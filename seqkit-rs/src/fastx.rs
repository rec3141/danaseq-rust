//! Streaming FASTA/FASTQ parser and writer with buffer reuse.

use std::io::{self, Read, Write};

const BUF_CAP: usize = 1024 * 1024;

/// Sequence record reused across streaming iterations.
#[derive(Clone, Debug, Default)]
pub struct Record {
    /// Header line without leading `>` or `@` and without trailing `\r\n`.
    pub header: Vec<u8>,
    /// Sequence bytes with line breaks removed.
    pub seq: Vec<u8>,
    /// Phred quality bytes (empty for FASTA).
    pub qual: Vec<u8>,
    /// True when parsed from FASTQ.
    pub is_fastq: bool,
}

impl Record {
    pub fn clear(&mut self) {
        self.header.clear();
        self.seq.clear();
        self.qual.clear();
        self.is_fastq = false;
    }

    /// First whitespace-delimited token of the header (`^(\S+)`).
    #[inline]
    pub fn id(&self) -> &[u8] {
        let end = self
            .header
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(self.header.len());
        &self.header[..end]
    }

    /// Header description following the ID and separating whitespace.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        match self.header.iter().position(|&b| b == b' ' || b == b'\t') {
            Some(i) => {
                let mut j = i + 1;
                while j < self.header.len()
                    && (self.header[j] == b' ' || self.header[j] == b'\t')
                {
                    j += 1;
                }
                &self.header[j..]
            }
            None => &[],
        }
    }
}

/// Find the index of the next `b'\n'` byte in `haystack` using 8-byte SWAR scanning.
#[inline]
pub fn find_newline(haystack: &[u8]) -> Option<usize> {
    const LO: u64 = 0x0101_0101_0101_0101;
    const HI: u64 = 0x8080_8080_8080_8080;
    const NL_MASK: u64 = 0x0A0A_0A0A_0A0A_0A0A;

    let mut i = 0usize;
    let len = haystack.len();
    let ptr = haystack.as_ptr();
    while i + 8 <= len {
        let word = unsafe { (ptr.add(i) as *const u64).read_unaligned() };
        let x = word ^ NL_MASK;
        let has_zero = x.wrapping_sub(LO) & !x & HI;
        if has_zero != 0 {
            let offset = (has_zero.trailing_zeros() >> 3) as usize;
            return Some(i + offset);
        }
        i += 8;
    }
    while i < len {
        if haystack[i] == b'\n' {
            return Some(i);
        }
        i += 1;
    }
    None
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Format {
    Unknown,
    Fasta,
    Fastq,
}

/// Buffered streaming FASTA/FASTQ reader.
pub struct FastxReader<R: Read> {
    inner: R,
    buf: Vec<u8>,
    pos: usize,
    filled: usize,
    eof: bool,
    format: Format,
    pending_header: Option<Vec<u8>>,
}

impl<R: Read> FastxReader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            buf: vec![0u8; BUF_CAP],
            pos: 0,
            filled: 0,
            eof: false,
            format: Format::Unknown,
            pending_header: None,
        }
    }

    pub fn format(&self) -> Format {
        self.format
    }

    #[inline]
    fn refill(&mut self) -> io::Result<usize> {
        if self.eof {
            return Ok(0);
        }
        let rem = self.filled - self.pos;
        if rem > 0 && self.pos > 0 {
            self.buf.copy_within(self.pos..self.filled, 0);
        }
        self.pos = 0;
        self.filled = rem;
        while self.filled < self.buf.len() {
            let n = self.inner.read(&mut self.buf[self.filled..])?;
            if n == 0 {
                self.eof = true;
                break;
            }
            self.filled += n;
            if self.filled >= 64 * 1024 {
                break;
            }
        }
        Ok(self.filled)
    }

    /// Read the next line (without trailing `\r\n`) into `dst`, returning false at EOF.
    #[inline]
    fn read_line_into(&mut self, dst: &mut Vec<u8>) -> io::Result<bool> {
        dst.clear();
        let mut any = false;
        loop {
            if self.pos >= self.filled {
                if self.refill()? == 0 {
                    break;
                }
            }
            let slice = &self.buf[self.pos..self.filled];
            if let Some(nl) = find_newline(slice) {
                let mut end = nl;
                if end > 0 && slice[end - 1] == b'\r' {
                    end -= 1;
                } else if end == 0 && dst.last() == Some(&b'\r') {
                    dst.pop();
                }
                dst.extend_from_slice(&slice[..end]);
                self.pos += nl + 1;
                any = true;
                break;
            } else {
                dst.extend_from_slice(slice);
                self.pos = self.filled;
                any = true;
            }
        }
        if any && dst.last() == Some(&b'\r') {
            dst.pop();
        }
        Ok(any)
    }

    /// Append a line (stripped of `\r\n`) to `dst`, stopping if the next line begins with `>`.
    /// Returns `Ok(true)` if a line was appended, `Ok(false)` on EOF or next FASTA header.
    #[inline]
    fn append_fasta_seq(&mut self, dst: &mut Vec<u8>) -> io::Result<()> {
        loop {
            if self.pos >= self.filled {
                if self.refill()? == 0 {
                    return Ok(());
                }
            }
            let slice = &self.buf[self.pos..self.filled];
            if slice[0] == b'>' {
                return Ok(());
            }
            if let Some(nl) = find_newline(slice) {
                let mut end = nl;
                if end > 0 && slice[end - 1] == b'\r' {
                    end -= 1;
                }
                dst.extend_from_slice(&slice[..end]);
                self.pos += nl + 1;
            } else {
                // Partial line spanning buffer boundary: copy chunk and continue until '\n'.
                dst.extend_from_slice(slice);
                self.pos = self.filled;
                loop {
                    if self.refill()? == 0 {
                        if dst.last() == Some(&b'\r') {
                            dst.pop();
                        }
                        return Ok(());
                    }
                    let s2 = &self.buf[self.pos..self.filled];
                    if let Some(nl2) = find_newline(s2) {
                        let mut end = nl2;
                        if end > 0 && s2[end - 1] == b'\r' {
                            end -= 1;
                        } else if end == 0 && dst.last() == Some(&b'\r') {
                            dst.pop();
                        }
                        dst.extend_from_slice(&s2[..end]);
                        self.pos += nl2 + 1;
                        break;
                    } else {
                        dst.extend_from_slice(s2);
                        self.pos = self.filled;
                    }
                }
            }
        }
    }

    /// Populate `rec` with the next FASTA or FASTQ record, returning `Ok(false)` at EOF.
    pub fn next_record(&mut self, rec: &mut Record) -> io::Result<bool> {
        rec.clear();
        if self.format == Format::Unknown {
            let mut line = Vec::with_capacity(256);
            loop {
                if !self.read_line_into(&mut line)? {
                    return Ok(false);
                }
                if line.is_empty() {
                    continue;
                }
                if line[0] == b'>' {
                    self.format = Format::Fasta;
                    rec.header.extend_from_slice(&line[1..]);
                    rec.is_fastq = false;
                    self.append_fasta_seq(&mut rec.seq)?;
                    return Ok(true);
                } else if line[0] == b'@' {
                    self.format = Format::Fastq;
                    rec.header.extend_from_slice(&line[1..]);
                    rec.is_fastq = true;
                    return self.finish_fastq_record(rec);
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("unexpected FASTA/FASTQ leading byte: 0x{:02x}", line[0]),
                    ));
                }
            }
        }

        match self.format {
            Format::Fasta => {
                if let Some(hdr) = self.pending_header.take() {
                    rec.header = hdr;
                } else {
                    loop {
                        if !self.read_line_into(&mut rec.header)? {
                            return Ok(false);
                        }
                        if rec.header.is_empty() {
                            continue;
                        }
                        if rec.header[0] != b'>' {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "expected '>' at start of FASTA record",
                            ));
                        }
                        rec.header.remove(0);
                        break;
                    }
                }
                rec.is_fastq = false;
                self.append_fasta_seq(&mut rec.seq)?;
                Ok(true)
            }
            Format::Fastq => {
                loop {
                    if !self.read_line_into(&mut rec.header)? {
                        return Ok(false);
                    }
                    if rec.header.is_empty() {
                        continue;
                    }
                    if rec.header[0] != b'@' {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "expected '@' at start of FASTQ record",
                        ));
                    }
                    rec.header.remove(0);
                    break;
                }
                rec.is_fastq = true;
                self.finish_fastq_record(rec)
            }
            Format::Unknown => unreachable!(),
        }
    }

    fn finish_fastq_record(&mut self, rec: &mut Record) -> io::Result<bool> {
        let mut line = Vec::with_capacity(256);
        // Read sequence line(s) until '+' separator line.
        if !self.read_line_into(&mut rec.seq)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record before sequence line",
            ));
        }
        loop {
            if !self.read_line_into(&mut line)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record before '+' separator",
                ));
            }
            if !line.is_empty() && line[0] == b'+' {
                break;
            }
            rec.seq.extend_from_slice(&line);
        }
        // Read quality line(s) matching sequence length.
        if !self.read_line_into(&mut rec.qual)? {
            if rec.seq.is_empty() {
                return Ok(true);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record before quality line",
            ));
        }
        while rec.qual.len() < rec.seq.len() {
            if !self.read_line_into(&mut line)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ quality shorter than sequence",
                ));
            }
            rec.qual.extend_from_slice(&line);
        }
        if rec.qual.len() != rec.seq.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ quality length ({}) does not match sequence length ({})",
                    rec.qual.len(),
                    rec.seq.len()
                ),
            ));
        }
        Ok(true)
    }
}

/// Write a sequence wrapped at `wrap` columns (`0` disables wrapping).
#[inline]
pub fn write_wrapped<W: Write>(w: &mut W, seq: &[u8], wrap: usize) -> io::Result<()> {
    if wrap == 0 {
        w.write_all(seq)?;
        w.write_all(b"\n")?;
        return Ok(());
    }
    if seq.is_empty() {
        w.write_all(b"\n")?;
        return Ok(());
    }
    for chunk in seq.chunks(wrap) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// Write a FASTA or FASTQ record with configurable FASTA wrap width.
#[inline]
pub fn write_record<W: Write>(w: &mut W, rec: &Record, wrap: usize) -> io::Result<()> {
    if rec.is_fastq {
        w.write_all(b"@")?;
        w.write_all(&rec.header)?;
        w.write_all(b"\n")?;
        w.write_all(&rec.seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(&rec.qual)?;
        w.write_all(b"\n")
    } else {
        w.write_all(b">")?;
        w.write_all(&rec.header)?;
        w.write_all(b"\n")?;
        write_wrapped(w, &rec.seq, wrap)
    }
}
