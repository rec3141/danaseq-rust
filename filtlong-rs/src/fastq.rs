//! Fast streaming FASTQ parser, strict record validator, and FASTA/FASTQ emitter.

use std::io::{self, Read, Write};

const BUF_CAP: usize = 256 * 1024;

/// Reusable FASTQ record buffer (lines stored without trailing `\r` or `\n`).
#[derive(Debug, Default, Clone)]
pub struct FastqRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub plus: Vec<u8>,
    pub qual: Vec<u8>,
}

impl FastqRecord {
    /// Extract the read identifier (header without leading `@`, up to first ASCII whitespace).
    #[inline]
    pub fn id(&self) -> &[u8] {
        let h = if self.header.first() == Some(&b'@') {
            &self.header[1..]
        } else {
            &self.header[..]
        };
        let end = h
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(h.len());
        &h[..end]
    }
}

/// Fast buffered line reader over any `Read` stream with minimal copying.
pub struct FastqReader<R: Read> {
    inner: R,
    buf: Vec<u8>,
    pos: usize,
    len: usize,
    eof: bool,
    line_num: u64,
}

impl<R: Read> FastqReader<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            buf: vec![0u8; BUF_CAP],
            pos: 0,
            len: 0,
            eof: false,
            line_num: 0,
        }
    }

    pub fn inner(&self) -> &R {
        &self.inner
    }

    pub fn line_number(&self) -> u64 {
        self.line_num
    }

    /// Read a single line (stripping trailing `\n` and `\r`) into `dst`.
    /// Returns `Ok(false)` at clean EOF when zero bytes are left.
    #[inline]
    fn read_line(&mut self, dst: &mut Vec<u8>) -> io::Result<bool> {
        dst.clear();
        let mut saw_any = false;

        loop {
            if self.pos < self.len {
                let avail = &self.buf[self.pos..self.len];
                if let Some(nl) = avail.iter().position(|&b| b == b'\n') {
                    dst.extend_from_slice(&avail[..nl]);
                    self.pos += nl + 1;
                    if dst.last() == Some(&b'\r') {
                        dst.pop();
                    }
                    self.line_num += 1;
                    return Ok(true);
                } else {
                    dst.extend_from_slice(avail);
                    self.pos = self.len;
                    saw_any = true;
                }
            }

            if self.eof {
                if saw_any {
                    if dst.last() == Some(&b'\r') {
                        dst.pop();
                    }
                    self.line_num += 1;
                    return Ok(true);
                }
                return Ok(false);
            }

            let n = self.inner.read(&mut self.buf)?;
            self.pos = 0;
            self.len = n;
            if n == 0 {
                self.eof = true;
            }
        }
    }

    /// Read the next 4-line FASTQ record into `rec`.
    ///
    /// Returns `Ok(false)` at clean EOF between records. Returns `InvalidData`
    /// if a record is truncated or structurally malformed (`@`, `+`, length mismatch).
    #[inline]
    pub fn read_record(&mut self, rec: &mut FastqRecord) -> io::Result<bool> {
        // Skip empty trailing lines only at EOF; any non-empty line must start a record.
        loop {
            if !self.read_line(&mut rec.header)? {
                return Ok(false);
            }
            if !rec.header.is_empty() {
                break;
            }
        }

        let start_line = self.line_num;
        if rec.header.first() != Some(&b'@') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ format error at line {start_line}: header does not start with '@'"
                ),
            ));
        }
        if rec.header.len() < 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("FASTQ format error at line {start_line}: empty read identifier"),
            ));
        }

        if !self.read_line(&mut rec.seq)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("truncated FASTQ record at line {start_line}: missing sequence line"),
            ));
        }
        if !self.read_line(&mut rec.plus)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("truncated FASTQ record at line {start_line}: missing '+' line"),
            ));
        }
        if rec.plus.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ format error at line {}: separator does not start with '+'",
                    start_line + 2
                ),
            ));
        }
        if !self.read_line(&mut rec.qual)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("truncated FASTQ record at line {start_line}: missing quality line"),
            ));
        }
        if rec.seq.len() != rec.qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ format error at line {start_line}: sequence length ({}) != quality length ({})",
                    rec.seq.len(),
                    rec.qual.len()
                ),
            ));
        }
        Ok(true)
    }
}

/// Precomputed table of valid IUPAC nucleotide ASCII bytes.
const fn build_seq_lut() -> [bool; 256] {
    let mut lut = [false; 256];
    let allowed = b"ACGTNacgtnRYKMSWBDHVUrykmswbdhvu";
    let mut i = 0;
    while i < allowed.len() {
        lut[allowed[i] as usize] = true;
        i += 1;
    }
    lut
}

static SEQ_VALID_LUT: [bool; 256] = build_seq_lut();

/// Strictly validate all structural and alphabet invariants of a parsed FASTQ record.
#[inline]
pub fn validate_record_strict(rec: &FastqRecord, record_index: u64) -> Result<(), String> {
    if rec.header.first() != Some(&b'@') || rec.header.len() < 2 {
        return Err(format!("record {record_index}: malformed '@' header"));
    }
    if rec.id().is_empty() {
        return Err(format!("record {record_index}: empty read ID after '@'"));
    }
    if rec.plus.first() != Some(&b'+') {
        return Err(format!("record {record_index}: malformed '+' separator"));
    }
    if rec.plus.len() > 1 && &rec.plus[1..] != &rec.header[1..] {
        // Optional header repeat after '+' must match the '@' header if present.
        let plus_id_end = rec.plus[1..]
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(rec.plus.len() - 1);
        if &rec.plus[1..1 + plus_id_end] != rec.id() {
            return Err(format!(
                "record {record_index}: '+' comment does not match '@' header"
            ));
        }
    }
    if rec.seq.len() != rec.qual.len() {
        return Err(format!(
            "record {record_index}: sequence length ({}) != quality length ({})",
            rec.seq.len(),
            rec.qual.len()
        ));
    }
    for (idx, &b) in rec.seq.iter().enumerate() {
        if !SEQ_VALID_LUT[b as usize] {
            return Err(format!(
                "record {record_index}: invalid sequence byte 0x{b:02x} at position {idx}"
            ));
        }
    }
    for (idx, &q) in rec.qual.iter().enumerate() {
        if !(33..=126).contains(&q) {
            return Err(format!(
                "record {record_index}: invalid ASCII quality byte 0x{q:02x} at position {idx} (expected 33..=126)"
            ));
        }
    }
    Ok(())
}

/// Write a FASTQ record (with optional head/tail crop) as FASTQ or FASTA.
#[inline]
pub fn write_record<W: Write>(
    w: &mut W,
    rec: &FastqRecord,
    headcrop: usize,
    tailcrop: usize,
    to_fasta: bool,
) -> io::Result<()> {
    let len = rec.seq.len();
    if headcrop + tailcrop >= len {
        return Ok(());
    }
    let start = headcrop;
    let end = len - tailcrop;
    let seq = &rec.seq[start..end];

    if to_fasta {
        w.write_all(b">")?;
        w.write_all(rec.id())?;
        w.write_all(b"\n")?;
        w.write_all(seq)?;
        w.write_all(b"\n")
    } else {
        let qual = &rec.qual[start..end];
        w.write_all(&rec.header)?;
        w.write_all(b"\n")?;
        w.write_all(seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(qual)?;
        w.write_all(b"\n")
    }
}
