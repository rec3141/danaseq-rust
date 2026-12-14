//! Streaming FASTA/FASTQ reader, writer, structural validator, and DNA sequence utilities.

use std::io::{self, BufRead, Write};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqFormat {
    Fasta,
    Fastq,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QualityOffset {
    Auto,
    Phred33,
    Phred64,
}

/// Reusable FASTA/FASTQ sequence record.
#[derive(Debug, Clone, Default)]
pub struct FastxRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub is_fastq: bool,
}

impl FastxRecord {
    pub fn clear(&mut self) {
        self.header.clear();
        self.seq.clear();
        self.qual.clear();
        self.is_fastq = false;
    }

    /// Returns the first whitespace-delimited token of the header.
    pub fn id(&self) -> &[u8] {
        let mut end = 0;
        while end < self.header.len() {
            let b = self.header[end];
            if b == b' ' || b == b'\t' {
                break;
            }
            end += 1;
        }
        &self.header[..end]
    }
}

/// Infers sequence format from a filename or `stdin.fq` / `stdout.fa` hint.
pub fn infer_format_from_name(spec: &str) -> Option<SeqFormat> {
    let mut lower = spec.to_ascii_lowercase();
    for suffix in [".gz", ".bgz", ".gzip"] {
        if lower.ends_with(suffix) {
            let new_len = lower.len() - suffix.len();
            lower.truncate(new_len);
            break;
        }
    }
    if lower.ends_with(".fq") || lower.ends_with(".fastq") {
        Some(SeqFormat::Fastq)
    } else if lower.ends_with(".fa") || lower.ends_with(".fasta") || lower.ends_with(".fna") {
        Some(SeqFormat::Fasta)
    } else {
        None
    }
}

/// Streaming FASTA/FASTQ parser with strict structural validation.
pub struct FastxReader<R: BufRead> {
    reader: R,
    format: Option<SeqFormat>,
    qin: QualityOffset,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    record_idx: u64,
    eof: bool,
}

impl<R: BufRead> FastxReader<R> {
    pub fn new(reader: R, format_hint: Option<SeqFormat>, qin: QualityOffset) -> Self {
        Self {
            reader,
            format: format_hint,
            qin,
            line_buf: Vec::with_capacity(4096),
            pending_header: None,
            record_idx: 0,
            eof: false,
        }
    }

    /// Reads the next record into `rec`. Returns `Ok(false)` on clean EOF.
    pub fn next_record(&mut self, rec: &mut FastxRecord) -> io::Result<bool> {
        rec.clear();
        if self.eof {
            return Ok(false);
        }

        if self.format.is_none() {
            // Detect format from the first non-empty line.
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(false);
                }
                strip_eol(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                match self.line_buf[0] {
                    b'>' => {
                        self.format = Some(SeqFormat::Fasta);
                        self.pending_header = Some(self.line_buf[1..].to_vec());
                        break;
                    }
                    b'@' => {
                        self.format = Some(SeqFormat::Fastq);
                        self.pending_header = Some(self.line_buf[1..].to_vec());
                        break;
                    }
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "invalid FASTA/FASTQ start byte 0x{:02x} ('{}')",
                                other, other as char
                            ),
                        ));
                    }
                }
            }
        }

        match self.format.unwrap() {
            SeqFormat::Fasta => self.read_fasta_record(rec),
            SeqFormat::Fastq => self.read_fastq_record(rec),
        }
    }

    fn read_fasta_record(&mut self, rec: &mut FastxRecord) -> io::Result<bool> {
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(false);
                }
                strip_eol(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] != b'>' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTA record {} expected '>' header, found '{}'",
                            self.record_idx + 1,
                            String::from_utf8_lossy(&self.line_buf[..self.line_buf.len().min(32)])
                        ),
                    ));
                }
                break self.line_buf[1..].to_vec();
            }
        };

        rec.header = header;
        rec.is_fastq = false;

        loop {
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                self.eof = true;
                break;
            }
            strip_eol(&mut self.line_buf);
            if self.line_buf.is_empty() {
                continue;
            }
            if self.line_buf[0] == b'>' {
                self.pending_header = Some(self.line_buf[1..].to_vec());
                break;
            }
            for &b in &self.line_buf {
                if b > b' ' {
                    rec.seq.push(b);
                }
            }
        }

        self.record_idx += 1;
        Ok(true)
    }

    fn read_fastq_record(&mut self, rec: &mut FastxRecord) -> io::Result<bool> {
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(false);
                }
                strip_eol(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] != b'@' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ record {} expected '@' header, found '{}'",
                            self.record_idx + 1,
                            String::from_utf8_lossy(&self.line_buf[..self.line_buf.len().min(32)])
                        ),
                    ));
                }
                break self.line_buf[1..].to_vec();
            }
        };

        if header.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("FASTQ record {} has empty header", self.record_idx + 1),
            ));
        }

        // Line 2: sequence
        self.line_buf.clear();
        let n_seq = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n_seq == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "truncated FASTQ record {} (missing sequence line)",
                    self.record_idx + 1
                ),
            ));
        }
        strip_eol(&mut self.line_buf);
        rec.seq.extend_from_slice(&self.line_buf);

        // Line 3: '+' separator
        self.line_buf.clear();
        let n_plus = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n_plus == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "truncated FASTQ record {} (missing '+' separator line)",
                    self.record_idx + 1
                ),
            ));
        }
        strip_eol(&mut self.line_buf);
        if self.line_buf.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ record {} expected '+' separator, found '{}'",
                    self.record_idx + 1,
                    String::from_utf8_lossy(&self.line_buf[..self.line_buf.len().min(32)])
                ),
            ));
        }

        // Line 4: quality
        self.line_buf.clear();
        let n_qual = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n_qual == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "truncated FASTQ record {} (missing quality line)",
                    self.record_idx + 1
                ),
            ));
        }
        strip_eol(&mut self.line_buf);
        rec.qual.extend_from_slice(&self.line_buf);

        if rec.seq.len() != rec.qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ record {} sequence/quality length mismatch ({} vs {})",
                    self.record_idx + 1,
                    rec.seq.len(),
                    rec.qual.len()
                ),
            ));
        }

        validate_qualities(&rec.qual, self.qin, self.record_idx + 1)?;

        rec.header = header;
        rec.is_fastq = true;
        self.record_idx += 1;
        Ok(true)
    }
}

fn validate_qualities(qual: &[u8], qin: QualityOffset, record_num: u64) -> io::Result<()> {
    let (min_q, max_q) = match qin {
        QualityOffset::Phred33 | QualityOffset::Auto => (33u8, 126u8),
        QualityOffset::Phred64 => (59u8, 126u8),
    };
    for &q in qual {
        if q < min_q || q > max_q {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ record {} quality byte {} out of valid ASCII range [{}..={}]",
                    record_num, q, min_q, max_q
                ),
            ));
        }
    }
    Ok(())
}

#[inline]
fn strip_eol(buf: &mut Vec<u8>) {
    while let Some(&last) = buf.last() {
        if last == b'\n' || last == b'\r' {
            buf.pop();
        } else {
            break;
        }
    }
}

/// Writes a FASTA record, wrapping sequence lines at `wrap` columns (0 disables wrapping).
pub fn write_fasta<W: Write>(
    w: &mut W,
    header: &[u8],
    seq: &[u8],
    wrap: usize,
) -> io::Result<()> {
    w.write_all(b">")?;
    w.write_all(header)?;
    w.write_all(b"\n")?;
    if wrap == 0 || seq.len() <= wrap {
        w.write_all(seq)?;
        w.write_all(b"\n")?;
    } else {
        for chunk in seq.chunks(wrap) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    Ok(())
}

/// Writes a FASTQ record, synthesizing `qfake` qualities when converting from FASTA.
pub fn write_fastq<W: Write>(
    w: &mut W,
    header: &[u8],
    seq: &[u8],
    qual: &[u8],
    qfake: u8,
    fake_buf: &mut Vec<u8>,
) -> io::Result<()> {
    w.write_all(b"@")?;
    w.write_all(header)?;
    w.write_all(b"\n")?;
    w.write_all(seq)?;
    w.write_all(b"\n+\n")?;
    if qual.len() == seq.len() {
        w.write_all(qual)?;
    } else {
        if fake_buf.len() < seq.len() {
            fake_buf.resize(seq.len(), qfake);
        }
        w.write_all(&fake_buf[..seq.len()])?;
    }
    w.write_all(b"\n")?;
    Ok(())
}

/// Compares paired-end read names, stripping `/1`, `/2`, or whitespace-separated comments.
pub fn pair_names_match(h1: &[u8], h2: &[u8]) -> bool {
    let n1 = canonical_pair_id(h1);
    let n2 = canonical_pair_id(h2);
    n1 == n2
}

fn canonical_pair_id(header: &[u8]) -> &[u8] {
    let mut end = 0;
    while end < header.len() {
        let b = header[end];
        if b == b' ' || b == b'\t' {
            break;
        }
        end += 1;
    }
    let id = &header[..end];
    if id.len() >= 2 && id[id.len() - 2] == b'/' && (id[id.len() - 1] == b'1' || id[id.len() - 1] == b'2') {
        &id[..id.len() - 2]
    } else {
        id
    }
}

/// Uppercase complement lookup table for canonical sequence comparisons.
pub const UPPER_COMPLEMENT_TABLE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'a' as usize] = b'T';
    t[b'T' as usize] = b'A';
    t[b't' as usize] = b'A';
    t[b'U' as usize] = b'A';
    t[b'u' as usize] = b'A';
    t[b'C' as usize] = b'G';
    t[b'c' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'g' as usize] = b'C';
    t[b'N' as usize] = b'N';
    t[b'n' as usize] = b'N';
    t[b'R' as usize] = b'Y';
    t[b'r' as usize] = b'Y';
    t[b'Y' as usize] = b'R';
    t[b'y' as usize] = b'R';
    t[b'S' as usize] = b'S';
    t[b's' as usize] = b'S';
    t[b'W' as usize] = b'W';
    t[b'w' as usize] = b'W';
    t[b'K' as usize] = b'M';
    t[b'k' as usize] = b'M';
    t[b'M' as usize] = b'K';
    t[b'm' as usize] = b'K';
    t[b'B' as usize] = b'V';
    t[b'b' as usize] = b'V';
    t[b'V' as usize] = b'B';
    t[b'v' as usize] = b'B';
    t[b'D' as usize] = b'H';
    t[b'd' as usize] = b'H';
    t[b'H' as usize] = b'D';
    t[b'h' as usize] = b'D';
    t
};

/// 2-bit DNA encoding (`A=0, C=1, G=2, T/U=3`, non-ACGT = 4).
pub const BASE_2BIT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Writes uppercase reverse complement of `seq` into `out`.
pub fn revcomp_upper_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &b in seq.iter().rev() {
        out.push(UPPER_COMPLEMENT_TABLE[b as usize]);
    }
}

/// Computes uppercase reverse complement as a new `Vec<u8>`.
#[cfg(test)]
pub fn revcomp_upper(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    revcomp_upper_into(seq, &mut out);
    out
}
