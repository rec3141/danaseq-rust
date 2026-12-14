//! Streaming FASTA/FASTQ reader, writer, and DNA utility functions.

use std::io::{self, BufRead, Write};

use crate::gzip::open_auto_reader;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqFormat {
    Fasta,
    Fastq,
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
    #[inline]
    pub fn clear(&mut self) {
        self.header.clear();
        self.seq.clear();
        self.qual.clear();
        self.is_fastq = false;
    }

    /// Returns the first whitespace-delimited token of the header.
    #[inline]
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

#[inline]
fn strip_eol(buf: &mut Vec<u8>) {
    while let Some(&b) = buf.last() {
        if b == b'\n' || b == b'\r' {
            buf.pop();
        } else {
            break;
        }
    }
}

/// Streaming FASTA/FASTQ parser that reuses record buffers across iterations.
pub struct FastxReader<R: BufRead> {
    reader: R,
    format: Option<SeqFormat>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    record_idx: u64,
    eof: bool,
}

impl<R: BufRead> FastxReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            format: None,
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
        if let Some(h) = self.pending_header.take() {
            rec.header = h;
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
                            "FASTA record {} expected '>' header",
                            self.record_idx + 1
                        ),
                    ));
                }
                rec.header.extend_from_slice(&self.line_buf[1..]);
                break;
            }
        }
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
            rec.seq.extend_from_slice(&self.line_buf);
        }

        self.record_idx += 1;
        Ok(true)
    }

    fn read_fastq_record(&mut self, rec: &mut FastxRecord) -> io::Result<bool> {
        if let Some(h) = self.pending_header.take() {
            rec.header = h;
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
                            "FASTQ record {} expected '@' header",
                            self.record_idx + 1
                        ),
                    ));
                }
                rec.header.extend_from_slice(&self.line_buf[1..]);
                break;
            }
        }
        rec.is_fastq = true;

        // Sequence line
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

        // Plus line
        self.line_buf.clear();
        let n_plus = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n_plus == 0 || self.line_buf[0] != b'+' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "malformed FASTQ record {} (expected '+' separator)",
                    self.record_idx + 1
                ),
            ));
        }

        // Quality line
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
        if rec.qual.len() != rec.seq.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ record {} sequence length ({}) != quality length ({})",
                    self.record_idx + 1,
                    rec.seq.len(),
                    rec.qual.len()
                ),
            ));
        }

        self.record_idx += 1;
        Ok(true)
    }
}

/// Writes a FASTA record, wrapping sequence lines at `wrap` columns when `wrap > 0`.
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

/// Writes a FASTQ record.
pub fn write_fastq<W: Write>(
    w: &mut W,
    header: &[u8],
    seq: &[u8],
    qual: &[u8],
) -> io::Result<()> {
    w.write_all(b"@")?;
    w.write_all(header)?;
    w.write_all(b"\n")?;
    w.write_all(seq)?;
    w.write_all(b"\n+\n")?;
    w.write_all(qual)?;
    w.write_all(b"\n")?;
    Ok(())
}

/// Loads all sequences from a FASTA/FASTQ file into memory.
pub fn load_reference_contigs(path: &str) -> io::Result<Vec<(String, Vec<u8>)>> {
    let reader = open_auto_reader(path)?;
    let mut fx = FastxReader::new(reader);
    let mut rec = FastxRecord::default();
    let mut out = Vec::new();
    while fx.next_record(&mut rec)? {
        if !rec.seq.is_empty() {
            let name = String::from_utf8_lossy(rec.id()).into_owned();
            let seq: Vec<u8> = rec.seq.iter().map(|b| b.to_ascii_uppercase()).collect();
            out.push((name, seq));
        }
    }
    Ok(out)
}
