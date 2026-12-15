//! Streaming FASTA/FASTQ reader and input path collection.

use std::fs;
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

use crate::gzip::open_maybe_gz;

/// A single sequence record parsed from FASTA or FASTQ.
#[derive(Clone, Debug)]
pub struct SeqRecord {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Streaming reader supporting multi-line FASTA and 4-line FASTQ (plain or gzip).
pub struct FastxReader {
    reader: Box<dyn BufRead + Send>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    is_fastq: Option<bool>,
}

impl FastxReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let reader = open_maybe_gz(path)?;
        Ok(Self {
            reader,
            line_buf: Vec::with_capacity(4096),
            pending_header: None,
            is_fastq: None,
        })
    }

    /// Read the next sequence record, returning `Ok(None)` at EOF.
    pub fn next_record(&mut self) -> io::Result<Option<SeqRecord>> {
        loop {
            let header = if let Some(h) = self.pending_header.take() {
                h
            } else {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(None);
                }
                trim_eol(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                self.line_buf.clone()
            };

            let first = header[0];
            if self.is_fastq.is_none() {
                if first == b'@' {
                    self.is_fastq = Some(true);
                } else if first == b'>' {
                    self.is_fastq = Some(false);
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "expected '>' or '@' at start of FASTA/FASTQ, got byte 0x{first:02x}"
                        ),
                    ));
                }
            }

            if self.is_fastq == Some(true) {
                if first != b'@' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "malformed FASTQ record: expected '@' header line, got byte 0x{first:02x}"
                        ),
                    ));
                }
                let id = extract_id(&header[1..]);
                let mut seq = Vec::new();
                self.line_buf.clear();
                if self.reader.read_until(b'\n', &mut self.line_buf)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!("truncated FASTQ record '{id}': missing sequence line"),
                    ));
                }
                trim_eol(&mut self.line_buf);
                seq.extend_from_slice(&self.line_buf);

                // Require '+' separator line.
                self.line_buf.clear();
                if self.reader.read_until(b'\n', &mut self.line_buf)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!("truncated FASTQ record '{id}': missing '+' separator line"),
                    ));
                }
                trim_eol(&mut self.line_buf);
                if self.line_buf.first() != Some(&b'+') {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("malformed FASTQ record '{id}': expected '+' separator line"),
                    ));
                }

                // Require quality line with matching length.
                self.line_buf.clear();
                if self.reader.read_until(b'\n', &mut self.line_buf)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!("truncated FASTQ record '{id}': missing quality line"),
                    ));
                }
                trim_eol(&mut self.line_buf);
                if self.line_buf.len() != seq.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "malformed FASTQ record '{id}': quality length ({}) does not match sequence length ({})",
                            self.line_buf.len(),
                            seq.len()
                        ),
                    ));
                }
                return Ok(Some(SeqRecord { id, seq }));
            } else {
                if first != b'>' {
                    continue;
                }
                let id = extract_id(&header[1..]);
                let mut seq = Vec::with_capacity(4096);
                loop {
                    self.line_buf.clear();
                    let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                    if n == 0 {
                        break;
                    }
                    trim_eol(&mut self.line_buf);
                    if self.line_buf.is_empty() {
                        continue;
                    }
                    if self.line_buf[0] == b'>' {
                        self.pending_header = Some(self.line_buf.clone());
                        break;
                    }
                    seq.extend_from_slice(&self.line_buf);
                }
                return Ok(Some(SeqRecord { id, seq }));
            }
        }
    }
}

fn trim_eol(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

fn extract_id(raw: &[u8]) -> String {
    let end = raw
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(raw.len());
    String::from_utf8_lossy(&raw[..end]).into_owned()
}

/// Read all sequence records from a FASTA/FASTQ file.
pub fn read_all_records<P: AsRef<Path>>(path: P) -> io::Result<Vec<SeqRecord>> {
    let mut reader = FastxReader::open(path)?;
    let mut records = Vec::new();
    while let Some(rec) = reader.next_record()? {
        records.push(rec);
    }
    Ok(records)
}

/// Derive a clean bin or genome identifier from a FASTA filename.
pub fn stem_id(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown");
    let stripped = name.strip_suffix(".gz").unwrap_or(name);
    for ext in [".fasta", ".fna", ".fa", ".fastq", ".fq"] {
        if let Some(s) = stripped.strip_suffix(ext) {
            return s.to_string();
        }
    }
    stripped.to_string()
}

fn is_seq_file(path: &Path) -> bool {
    let Some(name) = path.file_name().and_then(|s| s.to_str()) else {
        return false;
    };
    let lower = name.to_ascii_lowercase();
    let stripped = lower.strip_suffix(".gz").unwrap_or(&lower);
    stripped.ends_with(".fa")
        || stripped.ends_with(".fna")
        || stripped.ends_with(".fasta")
        || stripped.ends_with(".fq")
        || stripped.ends_with(".fastq")
}

/// Collect sequence file paths from a list of files and/or directories (sorted deterministically).
pub fn collect_input_paths(inputs: &[String]) -> io::Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    for item in inputs {
        let p = PathBuf::from(item);
        if p.is_dir() {
            let mut entries = Vec::new();
            for entry in fs::read_dir(&p)? {
                let ep = entry?.path();
                if ep.is_file() && is_seq_file(&ep) {
                    entries.push(ep);
                }
            }
            entries.sort();
            out.extend(entries);
        } else {
            out.push(p);
        }
    }
    Ok(out)
}
