//! Streaming FASTA and FASTQ parser supporting plain and gzipped inputs.

use std::io::{self, BufRead};
use std::path::Path;

use crate::gzip::open_maybe_gz;

#[derive(Clone, Debug)]
pub struct SeqRecord {
    pub id: String,
    pub header: String,
    pub seq: Vec<u8>,
}

enum Format {
    Fasta,
    Fastq,
}

/// Streaming reader for FASTA or FASTQ files (auto-detected from first non-empty byte).
pub struct SeqReader {
    reader: Box<dyn BufRead + Send>,
    format: Option<Format>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
}

impl SeqReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let reader = open_maybe_gz(path)?;
        Ok(Self::from_buf_read(reader))
    }

    pub fn from_buf_read(reader: Box<dyn BufRead + Send>) -> Self {
        Self {
            reader,
            format: None,
            line_buf: Vec::with_capacity(4096),
            pending_header: None,
        }
    }

    fn read_trimmed_line(&mut self) -> io::Result<usize> {
        self.line_buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
        while self.line_buf.last().copied() == Some(b'\n')
            || self.line_buf.last().copied() == Some(b'\r')
        {
            self.line_buf.pop();
        }
        Ok(n)
    }

    fn parse_header_bytes(raw: &[u8]) -> (String, String) {
        let trimmed = raw.strip_prefix(b">").or_else(|| raw.strip_prefix(b"@")).unwrap_or(raw);
        let full = String::from_utf8_lossy(trimmed).trim().to_string();
        let id = full
            .split(|c: char| c.is_ascii_whitespace())
            .next()
            .unwrap_or("")
            .to_string();
        (id, full)
    }

    /// Read the next sequence record, returning `Ok(None)` at EOF.
    pub fn next_record(&mut self) -> io::Result<Option<SeqRecord>> {
        if self.format.is_none() {
            loop {
                let n = self.read_trimmed_line()?;
                if n == 0 {
                    return Ok(None);
                }
                if self.line_buf.is_empty() {
                    continue;
                }
                match self.line_buf[0] {
                    b'>' => {
                        self.format = Some(Format::Fasta);
                        self.pending_header = Some(self.line_buf.clone());
                        break;
                    }
                    b'@' => {
                        self.format = Some(Format::Fastq);
                        self.pending_header = Some(self.line_buf.clone());
                        break;
                    }
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("expected '>' or '@' at start of FASTA/FASTQ, got byte 0x{other:02x}"),
                        ));
                    }
                }
            }
        }

        match self.format {
            Some(Format::Fasta) => self.next_fasta(),
            Some(Format::Fastq) => self.next_fastq(),
            None => Ok(None),
        }
    }

    fn next_fasta(&mut self) -> io::Result<Option<SeqRecord>> {
        let header_bytes = match self.pending_header.take() {
            Some(h) => h,
            None => return Ok(None),
        };
        let (id, header) = Self::parse_header_bytes(&header_bytes);
        let mut seq = Vec::with_capacity(4096);

        loop {
            let n = self.read_trimmed_line()?;
            if n == 0 {
                break;
            }
            if self.line_buf.is_empty() {
                continue;
            }
            if self.line_buf[0] == b'>' {
                self.pending_header = Some(self.line_buf.clone());
                break;
            }
            seq.extend_from_slice(&self.line_buf);
        }

        Ok(Some(SeqRecord { id, header, seq }))
    }

    fn next_fastq(&mut self) -> io::Result<Option<SeqRecord>> {
        let header_bytes = match self.pending_header.take() {
            Some(h) => h,
            None => loop {
                let n = self.read_trimmed_line()?;
                if n == 0 {
                    return Ok(None);
                }
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] != b'@' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "expected '@' header line in FASTQ",
                    ));
                }
                break self.line_buf.clone();
            },
        };

        let (id, header) = Self::parse_header_bytes(&header_bytes);

        let n_seq = self.read_trimmed_line()?;
        if n_seq == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record (missing sequence line)",
            ));
        }
        let seq = self.line_buf.clone();

        // Skip '+' line and quality line.
        let n_plus = self.read_trimmed_line()?;
        if n_plus == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record (missing '+' line)",
            ));
        }
        let n_qual = self.read_trimmed_line()?;
        if n_qual == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record (missing quality line)",
            ));
        }

        Ok(Some(SeqRecord { id, header, seq }))
    }
}
