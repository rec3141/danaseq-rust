//! Streaming plain and gzipped FASTQ/FASTA reader and writer for paired and single-end reads.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::cli::{is_stdin_spec, is_stdout_spec, wants_gzip_output};
use crate::zlib::{open_maybe_gz, GzipWriter};

const IO_BUF_SIZE: usize = 256 * 1024;

/// A single sequencing read (FASTQ or FASTA).
#[derive(Debug, Clone)]
pub struct ReadRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub is_fastq: bool,
}

impl ReadRecord {
    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        if self.is_fastq {
            w.write_all(b"@")?;
            w.write_all(&self.header)?;
            w.write_all(b"\n")?;
            w.write_all(&self.seq)?;
            w.write_all(b"\n+\n")?;
            w.write_all(&self.qual)?;
            w.write_all(b"\n")
        } else {
            w.write_all(b">")?;
            w.write_all(&self.header)?;
            w.write_all(b"\n")?;
            w.write_all(&self.seq)?;
            w.write_all(b"\n")
        }
    }
}

/// Streaming single-file FASTQ/FASTA reader supporting plain and `.gz` inputs.
pub struct SeqReader {
    reader: BufReader<Box<dyn Read + Send>>,
    peek_line: Option<Vec<u8>>,
    line_buf: Vec<u8>,
}

impl SeqReader {
    pub fn open(path: &str) -> io::Result<Self> {
        let stream: Box<dyn Read + Send> = if is_stdin_spec(path) {
            Box::new(io::stdin())
        } else {
            open_maybe_gz(Path::new(path))?
        };
        Ok(Self {
            reader: BufReader::with_capacity(IO_BUF_SIZE, stream),
            peek_line: None,
            line_buf: Vec::with_capacity(512),
        })
    }

    fn read_trimmed_line(&mut self) -> io::Result<Option<Vec<u8>>> {
        if let Some(p) = self.peek_line.take() {
            return Ok(Some(p));
        }
        self.line_buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n == 0 {
            return Ok(None);
        }
        while matches!(self.line_buf.last(), Some(b'\n' | b'\r')) {
            self.line_buf.pop();
        }
        Ok(Some(std::mem::take(&mut self.line_buf)))
    }

    pub fn next_record(&mut self) -> io::Result<Option<ReadRecord>> {
        let header_line = loop {
            match self.read_trimmed_line()? {
                None => return Ok(None),
                Some(line) if line.is_empty() => continue,
                Some(line) => break line,
            }
        };

        if header_line[0] == b'@' {
            let header = header_line[1..].to_vec();
            let seq = self.read_trimmed_line()?.ok_or_else(|| {
                io::Error::new(io::ErrorKind::UnexpectedEof, "truncated FASTQ sequence")
            })?;
            let _plus = self.read_trimmed_line()?.ok_or_else(|| {
                io::Error::new(io::ErrorKind::UnexpectedEof, "truncated FASTQ plus line")
            })?;
            let qual = self.read_trimmed_line()?.ok_or_else(|| {
                io::Error::new(io::ErrorKind::UnexpectedEof, "truncated FASTQ quality")
            })?;
            Ok(Some(ReadRecord {
                header,
                seq,
                qual,
                is_fastq: true,
            }))
        } else if header_line[0] == b'>' {
            let header = header_line[1..].to_vec();
            let mut seq = Vec::new();
            loop {
                match self.read_trimmed_line()? {
                    None => break,
                    Some(line) if line.is_empty() => continue,
                    Some(line) if line[0] == b'>' => {
                        self.peek_line = Some(line);
                        break;
                    }
                    Some(line) => seq.extend_from_slice(&line),
                }
            }
            Ok(Some(ReadRecord {
                header,
                seq,
                qual: Vec::new(),
                is_fastq: false,
            }))
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected FASTQ '@' or FASTA '>', got byte {}", header_line[0]),
            ))
        }
    }
}

/// Pair or single read unit produced by `PairedSeqReader`.
#[derive(Debug, Clone)]
pub struct ReadUnit {
    pub r1: ReadRecord,
    pub r2: Option<ReadRecord>,
}

/// Unified single-end, dual-file paired, and interleaved read stream.
pub struct PairedSeqReader {
    r1: SeqReader,
    r2: Option<SeqReader>,
    interleaved: bool,
}

impl PairedSeqReader {
    pub fn open(in1: &str, in2: Option<&str>, interleaved: bool) -> io::Result<Self> {
        let r1 = SeqReader::open(in1)?;
        let r2 = match in2 {
            Some(p) => Some(SeqReader::open(p)?),
            None => None,
        };
        Ok(Self {
            r1,
            r2,
            interleaved: interleaved && in2.is_none(),
        })
    }

    pub fn next_batch(&mut self, max_units: usize) -> io::Result<Vec<ReadUnit>> {
        let mut batch = Vec::with_capacity(max_units.min(4096));
        for _ in 0..max_units {
            let Some(rec1) = self.r1.next_record()? else {
                break;
            };
            let rec2 = if let Some(ref mut r2) = self.r2 {
                r2.next_record()?
            } else if self.interleaved {
                self.r1.next_record()?
            } else {
                None
            };
            batch.push(ReadUnit { r1: rec1, r2: rec2 });
        }
        Ok(batch)
    }
}

/// Buffered plain or gzipped output stream for FASTQ/FASTA writing.
pub struct SeqWriter {
    inner: Box<dyn Write + Send>,
}

impl SeqWriter {
    pub fn create(path: &str, zip_level: i32) -> io::Result<Self> {
        let inner: Box<dyn Write + Send> = if is_stdout_spec(path) {
            Box::new(BufWriter::with_capacity(IO_BUF_SIZE, io::stdout()))
        } else if wants_gzip_output(path) {
            let f = BufWriter::with_capacity(IO_BUF_SIZE, File::create(path)?);
            Box::new(BufWriter::with_capacity(
                IO_BUF_SIZE,
                GzipWriter::new(f, zip_level)?,
            ))
        } else {
            Box::new(BufWriter::with_capacity(IO_BUF_SIZE, File::create(path)?))
        };
        Ok(Self { inner })
    }

    pub fn write_record(&mut self, rec: &ReadRecord) -> io::Result<()> {
        rec.write_to(&mut self.inner)
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}
