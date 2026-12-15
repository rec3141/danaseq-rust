//! Streaming FASTA/FASTQ parser and DNA sequence utilities.

use std::io::{self, BufRead};
use std::path::Path;

use crate::gz::open_buf_read;

/// Lookup table mapping ASCII DNA bases to 2-bit codes (`A=0, C=1, G=2, T=3`, invalid=`4`).
pub const BASE_TO_2BIT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Lookup table mapping ASCII DNA bases to uppercase complement bases.
pub const COMP_BASE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'a' as usize] = b'T';
    t[b'C' as usize] = b'G';
    t[b'c' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'g' as usize] = b'C';
    t[b'T' as usize] = b'A';
    t[b't' as usize] = b'A';
    t
};

/// Returns uppercase ASCII reverse complement of `seq`.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(COMP_BASE[b as usize]);
    }
    out
}

/// Normalizes DNA bytes in place to uppercase `A/C/G/T/N`.
#[inline]
pub fn normalize_dna_in_place(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        *b = match *b {
            b'A' | b'a' => b'A',
            b'C' | b'c' => b'C',
            b'G' | b'g' => b'G',
            b'T' | b't' => b'T',
            _ => b'N',
        };
    }
}

/// Decodes a 2-bit packed `l`-mer into ASCII bases.
pub fn decode_lmer(code: u64, l: usize) -> Vec<u8> {
    const LUT: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut out = vec![b'A'; l];
    let mut c = code;
    for i in (0..l).rev() {
        out[i] = LUT[(c & 3) as usize];
        c >>= 2;
    }
    out
}

/// Streaming reader that auto-detects FASTA (`>`) and FASTQ (`@`) records.
pub struct SeqReader {
    reader: Box<dyn BufRead + Send>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    is_fastq: Option<bool>,
}

impl SeqReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let reader = open_buf_read(path)?;
        Ok(Self {
            reader,
            line_buf: Vec::with_capacity(16384),
            pending_header: None,
            is_fastq: None,
        })
    }

    /// Reads the next sequence record into `seq_out`, returning `Ok(true)` if a record was read.
    pub fn next_seq(&mut self, seq_out: &mut Vec<u8>) -> io::Result<bool> {
        seq_out.clear();

        if self.is_fastq.is_none() {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(false);
                }
                trim_newline(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                match self.line_buf[0] {
                    b'@' => {
                        self.is_fastq = Some(true);
                        break;
                    }
                    b'>' => {
                        self.is_fastq = Some(false);
                        break;
                    }
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("unexpected FASTA/FASTQ header byte: 0x{:02x}", other),
                        ));
                    }
                }
            }
            // Header already consumed into `line_buf`.
            return self.read_body(seq_out);
        }

        if self.is_fastq == Some(true) {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(false);
                }
                trim_newline(&mut self.line_buf);
                if !self.line_buf.is_empty() {
                    break;
                }
            }
            if self.line_buf[0] != b'@' {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "unexpected FASTQ header byte: 0x{:02x} (expected '@')",
                        self.line_buf[0]
                    ),
                ));
            }
            self.read_body(seq_out)
        } else {
            if self.pending_header.is_none() {
                loop {
                    self.line_buf.clear();
                    let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                    if n == 0 {
                        return Ok(false);
                    }
                    trim_newline(&mut self.line_buf);
                    if !self.line_buf.is_empty() {
                        break;
                    }
                }
            } else {
                self.pending_header = None;
            }
            self.read_body(seq_out)
        }
    }

    fn read_body(&mut self, seq_out: &mut Vec<u8>) -> io::Result<bool> {
        if self.is_fastq == Some(true) {
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record at sequence line",
                ));
            }
            trim_newline(&mut self.line_buf);
            seq_out.extend_from_slice(&self.line_buf);
            normalize_dna_in_place(seq_out);

            // Validate '+' separator line and quality line length.
            self.line_buf.clear();
            let n_plus = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n_plus == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record at '+' line",
                ));
            }
            trim_newline(&mut self.line_buf);
            if !self.line_buf.starts_with(b"+") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "malformed FASTQ record: separator line must start with '+'",
                ));
            }

            self.line_buf.clear();
            let n_qual = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n_qual == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record at quality line",
                ));
            }
            trim_newline(&mut self.line_buf);
            if self.line_buf.len() != seq_out.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTQ record: sequence length ({}) != quality length ({})",
                        seq_out.len(),
                        self.line_buf.len()
                    ),
                ));
            }
            Ok(true)
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    break;
                }
                trim_newline(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] == b'>' {
                    self.pending_header = Some(self.line_buf.clone());
                    break;
                }
                seq_out.extend_from_slice(&self.line_buf);
            }
            normalize_dna_in_place(seq_out);
            Ok(true)
        }
    }
}

#[inline]
fn trim_newline(buf: &mut Vec<u8>) {
    while buf.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
        buf.pop();
    }
}
