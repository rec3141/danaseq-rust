//! Compact FASTQ/FASTA paired-end read store backed by contiguous byte arrays.

use std::io::{self, BufRead};
use std::path::Path;

use crate::gzip::open_maybe_gz;

/// Contiguous storage for DNA sequences (either paired-end or single-end).
/// Paired-end reads are stored consecutively as `(2*i, 2*i + 1)` for `i < n_pairs`.
#[derive(Debug, Clone, Default)]
pub struct ReadStore {
    /// Uppercase ASCII bases concatenated across all reads.
    pub seq_data: Vec<u8>,
    /// Start offset of each read in `seq_data`, with trailing sentinel `seq_data.len()`.
    pub offsets: Vec<u64>,
    /// Number of paired-end read pairs (indices `0 .. 2*n_pairs`).
    pub n_pairs: usize,
}

impl ReadStore {
    pub fn new() -> Self {
        Self {
            seq_data: Vec::new(),
            offsets: vec![0],
            n_pairs: 0,
        }
    }

    #[inline]
    pub fn num_reads(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn total_bases(&self) -> usize {
        self.seq_data.len()
    }

    #[inline]
    pub fn read_seq(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.seq_data[s..e]
    }

    #[inline]
    pub fn pair_seqs(&self, pair_idx: usize) -> (&[u8], &[u8]) {
        (self.read_seq(2 * pair_idx), self.read_seq(2 * pair_idx + 1))
    }

    pub fn push_read(&mut self, seq: &[u8]) {
        self.seq_data.reserve(seq.len());
        for &b in seq {
            self.seq_data.push(b.to_ascii_uppercase());
        }
        self.offsets.push(self.seq_data.len() as u64);
    }

    pub fn push_pair(&mut self, r1: &[u8], r2: &[u8]) {
        self.push_read(r1);
        self.push_read(r2);
        self.n_pairs += 1;
    }

    /// Load paired-end reads from separate R1 and R2 FASTQ/FASTA files (plain or `.gz`).
    pub fn load_paired<P: AsRef<Path>>(
        r1_path: P,
        r2_path: P,
        max_pairs: Option<usize>,
    ) -> io::Result<Self> {
        let mut reader1 = SeqReader::open(r1_path)?;
        let mut reader2 = SeqReader::open(r2_path)?;
        let mut store = Self::new();
        let mut s1 = Vec::with_capacity(256);
        let mut s2 = Vec::with_capacity(256);

        loop {
            if let Some(lim) = max_pairs {
                if store.n_pairs >= lim {
                    break;
                }
            }
            let ok1 = reader1.next_seq(&mut s1)?;
            let ok2 = reader2.next_seq(&mut s2)?;
            match (ok1, ok2) {
                (true, true) => store.push_pair(&s1, &s2),
                (false, false) => break,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "R1 and R2 files have unequal read counts",
                    ));
                }
            }
        }
        Ok(store)
    }

    /// Load interleaved paired-end reads from a single FASTQ/FASTA file (plain or `.gz`).
    pub fn load_interleaved<P: AsRef<Path>>(
        path: P,
        max_pairs: Option<usize>,
    ) -> io::Result<Self> {
        let mut reader = SeqReader::open(path)?;
        let mut store = Self::new();
        let mut s1 = Vec::with_capacity(256);
        let mut s2 = Vec::with_capacity(256);

        loop {
            if let Some(lim) = max_pairs {
                if store.n_pairs >= lim {
                    break;
                }
            }
            if !reader.next_seq(&mut s1)? {
                break;
            }
            if !reader.next_seq(&mut s2)? {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "interleaved file has odd number of reads",
                ));
            }
            store.push_pair(&s1, &s2);
        }
        Ok(store)
    }
}

/// Streaming FASTQ/FASTA sequence reader that extracts only nucleotide lines.
struct SeqReader {
    inner: Box<dyn BufRead + Send>,
    line: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    is_fastq: Option<bool>,
}

fn read_trimmed_line(inner: &mut dyn BufRead, dst: &mut Vec<u8>) -> io::Result<usize> {
    dst.clear();
    let n = inner.read_until(b'\n', dst)?;
    while matches!(dst.last(), Some(b'\n' | b'\r')) {
        dst.pop();
    }
    Ok(n)
}

impl SeqReader {
    fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Ok(Self {
            inner: open_maybe_gz(path)?,
            line: Vec::with_capacity(512),
            pending_header: None,
            is_fastq: None,
        })
    }

    fn next_seq(&mut self, out: &mut Vec<u8>) -> io::Result<bool> {
        out.clear();

        // Obtain the record header line.
        let mut header = Vec::new();
        if let Some(h) = self.pending_header.take() {
            header = h;
        } else {
            loop {
                let n = read_trimmed_line(&mut *self.inner, &mut header)?;
                if n == 0 {
                    return Ok(false);
                }
                if !header.is_empty() {
                    break;
                }
            }
        }

        match header.first().copied() {
            Some(b'@') => {
                if self.is_fastq == Some(false) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "unexpected FASTQ '@' header in FASTA stream",
                    ));
                }
                self.is_fastq = Some(true);
                // FASTQ: 4-line record (header, seq, +, qual).
                let n_seq = read_trimmed_line(&mut *self.inner, out)?;
                if n_seq == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated FASTQ record at sequence line",
                    ));
                }
                let n_plus = read_trimmed_line(&mut *self.inner, &mut self.line)?;
                if n_plus == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated FASTQ record at '+' line",
                    ));
                }
                if !self.line.starts_with(b"+") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "malformed FASTQ record: separator line must start with '+'",
                    ));
                }
                let n_qual = read_trimmed_line(&mut *self.inner, &mut self.line)?;
                if n_qual == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated FASTQ record at quality line",
                    ));
                }
                if self.line.len() != out.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "malformed FASTQ record: sequence length ({}) != quality length ({})",
                            out.len(),
                            self.line.len()
                        ),
                    ));
                }
                Ok(true)
            }
            Some(b'>') => {
                if self.is_fastq == Some(true) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "unexpected FASTA '>' header in FASTQ stream",
                    ));
                }
                self.is_fastq = Some(false);
                // FASTA: multi-line sequence until next '>'.
                loop {
                    let n = read_trimmed_line(&mut *self.inner, &mut self.line)?;
                    if n == 0 {
                        break;
                    }
                    if self.line.starts_with(b">") {
                        self.pending_header = Some(self.line.clone());
                        break;
                    }
                    out.extend_from_slice(&self.line);
                }
                Ok(true)
            }
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "unexpected FASTQ/FASTA header byte: {:?}",
                    header.first().copied()
                ),
            )),
        }
    }
}
