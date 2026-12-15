//! FASTA/FASTQ streaming parsers, 2-bit DNA encoding, reverse complement, and quality trimming.

use crate::gz::open_reader;
use std::io::{self, BufRead, Write};

/// Maps ASCII DNA base to 2-bit code (`A=0, C=1, G=2, T=3`), or `4` for ambiguous/non-ACGT.
#[inline(always)]
pub fn base_to_2bit(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

/// Maps 2-bit code (`0..4`) back to uppercase ASCII base.
#[inline(always)]
pub fn twobit_to_base(code: u8) -> u8 {
    const TABLE: [u8; 4] = [b'A', b'C', b'G', b'T'];
    TABLE[(code & 3) as usize]
}

/// Returns the ASCII complement of a DNA base, preserving `N` for ambiguous characters.
#[inline(always)]
pub fn complement_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' | b'U' | b'u' => b'A',
        _ => b'N',
    }
}

/// Writes the reverse complement of `seq` into `out` (clearing `out` first).
pub fn revcomp_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &b in seq.iter().rev() {
        out.push(complement_base(b));
    }
}

/// Returns a newly allocated reverse complement of `seq`.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    revcomp_into(seq, &mut out);
    out
}

/// 2-bit packed contig sequence with an optional bitmask for `N`/ambiguous bases.
#[derive(Clone, Debug)]
pub struct PackedSeq {
    pub len: usize,
    pub data: Vec<u8>,
    pub n_mask: Vec<u64>,
    pub gc_count: usize,
    pub acgt_count: usize,
}

impl PackedSeq {
    /// Packs an ASCII DNA sequence into 2 bits per base (4 bases per byte) plus an N-mask if needed.
    pub fn from_ascii(seq: &[u8]) -> Self {
        let len = seq.len();
        let mut data = vec![0u8; (len + 3) / 4];
        let mut has_n = false;
        let mut gc_count = 0usize;
        let mut acgt_count = 0usize;

        for (i, &b) in seq.iter().enumerate() {
            let code = base_to_2bit(b);
            if code < 4 {
                data[i >> 2] |= code << ((i & 3) * 2);
                acgt_count += 1;
                if code == 1 || code == 2 {
                    gc_count += 1;
                }
            } else {
                has_n = true;
            }
        }

        let n_mask = if has_n {
            let mut mask = vec![0u64; (len + 63) / 64];
            for (i, &b) in seq.iter().enumerate() {
                if base_to_2bit(b) >= 4 {
                    mask[i >> 6] |= 1u64 << (i & 63);
                }
            }
            mask
        } else {
            Vec::new()
        };

        Self {
            len,
            data,
            n_mask,
            gc_count,
            acgt_count,
        }
    }

    /// Returns the 2-bit code (`0..4`), or `4` if position `idx` is ambiguous (`N`).
    #[inline(always)]
    pub fn get_code(&self, idx: usize) -> u8 {
        if !self.n_mask.is_empty() && ((self.n_mask[idx >> 6] >> (idx & 63)) & 1) != 0 {
            return 4;
        }
        (self.data[idx >> 2] >> ((idx & 3) * 2)) & 3
    }

    /// Returns uppercase ASCII base (`A`/`C`/`G`/`T`/`N`) at `idx`.
    #[inline(always)]
    pub fn get_base(&self, idx: usize) -> u8 {
        let code = self.get_code(idx);
        if code < 4 {
            twobit_to_base(code)
        } else {
            b'N'
        }
    }

    /// Unpacks the half-open range `[start, end)` into `out` as uppercase ASCII bases.
    pub fn unpack_slice(&self, start: usize, end: usize, out: &mut Vec<u8>) {
        out.clear();
        let s = start.min(self.len);
        let e = end.min(self.len);
        if s >= e {
            return;
        }
        out.reserve(e - s);
        if self.n_mask.is_empty() {
            for i in s..e {
                let code = (self.data[i >> 2] >> ((i & 3) * 2)) & 3;
                out.push(twobit_to_base(code));
            }
        } else {
            for i in s..e {
                out.push(self.get_base(i));
            }
        }
    }

    /// GC fraction over unambiguous ACGT bases.
    pub fn gc_fraction(&self) -> f64 {
        if self.acgt_count == 0 {
            0.0
        } else {
            self.gc_count as f64 / self.acgt_count as f64
        }
    }
}

/// Reference contig stored in memory.
#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub seq: PackedSeq,
}

#[inline(always)]
fn is_valid_fasta_seq_byte(b: u8) -> bool {
    b.is_ascii_alphabetic() || matches!(b, b'-' | b'*')
}

/// Reads all records from a FASTA file (plain or gzipped) into 2-bit packed `Contig`s.
pub fn read_fasta_packed(path: &str) -> io::Result<Vec<Contig>> {
    let mut reader = open_reader(path)?;
    let mut contigs = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = Vec::with_capacity(4096);

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(name) = cur_name.take() {
                contigs.push(Contig {
                    name,
                    seq: PackedSeq::from_ascii(&cur_seq),
                });
                cur_seq.clear();
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&c| c == b' ' || c == b'\t')
                .unwrap_or(header.len());
            cur_name = Some(String::from_utf8_lossy(&header[..end]).into_owned());
        } else {
            if cur_name.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTA: sequence line before '>' header: {:?}",
                        String::from_utf8_lossy(&line[..line.len().min(32)])
                    ),
                ));
            }
            if let Some(&bad) = line.iter().find(|&&b| !is_valid_fasta_seq_byte(b)) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTA sequence line contains unexpected byte '{}' (0x{:02x})",
                        bad as char, bad
                    ),
                ));
            }
            cur_seq.extend_from_slice(&line);
        }
    }
    if let Some(name) = cur_name.take() {
        contigs.push(Contig {
            name,
            seq: PackedSeq::from_ascii(&cur_seq),
        });
    }
    Ok(contigs)
}

/// Streams raw FASTA records one at a time, invoking `callback(name, seq)` without holding the entire file in RAM.
pub fn stream_fasta<F>(path: &str, mut callback: F) -> io::Result<()>
where
    F: FnMut(&str, &[u8]),
{
    let mut reader = open_reader(path)?;
    let mut cur_name = String::new();
    let mut cur_seq: Vec<u8> = Vec::with_capacity(1 << 20);
    let mut line = Vec::with_capacity(4096);

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if !cur_name.is_empty() {
                callback(&cur_name, &cur_seq);
                cur_seq.clear();
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&c| c == b' ' || c == b'\t')
                .unwrap_or(header.len());
            cur_name.clear();
            cur_name.push_str(&String::from_utf8_lossy(&header[..end]));
        } else {
            if cur_name.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTA: sequence line before '>' header: {:?}",
                        String::from_utf8_lossy(&line[..line.len().min(32)])
                    ),
                ));
            }
            if let Some(&bad) = line.iter().find(|&&b| !is_valid_fasta_seq_byte(b)) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTA sequence line contains unexpected byte '{}' (0x{:02x})",
                        bad as char, bad
                    ),
                ));
            }
            cur_seq.extend_from_slice(&line);
        }
    }
    if !cur_name.is_empty() {
        callback(&cur_name, &cur_seq);
    }
    Ok(())
}

/// A single FASTQ record.
#[derive(Clone, Debug)]
pub struct FastqRecord {
    /// Full header line without leading `@` and trailing newline.
    pub header: Vec<u8>,
    /// Uppercase ASCII DNA sequence.
    pub seq: Vec<u8>,
    /// Phred+33 quality string.
    pub qual: Vec<u8>,
}

impl FastqRecord {
    /// Extracts the canonical SAM QNAME: first whitespace-delimited token with trailing `/1` or `/2` removed.
    pub fn qname(&self) -> &[u8] {
        let end = self
            .header
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(self.header.len());
        let tok = &self.header[..end];
        if tok.len() >= 2 && tok[tok.len() - 2] == b'/' && (tok[tok.len() - 1] == b'1' || tok[tok.len() - 1] == b'2') {
            &tok[..tok.len() - 2]
        } else {
            tok
        }
    }

    /// Writes this record in 4-line FASTQ format.
    pub fn write_fastq<W: Write>(&self, w: &mut W) -> io::Result<()> {
        w.write_all(b"@")?;
        w.write_all(&self.header)?;
        w.write_all(b"\n")?;
        w.write_all(&self.seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(&self.qual)?;
        w.write_all(b"\n")
    }
}

/// Streaming FASTQ/FASTA read reader supporting plain and gzipped files.
pub struct FastqReader {
    reader: Box<dyn BufRead + Send>,
    buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    detected_fasta: Option<bool>,
}

impl FastqReader {
    pub fn open(path: &str) -> io::Result<Self> {
        Ok(Self {
            reader: open_reader(path)?,
            buf: Vec::with_capacity(512),
            pending_header: None,
            detected_fasta: None,
        })
    }

    /// Reads the next FASTQ or FASTA record, returning `Ok(None)` at EOF.
    /// For FASTA inputs, synthetic Phred 40 (`'I'`) qualities are generated.
    pub fn next_record(&mut self) -> io::Result<Option<FastqRecord>> {
        // Line 1: header (reuse peeked FASTA header if present, otherwise skip blank lines)
        let first_line = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                self.buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.buf)?;
                if n == 0 {
                    return Ok(None);
                }
                strip_eol(&mut self.buf);
                if !self.buf.is_empty() {
                    break self.buf.clone();
                }
            }
        };

        if first_line[0] == b'>' {
            if self.detected_fasta == Some(false) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "unexpected FASTA '>' record inside FASTQ stream",
                ));
            }
            self.detected_fasta = Some(true);
            let header = first_line[1..].to_vec();
            let mut seq = Vec::with_capacity(256);
            loop {
                self.buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.buf)?;
                if n == 0 {
                    break;
                }
                strip_eol(&mut self.buf);
                if self.buf.is_empty() {
                    continue;
                }
                if self.buf[0] == b'>' {
                    self.pending_header = Some(self.buf.clone());
                    break;
                }
                if self.buf[0] == b'@' || self.buf[0] == b'+' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "malformed FASTA: unexpected '{}' line inside FASTA sequence: {:?}",
                            self.buf[0] as char,
                            String::from_utf8_lossy(&self.buf[..self.buf.len().min(32)])
                        ),
                    ));
                }
                if let Some(&bad) = self.buf.iter().find(|&&b| !is_valid_fasta_seq_byte(b)) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "malformed FASTA sequence line contains unexpected byte '{}' (0x{:02x})",
                            bad as char, bad
                        ),
                    ));
                }
                seq.reserve(self.buf.len());
                for &b in &self.buf {
                    seq.push(b.to_ascii_uppercase());
                }
            }
            let qual = vec![b'I'; seq.len()];
            return Ok(Some(FastqRecord { header, seq, qual }));
        }

        if first_line[0] != b'@' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "expected '@' or '>' at start of FASTQ/FASTA record, got {:?}",
                    String::from_utf8_lossy(&first_line[..first_line.len().min(32)])
                ),
            ));
        }
        if self.detected_fasta == Some(true) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unexpected FASTQ '@' record inside FASTA stream",
            ));
        }
        self.detected_fasta = Some(false);
        let header = first_line[1..].to_vec();

        // Line 2: sequence
        self.buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.buf)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record at sequence line",
            ));
        }
        strip_eol(&mut self.buf);
        let mut seq = Vec::with_capacity(self.buf.len());
        for &b in &self.buf {
            seq.push(b.to_ascii_uppercase());
        }

        // Line 3: plus separator
        self.buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.buf)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record at '+' line",
            ));
        }
        strip_eol(&mut self.buf);
        if self.buf.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "malformed FASTQ record: expected '+' separator line, got {:?}",
                    String::from_utf8_lossy(&self.buf[..self.buf.len().min(32)])
                ),
            ));
        }

        // Line 4: quality
        self.buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.buf)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record at quality line",
            ));
        }
        strip_eol(&mut self.buf);
        let qual = self.buf.clone();

        if seq.len() != qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ sequence length ({}) != quality length ({}) for {}",
                    seq.len(),
                    qual.len(),
                    String::from_utf8_lossy(&header)
                ),
            ));
        }

        Ok(Some(FastqRecord { header, seq, qual }))
    }
}

#[inline]
fn strip_eol(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

/// Unified read input yielding either single-end reads (`r2 = None`) or paired-end reads (`r2 = Some`).
pub enum ReadInput {
    PairedSeparate {
        r1: FastqReader,
        r2: FastqReader,
    },
    Interleaved {
        reader: FastqReader,
    },
    Single {
        reader: FastqReader,
    },
}

/// A read unit (paired or single-end).
#[derive(Clone, Debug)]
pub struct ReadUnit {
    pub r1: FastqRecord,
    pub r2: Option<FastqRecord>,
}

impl ReadInput {
    /// Opens separate paired files (`in1`, `in2`) or a single file (`in1`) with optional interleaved detection.
    pub fn open(
        in1: &str,
        in2: Option<&str>,
        interleaved: Option<bool>,
    ) -> io::Result<Self> {
        if let Some(p2) = in2 {
            return Ok(Self::PairedSeparate {
                r1: FastqReader::open(in1)?,
                r2: FastqReader::open(p2)?,
            });
        }
        let is_interleaved = match interleaved {
            Some(v) => v,
            None => detect_interleaved(in1)?,
        };
        let reader = FastqReader::open(in1)?;
        if is_interleaved {
            Ok(Self::Interleaved { reader })
        } else {
            Ok(Self::Single { reader })
        }
    }

    pub fn is_paired(&self) -> bool {
        !matches!(self, Self::Single { .. })
    }

    /// Reads up to `batch_size` read units into `out`. Returns `Ok(0)` at EOF.
    pub fn read_batch(&mut self, batch_size: usize, out: &mut Vec<ReadUnit>) -> io::Result<usize> {
        out.clear();
        match self {
            Self::PairedSeparate { r1, r2 } => {
                for _ in 0..batch_size {
                    match (r1.next_record()?, r2.next_record()?) {
                        (Some(rec1), Some(rec2)) => out.push(ReadUnit {
                            r1: rec1,
                            r2: Some(rec2),
                        }),
                        (None, None) => break,
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "paired FASTQ files have different numbers of reads",
                            ));
                        }
                    }
                }
            }
            Self::Interleaved { reader } => {
                for _ in 0..batch_size {
                    match reader.next_record()? {
                        Some(rec1) => match reader.next_record()? {
                            Some(rec2) => out.push(ReadUnit {
                                r1: rec1,
                                r2: Some(rec2),
                            }),
                            None => {
                                return Err(io::Error::new(
                                    io::ErrorKind::UnexpectedEof,
                                    "interleaved FASTQ ended with an unpaired read",
                                ));
                            }
                        },
                        None => break,
                    }
                }
            }
            Self::Single { reader } => {
                for _ in 0..batch_size {
                    match reader.next_record()? {
                        Some(rec1) => out.push(ReadUnit { r1: rec1, r2: None }),
                        None => break,
                    }
                }
            }
        }
        Ok(out.len())
    }
}

/// Peeks the first two records of a FASTQ file to determine whether it is interleaved paired-end.
fn detect_interleaved(path: &str) -> io::Result<bool> {
    if path == "-" || path.eq_ignore_ascii_case("stdin") {
        return Ok(false);
    }
    let mut r = FastqReader::open(path)?;
    let rec1 = match r.next_record()? {
        Some(v) => v,
        None => return Ok(false),
    };
    let rec2 = match r.next_record()? {
        Some(v) => v,
        None => return Ok(false),
    };
    Ok(rec1.qname() == rec2.qname() && !rec1.qname().is_empty())
}

/// Quality-trimming mode matching BBMap `qtrim=`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QTrimMode {
    None,
    Left,
    Right,
    Both,
}

/// Mott/BBMap error-probability quality trimmer.
/// Returns `(start, end)` half-open coordinates of the retained high-quality subsegment.
pub fn quality_trim_bounds(qual: &[u8], mode: QTrimMode, trimq: f64) -> (usize, usize) {
    let n = qual.len();
    if n == 0 || mode == QTrimMode::None || trimq <= 0.0 {
        return (0, n);
    }
    let threshold = 10.0_f64.powf(-trimq / 10.0);

    // Precompute error probabilities for Phred+33 scores up to 93.
    let err_prob = |q_ascii: u8| -> f64 {
        let q = q_ascii.saturating_sub(33).min(60) as f64;
        10.0_f64.powf(-q / 10.0)
    };

    let mut start = 0usize;
    let mut end = n;

    if matches!(mode, QTrimMode::Left | QTrimMode::Both) {
        let mut score = 0.0_f64;
        let mut best_pos = 0usize;
        let mut min_score = 0.0_f64;
        for (i, &q) in qual.iter().enumerate() {
            score += threshold - err_prob(q);
            if score < min_score {
                min_score = score;
                best_pos = i + 1;
            }
        }
        start = best_pos;
    }

    if matches!(mode, QTrimMode::Right | QTrimMode::Both) && start < end {
        let mut score = 0.0_f64;
        let mut best_end = n;
        let mut min_score = 0.0_f64;
        for i in (start..n).rev() {
            score += threshold - err_prob(qual[i]);
            if score < min_score {
                min_score = score;
                best_end = i;
            }
        }
        end = best_end;
    }

    if start >= end {
        (0, 0)
    } else {
        (start, end)
    }
}
