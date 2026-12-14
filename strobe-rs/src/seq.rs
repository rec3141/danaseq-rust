//! Sequence utilities, FASTA reference loading, and streaming FASTQ reading.

use std::io::{self, BufRead};

use crate::gz::open_reader;

/// Lookup table mapping ASCII bases to 2-bit codes (`A=0, C=1, G=2, T=3, other=4`).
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

/// Lookup table mapping ASCII bases to uppercase DNA (`A/C/G/T/N`).
pub const NORM_BASE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'A';
    t[b'a' as usize] = b'A';
    t[b'C' as usize] = b'C';
    t[b'c' as usize] = b'C';
    t[b'G' as usize] = b'G';
    t[b'g' as usize] = b'G';
    t[b'T' as usize] = b'T';
    t[b't' as usize] = b'T';
    t
};

/// Lookup table mapping ASCII bases to their uppercase Watson-Crick complement.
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

/// Computes the uppercase reverse complement of `seq` into `out`.
pub fn revcomp_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &b in seq.iter().rev() {
        out.push(COMP_BASE[b as usize]);
    }
}

/// Returns the uppercase reverse complement of `seq`.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    revcomp_into(seq, &mut out);
    out
}

/// Normalizes a sequence to uppercase `A/C/G/T/N` in place.
pub fn normalize_seq(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        *b = NORM_BASE[*b as usize];
    }
}

/// A reference contig/transcript loaded from FASTA.
#[derive(Clone, Debug)]
pub struct RefContig {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Loads all reference contigs from a plain or gzipped FASTA file.
/// Uses the first whitespace-delimited header token as contig name so `@SQ` SN matches GFF seqids.
pub fn load_fasta(path: &str) -> io::Result<Vec<RefContig>> {
    let mut reader = open_reader(path)?;
    let mut contigs = Vec::new();
    let mut line = Vec::with_capacity(4096);
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        trim_newline(&mut line);
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(name) = cur_name.take() {
                contigs.push(RefContig {
                    name,
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&c| c == b' ' || c == b'\t')
                .unwrap_or(header.len());
            cur_name = Some(String::from_utf8_lossy(&header[..end]).into_owned());
        } else {
            cur_seq.reserve(line.len());
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(NORM_BASE[b as usize]);
                }
            }
        }
    }
    if let Some(name) = cur_name {
        contigs.push(RefContig { name, seq: cur_seq });
    }
    if contigs.is_empty() || contigs.iter().all(|c| c.seq.is_empty()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "reference FASTA contains 0 non-empty sequences",
        ));
    }
    Ok(contigs)
}

/// A single FASTQ read record with normalized uppercase bases.
#[derive(Clone, Debug)]
pub struct FastqRecord {
    pub name: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Streaming FASTQ/FASTA reader (handles plain text and gzip via `BufRead`).
pub struct FastqReader {
    reader: Box<dyn BufRead + Send>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
}

impl FastqReader {
    pub fn open(path: &str) -> io::Result<Self> {
        Ok(Self {
            reader: open_reader(path)?,
            line_buf: Vec::with_capacity(512),
            pending_header: None,
        })
    }

    pub fn from_bufread(reader: Box<dyn BufRead + Send>) -> Self {
        Self {
            reader,
            line_buf: Vec::with_capacity(512),
            pending_header: None,
        }
    }

    /// Reads the next FASTQ or FASTA record, returning `Ok(None)` at EOF.
    /// Normalizes QNAME to the first header token and strips trailing `/1` or `/2` when `strip_pair_suffix` is true.
    pub fn next_record(&mut self, strip_pair_suffix: bool) -> io::Result<Option<FastqRecord>> {
        // Line 1: header (either buffered from previous FASTA lookahead or read fresh).
        let header_line = if let Some(pending) = self.pending_header.take() {
            pending
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(None);
                }
                trim_newline(&mut self.line_buf);
                if !self.line_buf.is_empty() {
                    break self.line_buf.clone();
                }
            }
        };

        let first = header_line[0];
        if first != b'@' && first != b'>' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "expected '@' (FASTQ) or '>' (FASTA) record header, got '{}'",
                    first as char
                ),
            ));
        }

        let header = &header_line[1..];
        let mut end = header
            .iter()
            .position(|&c| c == b' ' || c == b'\t')
            .unwrap_or(header.len());
        if strip_pair_suffix
            && end >= 2
            && header[end - 2] == b'/'
            && (header[end - 1] == b'1' || header[end - 1] == b'2')
        {
            end -= 2;
        }
        let name = header[..end].to_vec();

        if first == b'>' {
            // Multi-line FASTA record: read sequence lines until EOF or next record header.
            let mut seq = Vec::new();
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
                if self.line_buf[0] == b'>' || self.line_buf[0] == b'@' {
                    self.pending_header = Some(self.line_buf.clone());
                    break;
                }
                seq.reserve(self.line_buf.len());
                for &b in &self.line_buf {
                    if !b.is_ascii_whitespace() {
                        seq.push(NORM_BASE[b as usize]);
                    }
                }
            }
            return Ok(Some(FastqRecord {
                name,
                seq,
                qual: Vec::new(),
            }));
        }

        // FASTQ Line 2: sequence
        self.line_buf.clear();
        let n2 = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n2 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record at sequence line",
            ));
        }
        trim_newline(&mut self.line_buf);
        let mut seq = self.line_buf.clone();
        normalize_seq(&mut seq);

        // FASTQ Line 3: '+' separator
        self.line_buf.clear();
        let n3 = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n3 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record at '+' line",
            ));
        }
        trim_newline(&mut self.line_buf);
        if self.line_buf.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "expected '+' separator line in FASTQ record",
            ));
        }

        // FASTQ Line 4: quality
        self.line_buf.clear();
        let n4 = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n4 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record at quality line",
            ));
        }
        trim_newline(&mut self.line_buf);
        if self.line_buf.len() != seq.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ quality length ({}) does not match sequence length ({}) for read '{}'",
                    self.line_buf.len(),
                    seq.len(),
                    String::from_utf8_lossy(&name)
                ),
            ));
        }
        let qual = self.line_buf.clone();

        Ok(Some(FastqRecord { name, seq, qual }))
    }
}

/// Estimates mean read length from up to `max_reads` non-empty records in a FASTQ/FASTA file.
/// Returns `Ok(None)` for stdin (`"-"`) or when no non-empty reads are present.
pub fn estimate_read_len(path: &str, max_reads: usize) -> io::Result<Option<usize>> {
    if path == "-" || max_reads == 0 {
        return Ok(None);
    }
    let mut reader = FastqReader::open(path)?;
    let mut total_bp: usize = 0;
    let mut count: usize = 0;
    while count < max_reads {
        match reader.next_record(false)? {
            Some(rec) => {
                if !rec.seq.is_empty() {
                    total_bp += rec.seq.len();
                    count += 1;
                }
            }
            None => break,
        }
    }
    if count == 0 {
        Ok(None)
    } else {
        Ok(Some((total_bp + count / 2) / count))
    }
}

#[inline]
fn trim_newline(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}
