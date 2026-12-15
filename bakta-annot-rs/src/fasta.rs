//! Fast FASTA reader, 2-bit nucleotide encoding, and assembly summary statistics.

use std::collections::HashSet;
use std::io::{self, BufRead, BufReader, Read};

/// Encoded nucleotide values: A=0, C=1, G=2, T=3, N/ambiguous=4.
pub const BASE_A: u8 = 0;
pub const BASE_C: u8 = 1;
pub const BASE_G: u8 = 2;
pub const BASE_T: u8 = 3;
pub const BASE_N: u8 = 4;

/// A single contig loaded from FASTA with encoded sequence bytes (`0..=4`).
#[derive(Debug, Clone)]
pub struct Contig {
    pub index: usize,
    pub id: String,
    pub desc: String,
    /// Sequence encoded as `0=A, 1=C, 2=G, 3=T, 4=N/other`.
    pub seq: Vec<u8>,
    pub gc_count: usize,
    pub acgt_count: usize,
}

impl Contig {
    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    #[inline]
    pub fn gc_fraction(&self) -> f64 {
        if self.acgt_count == 0 {
            0.5
        } else {
            self.gc_count as f64 / self.acgt_count as f64
        }
    }

    #[inline]
    pub fn n_count(&self) -> usize {
        self.seq.len().saturating_sub(self.acgt_count)
    }

    /// Build the reverse-complement encoded sequence (`0..=4`).
    pub fn revcomp(&self) -> Vec<u8> {
        revcomp_encoded(&self.seq)
    }

    /// Extract a 0-based half-open slice `[start, end)` decoded to uppercase ASCII DNA,
    /// reverse-complemented when `strand < 0`.
    pub fn extract_dna(&self, start: usize, end: usize, strand: i8) -> Vec<u8> {
        let slice = &self.seq[start..end];
        let mut out = Vec::with_capacity(slice.len());
        if strand >= 0 {
            for &b in slice {
                out.push(decode_base(b));
            }
        } else {
            for &b in slice.iter().rev() {
                out.push(decode_base(complement_base(b)));
            }
        }
        out
    }
}

/// Build the reverse-complement of an encoded (`0..=4`) DNA sequence.
pub fn revcomp_encoded(seq: &[u8]) -> Vec<u8> {
    let mut rc = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        rc.push(complement_base(b));
    }
    rc
}

#[inline(always)]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => BASE_A,
        b'C' | b'c' => BASE_C,
        b'G' | b'g' => BASE_G,
        b'T' | b't' | b'U' | b'u' => BASE_T,
        _ => BASE_N,
    }
}

#[inline(always)]
pub fn complement_base(b: u8) -> u8 {
    if b < 4 {
        3 - b
    } else {
        BASE_N
    }
}

#[inline(always)]
pub fn decode_base(b: u8) -> u8 {
    match b {
        BASE_A => b'A',
        BASE_C => b'C',
        BASE_G => b'G',
        BASE_T => b'T',
        _ => b'N',
    }
}

/// Parse all contigs from a FASTA stream.
pub fn read_fasta<R: Read>(reader: R) -> io::Result<Vec<Contig>> {
    let mut br = BufReader::with_capacity(256 * 1024, reader);
    let mut line = Vec::with_capacity(4096);
    let mut contigs = Vec::new();

    let mut cur_id: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut cur_gc: usize = 0;
    let mut cur_acgt: usize = 0;
    let mut seen_ids: HashSet<String> = HashSet::new();

    loop {
        line.clear();
        let n = br.read_until(b'\n', &mut line)?;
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
            if let Some(id) = cur_id.take() {
                contigs.push(Contig {
                    index: contigs.len() + 1,
                    id,
                    desc: std::mem::take(&mut cur_desc),
                    seq: std::mem::take(&mut cur_seq),
                    gc_count: cur_gc,
                    acgt_count: cur_acgt,
                });
                cur_gc = 0;
                cur_acgt = 0;
            }
            let header = String::from_utf8_lossy(&line[1..]);
            let trimmed = header.trim();
            let mut parts = trimmed.splitn(2, |c: char| c.is_ascii_whitespace());
            let id = parts.next().unwrap_or("").to_string();
            let desc = parts.next().unwrap_or("").trim().to_string();
            if id.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("empty contig identifier at FASTA record {}", contigs.len() + 1),
                ));
            }
            if !seen_ids.insert(id.clone()) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate contig identifier '{}' in FASTA input", id),
                ));
            }
            cur_id = Some(id);
            cur_desc = desc;
        } else if cur_id.is_some() {
            cur_seq.reserve(line.len());
            for &ch in &line {
                if ch.is_ascii_whitespace() {
                    continue;
                }
                let enc = encode_base(ch);
                if enc < 4 {
                    cur_acgt += 1;
                    if enc == BASE_C || enc == BASE_G {
                        cur_gc += 1;
                    }
                }
                cur_seq.push(enc);
            }
        }
    }

    if let Some(id) = cur_id {
        contigs.push(Contig {
            index: contigs.len() + 1,
            id,
            desc: cur_desc,
            seq: cur_seq,
            gc_count: cur_gc,
            acgt_count: cur_acgt,
        });
    }

    Ok(contigs)
}

/// Summary assembly metrics matching Bakta's `.txt` report.
#[derive(Debug, Clone)]
pub struct AssemblyStats {
    pub total_bp: usize,
    pub contig_count: usize,
    pub gc_pct: f64,
    pub n_ratio_pct: f64,
    pub n50: usize,
    pub n90: usize,
    pub l50: usize,
    pub longest: usize,
}

impl AssemblyStats {
    pub fn compute(contigs: &[Contig]) -> Self {
        let mut lens: Vec<usize> = contigs.iter().map(|c| c.len()).collect();
        lens.sort_unstable_by(|a, b| b.cmp(a));
        let total_bp: usize = lens.iter().sum();
        let total_gc: usize = contigs.iter().map(|c| c.gc_count).sum();
        let total_acgt: usize = contigs.iter().map(|c| c.acgt_count).sum();
        let total_n: usize = total_bp.saturating_sub(total_acgt);

        let gc_pct = if total_acgt > 0 {
            100.0 * total_gc as f64 / total_acgt as f64
        } else {
            0.0
        };
        let n_ratio_pct = if total_bp > 0 {
            100.0 * total_n as f64 / total_bp as f64
        } else {
            0.0
        };

        let half = (total_bp + 1) / 2;
        let ninety = (total_bp * 9 + 9) / 10;
        let mut acc = 0usize;
        let mut n50 = 0usize;
        let mut n90 = 0usize;
        let mut l50 = 0usize;
        for (idx, &l) in lens.iter().enumerate() {
            acc += l;
            if n50 == 0 && acc >= half {
                n50 = l;
                l50 = idx + 1;
            }
            if n90 == 0 && acc >= ninety {
                n90 = l;
            }
        }

        Self {
            total_bp,
            contig_count: contigs.len(),
            gc_pct,
            n_ratio_pct,
            n50,
            n90,
            l50,
            longest: lens.first().copied().unwrap_or(0),
        }
    }
}
