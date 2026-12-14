//! FASTA parsing (DNA & protein, plain or `.gz`), assembly statistics,
//! canonical 136-dim Tetranucleotide Frequency (TNF) computation,
//! and 6-frame standard genetic code translation.

use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::zlib::open_maybe_gzip;

/// Canonical 20 amino acid alphabet order matching HMMER3 (`A C D E F G H I K L M N P Q R S T V W Y`).
pub const ALPH_SIZE: usize = 20;
pub const DEGEN_IDX: u8 = 20;
pub const AA_CHARS: [u8; ALPH_SIZE] = *b"ACDEFGHIKLMNPQRSTVWY";

/// Maps ASCII amino acid byte to `0..20` (`DEGEN_IDX = 20` for ambiguous/unknown).
#[inline]
pub fn aa_to_idx(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'D' => 2,
        b'E' => 3,
        b'F' => 4,
        b'G' => 5,
        b'H' => 6,
        b'I' => 7,
        b'K' => 8,
        b'L' => 9,
        b'M' => 10,
        b'N' => 11,
        b'P' => 12,
        b'Q' => 13,
        b'R' => 14,
        b'S' => 15,
        b'T' => 16,
        b'V' => 17,
        b'W' => 18,
        b'Y' => 19,
        _ => DEGEN_IDX,
    }
}

/// Murphy-11 reduced amino acid alphabet (`0..11`) for fast spaced-seed prefiltering.
#[inline]
pub fn aa_to_murphy11(idx: u8) -> u8 {
    match idx {
        0 => 0,      // A
        1 => 1,      // C
        2 | 3 => 2,  // D, E
        4 | 19 => 3, // F, Y
        5 => 4,      // G
        6 => 5,      // H
        7 | 9 | 10 | 17 => 6, // I, L, M, V
        8 | 14 => 7, // K, R
        11 | 13 => 8, // N, Q
        12 => 9,     // P
        15 | 16 => 10, // S, T
        18 => 3,     // W grouped with aromatic F/Y
        _ => 0,
    }
}

/// A parsed FASTA sequence record.
#[derive(Debug, Clone)]
pub struct FastaRecord {
    pub id: String,
    pub desc: String,
    pub seq: Vec<u8>,
}

/// Assembly summary statistics for a genome or proteome input.
#[derive(Debug, Clone, Default)]
pub struct AssemblyStats {
    pub total_bp: u64,
    pub n_seqs: usize,
    pub gc_fraction: f64,
    pub n50: u64,
}

/// Reads all FASTA records from a plain or `.gz` file, uppercasing sequence bytes.
pub fn read_fasta(path: &Path) -> io::Result<Vec<FastaRecord>> {
    let reader = open_maybe_gzip(path)?;
    read_fasta_from_reader(BufReader::new(reader))
}

/// Reads FASTA records from any `BufRead`.
pub fn read_fasta_from_reader<R: BufRead>(mut reader: R) -> io::Result<Vec<FastaRecord>> {
    let mut records = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                records.push(FastaRecord {
                    id,
                    desc: std::mem::take(&mut cur_desc),
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let mut parts = rest.splitn(2, |c: char| c.is_ascii_whitespace());
            let id = parts.next().unwrap_or("").to_string();
            let desc = parts.next().unwrap_or("").trim().to_string();
            cur_id = Some(id);
            cur_desc = desc;
        } else {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() && b != b'*' {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }

    if let Some(id) = cur_id {
        records.push(FastaRecord {
            id,
            desc: cur_desc,
            seq: cur_seq,
        });
    }
    Ok(records)
}

/// Computes genome/proteome assembly summary statistics (`total_bp`, `n_seqs`, `gc_fraction`, `n50`).
pub fn compute_assembly_stats(records: &[FastaRecord], is_dna: bool) -> AssemblyStats {
    let mut lens: Vec<u64> = Vec::with_capacity(records.len());
    let mut total = 0u64;
    let mut gc = 0u64;
    let mut atgc = 0u64;

    for r in records {
        let l = r.seq.len() as u64;
        lens.push(l);
        total += l;
        if is_dna {
            for &b in &r.seq {
                match b {
                    b'G' | b'C' => {
                        gc += 1;
                        atgc += 1;
                    }
                    b'A' | b'T' | b'U' => {
                        atgc += 1;
                    }
                    _ => {}
                }
            }
        }
    }

    lens.sort_unstable_by(|a, b| b.cmp(a));
    let half = total.div_ceil(2);
    let mut acc = 0u64;
    let mut n50 = 0u64;
    for &l in &lens {
        acc += l;
        if acc >= half {
            n50 = l;
            break;
        }
    }

    AssemblyStats {
        total_bp: total,
        n_seqs: records.len(),
        gc_fraction: if atgc > 0 { gc as f64 / atgc as f64 } else { 0.0 },
        n50,
    }
}

/// Computes GC fraction of a single DNA contig.
pub fn contig_gc(seq: &[u8]) -> f64 {
    let mut gc = 0u64;
    let mut atgc = 0u64;
    for &b in seq {
        match b {
            b'G' | b'C' => {
                gc += 1;
                atgc += 1;
            }
            b'A' | b'T' => {
                atgc += 1;
            }
            _ => {}
        }
    }
    if atgc > 0 {
        gc as f64 / atgc as f64
    } else {
        0.5
    }
}

/// Canonical 136-dim Tetranucleotide Frequency (TNF) lookup table (256 4-mers -> 136 canonical bins).
pub struct TnfIndex {
    map: [u8; 256],
}

impl TnfIndex {
    pub fn new() -> Self {
        let mut map = [0u8; 256];
        let mut next_id = 0u8;
        let mut assigned = [false; 256];
        for k in 0..256usize {
            if assigned[k] {
                continue;
            }
            let rc = revcomp_4mer(k);
            map[k] = next_id;
            map[rc] = next_id;
            assigned[k] = true;
            assigned[rc] = true;
            next_id += 1;
        }
        Self { map }
    }

    /// Computes normalized 136-dim canonical TNF vector for a DNA sequence.
    pub fn compute(&self, seq: &[u8]) -> [f32; 136] {
        let mut counts = [0u32; 136];
        let mut kmer = 0usize;
        let mut valid = 0usize;
        let mut total = 0u32;

        for &b in seq {
            let code = match b {
                b'A' => 0usize,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    valid = 0;
                    continue;
                }
            };
            kmer = ((kmer << 2) | code) & 0xFF;
            valid += 1;
            if valid >= 4 {
                counts[self.map[kmer] as usize] += 1;
                total += 1;
            }
        }

        let mut vec = [0.0f32; 136];
        if total > 0 {
            let inv = 1.0 / (total as f32);
            for i in 0..136 {
                vec[i] = (counts[i] as f32) * inv;
            }
        }
        vec
    }
}

#[inline]
fn revcomp_4mer(k: usize) -> usize {
    let mut x = k;
    let mut rc = 0usize;
    for _ in 0..4 {
        let base = x & 3;
        rc = (rc << 2) | (3 - base);
        x >>= 2;
    }
    rc
}

/// Cosine similarity between two 136-dim TNF vectors (centered around uniform `1/136`).
pub fn tnf_cosine_similarity(a: &[f32; 136], b: &[f32; 136]) -> f64 {
    let mean = 1.0f64 / 136.0;
    let mut dot = 0.0f64;
    let mut na = 0.0f64;
    let mut nb = 0.0f64;
    for i in 0..136 {
        let xa = a[i] as f64 - mean;
        let xb = b[i] as f64 - mean;
        dot += xa * xb;
        na += xa * xa;
        nb += xb * xb;
    }
    if na <= 1e-12 || nb <= 1e-12 {
        return 1.0;
    }
    (dot / (na.sqrt() * nb.sqrt())).clamp(-1.0, 1.0)
}

/// Reverse-complements a DNA sequence.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        });
    }
    out
}

/// Standard genetic code (NCBI table 1): returns amino acid byte (`b'*'` for stop, `b'X'` for ambiguous).
#[inline]
pub fn translate_codon(b0: u8, b1: u8, b2: u8) -> u8 {
    let c0 = base2bit(b0);
    let c1 = base2bit(b1);
    let c2 = base2bit(b2);
    if c0 > 3 || c1 > 3 || c2 > 3 {
        return b'X';
    }
    // Index order: T=0, C=1, A=2, G=3
    const TABLE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    TABLE[((c0 as usize) << 4) | ((c1 as usize) << 2) | (c2 as usize)]
}

#[inline]
fn base2bit(b: u8) -> u8 {
    match b {
        b'T' | b't' | b'U' | b'u' => 0,
        b'C' | b'c' => 1,
        b'A' | b'a' => 2,
        b'G' | b'g' => 3,
        _ => 4,
    }
}

/// Translated stop-to-stop reading frame segment on a contig (used for 6-frame exon discovery).
#[derive(Debug, Clone)]
pub struct TranslatedOrf {
    pub contig_idx: usize,
    pub strand: i8,       // +1 or -1
    pub start_bp: usize,  // 0-based inclusive on forward contig strand
    pub end_bp: usize,    // 0-based exclusive on forward contig strand
    pub aa_idx: Vec<u8>,  // encoded 0..=20
    pub aa_ascii: Vec<u8>,
}

/// Extracts all stop-to-stop translated ORFs (`>= min_aa` residues) across all 6 frames of a contig.
pub fn extract_six_frame_orfs(
    contig_idx: usize,
    dna: &[u8],
    min_aa: usize,
    out: &mut Vec<TranslatedOrf>,
) {
    let len = dna.len();
    if len < min_aa * 3 {
        return;
    }
    // Forward frames 0, 1, 2
    for frame in 0..3 {
        scan_strand_frame(contig_idx, dna, len, frame, 1, min_aa, out);
    }
    // Reverse frames 0, 1, 2
    let rc = revcomp(dna);
    for frame in 0..3 {
        scan_strand_frame(contig_idx, &rc, len, frame, -1, min_aa, out);
    }
}

fn scan_strand_frame(
    contig_idx: usize,
    seq: &[u8],
    contig_len: usize,
    frame: usize,
    strand: i8,
    min_aa: usize,
    out: &mut Vec<TranslatedOrf>,
) {
    let mut aa_idx = Vec::with_capacity(256);
    let mut aa_ascii = Vec::with_capacity(256);
    let mut seg_start = frame;
    let mut pos = frame;

    while pos + 3 <= seq.len() {
        let aa = translate_codon(seq[pos], seq[pos + 1], seq[pos + 2]);
        if aa == b'*' {
            if aa_idx.len() >= min_aa {
                let (s_bp, e_bp) = if strand == 1 {
                    (seg_start, pos)
                } else {
                    (contig_len - pos, contig_len - seg_start)
                };
                out.push(TranslatedOrf {
                    contig_idx,
                    strand,
                    start_bp: s_bp,
                    end_bp: e_bp,
                    aa_idx: std::mem::take(&mut aa_idx),
                    aa_ascii: std::mem::take(&mut aa_ascii),
                });
            } else {
                aa_idx.clear();
                aa_ascii.clear();
            }
            seg_start = pos + 3;
        } else {
            aa_idx.push(aa_to_idx(aa));
            aa_ascii.push(aa);
        }
        pos += 3;
    }

    if aa_idx.len() >= min_aa {
        let (s_bp, e_bp) = if strand == 1 {
            (seg_start, pos)
        } else {
            (contig_len - pos, contig_len - seg_start)
        };
        out.push(TranslatedOrf {
            contig_idx,
            strand,
            start_bp: s_bp,
            end_bp: e_bp,
            aa_idx,
            aa_ascii,
        });
    }
}

/// Translates a DNA slice on the forward strand (`frame = 0`) into ASCII amino acids and indices.
pub fn translate_dna_frame0(dna: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let n = dna.len() / 3;
    let mut idx = Vec::with_capacity(n);
    let mut asc = Vec::with_capacity(n);
    for i in 0..n {
        let aa = translate_codon(dna[i * 3], dna[i * 3 + 1], dna[i * 3 + 2]);
        if aa == b'*' {
            break;
        }
        idx.push(aa_to_idx(aa));
        asc.push(aa);
    }
    (idx, asc)
}
