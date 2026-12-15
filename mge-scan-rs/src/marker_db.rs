//! Marker profile database (`.mgedb` / `.cvdb`), Murphy-11 spaced-seed CSR index,
//! MMseqs2 profile & HMMER3 Plan-7 `.hmm` parsers, and banded Gotoh local alignment.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use crate::gzip::open_maybe_gz;

const MAGIC: &[u8; 8] = b"MGEDB02\0";
const FORMAT_VERSION: u32 = 2;

/// Database origin kind recorded in the binary header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum DbKind {
    GeNomad = 0,
    CheckV = 1,
    Hmm = 2,
    Fasta = 3,
}

impl DbKind {
    fn from_u8(v: u8) -> Result<Self, String> {
        match v {
            0 => Ok(DbKind::GeNomad),
            1 => Ok(DbKind::CheckV),
            2 => Ok(DbKind::Hmm),
            3 => Ok(DbKind::Fasta),
            _ => Err(format!("invalid .mgedb kind byte: {}", v)),
        }
    }
}

/// Marker metadata flag bits.
pub const FLAG_VIRUS_HALLMARK: u16 = 1 << 0;
pub const FLAG_PLASMID_HALLMARK: u16 = 1 << 1;
pub const FLAG_CONJUGATION: u16 = 1 << 2;
pub const FLAG_AMR: u16 = 1 << 3;
pub const FLAG_USCG: u16 = 1 << 4;
pub const FLAG_GV_MARKER: u16 = 1 << 5;
pub const FLAG_MINIMAL_SET: u16 = 1 << 6;
pub const FLAG_CHECKV_VIRAL: u16 = 1 << 7;
pub const FLAG_CHECKV_MICROBIAL: u16 = 1 << 8;

/// geNomad specificity class codes (`CC`, `CP`, `CV`, `PC`, `PP`, `PV`, `VC`, `VP`, `VV`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum SpecClass {
    Cc = 0,
    Cp = 1,
    Cv = 2,
    Pc = 3,
    Pp = 4,
    Pv = 5,
    Vc = 6,
    Vp = 7,
    Vv = 8,
    Unknown = 9,
}

impl SpecClass {
    pub fn parse(s: &str) -> Self {
        match s {
            "CC" => SpecClass::Cc,
            "CP" => SpecClass::Cp,
            "CV" => SpecClass::Cv,
            "PC" => SpecClass::Pc,
            "PP" => SpecClass::Pp,
            "PV" => SpecClass::Pv,
            "VC" => SpecClass::Vc,
            "VP" => SpecClass::Vp,
            "VV" => SpecClass::Vv,
            _ => SpecClass::Unknown,
        }
    }

    pub fn from_u8(v: u8) -> Self {
        match v {
            0 => SpecClass::Cc,
            1 => SpecClass::Cp,
            2 => SpecClass::Cv,
            3 => SpecClass::Pc,
            4 => SpecClass::Pp,
            5 => SpecClass::Pv,
            6 => SpecClass::Vc,
            7 => SpecClass::Vp,
            8 => SpecClass::Vv,
            _ => SpecClass::Unknown,
        }
    }

    #[inline]
    pub fn primary_class(self) -> u8 {
        match self {
            SpecClass::Cc | SpecClass::Cp | SpecClass::Cv => 0, // chromosome
            SpecClass::Pc | SpecClass::Pp | SpecClass::Pv => 1, // plasmid
            SpecClass::Vc | SpecClass::Vp | SpecClass::Vv => 2, // virus
            SpecClass::Unknown => 3,
        }
    }
}

/// Compact per-marker metadata stored in `.mgedb` / `.cvdb`.
#[derive(Debug, Clone)]
pub struct MarkerMeta {
    pub spm_c: f32,
    pub spm_p: f32,
    pub spm_v: f32,
    pub pielou: f32,
    pub flags: u16,
    pub spec_class: SpecClass,
    pub score_cutoff: f32,
    pub expected_len_mean: f32,
    pub expected_len_cv: f32,
    pub expected_len_n: u32,
    pub name_off: u32,
    pub name_len: u16,
    pub desc_off: u32,
    pub desc_len: u16,
}

impl MarkerMeta {
    #[inline]
    pub fn is_virus_hallmark(&self) -> bool {
        (self.flags & FLAG_VIRUS_HALLMARK) != 0
    }
    #[inline]
    pub fn is_plasmid_hallmark(&self) -> bool {
        (self.flags & FLAG_PLASMID_HALLMARK) != 0
    }
    #[inline]
    pub fn is_conjugation(&self) -> bool {
        (self.flags & FLAG_CONJUGATION) != 0
    }
    #[inline]
    pub fn is_amr(&self) -> bool {
        (self.flags & FLAG_AMR) != 0
    }
    #[inline]
    pub fn is_uscg(&self) -> bool {
        (self.flags & FLAG_USCG) != 0
    }
    #[inline]
    pub fn is_checkv_viral(&self) -> bool {
        (self.flags & FLAG_CHECKV_VIRAL) != 0
    }
    #[inline]
    pub fn is_checkv_microbial(&self) -> bool {
        (self.flags & FLAG_CHECKV_MICROBIAL) != 0
    }
}

/// Encodes ASCII amino acid into canonical alphabetical index `0..20` (`ACDEFGHIKLMNPQRSTVWY`),
/// matching both MMseqs2 profile and HMMER3 emission order. Ambiguous/unknown bytes map to `20`.
#[inline(always)]
pub fn encode_aa(b: u8) -> u8 {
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
        _ => 20,
    }
}

/// Murphy-11 reduced alphabet mapping (`0..10` active classes, `255` masked) over `0..=20` (`ACDEFGHIKLMNPQRSTVWY` + `X`).
/// Classes: `{K,R}=0, {E,D,N,Q}=1, {S,T}=2, {A}=3, {G}=4, {P}=5, {C}=6, {I,L,V,M}=7, {F,Y,W}=8, {H}=9`.
const MURPHY11: [u8; 21] = [
    3,   // 0  A
    6,   // 1  C
    1,   // 2  D
    1,   // 3  E
    8,   // 4  F
    4,   // 5  G
    9,   // 6  H
    7,   // 7  I
    0,   // 8  K
    7,   // 9  L
    7,   // 10 M
    1,   // 11 N
    5,   // 12 P
    1,   // 13 Q
    0,   // 14 R
    2,   // 15 S
    2,   // 16 T
    7,   // 17 V
    8,   // 18 W
    8,   // 19 Y
    255, // 20 X
];

/// BLOSUM62 substitution matrix in canonical alphabetical order `ACDEFGHIKLMNPQRSTVWY` + `X` (`21x21`).
#[rustfmt::skip]
pub const BLOSUM62: [[i8; 21]; 21] = [
    // A   C   D   E   F   G   H   I   K   L   M   N   P   Q   R   S   T   V   W   Y   X
    [  4,  0, -2, -1, -2,  0, -2, -1, -1, -1, -1, -2, -1, -1, -1,  1,  0,  0, -3, -2, -1], // A
    [  0,  9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2, -1], // C
    [ -2, -3,  6,  2, -3, -1, -1, -3, -1, -4, -3,  1, -1,  0, -2,  0, -1, -3, -4, -3, -1], // D
    [ -1, -4,  2,  5, -3, -2,  0, -3,  1, -3, -2,  0, -1,  2,  0,  0, -1, -2, -3, -2, -1], // E
    [ -2, -2, -3, -3,  6, -3, -1,  0, -3,  0,  0, -3, -4, -3, -3, -2, -2, -1,  1,  3, -1], // F
    [  0, -3, -1, -2, -3,  6, -2, -4, -2, -4, -3,  0, -2, -2, -2,  0, -2, -3, -2, -3, -1], // G
    [ -2, -3, -1,  0, -1, -2,  8, -3, -1, -3, -2,  1, -2,  0,  0, -1, -2, -3, -2,  2, -1], // H
    [ -1, -1, -3, -3,  0, -4, -3,  4, -3,  2,  1, -3, -3, -3, -3, -2, -1,  3, -3, -1, -1], // I
    [ -1, -3, -1,  1, -3, -2, -1, -3,  5, -2, -1,  0, -1,  1,  2,  0, -1, -2, -3, -2, -1], // K
    [ -1, -1, -4, -3,  0, -4, -3,  2, -2,  4,  2, -3, -3, -2, -2, -2, -1,  1, -2, -1, -1], // L
    [ -1, -1, -3, -2,  0, -3, -2,  1, -1,  2,  5, -2, -2,  0, -1, -1, -1,  1, -1, -1, -1], // M
    [ -2, -3,  1,  0, -3,  0,  1, -3,  0, -3, -2,  6, -2,  0,  0,  1,  0, -3, -4, -2, -1], // N
    [ -1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2,  7, -1, -2, -1, -1, -2, -4, -3, -1], // P
    [ -1, -3,  0,  2, -3, -2,  0, -3,  1, -2,  0,  0, -1,  5,  1,  0, -1, -2, -2, -1, -1], // Q
    [ -1, -3, -2,  0, -3, -2,  0, -3,  2, -2, -1,  0, -2,  1,  5, -1, -1, -3, -3, -2, -1], // R
    [  1, -1,  0,  0, -2,  0, -1, -2,  0, -2, -1,  1, -1,  0, -1,  4,  1, -2, -3, -2, -1], // S
    [  0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1,  0, -1, -1, -1,  1,  5,  0, -2, -2, -1], // T
    [  0, -1, -3, -2, -1, -3, -3,  3, -2,  1,  1, -3, -2, -2, -3, -2,  0,  4, -3, -1, -1], // V
    [ -3, -2, -4, -3,  1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11,  2, -1], // W
    [ -2, -2, -3, -2,  3, -3,  2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1,  2,  7, -1], // Y
    [ -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1], // X
];

/// Robinson-Robinson amino-acid Null1 background frequencies in alphabetical `ACDEFGHIKLMNPQRSTVWY` order.
const HMMER_NULL1_BG: [f64; 20] = [
    0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062,
    0.0695071, 0.0229198, 0.0590092, 0.0594422, 0.0963728,
    0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978,
    0.0683364, 0.0540687, 0.0673417, 0.0114135, 0.0304133,
];

/// Three complementary weight-8 spaced seeds over Murphy-11 (`10^8` key space, fits in 27 bits).
const SEED_PATTERNS: [[usize; 8]; 3] = [
    [0, 1, 2, 4, 5, 7, 9, 10], // 11101101011 (span 11)
    [0, 1, 3, 4, 6, 8, 9, 11], // 110110101101 (span 12)
    [0, 2, 3, 5, 6, 7, 10, 11], // 101101110011 (span 12)
];
const SEED_SPANS: [usize; 3] = [11, 12, 12];
const MAX_POSTINGS_PER_KEY: usize = 64;

#[inline(always)]
fn mix32(mut x: u32) -> u32 {
    x ^= x >> 16;
    x = x.wrapping_mul(0x7feb_352d);
    x ^= x >> 15;
    x = x.wrapping_mul(0x846c_a68b);
    x ^= x >> 16;
    x
}

#[inline(always)]
fn extract_seed_m11(m11: &[u8], pos: usize, pat: &[usize; 8]) -> Option<u32> {
    let mut key = 0u32;
    let mut class_mask = 0u16;
    for &off in pat {
        let cls = unsafe { *m11.get_unchecked(pos + off) };
        if cls >= 10 {
            return None;
        }
        class_mask |= 1u16 << cls;
        key = key * 10 + cls as u32;
    }
    // Reject low-complexity seeds with fewer than 3 distinct Murphy-11 classes.
    if class_mask.count_ones() < 3 {
        return None;
    }
    Some(key)
}

/// Packs `(key: u32, seq_id: u32 [18 bits], pos: u32 [14 bits])` into one 8-byte `u64`.
#[inline(always)]
fn pack_posting(key: u32, seq_id: u32, pos: u32) -> u64 {
    ((key as u64) << 32) | (((seq_id as u64) & 0x3_ffff) << 14) | ((pos as u64) & 0x3fff)
}

#[inline(always)]
fn posting_key(p: u64) -> u32 {
    (p >> 32) as u32
}

#[inline(always)]
fn posting_seq_id(p: u64) -> usize {
    ((p >> 14) & 0x3_ffff) as usize
}

#[inline(always)]
fn posting_pos(p: u64) -> usize {
    (p & 0x3fff) as usize
}

/// Bucketed CSR inverted index for one Murphy-11 spaced-seed shape.
#[derive(Debug)]
struct SeedTable {
    bucket_bits: u32,
    keep_mask: u32,
    offsets: Vec<u32>,
    postings: Vec<u64>,
}

impl SeedTable {
    fn build(
        seq_offsets: &[u32],
        seq_data: &[u8],
        pat: &[usize; 8],
        span: usize,
        bucket_bits: u32,
        keep_mask: u32,
    ) -> Self {
        let n_seqs = seq_offsets.len().saturating_sub(1);
        let n_buckets = 1usize << bucket_bits;
        let bmask = (n_buckets - 1) as u32;
        let mut counts = vec![0u32; n_buckets];
        let mut m11_buf = Vec::with_capacity(1024);

        // Pass 1: count bucket occupancy.
        for sid in 0..n_seqs {
            let s0 = seq_offsets[sid] as usize;
            let s1 = seq_offsets[sid + 1] as usize;
            let slen = s1 - s0;
            if slen < span || sid >= (1 << 18) {
                continue;
            }
            m11_buf.clear();
            m11_buf.extend(seq_data[s0..s1].iter().map(|&aa| MURPHY11[aa as usize]));
            let max_pos = slen.min(16383) - span + 1;
            for pos in 0..max_pos {
                if let Some(key) = extract_seed_m11(&m11_buf, pos, pat) {
                    let h = mix32(key);
                    if keep_mask != 0 && ((h >> 24) & keep_mask) != 0 {
                        continue;
                    }
                    counts[(h & bmask) as usize] += 1;
                }
            }
        }

        let mut offsets = vec![0u32; n_buckets + 1];
        let mut total = 0u32;
        for b in 0..n_buckets {
            offsets[b] = total;
            total += counts[b];
        }
        offsets[n_buckets] = total;

        let mut raw_postings = vec![0u64; total as usize];
        let mut cursor = offsets[..n_buckets].to_vec();

        // Pass 2: scatter postings into buckets.
        for sid in 0..n_seqs {
            let s0 = seq_offsets[sid] as usize;
            let s1 = seq_offsets[sid + 1] as usize;
            let slen = s1 - s0;
            if slen < span || sid >= (1 << 18) {
                continue;
            }
            m11_buf.clear();
            m11_buf.extend(seq_data[s0..s1].iter().map(|&aa| MURPHY11[aa as usize]));
            let max_pos = slen.min(16383) - span + 1;
            for pos in 0..max_pos {
                if let Some(key) = extract_seed_m11(&m11_buf, pos, pat) {
                    let h = mix32(key);
                    if keep_mask != 0 && ((h >> 24) & keep_mask) != 0 {
                        continue;
                    }
                    let b = (h & bmask) as usize;
                    let idx = cursor[b] as usize;
                    raw_postings[idx] = pack_posting(key, sid as u32, pos as u32);
                    cursor[b] += 1;
                }
            }
        }

        // Pass 3: sort each bucket by key and prune ultra-repetitive keys (> MAX_POSTINGS_PER_KEY).
        let mut postings = Vec::with_capacity(raw_postings.len());
        let mut new_offsets = vec![0u32; n_buckets + 1];
        for b in 0..n_buckets {
            let lo = offsets[b] as usize;
            let hi = offsets[b + 1] as usize;
            new_offsets[b] = postings.len() as u32;
            if hi > lo {
                let slice = &mut raw_postings[lo..hi];
                if slice.len() > 1 {
                    slice.sort_unstable();
                }
                let mut i = 0usize;
                while i < slice.len() {
                    let k = posting_key(slice[i]);
                    let mut j = i + 1;
                    while j < slice.len() && posting_key(slice[j]) == k {
                        j += 1;
                    }
                    let len = j - i;
                    if len <= MAX_POSTINGS_PER_KEY {
                        postings.extend_from_slice(&slice[i..j]);
                    } else {
                        // Deterministically stride-subsample high-occupancy keys instead of dropping the key.
                        let stride = (len + MAX_POSTINGS_PER_KEY - 1) / MAX_POSTINGS_PER_KEY;
                        let mut idx = i;
                        let mut kept = 0usize;
                        while idx < j && kept < MAX_POSTINGS_PER_KEY {
                            postings.push(slice[idx]);
                            idx += stride;
                            kept += 1;
                        }
                    }
                    i = j;
                }
            }
        }
        new_offsets[n_buckets] = postings.len() as u32;
        postings.shrink_to_fit();

        Self {
            bucket_bits,
            keep_mask,
            offsets: new_offsets,
            postings,
        }
    }

    #[inline(always)]
    fn lookup(&self, key: u32) -> &[u64] {
        let h = mix32(key);
        if self.keep_mask != 0 && ((h >> 24) & self.keep_mask) != 0 {
            return &[];
        }
        let b = (h & ((1u32 << self.bucket_bits) - 1)) as usize;
        let lo = self.offsets[b] as usize;
        let hi = self.offsets[b + 1] as usize;
        if lo == hi {
            return &[];
        }
        let slice = &self.postings[lo..hi];
        let start = if slice.len() <= 10 {
            let mut idx = 0usize;
            while idx < slice.len() && posting_key(slice[idx]) < key {
                idx += 1;
            }
            idx
        } else {
            slice.partition_point(|&p| posting_key(p) < key)
        };
        if start >= slice.len() || posting_key(slice[start]) != key {
            return &[];
        }
        let mut end = start + 1;
        while end < slice.len() && posting_key(slice[end]) == key {
            end += 1;
        }
        &slice[start..end]
    }
}

/// Best marker hit returned for a single query protein.
#[derive(Debug, Clone, Copy)]
pub struct MarkerHit {
    pub marker_idx: usize,
    pub bitscore: f64,
    pub evalue: f64,
}

/// Reusable per-thread search scratchpad (zero-allocation O(1) target deduplication).
pub struct SearchWorkspace {
    q_enc: Vec<u8>,
    q_m11: Vec<u8>,
    seen_gen: Vec<u32>,
    best_diag: Vec<i32>,
    best_score: Vec<i32>,
    touched: Vec<u32>,
    cur_gen: u32,
    cands: Vec<(usize, i32, i32)>,
    h_prev: Vec<i32>,
    h_curr: Vec<i32>,
    e_prev: Vec<i32>,
    e_curr: Vec<i32>,
}

impl SearchWorkspace {
    pub fn new(n_markers: usize) -> Self {
        Self {
            q_enc: Vec::with_capacity(512),
            q_m11: Vec::with_capacity(512),
            seen_gen: vec![0u32; n_markers],
            best_diag: vec![0i32; n_markers],
            best_score: vec![0i32; n_markers],
            touched: Vec::with_capacity(128),
            cur_gen: 0,
            cands: Vec::with_capacity(64),
            h_prev: Vec::with_capacity(64),
            h_curr: Vec::with_capacity(64),
            e_prev: Vec::with_capacity(64),
            e_curr: Vec::with_capacity(64),
        }
    }

    #[inline]
    fn next_gen(&mut self, n_markers: usize) -> u32 {
        if self.seen_gen.len() < n_markers {
            self.seen_gen.resize(n_markers, 0);
            self.best_diag.resize(n_markers, 0);
            self.best_score.resize(n_markers, 0);
        }
        self.touched.clear();
        self.cur_gen = self.cur_gen.wrapping_add(1);
        if self.cur_gen == 0 {
            self.seen_gen.fill(0);
            self.cur_gen = 1;
        }
        self.cur_gen
    }
}

/// Compiled marker profile/consensus database with Murphy-11 spaced-seed CSR index.
pub struct MarkerDb {
    pub kind: DbKind,
    pub has_pssm: bool,
    pub metas: Vec<MarkerMeta>,
    pub strings: Vec<u8>,
    pub seq_offsets: Vec<u32>,
    pub seq_data: Vec<u8>,
    /// Optional 20-AA quarter-bit PSSM scores (`seq_data.len() * 20` bytes when `has_pssm` is true).
    pub pssm_data: Vec<i8>,
    pub total_residues: usize,
    tables: Vec<SeedTable>,
}

impl MarkerDb {
    pub fn len(&self) -> usize {
        self.metas.len()
    }

    pub fn marker_name(&self, idx: usize) -> &str {
        let m = &self.metas[idx];
        let s = m.name_off as usize;
        let e = s + m.name_len as usize;
        std::str::from_utf8(&self.strings[s..e]).unwrap_or("")
    }

    pub fn marker_desc(&self, idx: usize) -> &str {
        let m = &self.metas[idx];
        let s = m.desc_off as usize;
        let e = s + m.desc_len as usize;
        std::str::from_utf8(&self.strings[s..e]).unwrap_or("")
    }

    #[inline]
    fn target_seq(&self, idx: usize) -> &[u8] {
        let s0 = self.seq_offsets[idx] as usize;
        let s1 = self.seq_offsets[idx + 1] as usize;
        &self.seq_data[s0..s1]
    }

    #[inline]
    fn target_pssm(&self, idx: usize) -> &[i8] {
        let s0 = self.seq_offsets[idx] as usize * 20;
        let s1 = self.seq_offsets[idx + 1] as usize * 20;
        &self.pssm_data[s0..s1]
    }

    /// Searches one ASCII protein sequence against the marker database, returning the best hit
    /// passing `min_bitscore`, `max_evalue`, and per-marker `score_cutoff` (when positive).
    pub fn search_protein(
        &self,
        protein_ascii: &[u8],
        min_bitscore: f64,
        max_evalue: f64,
        ws: &mut SearchWorkspace,
    ) -> Option<MarkerHit> {
        let qlen = protein_ascii.len();
        if qlen < 16 || self.metas.is_empty() {
            return None;
        }
        ws.q_enc.clear();
        ws.q_m11.clear();
        ws.q_enc.reserve(qlen);
        ws.q_m11.reserve(qlen);
        for &b in protein_ascii {
            let e = encode_aa(b);
            ws.q_enc.push(e);
            ws.q_m11.push(MURPHY11[e as usize]);
        }

        let gen = ws.next_gen(self.metas.len());
        let min_ungapped = if self.has_pssm { 44 } else { 34 };
        let xdrop = if self.has_pssm { 56 } else { 22 };

        for (s_idx, table) in self.tables.iter().enumerate() {
            let span = SEED_SPANS[s_idx];
            if qlen < span {
                continue;
            }
            let pat = &SEED_PATTERNS[s_idx];
            let limit = qlen - span + 1;
            for qpos in 0..limit {
                let Some(key) = extract_seed_m11(&ws.q_m11, qpos, pat) else {
                    continue;
                };
                let postings = table.lookup(key);
                if postings.is_empty() {
                    continue;
                }
                for &p in postings {
                    let tid = posting_seq_id(p);
                    let tpos = posting_pos(p);
                    let diag = tpos as i32 - qpos as i32;
                    let is_new = ws.seen_gen[tid] != gen;
                    if is_new || (ws.best_diag[tid] - diag).abs() > 4 {
                        let score = if self.has_pssm {
                            ungapped_xdrop_pssm(
                                &ws.q_enc,
                                self.target_pssm(tid),
                                qpos + span / 2,
                                tpos + span / 2,
                                xdrop,
                            )
                        } else {
                            ungapped_xdrop_blosum(
                                &ws.q_enc,
                                self.target_seq(tid),
                                qpos + span / 2,
                                tpos + span / 2,
                                xdrop,
                            )
                        };
                        if is_new {
                            ws.seen_gen[tid] = gen;
                            ws.best_diag[tid] = diag;
                            ws.best_score[tid] = score;
                            ws.touched.push(tid as u32);
                        } else if score > ws.best_score[tid] {
                            ws.best_diag[tid] = diag;
                            ws.best_score[tid] = score;
                        }
                    }
                }
            }
        }

        if ws.touched.is_empty() {
            return None;
        }

        ws.cands.clear();
        for &tid_u32 in &ws.touched {
            let tid = tid_u32 as usize;
            let sc = ws.best_score[tid];
            if sc >= min_ungapped {
                ws.cands.push((tid, ws.best_diag[tid], sc));
            }
        }
        if ws.cands.is_empty() {
            return None;
        }
        ws.cands
            .sort_unstable_by(|a, b| b.2.cmp(&a.2).then_with(|| a.0.cmp(&b.0)));
        if ws.cands.len() > 8 {
            ws.cands.truncate(8);
        }

        let db_eff = (self.total_residues as f64).max(1.0);
        let mut best_hit: Option<MarkerHit> = None;

        // Avoid aliasing ws by reading cands by index.
        let n_cands = ws.cands.len();
        for ci in 0..n_cands {
            let (tid, diag, _) = ws.cands[ci];
            let (bitscore, evalue) = if self.has_pssm {
                let raw = banded_gotoh_pssm(
                    &ws.q_enc,
                    self.target_pssm(tid),
                    diag,
                    16,
                    28,
                    4,
                    &mut ws.h_prev,
                    &mut ws.h_curr,
                    &mut ws.e_prev,
                    &mut ws.e_curr,
                );
                let bits = raw as f64 / 4.0;
                let ev = (qlen as f64) * (self.metas.len() as f64) * 2.0_f64.powf(-bits);
                (bits, ev)
            } else {
                let raw = banded_gotoh_blosum(
                    &ws.q_enc,
                    self.target_seq(tid),
                    diag,
                    16,
                    11,
                    1,
                    &mut ws.h_prev,
                    &mut ws.h_curr,
                    &mut ws.e_prev,
                    &mut ws.e_curr,
                );
                // BLOSUM62 Karlin-Altschul (lambda = 0.267, ln(K) = -3.194).
                let bits = (0.267 * raw as f64 + 3.194) / std::f64::consts::LN_2;
                let ev = (qlen as f64) * db_eff * 2.0_f64.powf(-bits);
                (bits, ev)
            };

            let cutoff = self.metas[tid].score_cutoff as f64;
            let req_bits = if cutoff > 0.0 {
                cutoff.max(min_bitscore)
            } else {
                min_bitscore
            };
            if bitscore < req_bits || evalue > max_evalue {
                continue;
            }
            let better = match best_hit {
                None => true,
                Some(prev) => {
                    bitscore > prev.bitscore
                        || (bitscore == prev.bitscore && tid < prev.marker_idx)
                }
            };
            if better {
                best_hit = Some(MarkerHit {
                    marker_idx: tid,
                    bitscore,
                    evalue,
                });
            }
        }

        best_hit
    }

    /// Saves the compiled marker database and CSR spaced-seed tables to a compact binary `.mgedb` file.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create dir for {}: {}", path.display(), e))?;
            }
        }
        let f = File::create(path)
            .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
        let mut w = BufWriter::with_capacity(1024 * 1024, f);

        w.write_all(MAGIC).map_err(|e| e.to_string())?;
        write_u32(&mut w, FORMAT_VERSION)?;
        w.write_all(&[self.kind as u8, self.has_pssm as u8, 0, 0])
            .map_err(|e| e.to_string())?;
        write_u32(&mut w, self.metas.len() as u32)?;
        write_u64(&mut w, self.total_residues as u64)?;
        write_u32(&mut w, self.strings.len() as u32)?;
        write_u32(&mut w, self.seq_data.len() as u32)?;
        write_u32(&mut w, self.tables.len() as u32)?;

        for m in &self.metas {
            write_f32(&mut w, m.spm_c)?;
            write_f32(&mut w, m.spm_p)?;
            write_f32(&mut w, m.spm_v)?;
            write_f32(&mut w, m.pielou)?;
            write_u16(&mut w, m.flags)?;
            w.write_all(&[m.spec_class as u8, 0])
                .map_err(|e| e.to_string())?;
            write_f32(&mut w, m.score_cutoff)?;
            write_f32(&mut w, m.expected_len_mean)?;
            write_f32(&mut w, m.expected_len_cv)?;
            write_u32(&mut w, m.expected_len_n)?;
            write_u32(&mut w, m.name_off)?;
            write_u16(&mut w, m.name_len)?;
            write_u32(&mut w, m.desc_off)?;
            write_u16(&mut w, m.desc_len)?;
        }

        w.write_all(&self.strings).map_err(|e| e.to_string())?;
        write_u32_slice(&mut w, &self.seq_offsets)?;
        w.write_all(&self.seq_data).map_err(|e| e.to_string())?;
        if self.has_pssm {
            let bytes: &[u8] = unsafe {
                std::slice::from_raw_parts(self.pssm_data.as_ptr() as *const u8, self.pssm_data.len())
            };
            w.write_all(bytes).map_err(|e| e.to_string())?;
        }

        for t in &self.tables {
            write_u32(&mut w, t.bucket_bits)?;
            write_u32(&mut w, t.keep_mask)?;
            write_u32(&mut w, t.offsets.len() as u32)?;
            write_u32(&mut w, t.postings.len() as u32)?;
            write_u32_slice(&mut w, &t.offsets)?;
            write_u64_slice(&mut w, &t.postings)?;
        }

        w.flush().map_err(|e| e.to_string())?;
        Ok(())
    }

    /// Loads a compiled binary `.mgedb` / `.cvdb` database directly into memory.
    pub fn load(path: &Path) -> Result<Self, String> {
        let f = File::open(path)
            .map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
        let mut r = BufReader::with_capacity(1024 * 1024, f);

        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)
            .map_err(|e| format!("failed reading magic from {}: {}", path.display(), e))?;
        if &magic != MAGIC {
            return Err(format!("invalid .mgedb magic in {}", path.display()));
        }
        let ver = read_u32(&mut r)?;
        if ver != FORMAT_VERSION {
            return Err(format!(
                "unsupported .mgedb version {} (expected {})",
                ver, FORMAT_VERSION
            ));
        }
        let mut hdr = [0u8; 4];
        r.read_exact(&mut hdr).map_err(|e| e.to_string())?;
        let kind = DbKind::from_u8(hdr[0])?;
        let has_pssm = hdr[1] != 0;
        let n_metas = read_u32(&mut r)? as usize;
        let total_residues = read_u64(&mut r)? as usize;
        let strings_len = read_u32(&mut r)? as usize;
        let seq_len = read_u32(&mut r)? as usize;
        let n_tables = read_u32(&mut r)? as usize;

        let mut metas = Vec::with_capacity(n_metas);
        for _ in 0..n_metas {
            let spm_c = read_f32(&mut r)?;
            let spm_p = read_f32(&mut r)?;
            let spm_v = read_f32(&mut r)?;
            let pielou = read_f32(&mut r)?;
            let flags = read_u16(&mut r)?;
            let mut sb = [0u8; 2];
            r.read_exact(&mut sb).map_err(|e| e.to_string())?;
            let spec_class = SpecClass::from_u8(sb[0]);
            let score_cutoff = read_f32(&mut r)?;
            let expected_len_mean = read_f32(&mut r)?;
            let expected_len_cv = read_f32(&mut r)?;
            let expected_len_n = read_u32(&mut r)?;
            let name_off = read_u32(&mut r)?;
            let name_len = read_u16(&mut r)?;
            let desc_off = read_u32(&mut r)?;
            let desc_len = read_u16(&mut r)?;
            metas.push(MarkerMeta {
                spm_c,
                spm_p,
                spm_v,
                pielou,
                flags,
                spec_class,
                score_cutoff,
                expected_len_mean,
                expected_len_cv,
                expected_len_n,
                name_off,
                name_len,
                desc_off,
                desc_len,
            });
        }

        let mut strings = vec![0u8; strings_len];
        r.read_exact(&mut strings).map_err(|e| e.to_string())?;
        let seq_offsets = read_u32_vec(&mut r, n_metas + 1)?;
        let mut seq_data = vec![0u8; seq_len];
        r.read_exact(&mut seq_data).map_err(|e| e.to_string())?;

        let pssm_data = if has_pssm {
            let mut raw = vec![0u8; seq_len * 20];
            r.read_exact(&mut raw).map_err(|e| e.to_string())?;
            raw.into_iter().map(|b| b as i8).collect()
        } else {
            Vec::new()
        };

        let mut tables = Vec::with_capacity(n_tables);
        for _ in 0..n_tables {
            let bucket_bits = read_u32(&mut r)?;
            let keep_mask = read_u32(&mut r)?;
            let n_off = read_u32(&mut r)? as usize;
            let n_post = read_u32(&mut r)? as usize;
            let offsets = read_u32_vec(&mut r, n_off)?;
            let postings = read_u64_vec(&mut r, n_post)?;
            tables.push(SeedTable {
                bucket_bits,
                keep_mask,
                offsets,
                postings,
            });
        }

        Ok(Self {
            kind,
            has_pssm,
            metas,
            strings,
            seq_offsets,
            seq_data,
            pssm_data,
            total_residues,
            tables,
        })
    }

    /// Loads a marker DB from either a compiled `.mgedb` file or a `genomad_db` directory.
    pub fn load_or_build_genomad(path: &Path, mini_only: bool, threads: usize) -> Result<Self, String> {
        if path.is_file() {
            return Self::load(path);
        }
        if path.is_dir() {
            let cached = path.join("genomad.mgedb");
            if cached.is_file() {
                return Self::load(&cached);
            }
            return Self::build_from_genomad_dir(path, mini_only, threads);
        }
        Err(format!("marker-db path does not exist: {}", path.display()))
    }

    /// Loads a CheckV DB from either a compiled `.cvdb`/`.mgedb` file or a `checkv_db` directory.
    pub fn load_or_build_checkv(path: &Path, threads: usize) -> Result<Self, String> {
        if path.is_file() {
            return Self::load(path);
        }
        if path.is_dir() {
            let cached = path.join("checkv.cvdb");
            if cached.is_file() {
                return Self::load(&cached);
            }
            return Self::build_from_checkv_dir(path, threads);
        }
        Err(format!("checkv-db path does not exist: {}", path.display()))
    }

    /// Builds a compiled `.mgedb` directly from a `genomad_db` directory (`genomad_db`,
    /// `genomad_db.index` / `genomad_mini_db.index`, `genomad_db_h`, `genomad_marker_metadata.tsv`).
    pub fn build_from_genomad_dir(
        dir: &Path,
        mini_only: bool,
        threads: usize,
    ) -> Result<Self, String> {
        let meta_path = dir.join("genomad_marker_metadata.tsv");
        let db_path = dir.join("genomad_db");
        let db_idx_path = if mini_only && dir.join("genomad_mini_db.index").is_file() {
            dir.join("genomad_mini_db.index")
        } else {
            dir.join("genomad_db.index")
        };
        let hdr_path = dir.join("genomad_db_h");
        let hdr_idx_path = dir.join("genomad_db_h.index");

        if !meta_path.is_file() || !db_path.is_file() || !db_idx_path.is_file() {
            return Err(format!(
                "incomplete genomad_db directory {}: missing genomad_db / index / genomad_marker_metadata.tsv",
                dir.display()
            ));
        }

        // 1. Parse metadata TSV keyed by MARKER name.
        struct RawMeta {
            spm_c: f32,
            spm_p: f32,
            spm_v: f32,
            pielou: f32,
            flags: u16,
            spec_class: SpecClass,
            desc: String,
        }
        let mut meta_map: HashMap<String, RawMeta> = HashMap::with_capacity(240_000);
        {
            let f = File::open(&meta_path)
                .map_err(|e| format!("open {}: {}", meta_path.display(), e))?;
            let mut r = BufReader::with_capacity(512 * 1024, f);
            let mut line = String::new();
            let _ = r.read_line(&mut line); // header
            loop {
                line.clear();
                let n = r.read_line(&mut line).map_err(|e| e.to_string())?;
                if n == 0 {
                    break;
                }
                let cols: Vec<&str> = line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
                if cols.len() < 25 {
                    continue;
                }
                let marker = cols[0];
                let minimal = cols[1] == "1";
                let spec_class = SpecClass::parse(cols[2]);
                let pielou = cols[3].parse::<f32>().unwrap_or(0.0);
                let spm_c = cols[4].parse::<f32>().unwrap_or(0.0);
                let spm_p = cols[5].parse::<f32>().unwrap_or(0.0);
                let spm_v = cols[6].parse::<f32>().unwrap_or(0.0);
                let gv = cols[7] == "1";
                let uscg = cols[18] != "NA" && !cols[18].is_empty();
                let ph = cols[19] == "1";
                let vh = cols[20] == "1";
                let conj = cols[21] != "NA" && !cols[21].is_empty();
                let amr = cols[22] != "NA" && !cols[22].is_empty();
                let desc = cols[24];
                let mut flags = 0u16;
                if vh {
                    flags |= FLAG_VIRUS_HALLMARK;
                }
                if ph {
                    flags |= FLAG_PLASMID_HALLMARK;
                }
                if conj {
                    flags |= FLAG_CONJUGATION;
                }
                if amr {
                    flags |= FLAG_AMR;
                }
                if uscg {
                    flags |= FLAG_USCG;
                }
                if gv {
                    flags |= FLAG_GV_MARKER;
                }
                if minimal {
                    flags |= FLAG_MINIMAL_SET;
                }
                let desc_short = if desc == "NA" {
                    String::new()
                } else {
                    desc.chars().take(96).collect()
                };
                meta_map.insert(
                    marker.to_string(),
                    RawMeta {
                        spm_c,
                        spm_p,
                        spm_v,
                        pielou,
                        flags,
                        spec_class,
                        desc: desc_short,
                    },
                );
            }
        }

        // 2. Parse header index -> map numeric MMseqs key -> marker name.
        let hdr_bytes = fs::read(&hdr_path)
            .map_err(|e| format!("read {}: {}", hdr_path.display(), e))?;
        let mut key_to_name: HashMap<u32, String> = HashMap::with_capacity(240_000);
        {
            let f = File::open(&hdr_idx_path)
                .map_err(|e| format!("open {}: {}", hdr_idx_path.display(), e))?;
            for line in BufReader::new(f).lines() {
                let l = line.map_err(|e| e.to_string())?;
                let mut it = l.split('\t');
                let k: u32 = match it.next().and_then(|s| s.parse().ok()) {
                    Some(v) => v,
                    None => continue,
                };
                let off: usize = match it.next().and_then(|s| s.parse().ok()) {
                    Some(v) => v,
                    None => continue,
                };
                let ln: usize = match it.next().and_then(|s| s.parse().ok()) {
                    Some(v) => v,
                    None => continue,
                };
                if off + ln <= hdr_bytes.len() {
                    let raw = &hdr_bytes[off..off + ln];
                    let trimmed = std::str::from_utf8(raw)
                        .unwrap_or("")
                        .trim_matches(|c: char| c == '\0' || c.is_ascii_whitespace());
                    key_to_name.insert(k, trimmed.to_string());
                }
            }
        }

        // 3. Parse profile index and sort by byte offset for sequential disk I/O.
        let mut entries: Vec<(u64, usize, u32)> = Vec::with_capacity(240_000);
        {
            let f = File::open(&db_idx_path)
                .map_err(|e| format!("open {}: {}", db_idx_path.display(), e))?;
            for line in BufReader::new(f).lines() {
                let l = line.map_err(|e| e.to_string())?;
                let mut it = l.split('\t');
                let k: u32 = match it.next().and_then(|s| s.parse().ok()) {
                    Some(v) => v,
                    None => continue,
                };
                let off: u64 = match it.next().and_then(|s| s.parse().ok()) {
                    Some(v) => v,
                    None => continue,
                };
                let ln: usize = match it.next().and_then(|s| s.parse().ok()) {
                    Some(v) => v,
                    None => continue,
                };
                if ln >= 26 {
                    entries.push((off, ln, k));
                }
            }
        }
        entries.sort_unstable_by_key(|e| e.0);

        // 4. Sequentially stream MMseqs2 profile records (25 bytes/col + 1 NUL byte) to extract consensus AA.
        let mut db_file = File::open(&db_path)
            .map_err(|e| format!("open {}: {}", db_path.display(), e))?;
        let mut metas = Vec::with_capacity(entries.len());
        let mut strings = Vec::with_capacity(entries.len() * 48);
        let mut seq_offsets = Vec::with_capacity(entries.len() + 1);
        let mut seq_data = Vec::with_capacity(if mini_only { 15_000_000 } else { 56_000_000 });
        let mut raw_buf = Vec::with_capacity(65536);

        for (off, ln, k) in entries {
            let Some(name) = key_to_name.get(&k) else {
                continue;
            };
            let Some(rm) = meta_map.get(name) else {
                continue;
            };
            let prof_len = (ln - 1) / 25;
            if prof_len < 12 {
                continue;
            }
            raw_buf.resize(ln, 0);
            db_file
                .seek(SeekFrom::Start(off))
                .map_err(|e| e.to_string())?;
            db_file.read_exact(&mut raw_buf).map_err(|e| e.to_string())?;

            seq_offsets.push(seq_data.len() as u32);
            for pos in 0..prof_len {
                let row = &raw_buf[pos * 25..(pos + 1) * 25];
                let caa = row[21];
                if caa < 20 {
                    seq_data.push(caa);
                } else {
                    // Fallback to argmax of the 20 PSSM scores when consensus byte is masked.
                    let mut best_aa = 20u8;
                    let mut best_sc = i8::MIN;
                    for a in 0..20usize {
                        let sc = row[a] as i8;
                        if sc > best_sc {
                            best_sc = sc;
                            best_aa = a as u8;
                        }
                    }
                    seq_data.push(best_aa);
                }
            }

            let name_off = strings.len() as u32;
            strings.extend_from_slice(name.as_bytes());
            let name_len = name.len().min(u16::MAX as usize) as u16;
            let desc_off = strings.len() as u32;
            strings.extend_from_slice(rm.desc.as_bytes());
            let desc_len = rm.desc.len().min(u16::MAX as usize) as u16;

            metas.push(MarkerMeta {
                spm_c: rm.spm_c,
                spm_p: rm.spm_p,
                spm_v: rm.spm_v,
                pielou: rm.pielou,
                flags: rm.flags,
                spec_class: rm.spec_class,
                score_cutoff: 0.0,
                expected_len_mean: 0.0,
                expected_len_cv: 0.0,
                expected_len_n: 0,
                name_off,
                name_len,
                desc_off,
                desc_len,
            });
        }
        seq_offsets.push(seq_data.len() as u32);

        Self::finalize(
            DbKind::GeNomad,
            false,
            metas,
            strings,
            seq_offsets,
            seq_data,
            Vec::new(),
            threads,
        )
    }

    /// Builds a compiled CheckV HMM profile database (`.cvdb`) directly from a CheckV database directory.
    pub fn build_from_checkv_dir(dir: &Path, threads: usize) -> Result<Self, String> {
        let hmm_dir = dir.join("hmm_db").join("checkv_hmms");
        let hmms_tsv = dir.join("hmm_db").join("checkv_hmms.tsv");
        let glen_tsv = dir.join("hmm_db").join("genome_lengths.tsv");

        if !hmm_dir.is_dir() || !hmms_tsv.is_file() {
            return Err(format!(
                "incomplete checkv_db directory {}: missing hmm_db/checkv_hmms or checkv_hmms.tsv",
                dir.display()
            ));
        }

        // 1. Parse checkv_hmms.tsv (selected HMMs -> category, score_cutoff, desc).
        struct CvHmmInfo {
            is_viral: bool,
            cutoff: f32,
            desc: String,
        }
        let mut info_map: HashMap<String, CvHmmInfo> = HashMap::with_capacity(20_000);
        {
            let f = File::open(&hmms_tsv)
                .map_err(|e| format!("open {}: {}", hmms_tsv.display(), e))?;
            let mut r = BufReader::new(f);
            let mut line = String::new();
            let _ = r.read_line(&mut line);
            loop {
                line.clear();
                let n = r.read_line(&mut line).map_err(|e| e.to_string())?;
                if n == 0 {
                    break;
                }
                let cols: Vec<&str> = line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
                if cols.len() < 11 || cols[10] != "Yes" {
                    continue;
                }
                let name = cols[2].to_string();
                let desc = if cols[5] == "NA" {
                    String::new()
                } else {
                    cols[5].chars().take(96).collect()
                };
                let cutoff = cols[6].parse::<f32>().unwrap_or(20.0);
                let is_viral = cols[7].eq_ignore_ascii_case("viral");
                info_map.insert(
                    name,
                    CvHmmInfo {
                        is_viral,
                        cutoff,
                        desc,
                    },
                );
            }
        }

        // 2. Parse genome_lengths.tsv (HMM name -> mean, cv, n_genomes).
        let mut glen_map: HashMap<String, (f32, f32, u32)> = HashMap::with_capacity(10_000);
        if glen_tsv.is_file() {
            let f = File::open(&glen_tsv)
                .map_err(|e| format!("open {}: {}", glen_tsv.display(), e))?;
            let mut r = BufReader::with_capacity(256 * 1024, f);
            let mut line = String::new();
            let _ = r.read_line(&mut line);
            loop {
                line.clear();
                let n = r.read_line(&mut line).map_err(|e| e.to_string())?;
                if n == 0 {
                    break;
                }
                let mut it = line.trim_end_matches(&['\r', '\n'][..]).split('\t');
                let name = match it.next() {
                    Some(v) => v,
                    None => continue,
                };
                let n_g: u32 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0);
                let mean: f32 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0.0);
                let _std = it.next();
                let cv: f32 = it.next().and_then(|s| s.parse().ok()).unwrap_or(1.0);
                if mean > 0.0 && n_g > 0 {
                    glen_map.insert(name.to_string(), (mean, cv, n_g));
                }
            }
        }

        // 3. Collect and sort all .hmm files, then parse in parallel.
        let mut hmm_files: Vec<PathBuf> = fs::read_dir(&hmm_dir)
            .map_err(|e| format!("read_dir {}: {}", hmm_dir.display(), e))?
            .filter_map(|e| e.ok().map(|x| x.path()))
            .filter(|p| p.extension().and_then(|x| x.to_str()) == Some("hmm"))
            .collect();
        hmm_files.sort();

        let parsed = parse_hmm_files_parallel(&hmm_files, threads)?;

        let mut metas = Vec::with_capacity(parsed.len());
        let mut strings = Vec::with_capacity(parsed.len() * 48);
        let mut seq_offsets = Vec::with_capacity(parsed.len() + 1);
        let mut seq_data = Vec::with_capacity(5_000_000);
        let mut pssm_data = Vec::with_capacity(5_000_000 * 20);

        for prof in parsed {
            let Some(info) = info_map.get(&prof.name) else {
                continue;
            };
            if prof.consensus.len() < 12 {
                continue;
            }
            seq_offsets.push(seq_data.len() as u32);
            seq_data.extend_from_slice(&prof.consensus);
            pssm_data.extend_from_slice(&prof.pssm);

            let (mean, cv, ng) = glen_map
                .get(&prof.name)
                .copied()
                .unwrap_or((0.0, 0.0, 0));

            let name_off = strings.len() as u32;
            strings.extend_from_slice(prof.name.as_bytes());
            let name_len = prof.name.len().min(u16::MAX as usize) as u16;
            let desc_src = if !info.desc.is_empty() {
                info.desc.as_str()
            } else {
                prof.desc.as_str()
            };
            let desc_off = strings.len() as u32;
            strings.extend_from_slice(desc_src.as_bytes());
            let desc_len = desc_src.len().min(u16::MAX as usize) as u16;

            let flags = if info.is_viral {
                FLAG_CHECKV_VIRAL
            } else {
                FLAG_CHECKV_MICROBIAL
            };
            metas.push(MarkerMeta {
                spm_c: if info.is_viral { 0.0 } else { 1.0 },
                spm_p: 0.0,
                spm_v: if info.is_viral { 1.0 } else { 0.0 },
                pielou: 1.0,
                flags,
                spec_class: if info.is_viral {
                    SpecClass::Vv
                } else {
                    SpecClass::Cc
                },
                score_cutoff: info.cutoff,
                expected_len_mean: mean,
                expected_len_cv: cv,
                expected_len_n: ng,
                name_off,
                name_len,
                desc_off,
                desc_len,
            });
        }
        seq_offsets.push(seq_data.len() as u32);

        Self::finalize(
            DbKind::CheckV,
            true,
            metas,
            strings,
            seq_offsets,
            seq_data,
            pssm_data,
            threads,
        )
    }

    /// Builds a compiled `.mgedb` from a Plan-7 HMMER3 `.hmm` file or directory of `.hmm` files.
    pub fn build_from_hmm_path(path: &Path, threads: usize) -> Result<Self, String> {
        let mut files = Vec::new();
        if path.is_file() {
            files.push(path.to_path_buf());
        } else if path.is_dir() {
            for e in fs::read_dir(path).map_err(|e| e.to_string())? {
                if let Ok(entry) = e {
                    let p = entry.path();
                    if p.extension().and_then(|x| x.to_str()) == Some("hmm") {
                        files.push(p);
                    }
                }
            }
            files.sort();
        } else {
            return Err(format!("HMM path not found: {}", path.display()));
        }
        let parsed = parse_hmm_files_parallel(&files, threads)?;
        let mut metas = Vec::with_capacity(parsed.len());
        let mut strings = Vec::with_capacity(parsed.len() * 48);
        let mut seq_offsets = Vec::with_capacity(parsed.len() + 1);
        let mut seq_data = Vec::new();
        let mut pssm_data = Vec::new();

        for prof in parsed {
            if prof.consensus.len() < 12 {
                continue;
            }
            seq_offsets.push(seq_data.len() as u32);
            seq_data.extend_from_slice(&prof.consensus);
            pssm_data.extend_from_slice(&prof.pssm);
            let name_off = strings.len() as u32;
            strings.extend_from_slice(prof.name.as_bytes());
            let name_len = prof.name.len().min(u16::MAX as usize) as u16;
            let desc_off = strings.len() as u32;
            strings.extend_from_slice(prof.desc.as_bytes());
            let desc_len = prof.desc.len().min(u16::MAX as usize) as u16;
            let (spm_c, spm_p, spm_v, flags, sc) = infer_class_from_text(&prof.name, &prof.desc);
            metas.push(MarkerMeta {
                spm_c,
                spm_p,
                spm_v,
                pielou: 1.0,
                flags,
                spec_class: sc,
                score_cutoff: prof.ga_cutoff.unwrap_or(25.0),
                expected_len_mean: 0.0,
                expected_len_cv: 0.0,
                expected_len_n: 0,
                name_off,
                name_len,
                desc_off,
                desc_len,
            });
        }
        seq_offsets.push(seq_data.len() as u32);
        Self::finalize(
            DbKind::Hmm,
            true,
            metas,
            strings,
            seq_offsets,
            seq_data,
            pssm_data,
            threads,
        )
    }

    /// Builds a compiled `.mgedb` from a protein FASTA file (`.faa[.gz]`) and optional metadata TSV.
    pub fn build_from_faa(
        faa_path: &Path,
        meta_tsv: Option<&Path>,
        threads: usize,
    ) -> Result<Self, String> {
        let mut meta_override: HashMap<String, (f32, f32, f32, u16, SpecClass, String)> =
            HashMap::new();
        if let Some(mp) = meta_tsv {
            let mut r = open_maybe_gz(mp)
                .map_err(|e| format!("open metadata {}: {}", mp.display(), e))?;
            let mut line = String::new();
            let _ = r.read_line(&mut line);
            loop {
                line.clear();
                let n = r.read_line(&mut line).map_err(|e| e.to_string())?;
                if n == 0 {
                    break;
                }
                let cols: Vec<&str> = line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
                if cols.len() >= 7 {
                    let id = cols[0].to_string();
                    let sc = SpecClass::parse(cols[2]);
                    let spm_c = cols[4].parse::<f32>().unwrap_or(0.0);
                    let spm_p = cols[5].parse::<f32>().unwrap_or(0.0);
                    let spm_v = cols[6].parse::<f32>().unwrap_or(0.0);
                    let mut flags = 0u16;
                    if cols.get(19).copied() == Some("1") {
                        flags |= FLAG_PLASMID_HALLMARK;
                    }
                    if cols.get(20).copied() == Some("1") {
                        flags |= FLAG_VIRUS_HALLMARK;
                    }
                    if cols.get(18).map(|s| *s != "NA" && !s.is_empty()).unwrap_or(false) {
                        flags |= FLAG_USCG;
                    }
                    if cols.get(21).map(|s| *s != "NA" && !s.is_empty()).unwrap_or(false) {
                        flags |= FLAG_CONJUGATION;
                    }
                    let desc = cols.get(24).copied().unwrap_or("").to_string();
                    meta_override.insert(id, (spm_c, spm_p, spm_v, flags, sc, desc));
                }
            }
        }

        let mut reader = open_maybe_gz(faa_path)
            .map_err(|e| format!("open FAA {}: {}", faa_path.display(), e))?;
        let mut metas = Vec::new();
        let mut strings = Vec::new();
        let mut seq_offsets = Vec::new();
        let mut seq_data = Vec::new();
        let mut line = String::new();
        let mut cur_id = String::new();
        let mut cur_desc = String::new();
        let mut cur_seq: Vec<u8> = Vec::new();

        let mut flush_one = |id: &str, desc: &str, seq: &[u8]| {
            if id.is_empty() || seq.len() < 12 {
                return;
            }
            seq_offsets.push(seq_data.len() as u32);
            for &b in seq {
                seq_data.push(encode_aa(b));
            }
            let (spm_c, spm_p, spm_v, flags, sc, final_desc) = if let Some(ov) = meta_override.get(id)
            {
                (ov.0, ov.1, ov.2, ov.3, ov.4, ov.5.as_str())
            } else {
                let (c, p, v, f, s) = infer_class_from_text(id, desc);
                (c, p, v, f, s, desc)
            };
            let name_off = strings.len() as u32;
            strings.extend_from_slice(id.as_bytes());
            let name_len = id.len().min(u16::MAX as usize) as u16;
            let desc_off = strings.len() as u32;
            strings.extend_from_slice(final_desc.as_bytes());
            let desc_len = final_desc.len().min(u16::MAX as usize) as u16;
            metas.push(MarkerMeta {
                spm_c,
                spm_p,
                spm_v,
                pielou: 1.0,
                flags,
                spec_class: sc,
                score_cutoff: 0.0,
                expected_len_mean: 0.0,
                expected_len_cv: 0.0,
                expected_len_n: 0,
                name_off,
                name_len,
                desc_off,
                desc_len,
            });
        };

        loop {
            line.clear();
            let n = reader.read_line(&mut line).map_err(|e| e.to_string())?;
            if n == 0 {
                flush_one(&cur_id, &cur_desc, &cur_seq);
                break;
            }
            let t = line.trim();
            if t.is_empty() {
                continue;
            }
            if let Some(rest) = t.strip_prefix('>') {
                flush_one(&cur_id, &cur_desc, &cur_seq);
                cur_seq.clear();
                let mut parts = rest.splitn(2, |c: char| c.is_ascii_whitespace());
                cur_id = parts.next().unwrap_or("").to_string();
                cur_desc = parts.next().unwrap_or("").trim().to_string();
            } else {
                cur_seq.extend(t.bytes().filter(|b| b.is_ascii_alphabetic()));
            }
        }
        seq_offsets.push(seq_data.len() as u32);
        Self::finalize(
            DbKind::Fasta,
            false,
            metas,
            strings,
            seq_offsets,
            seq_data,
            Vec::new(),
            threads,
        )
    }

    /// Builds a small in-memory marker DB from `(name, desc, aa_seq, meta_tuple)` for unit tests.
    #[cfg(test)]
    pub fn build_synthetic(
        kind: DbKind,
        entries: &[(&str, &str, &[u8], f32, f32, f32, u16, SpecClass, f32, f32)],
    ) -> Result<Self, String> {
        let mut metas = Vec::with_capacity(entries.len());
        let mut strings = Vec::new();
        let mut seq_offsets = Vec::with_capacity(entries.len() + 1);
        let mut seq_data = Vec::new();
        for &(name, desc, seq, sc_c, sc_p, sc_v, flags, spec, cutoff, exp_len) in entries {
            seq_offsets.push(seq_data.len() as u32);
            for &b in seq {
                seq_data.push(encode_aa(b));
            }
            let name_off = strings.len() as u32;
            strings.extend_from_slice(name.as_bytes());
            let name_len = name.len() as u16;
            let desc_off = strings.len() as u32;
            strings.extend_from_slice(desc.as_bytes());
            let desc_len = desc.len() as u16;
            metas.push(MarkerMeta {
                spm_c: sc_c,
                spm_p: sc_p,
                spm_v: sc_v,
                pielou: 1.0,
                flags,
                spec_class: spec,
                score_cutoff: cutoff,
                expected_len_mean: exp_len,
                expected_len_cv: if exp_len > 0.0 { 0.15 } else { 0.0 },
                expected_len_n: if exp_len > 0.0 { 50 } else { 0 },
                name_off,
                name_len,
                desc_off,
                desc_len,
            });
        }
        seq_offsets.push(seq_data.len() as u32);
        Self::finalize(kind, false, metas, strings, seq_offsets, seq_data, Vec::new(), 1)
    }

    #[allow(clippy::too_many_arguments)]
    fn finalize(
        kind: DbKind,
        has_pssm: bool,
        metas: Vec<MarkerMeta>,
        strings: Vec<u8>,
        seq_offsets: Vec<u32>,
        seq_data: Vec<u8>,
        pssm_data: Vec<i8>,
        threads: usize,
    ) -> Result<Self, String> {
        let total_residues = seq_data.len();
        let (bucket_bits, keep_mask) = if total_residues > 20_000_000 {
            (20u32, 3u32) // 25% deterministic subsampling across 3 seeds -> ~41M postings
        } else if total_residues > 6_000_000 {
            (19u32, 1u32) // 50% subsampling -> ~21M postings
        } else if total_residues > 200_000 {
            (18u32, 0u32) // 100% seeds (CheckV HMMs & medium DBs)
        } else {
            (12u32, 0u32) // small/synthetic DBs
        };

        let tables: Vec<SeedTable> = if threads > 1 {
            let mut slots: Vec<Option<SeedTable>> = (0..SEED_PATTERNS.len()).map(|_| None).collect();
            let seq_off_ref = &seq_offsets;
            let seq_dat_ref = &seq_data;
            std::thread::scope(|s| {
                for (i, slot) in slots.iter_mut().enumerate() {
                    let pat = &SEED_PATTERNS[i];
                    let span = SEED_SPANS[i];
                    s.spawn(move || {
                        *slot = Some(SeedTable::build(
                            seq_off_ref,
                            seq_dat_ref,
                            pat,
                            span,
                            bucket_bits,
                            keep_mask,
                        ));
                    });
                }
            });
            slots.into_iter().map(|o| o.unwrap()).collect()
        } else {
            SEED_PATTERNS
                .iter()
                .zip(SEED_SPANS.iter())
                .map(|(pat, &span)| {
                    SeedTable::build(&seq_offsets, &seq_data, pat, span, bucket_bits, keep_mask)
                })
                .collect()
        };

        Ok(Self {
            kind,
            has_pssm,
            metas,
            strings,
            seq_offsets,
            seq_data,
            pssm_data,
            total_residues,
            tables,
        })
    }
}

struct ParsedHmm {
    name: String,
    desc: String,
    ga_cutoff: Option<f32>,
    consensus: Vec<u8>,
    pssm: Vec<i8>,
}

fn parse_hmm_files_parallel(files: &[PathBuf], threads: usize) -> Result<Vec<ParsedHmm>, String> {
    if threads <= 1 || files.len() <= 2 {
        let mut all = Vec::new();
        for fp in files {
            all.extend(parse_hmm_file(fp)?);
        }
        return Ok(all);
    }
    let n_workers = threads.min(files.len());
    let chunk_size = (files.len() + n_workers - 1) / n_workers;
    let mut results: Vec<Result<Vec<ParsedHmm>, String>> =
        (0..n_workers).map(|_| Ok(Vec::new())).collect();
    std::thread::scope(|s| {
        for (chunk, slot) in files.chunks(chunk_size).zip(results.iter_mut()) {
            s.spawn(move || {
                let mut local = Vec::new();
                for fp in chunk {
                    match parse_hmm_file(fp) {
                        Ok(v) => local.extend(v),
                        Err(e) => {
                            *slot = Err(e);
                            return;
                        }
                    }
                }
                *slot = Ok(local);
            });
        }
    });
    let mut out = Vec::new();
    for r in results {
        out.extend(r?);
    }
    Ok(out)
}

/// Parses one HMMER3/f `.hmm` file into exact quarter-bit 20-AA PSSM profiles + consensus sequences.
fn parse_hmm_file(path: &Path) -> Result<Vec<ParsedHmm>, String> {
    let f = File::open(path).map_err(|e| format!("open HMM {}: {}", path.display(), e))?;
    let mut r = BufReader::with_capacity(256 * 1024, f);
    let mut line = String::new();
    let mut out = Vec::new();
    let neg_ln_bg: [f64; 20] = {
        let mut a = [0.0f64; 20];
        for i in 0..20 {
            a[i] = -HMMER_NULL1_BG[i].ln();
        }
        a
    };
    let inv_ln2_x4 = 4.0 / std::f64::consts::LN_2;

    let mut name = String::new();
    let mut desc = String::new();
    let mut ga_cutoff: Option<f32> = None;
    let mut in_body = false;
    let mut body_skip = 0u8;
    let mut consensus = Vec::new();
    let mut pssm = Vec::new();

    loop {
        line.clear();
        let n = r.read_line(&mut line).map_err(|e| e.to_string())?;
        if n == 0 {
            break;
        }
        if line.starts_with("//") {
            if !name.is_empty() && !consensus.is_empty() {
                out.push(ParsedHmm {
                    name: std::mem::take(&mut name),
                    desc: std::mem::take(&mut desc),
                    ga_cutoff: ga_cutoff.take(),
                    consensus: std::mem::take(&mut consensus),
                    pssm: std::mem::take(&mut pssm),
                });
            } else {
                name.clear();
                desc.clear();
                ga_cutoff = None;
                consensus.clear();
                pssm.clear();
            }
            in_body = false;
            body_skip = 0;
            continue;
        }
        if !in_body {
            if let Some(rest) = line.strip_prefix("NAME") {
                name = rest.trim().to_string();
            } else if let Some(rest) = line.strip_prefix("DESC") {
                desc = rest.trim().chars().take(96).collect();
            } else if let Some(rest) = line.strip_prefix("GA") {
                ga_cutoff = rest.split_whitespace().next().and_then(|s| s.parse().ok());
            } else if line.starts_with("HMM ") || line.starts_with("HMM\t") {
                in_body = true;
                body_skip = 0;
            }
        } else {
            // Skip header sub-lines (`m->m ...`, `COMPO`, node-0 insert & transitions).
            let trimmed = line.trim_start();
            if trimmed.starts_with("COMPO") {
                body_skip = 2;
                continue;
            }
            if trimmed.is_empty() || trimmed.starts_with("m->m") {
                continue;
            }
            if body_skip > 0 {
                body_skip -= 1;
                continue;
            }
            // Match emission line starts with 1-based integer node index followed by 20 floats + map + cons.
            let mut it = trimmed.split_whitespace();
            let first = match it.next() {
                Some(v) => v,
                None => continue,
            };
            if !first.bytes().all(|b| b.is_ascii_digit()) {
                continue;
            }
            let mut best_aa = 20u8;
            let mut best_sc = i8::MIN;
            let mut ok = true;
            let mut row = [0i8; 20];
            for a in 0..20 {
                let tok = match it.next() {
                    Some(v) => v,
                    None => {
                        ok = false;
                        break;
                    }
                };
                let nll = tok.parse::<f64>().unwrap_or(10.0);
                // Match log-odds score in quarter-bits relative to Robinson-Robinson Null1.
                let qbits = ((neg_ln_bg[a] - nll) * inv_ln2_x4)
                    .round()
                    .clamp(-120.0, 120.0) as i8;
                row[a] = qbits;
                if qbits > best_sc {
                    best_sc = qbits;
                    best_aa = a as u8;
                }
            }
            if ok {
                // Optional MAP + CONS columns follow the 20 match emissions.
                let _map = it.next();
                let cons_tok = it.next();
                let cons_aa = cons_tok
                    .and_then(|s| s.bytes().next())
                    .map(encode_aa)
                    .filter(|&e| e < 20)
                    .unwrap_or(best_aa);
                consensus.push(cons_aa);
                pssm.extend_from_slice(&row);
                // Next 2 lines are insert emissions and state transitions for this node.
                body_skip = 2;
            }
        }
    }

    Ok(out)
}

fn infer_class_from_text(id: &str, desc: &str) -> (f32, f32, f32, u16, SpecClass) {
    let text = format!("{} {}", id, desc).to_ascii_lowercase();
    if text.contains("capsid")
        || text.contains("terminase")
        || text.contains("portal")
        || text.contains("phage")
        || text.contains("virion")
        || text.contains("tail")
        || text.contains("holin")
        || text.contains("endolysin")
    {
        return (0.0, 0.0, 1.0, FLAG_VIRUS_HALLMARK, SpecClass::Vv);
    }
    if text.contains("relaxase")
        || text.contains("conjugat")
        || text.contains("plasmid")
        || text.contains("mobiliz")
        || text.contains("virb4")
        || text.contains("vird4")
        || text.contains("repa")
    {
        return (0.0, 1.0, 0.0, FLAG_PLASMID_HALLMARK, SpecClass::Pp);
    }
    if text.contains("ribosomal")
        || text.contains("gyrase")
        || text.contains("rna polymerase")
        || text.contains("reca")
        || text.contains("ftsz")
    {
        return (1.0, 0.0, 0.0, FLAG_USCG, SpecClass::Cc);
    }
    (1.0, 0.0, 0.0, 0, SpecClass::Cc)
}

/// Ungapped BLOSUM62 X-drop extension from `(q_mid, t_mid)`.
#[inline]
fn ungapped_xdrop_blosum(q: &[u8], t: &[u8], q_mid: usize, t_mid: usize, xdrop: i32) -> i32 {
    let qlen = q.len();
    let tlen = t.len();
    if q_mid >= qlen || t_mid >= tlen {
        return 0;
    }
    let center = BLOSUM62[q[q_mid] as usize][t[t_mid] as usize] as i32;

    let mut best_r = 0i32;
    let mut cur = 0i32;
    let mut qi = q_mid + 1;
    let mut ti = t_mid + 1;
    while qi < qlen && ti < tlen {
        cur += BLOSUM62[q[qi] as usize][t[ti] as usize] as i32;
        if cur > best_r {
            best_r = cur;
        } else if best_r - cur > xdrop {
            break;
        }
        qi += 1;
        ti += 1;
    }

    let mut best_l = 0i32;
    cur = 0;
    qi = q_mid;
    ti = t_mid;
    while qi > 0 && ti > 0 {
        qi -= 1;
        ti -= 1;
        cur += BLOSUM62[q[qi] as usize][t[ti] as usize] as i32;
        if cur > best_l {
            best_l = cur;
        } else if best_l - cur > xdrop {
            break;
        }
    }

    (center + best_l + best_r).max(0)
}

/// Ungapped quarter-bit PSSM X-drop extension from `(q_mid, t_mid)`.
#[inline]
fn ungapped_xdrop_pssm(q: &[u8], pssm: &[i8], q_mid: usize, t_mid: usize, xdrop: i32) -> i32 {
    let qlen = q.len();
    let tlen = pssm.len() / 20;
    if q_mid >= qlen || t_mid >= tlen {
        return 0;
    }
    let pssm_at = |qa: u8, ti: usize| -> i32 {
        if qa < 20 {
            pssm[ti * 20 + qa as usize] as i32
        } else {
            -2
        }
    };
    let center = pssm_at(q[q_mid], t_mid);

    let mut best_r = 0i32;
    let mut cur = 0i32;
    let mut qi = q_mid + 1;
    let mut ti = t_mid + 1;
    while qi < qlen && ti < tlen {
        cur += pssm_at(q[qi], ti);
        if cur > best_r {
            best_r = cur;
        } else if best_r - cur > xdrop {
            break;
        }
        qi += 1;
        ti += 1;
    }

    let mut best_l = 0i32;
    cur = 0;
    qi = q_mid;
    ti = t_mid;
    while qi > 0 && ti > 0 {
        qi -= 1;
        ti -= 1;
        cur += pssm_at(q[qi], ti);
        if cur > best_l {
            best_l = cur;
        } else if best_l - cur > xdrop {
            break;
        }
    }

    (center + best_l + best_r).max(0)
}

/// Banded 3-state Gotoh affine-gap local alignment using BLOSUM62 around diagonal `diag = t - q`.
#[allow(clippy::too_many_arguments)]
fn banded_gotoh_blosum(
    q: &[u8],
    t: &[u8],
    diag: i32,
    band: i32,
    gap_open: i32,
    gap_extend: i32,
    h_prev: &mut Vec<i32>,
    h_curr: &mut Vec<i32>,
    e_prev: &mut Vec<i32>,
    e_curr: &mut Vec<i32>,
) -> i32 {
    let qlen = q.len();
    let tlen = t.len();
    let width = (2 * band + 1) as usize;
    let neg_inf = -1_000_000i32;
    let go_ge = gap_open + gap_extend;

    h_prev.clear();
    h_prev.resize(width, 0);
    h_curr.clear();
    h_curr.resize(width, 0);
    e_prev.clear();
    e_prev.resize(width, neg_inf);
    e_curr.clear();
    e_curr.resize(width, neg_inf);

    let mut best = 0i32;
    for qi in 0..qlen {
        let q_row = &BLOSUM62[q[qi] as usize];
        let t_center = qi as i32 + diag;
        let t_lo = t_center - band;
        let mut f_cur = neg_inf;
        for b in 0..width {
            let ti = t_lo + b as i32;
            if ti < 0 || ti >= tlen as i32 {
                h_curr[b] = 0;
                e_curr[b] = neg_inf;
                f_cur = neg_inf;
                continue;
            }
            // Diagonal predecessor (qi-1, ti-1) sits at same band index b.
            let h_diag = h_prev[b];
            // Up predecessor (qi-1, ti) sits at band index b + 1.
            let e_val = if b + 1 < width {
                (h_prev[b + 1] - go_ge).max(e_prev[b + 1] - gap_extend)
            } else {
                neg_inf
            };
            // Left predecessor (qi, ti-1) sits at b - 1 (tracked via f_cur).
            let sub = q_row[t[ti as usize] as usize] as i32;
            let h = 0.max(h_diag + sub).max(e_val).max(f_cur);
            h_curr[b] = h;
            e_curr[b] = e_val;
            if h > best {
                best = h;
            }
            f_cur = (h - go_ge).max(f_cur - gap_extend);
        }
        std::mem::swap(h_prev, h_curr);
        std::mem::swap(e_prev, e_curr);
    }
    best
}

/// Banded 3-state Gotoh affine-gap local alignment against a 20-AA quarter-bit PSSM.
#[allow(clippy::too_many_arguments)]
fn banded_gotoh_pssm(
    q: &[u8],
    pssm: &[i8],
    diag: i32,
    band: i32,
    gap_open: i32,
    gap_extend: i32,
    h_prev: &mut Vec<i32>,
    h_curr: &mut Vec<i32>,
    e_prev: &mut Vec<i32>,
    e_curr: &mut Vec<i32>,
) -> i32 {
    let qlen = q.len();
    let tlen = pssm.len() / 20;
    let width = (2 * band + 1) as usize;
    let neg_inf = -1_000_000i32;
    let go_ge = gap_open + gap_extend;

    h_prev.clear();
    h_prev.resize(width, 0);
    h_curr.clear();
    h_curr.resize(width, 0);
    e_prev.clear();
    e_prev.resize(width, neg_inf);
    e_curr.clear();
    e_curr.resize(width, neg_inf);

    let mut best = 0i32;
    for qi in 0..qlen {
        let qa = q[qi];
        let t_center = qi as i32 + diag;
        let t_lo = t_center - band;
        let mut f_cur = neg_inf;
        for b in 0..width {
            let ti = t_lo + b as i32;
            if ti < 0 || ti >= tlen as i32 {
                h_curr[b] = 0;
                e_curr[b] = neg_inf;
                f_cur = neg_inf;
                continue;
            }
            let h_diag = h_prev[b];
            let e_val = if b + 1 < width {
                (h_prev[b + 1] - go_ge).max(e_prev[b + 1] - gap_extend)
            } else {
                neg_inf
            };
            let sub = if qa < 20 {
                pssm[(ti as usize) * 20 + qa as usize] as i32
            } else {
                -2
            };
            let h = 0.max(h_diag + sub).max(e_val).max(f_cur);
            h_curr[b] = h;
            e_curr[b] = e_val;
            if h > best {
                best = h;
            }
            f_cur = (h - go_ge).max(f_cur - gap_extend);
        }
        std::mem::swap(h_prev, h_curr);
        std::mem::swap(e_prev, e_curr);
    }
    best
}

fn write_u16<W: Write>(w: &mut W, v: u16) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())
}
fn write_u32<W: Write>(w: &mut W, v: u32) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())
}
fn write_u64<W: Write>(w: &mut W, v: u64) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())
}
fn write_f32<W: Write>(w: &mut W, v: f32) -> Result<(), String> {
    w.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())
}

fn write_u32_slice<W: Write>(w: &mut W, data: &[u32]) -> Result<(), String> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, data.len() * 4)
        };
        w.write_all(bytes).map_err(|e| e.to_string())
    }
    #[cfg(not(target_endian = "little"))]
    {
        for &v in data {
            write_u32(w, v)?;
        }
        Ok(())
    }
}

fn write_u64_slice<W: Write>(w: &mut W, data: &[u64]) -> Result<(), String> {
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe {
            std::slice::from_raw_parts(data.as_ptr() as *const u8, data.len() * 8)
        };
        w.write_all(bytes).map_err(|e| e.to_string())
    }
    #[cfg(not(target_endian = "little"))]
    {
        for &v in data {
            write_u64(w, v)?;
        }
        Ok(())
    }
}

fn read_u16<R: Read>(r: &mut R) -> Result<u16, String> {
    let mut b = [0u8; 2];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(u16::from_le_bytes(b))
}
fn read_u32<R: Read>(r: &mut R) -> Result<u32, String> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(u32::from_le_bytes(b))
}
fn read_u64<R: Read>(r: &mut R) -> Result<u64, String> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(u64::from_le_bytes(b))
}
fn read_f32<R: Read>(r: &mut R) -> Result<f32, String> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok(f32::from_le_bytes(b))
}

fn read_u32_vec<R: Read>(r: &mut R, len: usize) -> Result<Vec<u32>, String> {
    let mut v = vec![0u32; len];
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, len * 4) };
        r.read_exact(bytes).map_err(|e| e.to_string())?;
    }
    #[cfg(not(target_endian = "little"))]
    {
        for slot in &mut v {
            *slot = read_u32(r)?;
        }
    }
    Ok(v)
}

fn read_u64_vec<R: Read>(r: &mut R, len: usize) -> Result<Vec<u64>, String> {
    let mut v = vec![0u64; len];
    #[cfg(target_endian = "little")]
    {
        let bytes = unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, len * 8) };
        r.read_exact(bytes).map_err(|e| e.to_string())?;
    }
    #[cfg(not(target_endian = "little"))]
    {
        for slot in &mut v {
            *slot = read_u64(r)?;
        }
    }
    Ok(v)
}
