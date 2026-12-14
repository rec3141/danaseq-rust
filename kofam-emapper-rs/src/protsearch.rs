//! Fast built-in Murphy-11 spaced-seed + BLOSUM62 banded Smith-Waterman protein searcher.
//!
//! Powers `emapper` zero-external-tool mode (`--faa` + `--db`) with O(1) CSR spaced-seed
//! lookup, diagonal deduplication, ungapped X-drop prefiltering, and banded affine-gap
//! Gotoh alignment.

use std::sync::atomic::{AtomicUsize, Ordering};

use crate::fasta::{ProteinDb, ALPH_SIZE, DEGEN_IDX};

/// Standard BLOSUM62 Karlin-Altschul statistical parameters (gap open 11, extend 1).
const KA_LAMBDA: f64 = 0.267;
const KA_K: f64 = 0.041;
const GAP_OPEN: i32 = 11;
const GAP_EXTEND: i32 = 1;
const UNGAPPED_XDROP: i32 = 20;
const UNGAPPED_MIN_SCORE: i32 = 26;
const BAND_HALF_WIDTH: i32 = 32;
const MAX_SEED_OCC: usize = 512;
const MAX_CANDIDATES_PER_QUERY: usize = 16;

/// BLOSUM62 substitution matrix in HMMER3/FASTA alphabetical amino-acid order:
/// `A C D E F G H I K L M N P Q R S T V W Y X` (21 x 21).
#[rustfmt::skip]
const BLOSUM62: [[i8; 21]; 21] = [
//  A   C   D   E   F   G   H   I   K   L   M   N   P   Q   R   S   T   V   W   Y   X
  [ 4,  0, -2, -1, -2,  0, -2, -1, -1, -1, -1, -2, -1, -1, -1,  1,  0,  0, -3, -2,  0], // A
  [ 0,  9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2, -2], // C
  [-2, -3,  6,  2, -3, -1, -1, -3, -1, -4, -3,  1, -1,  0, -2,  0, -1, -3, -4, -3, -1], // D
  [-1, -4,  2,  5, -3, -2,  0, -3,  1, -3, -2,  0, -1,  2,  0,  0, -1, -2, -3, -2, -1], // E
  [-2, -2, -3, -3,  6, -3, -1,  0, -3,  0,  0, -3, -4, -3, -3, -2, -2, -1,  1,  3, -1], // F
  [ 0, -3, -1, -2, -3,  6, -2, -4, -2, -4, -3,  0, -2, -2, -2,  0, -2, -3, -2, -3, -1], // G
  [-2, -3, -1,  0, -1, -2,  8, -3, -1, -3, -2,  1, -2,  0,  0, -1, -2, -3, -2,  2, -1], // H
  [-1, -1, -3, -3,  0, -4, -3,  4, -3,  2,  1, -3, -3, -3, -3, -2, -1,  3, -3, -1, -1], // I
  [-1, -3, -1,  1, -3, -2, -1, -3,  5, -2, -1,  0, -1,  1,  2,  0, -1, -2, -3, -2, -1], // K
  [-1, -1, -4, -3,  0, -4, -3,  2, -2,  4,  2, -3, -3, -2, -2, -2, -1,  1, -2, -1, -1], // L
  [-1, -1, -3, -2,  0, -3, -2,  1, -1,  2,  5, -2, -2,  0, -1, -1, -1,  1, -1, -1, -1], // M
  [-2, -3,  1,  0, -3,  0,  1, -3,  0, -3, -2,  6, -2,  0,  0,  1,  0, -3, -4, -2, -1], // N
  [-1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2,  7, -1, -2, -1, -1, -2, -4, -3, -2], // P
  [-1, -3,  0,  2, -3, -2,  0, -3,  1, -2,  0,  0, -1,  5,  1,  0, -1, -2, -2, -1, -1], // Q
  [-1, -3, -2,  0, -3, -2,  0, -3,  2, -2, -1,  0, -2,  1,  5, -1, -1, -3, -3, -2, -1], // R
  [ 1, -1,  0,  0, -2,  0, -1, -2,  0, -2, -1,  1, -1,  0, -1,  4,  1, -2, -3, -2,  0], // S
  [ 0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1,  0, -1, -1, -1,  1,  5,  0, -2, -2,  0], // T
  [ 0, -1, -3, -2, -1, -3, -3,  3, -2,  1,  1, -3, -2, -2, -3, -2,  0,  4, -3, -1, -1], // V
  [-3, -2, -4, -3,  1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11,  2, -2], // W
  [-2, -2, -3, -2,  3, -3,  2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1,  2,  7, -1], // Y
  [ 0, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, -1, -1,  0,  0, -1, -2, -1, -1], // X
];

/// Murphy-11 reduced alphabet classes indexed by `0..=20` (`A..Y`, `X`).
/// Classes `0..10` are valid; `10` marks degenerate/invalid residues.
const MURPHY11: [u8; ALPH_SIZE + 1] = [
    3,  // A -> {A}
    6,  // C -> {C}
    1,  // D -> {E,D,N,Q}
    1,  // E -> {E,D,N,Q}
    8,  // F -> {F,Y,W}
    4,  // G -> {G}
    9,  // H -> {H}
    7,  // I -> {I,L,V,M}
    0,  // K -> {K,R}
    7,  // L -> {I,L,V,M}
    7,  // M -> {I,L,V,M}
    1,  // N -> {E,D,N,Q}
    5,  // P -> {P}
    1,  // Q -> {E,D,N,Q}
    0,  // R -> {K,R}
    2,  // S -> {S,T}
    2,  // T -> {S,T}
    7,  // V -> {I,L,V,M}
    8,  // W -> {F,Y,W}
    8,  // Y -> {F,Y,W}
    10, // X -> invalid
];

/// Three complementary weight-8 spaced-seed shapes (span 11-12).
const SEED_SHAPES: [([u8; 8], usize); 3] = [
    ([0, 1, 2, 4, 6, 7, 9, 10], 11),  // 11101011011
    ([0, 1, 3, 4, 6, 8, 9, 10], 11),  // 11011010111
    ([0, 1, 2, 5, 6, 8, 10, 11], 12), // 111001101011
];

/// Prefix bucket bit count for CSR lookup (`2^16 = 65536` buckets).
const PREFIX_BITS: u32 = 16;
const NUM_BUCKETS: usize = 1 << PREFIX_BITS;

/// One aligned query-subject hit produced by `search_proteins`.
#[derive(Debug, Clone)]
pub struct ProtHit {
    pub query_idx: usize,
    pub subject_idx: usize,
    pub pident: f64,
    pub aln_len: usize,
    pub qcov: f64,
    pub scov: f64,
    pub evalue: f64,
    pub bitscore: f64,
}

/// Configuration for the built-in protein searcher.
#[derive(Debug, Clone)]
pub struct ProtSearchConfig {
    pub max_evalue: f64,
    pub min_pident: f64,
    pub min_qcov: f64,
    pub min_score: f64,
    pub threads: usize,
}

impl Default for ProtSearchConfig {
    fn default() -> Self {
        Self {
            max_evalue: 1e-3,
            min_pident: 0.0,
            min_qcov: 0.0,
            min_score: 0.0,
            threads: 2,
        }
    }
}

/// Compact seed occurrence pointing into `ProteinDb`.
#[derive(Debug, Clone, Copy)]
struct SeedEntry {
    key: u32,
    subj_idx: u32,
    subj_pos: u32,
}

/// Prefix-bucketed sorted CSR table for one spaced-seed shape.
struct ShapeIndex {
    offsets: Vec<u32>,
    entries: Vec<SeedEntry>,
}

impl ShapeIndex {
    fn build(db: &ProteinDb, offsets_pat: &[u8; 8], span: usize) -> Self {
        let mut counts = vec![0u32; NUM_BUCKETS];
        let mut reduced = Vec::new();

        for s_idx in 0..db.len() {
            let seq = db.seq(s_idx);
            if seq.len() < span {
                continue;
            }
            reduce_into(seq, &mut reduced);
            for pos in 0..=(seq.len() - span) {
                if let Some(key) = extract_seed(&reduced, pos, offsets_pat) {
                    let bucket = (mix_u32(key) >> (32 - PREFIX_BITS)) as usize;
                    counts[bucket] += 1;
                }
            }
        }

        let mut offsets = vec![0u32; NUM_BUCKETS + 1];
        let mut total = 0u32;
        for b in 0..NUM_BUCKETS {
            offsets[b] = total;
            total += counts[b];
        }
        offsets[NUM_BUCKETS] = total;

        let mut entries = vec![
            SeedEntry {
                key: 0,
                subj_idx: 0,
                subj_pos: 0,
            };
            total as usize
        ];
        let mut write_pos = offsets[..NUM_BUCKETS].to_vec();

        for s_idx in 0..db.len() {
            let seq = db.seq(s_idx);
            if seq.len() < span {
                continue;
            }
            reduce_into(seq, &mut reduced);
            for pos in 0..=(seq.len() - span) {
                if let Some(key) = extract_seed(&reduced, pos, offsets_pat) {
                    let bucket = (mix_u32(key) >> (32 - PREFIX_BITS)) as usize;
                    let idx = write_pos[bucket] as usize;
                    entries[idx] = SeedEntry {
                        key,
                        subj_idx: s_idx as u32,
                        subj_pos: pos as u32,
                    };
                    write_pos[bucket] += 1;
                }
            }
        }

        for b in 0..NUM_BUCKETS {
            let lo = offsets[b] as usize;
            let hi = offsets[b + 1] as usize;
            if hi - lo > 1 {
                entries[lo..hi].sort_unstable_by_key(|e| (e.key, e.subj_idx, e.subj_pos));
            }
        }

        Self { offsets, entries }
    }

    #[inline]
    fn lookup(&self, key: u32) -> &[SeedEntry] {
        let bucket = (mix_u32(key) >> (32 - PREFIX_BITS)) as usize;
        let lo = self.offsets[bucket] as usize;
        let hi = self.offsets[bucket + 1] as usize;
        if lo == hi {
            return &[];
        }
        let slice = &self.entries[lo..hi];
        let start = slice.partition_point(|e| e.key < key);
        if start >= slice.len() || slice[start].key != key {
            return &[];
        }
        let mut end = start + 1;
        while end < slice.len() && slice[end].key == key {
            end += 1;
        }
        &slice[start..end]
    }
}

#[inline(always)]
fn mix_u32(mut x: u32) -> u32 {
    x ^= x >> 16;
    x = x.wrapping_mul(0x7feb_352d);
    x ^= x >> 15;
    x = x.wrapping_mul(0x846c_a68b);
    x ^= x >> 16;
    x
}

#[inline]
fn reduce_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &b in seq {
        let idx = (b as usize).min(DEGEN_IDX as usize);
        out.push(MURPHY11[idx]);
    }
}

/// Extracts exact base-10 seed key `< 10^8` for a weight-8 spaced seed.
#[inline(always)]
fn extract_seed(reduced: &[u8], pos: usize, off: &[u8; 8]) -> Option<u32> {
    let c0 = reduced[pos + off[0] as usize];
    let c1 = reduced[pos + off[1] as usize];
    let c2 = reduced[pos + off[2] as usize];
    let c3 = reduced[pos + off[3] as usize];
    let c4 = reduced[pos + off[4] as usize];
    let c5 = reduced[pos + off[5] as usize];
    let c6 = reduced[pos + off[6] as usize];
    let c7 = reduced[pos + off[7] as usize];
    if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) >= 10 {
        return None;
    }
    let key = (((((((c0 as u32) * 10 + c1 as u32) * 10 + c2 as u32) * 10 + c3 as u32) * 10
        + c4 as u32)
        * 10
        + c5 as u32)
        * 10
        + c6 as u32)
        * 10
        + c7 as u32;
    Some(key)
}

#[inline(always)]
fn sub_score(a: u8, b: u8) -> i32 {
    BLOSUM62[(a as usize).min(20)][(b as usize).min(20)] as i32
}

/// Fast ungapped BLOSUM62 X-drop extension around `(qpos, spos)`.
#[inline]
fn ungapped_extend(q: &[u8], s: &[u8], qpos: usize, spos: usize) -> i32 {
    let mut best_right = 0i32;
    let mut cur = 0i32;
    let mut qi = qpos;
    let mut si = spos;
    while qi < q.len() && si < s.len() {
        cur += sub_score(q[qi], s[si]);
        if cur > best_right {
            best_right = cur;
        } else if best_right - cur > UNGAPPED_XDROP {
            break;
        }
        qi += 1;
        si += 1;
    }

    let mut best_left = 0i32;
    cur = 0;
    let mut ql = qpos;
    let mut sl = spos;
    while ql > 0 && sl > 0 {
        ql -= 1;
        sl -= 1;
        cur += sub_score(q[ql], s[sl]);
        if cur > best_left {
            best_left = cur;
        } else if best_left - cur > UNGAPPED_XDROP {
            break;
        }
    }
    best_right + best_left
}

/// Reusable DP buffers for banded Gotoh affine-gap local alignment.
struct SwScratch {
    h_prev: Vec<i32>,
    e_prev: Vec<i32>,
    h_cur: Vec<i32>,
    e_cur: Vec<i32>,
    trace: Vec<u8>,
}

impl SwScratch {
    fn new() -> Self {
        Self {
            h_prev: Vec::new(),
            e_prev: Vec::new(),
            h_cur: Vec::new(),
            e_cur: Vec::new(),
            trace: Vec::new(),
        }
    }
}

struct SwResult {
    raw_score: i32,
    aln_len: usize,
    identities: usize,
    q_span: usize,
    s_span: usize,
}

/// Banded Gotoh affine-gap Smith-Waterman centered on diagonal `diag = s_pos - q_pos`.
fn banded_sw(q: &[u8], s: &[u8], diag: i32, scratch: &mut SwScratch) -> SwResult {
    let qlen = q.len();
    let slen = s.len();
    let band_w = (2 * BAND_HALF_WIDTH + 1) as usize;

    scratch.h_prev.clear();
    scratch.h_prev.resize(band_w + 2, 0);
    scratch.e_prev.clear();
    scratch.e_prev.resize(band_w + 2, -1_000_000);
    scratch.h_cur.clear();
    scratch.h_cur.resize(band_w + 2, 0);
    scratch.e_cur.clear();
    scratch.e_cur.resize(band_w + 2, -1_000_000);

    // 2 bits per cell packed into u8: 0 = stop, 1 = diag, 2 = up (gap in s), 3 = left (gap in q).
    let total_cells = (qlen + 1) * band_w;
    scratch.trace.clear();
    scratch.trace.resize(total_cells, 0);

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        let center_j = (i as i32) + diag;
        let j_lo = (center_j - BAND_HALF_WIDTH).max(1);
        let j_hi = (center_j + BAND_HALF_WIDTH).min(slen as i32);

        scratch.h_cur.fill(0);
        scratch.e_cur.fill(-1_000_000);

        if j_lo <= j_hi {
            let qa = q[i - 1];
            let mut f_val = -1_000_000i32;
            let prev_center = ((i - 1) as i32) + diag;

            for j in j_lo..=j_hi {
                let col = (j - (center_j - BAND_HALF_WIDTH)) as usize;
                let prev_diag_col = (j - 1) - (prev_center - BAND_HALF_WIDTH);
                let prev_up_col = j - (prev_center - BAND_HALF_WIDTH);

                let h_diag = if prev_diag_col >= 0 && (prev_diag_col as usize) < band_w {
                    scratch.h_prev[prev_diag_col as usize]
                } else {
                    0
                };
                let (h_up, e_up) = if prev_up_col >= 0 && (prev_up_col as usize) < band_w {
                    (
                        scratch.h_prev[prev_up_col as usize],
                        scratch.e_prev[prev_up_col as usize],
                    )
                } else {
                    (0, -1_000_000)
                };

                let e_val = (h_up - GAP_OPEN - GAP_EXTEND).max(e_up - GAP_EXTEND);
                let h_left = if col > 0 { scratch.h_cur[col - 1] } else { 0 };
                f_val = (h_left - GAP_OPEN - GAP_EXTEND).max(f_val - GAP_EXTEND);

                let m_val = h_diag + sub_score(qa, s[(j - 1) as usize]);

                let mut h = 0i32;
                let mut dir = 0u8;
                if m_val > h {
                    h = m_val;
                    dir = 1;
                }
                if e_val > h {
                    h = e_val;
                    dir = 2;
                }
                if f_val > h {
                    h = f_val;
                    dir = 3;
                }

                scratch.h_cur[col] = h;
                scratch.e_cur[col] = e_val;
                scratch.trace[i * band_w + col] = dir;

                if h > best_score {
                    best_score = h;
                    best_i = i;
                    best_j = j as usize;
                }
            }
        }
        std::mem::swap(&mut scratch.h_prev, &mut scratch.h_cur);
        std::mem::swap(&mut scratch.e_prev, &mut scratch.e_cur);
    }

    if best_score <= 0 {
        return SwResult {
            raw_score: 0,
            aln_len: 0,
            identities: 0,
            q_span: 0,
            s_span: 0,
        };
    }

    // Traceback to compute exact alignment length, identities, and query/subject span.
    let mut ci = best_i;
    let mut cj = best_j;
    let mut aln_len = 0usize;
    let mut identities = 0usize;
    let mut q_start = best_i;
    let mut s_start = best_j;

    while ci > 0 && cj > 0 {
        let center_j = (ci as i32) + diag;
        let col_i = (cj as i32) - (center_j - BAND_HALF_WIDTH);
        if col_i < 0 || (col_i as usize) >= band_w {
            break;
        }
        let dir = scratch.trace[ci * band_w + col_i as usize];
        match dir {
            1 => {
                if q[ci - 1] == s[cj - 1] && q[ci - 1] < 20 {
                    identities += 1;
                }
                aln_len += 1;
                q_start = ci;
                s_start = cj;
                ci -= 1;
                cj -= 1;
            }
            2 => {
                aln_len += 1;
                q_start = ci;
                ci -= 1;
            }
            3 => {
                aln_len += 1;
                s_start = cj;
                cj -= 1;
            }
            _ => break,
        }
    }

    SwResult {
        raw_score: best_score,
        aln_len,
        identities,
        q_span: best_i.saturating_sub(q_start) + 1,
        s_span: best_j.saturating_sub(s_start) + 1,
    }
}

#[inline]
fn raw_to_bitscore(raw: i32) -> f64 {
    (KA_LAMBDA * (raw as f64) - KA_K.ln()) / std::f64::consts::LN_2
}

#[inline]
fn calc_evalue(bitscore: f64, qlen: usize, db_residues: usize) -> f64 {
    let eff_db = (db_residues.max(1000)) as f64;
    let m = (qlen.max(1)) as f64;
    let e = m * eff_db * (-bitscore * std::f64::consts::LN_2).exp();
    if e.is_finite() {
        e
    } else {
        0.0
    }
}

/// Runs multi-threaded spaced-seed + banded SW search returning the single best hit per query.
pub fn search_best_hits(
    queries: &ProteinDb,
    subjects: &ProteinDb,
    cfg: &ProtSearchConfig,
) -> Vec<ProtHit> {
    if queries.is_empty() || subjects.is_empty() {
        return Vec::new();
    }

    let indices: Vec<ShapeIndex> = SEED_SHAPES
        .iter()
        .map(|(pat, span)| ShapeIndex::build(subjects, pat, *span))
        .collect();

    let n_queries = queries.len();
    let db_residues = subjects.total_residues().max(1);
    let n_threads = cfg.threads.max(1).min(n_queries.max(1));
    let next_q = AtomicUsize::new(0);
    let batch_size = 64usize;

    let per_thread: Vec<Vec<ProtHit>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_q;
            let idx_ref = &indices;
            handles.push(scope.spawn(move || {
                let mut local_hits = Vec::new();
                let mut reduced = Vec::new();
                let mut scratch = SwScratch::new();
                // Per-query candidate map: (subj_idx -> (best_ungapped_score, best_diag)).
                let mut cand_map: Vec<(u32, i32, i32)> = Vec::new();
                let mut diag_seen: Vec<(u32, i32)> = Vec::new();

                loop {
                    let q_start = next_ref.fetch_add(batch_size, Ordering::Relaxed);
                    if q_start >= n_queries {
                        break;
                    }
                    let q_end = (q_start + batch_size).min(n_queries);

                    for q_idx in q_start..q_end {
                        let qseq = queries.seq(q_idx);
                        if qseq.len() < 12 {
                            continue;
                        }
                        reduce_into(qseq, &mut reduced);
                        cand_map.clear();
                        diag_seen.clear();

                        for (shape_i, (pat, span)) in SEED_SHAPES.iter().enumerate() {
                            if qseq.len() < *span {
                                continue;
                            }
                            let index = &idx_ref[shape_i];
                            for qpos in 0..=(qseq.len() - *span) {
                                let Some(key) = extract_seed(&reduced, qpos, pat) else {
                                    continue;
                                };
                                let postings = index.lookup(key);
                                if postings.is_empty() || postings.len() > MAX_SEED_OCC {
                                    continue;
                                }
                                for p in postings {
                                    let diag = (p.subj_pos as i32) - (qpos as i32);
                                    if diag_seen.contains(&(p.subj_idx, diag)) {
                                        continue;
                                    }
                                    if diag_seen.len() < 512 {
                                        diag_seen.push((p.subj_idx, diag));
                                    }
                                    let sseq = subjects.seq(p.subj_idx as usize);
                                    let uscore =
                                        ungapped_extend(qseq, sseq, qpos, p.subj_pos as usize);
                                    if uscore < UNGAPPED_MIN_SCORE {
                                        continue;
                                    }
                                    if let Some(entry) =
                                        cand_map.iter_mut().find(|c| c.0 == p.subj_idx)
                                    {
                                        if uscore > entry.1 {
                                            entry.1 = uscore;
                                            entry.2 = diag;
                                        }
                                    } else {
                                        cand_map.push((p.subj_idx, uscore, diag));
                                    }
                                }
                            }
                        }

                        if cand_map.is_empty() {
                            continue;
                        }
                        cand_map.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                        cand_map.truncate(MAX_CANDIDATES_PER_QUERY);

                        let mut best_hit: Option<ProtHit> = None;
                        for &(s_idx, _uscore, diag) in &cand_map {
                            let sseq = subjects.seq(s_idx as usize);
                            let sw = banded_sw(qseq, sseq, diag, &mut scratch);
                            if sw.raw_score <= 0 || sw.aln_len == 0 {
                                continue;
                            }
                            let bits = raw_to_bitscore(sw.raw_score);
                            let ev = calc_evalue(bits, qseq.len(), db_residues);
                            let pident = 100.0 * (sw.identities as f64) / (sw.aln_len as f64);
                            let qcov = 100.0 * (sw.q_span as f64) / (qseq.len() as f64);
                            let scov = 100.0 * (sw.s_span as f64) / (sseq.len() as f64);

                            if ev > cfg.max_evalue
                                || pident < cfg.min_pident
                                || qcov < cfg.min_qcov
                                || bits < cfg.min_score
                            {
                                continue;
                            }

                            let cand = ProtHit {
                                query_idx: q_idx,
                                subject_idx: s_idx as usize,
                                pident,
                                aln_len: sw.aln_len,
                                qcov,
                                scov,
                                evalue: ev,
                                bitscore: bits,
                            };

                            let replace = match &best_hit {
                                None => true,
                                Some(cur) => {
                                    cand.bitscore > cur.bitscore
                                        || (cand.bitscore == cur.bitscore
                                            && (cand.evalue < cur.evalue
                                                || (cand.evalue == cur.evalue
                                                    && (cand.pident > cur.pident
                                                        || (cand.pident == cur.pident
                                                            && subjects.id(cand.subject_idx)
                                                                < subjects.id(cur.subject_idx))))))
                                }
                            };
                            if replace {
                                best_hit = Some(cand);
                            }
                        }

                        if let Some(hit) = best_hit {
                            local_hits.push(hit);
                        }
                    }
                }
                local_hits
            }));
        }

        let mut all = Vec::with_capacity(n_threads);
        for h in handles {
            all.push(h.join().expect("protsearch worker thread panicked"));
        }
        all
    });

    let mut combined: Vec<ProtHit> = per_thread.into_iter().flatten().collect();
    combined.sort_by_key(|h| h.query_idx);
    combined
}
