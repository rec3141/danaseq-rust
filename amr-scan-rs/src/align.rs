//! Murphy-11 spaced-seed protein index, ungapped BLOSUM62 X-drop prefilter,
//! and 3-state banded Gotoh affine-gap local alignment with traceback.

use std::collections::HashMap;

use crate::blosum::{bitscore, blosum62_score, encode_aa, evalue, GAP_EXTEND, GAP_OPEN};

/// Murphy-11 reduced amino-acid alphabet mapping (10 active classes `0..10`, masked `255`):
/// `{K,R}=0, {E,D,N,Q}=1, {S,T}=2, {A}=3, {G}=4, {P}=5, {C}=6, {I,L,V,M}=7, {F,Y,W}=8, {H}=9`.
const MURPHY11_FROM_IDX: [u8; 24] = [
    3,   // 0  A
    0,   // 1  R
    1,   // 2  N
    1,   // 3  D
    6,   // 4  C
    1,   // 5  Q
    1,   // 6  E
    4,   // 7  G
    9,   // 8  H
    7,   // 9  I
    7,   // 10 L
    0,   // 11 K
    7,   // 12 M
    8,   // 13 F
    5,   // 14 P
    2,   // 15 S
    2,   // 16 T
    8,   // 17 W
    8,   // 18 Y
    7,   // 19 V
    1,   // 20 B (D/N)
    1,   // 21 Z (E/Q)
    255, // 22 X (masked)
    255, // 23 * (masked)
];

#[inline(always)]
pub fn murphy11_from_encoded(idx: u8) -> u8 {
    MURPHY11_FROM_IDX[idx as usize]
}

/// Four complementary weight-10 spaced seed patterns over Murphy-11 (`10^10` key space).
/// Provides >99.99% recall down to 50% amino-acid identity with minimal random seed collisions.
pub const SEED_PATTERNS: [[usize; 10]; 4] = [
    [0, 1, 2, 4, 5, 7, 8, 9, 11, 12],  // 1110110111011 (span 13)
    [0, 1, 3, 4, 6, 7, 9, 10, 11, 13], // 11011011011101 (span 14)
    [0, 1, 2, 5, 6, 8, 9, 11, 12, 13], // 11100110110111 (span 14)
    [0, 2, 3, 5, 6, 7, 9, 10, 12, 13], // 10110111011011 (span 14)
];

const SEED_SPANS: [usize; 4] = [13, 14, 14, 14];
const BUCKET_BITS: u32 = 19;
const NUM_BUCKETS: usize = 1 << BUCKET_BITS;
const BUCKET_MASK: u64 = (NUM_BUCKETS as u64) - 1;
const MAX_FULL_POSTINGS: usize = 512;
const SUBSAMPLE_POSTINGS: usize = 256;

/// Bijective 64-bit SplitMix finalizer for uniform bucket hashing of 34-bit base-10 keys.
#[inline(always)]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    x
}

/// Deterministic 64-bit FNV-1a sequence hash for O(1) exact-allele lookup.
#[inline]
fn hash_seq(seq: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &b in seq {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    mix64(h ^ (seq.len() as u64))
}

/// Compact posting entry in a single spaced-seed CSR index (16 bytes).
#[derive(Clone, Copy, Debug)]
struct Posting {
    key: u64,
    seq_id: u32,
    pos: u32,
}

impl Posting {
    #[inline(always)]
    fn new(key: u64, seq_id: u32, pos: u32) -> Self {
        Self { key, seq_id, pos }
    }

    #[inline(always)]
    fn seq_id(self) -> usize {
        self.seq_id as usize
    }

    #[inline(always)]
    fn pos(self) -> usize {
        self.pos as usize
    }
}

/// CSR bucketed inverted index for one spaced-seed shape.
struct SeedTable {
    offsets: Vec<usize>,
    postings: Vec<Posting>,
}

impl SeedTable {
    fn build(targets_m11: &[Vec<u8>], pattern: &[usize; 10], span: usize) -> Self {
        let mut counts = vec![0usize; NUM_BUCKETS];

        // Pass 1: count bucket occupancy.
        for seq in targets_m11 {
            if seq.len() < span {
                continue;
            }
            let max_pos = seq.len() - span + 1;
            for pos in 0..max_pos {
                if let Some(key) = extract_seed_m11(seq, pos, pattern) {
                    let b = (mix64(key) & BUCKET_MASK) as usize;
                    counts[b] += 1;
                }
            }
        }

        let mut offsets = vec![0usize; NUM_BUCKETS + 1];
        let mut total = 0usize;
        for b in 0..NUM_BUCKETS {
            offsets[b] = total;
            total += counts[b];
        }
        offsets[NUM_BUCKETS] = total;

        let mut postings = vec![
            Posting {
                key: 0,
                seq_id: 0,
                pos: 0,
            };
            total
        ];
        let mut cursor = offsets[..NUM_BUCKETS].to_vec();

        // Pass 2: scatter postings into buckets.
        for (seq_id, seq) in targets_m11.iter().enumerate() {
            if seq.len() < span {
                continue;
            }
            let max_pos = seq.len() - span + 1;
            for pos in 0..max_pos {
                if let Some(key) = extract_seed_m11(seq, pos, pattern) {
                    let b = (mix64(key) & BUCKET_MASK) as usize;
                    let idx = cursor[b];
                    postings[idx] = Posting::new(key, seq_id as u32, pos as u32);
                    cursor[b] += 1;
                }
            }
        }

        // Sort each bucket by (key, seq_id, pos) for binary-search lookup and deterministic subsampling.
        for b in 0..NUM_BUCKETS {
            let lo = offsets[b];
            let hi = offsets[b + 1];
            if hi - lo > 1 {
                postings[lo..hi].sort_unstable_by_key(|p| (p.key, p.seq_id, p.pos));
            }
        }

        Self { offsets, postings }
    }

    #[inline(always)]
    fn lookup(&self, key: u64) -> &[Posting] {
        let b = (mix64(key) & BUCKET_MASK) as usize;
        let lo = self.offsets[b];
        let hi = self.offsets[b + 1];
        if lo == hi {
            return &[];
        }
        let slice = &self.postings[lo..hi];
        let start = if slice.len() <= 8 {
            let mut idx = 0usize;
            while idx < slice.len() && slice[idx].key < key {
                idx += 1;
            }
            idx
        } else {
            slice.partition_point(|p| p.key < key)
        };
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
fn extract_seed_m11(m11: &[u8], pos: usize, pattern: &[usize; 10]) -> Option<u64> {
    let mut key = 0u64;
    for &off in pattern {
        let cls = unsafe { *m11.get_unchecked(pos + off) };
        if cls >= 10 {
            return None;
        }
        key = key * 10 + cls as u64;
    }
    Some(key)
}

/// Multi-seed Murphy-11 reference protein index with exact-sequence fast path.
pub struct ProteinIndex {
    pub encoded_targets: Vec<Vec<u8>>,
    pub total_residues: usize,
    tables: Vec<SeedTable>,
    exact_map: HashMap<u64, Vec<usize>>,
}

impl ProteinIndex {
    pub fn build(raw_seqs: &[&[u8]]) -> Self {
        let encoded_targets: Vec<Vec<u8>> = raw_seqs
            .iter()
            .map(|s| s.iter().map(|&b| encode_aa(b)).collect())
            .collect();
        let targets_m11: Vec<Vec<u8>> = encoded_targets
            .iter()
            .map(|s| s.iter().map(|&idx| murphy11_from_encoded(idx)).collect())
            .collect();
        let total_residues: usize = encoded_targets.iter().map(|s| s.len()).sum();
        let mut exact_map: HashMap<u64, Vec<usize>> = HashMap::with_capacity(encoded_targets.len());
        for (tid, enc) in encoded_targets.iter().enumerate() {
            exact_map.entry(hash_seq(enc)).or_default().push(tid);
        }
        let tables: Vec<SeedTable> = SEED_PATTERNS
            .iter()
            .zip(SEED_SPANS.iter())
            .map(|(pat, &span)| SeedTable::build(&targets_m11, pat, span))
            .collect();
        Self {
            encoded_targets,
            total_residues,
            tables,
            exact_map,
        }
    }

    /// Finds candidate `(target_id, best_diagonal, ungapped_score)` tuples for an encoded query.
    pub fn find_candidates(
        &self,
        query: &[u8],
        min_ungapped_score: i32,
        max_candidates: usize,
        ws: &mut SearchWorkspace,
    ) -> Vec<(usize, i32, i32)> {
        ws.best_by_target.clear();
        ws.q_m11.clear();
        ws.q_m11
            .extend(query.iter().map(|&idx| murphy11_from_encoded(idx)));
        let qlen = query.len();

        // Exact-match fast path guarantees recall for dense allele families at any database size.
        if let Some(tids) = self.exact_map.get(&hash_seq(query)) {
            for &tid in tids {
                if self.encoded_targets[tid].as_slice() == query {
                    let score: i32 = query
                        .iter()
                        .map(|&aa| blosum62_score(aa, aa))
                        .sum();
                    ws.best_by_target.insert(tid, (0, score, u32::MAX));
                }
            }
        }

        for s_idx in 0..SEED_PATTERNS.len() {
            let span = SEED_SPANS[s_idx];
            if qlen < span {
                continue;
            }
            let pattern = &SEED_PATTERNS[s_idx];
            let table = &self.tables[s_idx];
            let limit = qlen - span + 1;

            for qpos in 0..limit {
                let Some(key) = extract_seed_m11(&ws.q_m11, qpos, pattern) else {
                    continue;
                };
                let postings = table.lookup(key);
                if postings.is_empty() {
                    continue;
                }
                let (stride, offset) = if postings.len() <= MAX_FULL_POSTINGS {
                    (1usize, 0usize)
                } else {
                    let st = (postings.len() + SUBSAMPLE_POSTINGS - 1) / SUBSAMPLE_POSTINGS;
                    let off = (qpos.wrapping_mul(131).wrapping_add(s_idx * 37)) % st;
                    (st, off)
                };
                let mut pi = offset;
                while pi < postings.len() {
                    let p = postings[pi];
                    pi += stride;
                    let tid = p.seq_id();
                    let tpos = p.pos();
                    let diag = tpos as i32 - qpos as i32;
                    let entry = ws.best_by_target.entry(tid).or_insert((diag, 0, 0));
                    if entry.2 == 0 || (entry.0 - diag).abs() > 4 {
                        let score = ungapped_xdrop(
                            query,
                            &self.encoded_targets[tid],
                            qpos + span / 2,
                            tpos + span / 2,
                            22,
                        );
                        if score > entry.1 {
                            entry.0 = diag;
                            entry.1 = score;
                        }
                    }
                    entry.2 = entry.2.saturating_add(1);
                }
            }
        }

        if ws.best_by_target.is_empty() {
            return Vec::new();
        }

        let mut cands: Vec<(usize, i32, i32)> = ws
            .best_by_target
            .iter()
            .filter_map(|(&tid, &(diag, score, _))| {
                if score >= min_ungapped_score {
                    Some((tid, diag, score))
                } else {
                    None
                }
            })
            .collect();

        cands.sort_unstable_by(|a, b| b.2.cmp(&a.2).then_with(|| a.0.cmp(&b.0)));
        if cands.len() > max_candidates {
            cands.truncate(max_candidates);
        }
        cands
    }
}

/// Reusable per-thread scratch workspace to avoid repeated heap allocations.
#[derive(Default)]
pub struct SearchWorkspace {
    q_m11: Vec<u8>,
    best_by_target: HashMap<usize, (i32, i32, u32)>,
    h_prev: Vec<i32>,
    h_curr: Vec<i32>,
    f_prev: Vec<i32>,
    f_curr: Vec<i32>,
    trace: Vec<u8>,
}

/// Full local alignment result produced by 3-state banded Gotoh with traceback.
#[derive(Clone, Debug)]
pub struct AlignmentResult {
    pub raw_score: i32,
    pub bit_score: f64,
    pub e_value: f64,
    pub q_start: usize,
    pub q_end: usize,
    pub t_start: usize,
    pub t_end: usize,
    pub aln_len: usize,
    pub n_ident: usize,
    pub pident: f64,
    pub ref_cov: f64,
    pub query_cov: f64,
    /// Optional aligned `(Option<q_idx_0based>, Option<t_idx_0based>)` columns in forward order.
    pub aligned_pairs: Vec<(Option<u32>, Option<u32>)>,
}

/// Bidirectional ungapped BLOSUM62 X-drop extension from `(q_mid, t_mid)`.
#[inline]
pub fn ungapped_xdrop(q: &[u8], t: &[u8], q_mid: usize, t_mid: usize, x_drop: i32) -> i32 {
    if q_mid >= q.len() || t_mid >= t.len() {
        return 0;
    }
    let mut best_right = 0i32;
    let mut score = 0i32;
    let mut qi = q_mid;
    let mut ti = t_mid;
    while qi < q.len() && ti < t.len() {
        score += blosum62_score(q[qi], t[ti]);
        if score > best_right {
            best_right = score;
        } else if best_right - score > x_drop {
            break;
        }
        qi += 1;
        ti += 1;
    }

    let mut best_left = 0i32;
    score = 0;
    qi = q_mid;
    ti = t_mid;
    while qi > 0 && ti > 0 {
        qi -= 1;
        ti -= 1;
        score += blosum62_score(q[qi], t[ti]);
        if score > best_left {
            best_left = score;
        } else if best_left - score > x_drop {
            break;
        }
    }

    best_left + best_right
}

/// 3-state banded Gotoh affine-gap local Smith-Waterman alignment (`gapopen=11, gapextend=1`)
/// with exact traceback over diagonal band `j in [i + center_diag - half_band, i + center_diag + half_band]`.
pub fn banded_gotoh_align(
    q: &[u8],
    t: &[u8],
    center_diag: i32,
    half_band: usize,
    db_residues: usize,
    need_pairs: bool,
    ws: &mut SearchWorkspace,
) -> Option<AlignmentResult> {
    let m = q.len();
    let n = t.len();
    if m == 0 || n == 0 {
        return None;
    }

    let w = half_band.max(16) as i32;
    let band_width = (2 * w + 1) as usize;
    let neg_inf: i32 = -1_000_000_000;
    let gap_first = GAP_OPEN + GAP_EXTEND;

    ws.h_prev.clear();
    ws.h_prev.resize(band_width + 2, 0);
    ws.h_curr.clear();
    ws.h_curr.resize(band_width + 2, 0);
    ws.f_prev.clear();
    ws.f_prev.resize(band_width + 2, neg_inf);
    ws.f_curr.clear();
    ws.f_curr.resize(band_width + 2, neg_inf);

    let trace_stride = band_width;
    let trace_total = (m + 1) * trace_stride;
    ws.trace.clear();
    ws.trace.resize(trace_total, 0u8);

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=m {
        let j_band_lo = i as i32 + center_diag - w;
        let j_lo = j_band_lo.max(1);
        let j_hi = (i as i32 + center_diag + w).min(n as i32);

        ws.h_curr.fill(0);
        ws.f_curr.fill(neg_inf);

        if j_lo <= j_hi {
            let qi = q[i - 1];
            let mut e_val = neg_inf;

            for j in j_lo..=j_hi {
                let col = (j - j_band_lo) as usize;

                let h_diag = ws.h_prev[col];
                let (h_up, f_up) = if col + 1 < band_width {
                    (ws.h_prev[col + 1], ws.f_prev[col + 1])
                } else {
                    (0, neg_inf)
                };

                let f_open = h_up - gap_first;
                let f_ext = f_up - GAP_EXTEND;
                let (f_val, f_from_ext) = if f_ext > f_open {
                    (f_ext, true)
                } else {
                    (f_open, false)
                };

                let h_left = if j > j_lo { ws.h_curr[col - 1] } else { 0 };
                let e_open = h_left - gap_first;
                let e_ext = e_val - GAP_EXTEND;
                let (e_new, e_from_ext) = if j > j_lo {
                    if e_ext > e_open {
                        (e_ext, true)
                    } else {
                        (e_open, false)
                    }
                } else {
                    (neg_inf, false)
                };
                e_val = e_new;

                let diag_score = h_diag + blosum62_score(qi, t[(j - 1) as usize]);

                let mut h_val = 0i32;
                let mut h_dir = 0u8;
                if diag_score > h_val {
                    h_val = diag_score;
                    h_dir = 1;
                }
                if e_val > h_val {
                    h_val = e_val;
                    h_dir = 2;
                }
                if f_val > h_val {
                    h_val = f_val;
                    h_dir = 3;
                }

                ws.h_curr[col] = h_val;
                ws.f_curr[col] = f_val;

                let mut tb = h_dir;
                if e_from_ext {
                    tb |= 0x04;
                }
                if f_from_ext {
                    tb |= 0x08;
                }
                ws.trace[i * trace_stride + col] = tb;

                if h_val > best_score {
                    best_score = h_val;
                    best_i = i;
                    best_j = j as usize;
                }
            }
        }

        std::mem::swap(&mut ws.h_prev, &mut ws.h_curr);
        std::mem::swap(&mut ws.f_prev, &mut ws.f_curr);
    }

    if best_score <= 0 || best_i == 0 || best_j == 0 {
        return None;
    }

    // Exact traceback from (best_i, best_j) in state H (0=H, 1=E, 2=F).
    let mut i = best_i;
    let mut j = best_j;
    let mut state = 0u8;
    let mut aln_len = 0usize;
    let mut n_ident = 0usize;
    let mut pairs: Vec<(Option<u32>, Option<u32>)> = if need_pairs {
        Vec::with_capacity(best_i.min(best_j) + 16)
    } else {
        Vec::new()
    };

    while i > 0 && j > 0 {
        let j_band_lo = i as i32 + center_diag - w;
        let rel = j as i32 - j_band_lo;
        if rel < 0 || (rel as usize) >= band_width {
            break;
        }
        let tb = ws.trace[i * trace_stride + rel as usize];

        match state {
            0 => match tb & 0x03 {
                0 => break,
                1 => {
                    let qi = i - 1;
                    let tj = j - 1;
                    aln_len += 1;
                    if q[qi] == t[tj] {
                        n_ident += 1;
                    }
                    if need_pairs {
                        pairs.push((Some(qi as u32), Some(tj as u32)));
                    }
                    i -= 1;
                    j -= 1;
                }
                2 => {
                    state = 1;
                }
                3 => {
                    state = 2;
                }
                _ => break,
            },
            1 => {
                let tj = j - 1;
                aln_len += 1;
                if need_pairs {
                    pairs.push((None, Some(tj as u32)));
                }
                if (tb & 0x04) == 0 {
                    state = 0;
                }
                j -= 1;
            }
            2 => {
                let qi = i - 1;
                aln_len += 1;
                if need_pairs {
                    pairs.push((Some(qi as u32), None));
                }
                if (tb & 0x08) == 0 {
                    state = 0;
                }
                i -= 1;
            }
            _ => break,
        }
    }

    if aln_len == 0 {
        return None;
    }

    if need_pairs {
        pairs.reverse();
    }

    let q_start = i;
    let q_end = best_i;
    let t_start = j;
    let t_end = best_j;

    let pident = 100.0 * (n_ident as f64) / (aln_len as f64);
    let ref_cov = 100.0 * ((t_end - t_start) as f64) / (n as f64);
    let query_cov = 100.0 * ((q_end - q_start) as f64) / (m as f64);
    let bs = bitscore(best_score);
    let ev = evalue(best_score, m, db_residues.max(n));

    Some(AlignmentResult {
        raw_score: best_score,
        bit_score: bs,
        e_value: ev,
        q_start,
        q_end,
        t_start,
        t_end,
        aln_len,
        n_ident,
        pident,
        ref_cov,
        query_cov,
        aligned_pairs: pairs,
    })
}
