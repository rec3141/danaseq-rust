//! Banded Gotoh affine-gap BLOSUM62 protein alignment and star-MSA builder.

use crate::blosum::{blosum62_score, exact21};

/// Standard BLOSUM62 affine gap penalties (gap of length k costs `GAP_OPEN + (k-1)*GAP_EXT`).
const GAP_OPEN: i32 = 11;
const GAP_EXT: i32 = 1;
const NEG_INF: i32 = i32::MIN / 4;

/// Summary metrics of a pairwise protein alignment.
#[derive(Clone, Copy, Debug)]
pub struct PairAlignStats {
    pub score: i32,
    pub identity: f64,
    pub cov_a: f64,
    pub cov_b: f64,
    pub matches: usize,
    pub aligned_cols: usize,
}

/// Full pairwise global alignment with aligned byte sequences (containing `b'-'` for gaps).
#[derive(Clone, Debug)]
pub struct PairAlignment {
    pub stats: PairAlignStats,
    pub aln_a: Vec<u8>,
    pub aln_b: Vec<u8>,
}

/// Fast verification of a candidate pair against `(min_ident, min_cov)`.
/// Uses O(L) exact and ungapped checks before running banded Gotoh DP.
pub fn verify_pair(a: &[u8], b: &[u8], min_ident: f64, min_cov: f64) -> Option<PairAlignStats> {
    let m = a.len();
    let n = b.len();
    if m == 0 || n == 0 {
        return None;
    }
    let min_len = m.min(n) as f64;
    let max_len = m.max(n) as f64;
    if min_len / max_len < min_cov {
        return None;
    }

    // Fast path 1: byte-identical sequences.
    if a == b {
        let score: i32 = a.iter().map(|&x| blosum62_score(x, x) as i32).sum();
        return Some(PairAlignStats {
            score,
            identity: 1.0,
            cov_a: 1.0,
            cov_b: 1.0,
            matches: m,
            aligned_cols: m,
        });
    }

    // Fast path 2: equal-length ungapped high-identity check.
    if m == n {
        let mut matches = 0usize;
        for (&ca, &cb) in a.iter().zip(b.iter()) {
            if ca == cb {
                matches += 1;
            }
        }
        let ident = matches as f64 / m as f64;
        if ident >= min_ident {
            let score: i32 = a
                .iter()
                .zip(b.iter())
                .map(|(&ca, &cb)| blosum62_score(ca, cb) as i32)
                .sum();
            return Some(PairAlignStats {
                score,
                identity: ident,
                cov_a: 1.0,
                cov_b: 1.0,
                matches,
                aligned_cols: m,
            });
        }
    }

    // Fast path 3: exact substring match (e.g., alternative start codon or contig-edge truncation).
    if m != n {
        let (longer, shorter) = if m > n { (a, b) } else { (b, a) };
        if let Some(pos) = find_subslice(longer, shorter) {
            let _ = pos;
            let cov_long = shorter.len() as f64 / longer.len() as f64;
            if cov_long >= min_cov {
                let score: i32 = shorter.iter().map(|&x| blosum62_score(x, x) as i32).sum();
                let (cov_a, cov_b) = if m > n { (cov_long, 1.0) } else { (1.0, cov_long) };
                return Some(PairAlignStats {
                    score,
                    identity: 1.0,
                    cov_a,
                    cov_b,
                    matches: shorter.len(),
                    aligned_cols: shorter.len(),
                });
            }
        }
    }

    // Fast path 4: exact zero-false-negative amino-acid composition upper bound.
    // Every passing alignment has `aligned_cols >= min_cov * max(m, n)` and
    // `matches <= sum_c min(hist_a[c], hist_b[c])`, so reject pairs that cannot reach `min_ident`.
    let mut hist_a = [0u32; 21];
    let mut hist_b = [0u32; 21];
    for &x in a {
        hist_a[exact21(x) as usize] += 1;
    }
    for &x in b {
        hist_b[exact21(x) as usize] += 1;
    }
    let mut max_matches = 0u32;
    for c in 0..21 {
        max_matches += hist_a[c].min(hist_b[c]);
    }
    if (max_matches as f64) + 1e-6 < min_ident * min_cov * max_len {
        return None;
    }

    // Fast path 5: for high-identity clustering (>= 0.85, cov >= 0.75), apply a conservative
    // exact 3-mer pigeonhole lower bound (fits in 1.16 KB L1 bitset, zero false negatives).
    if min_ident >= 0.85 && min_cov >= 0.75 && m >= 30 && n >= 30 {
        let min_hits = if min_ident >= 0.90 {
            (m.min(n) / 5).max(2)
        } else {
            (m.min(n) / 10).max(1)
        };
        if !has_min_shared_exact_3mers(a, b, min_hits) {
            return None;
        }
    }

    let aln = banded_gotoh_global(a, b);
    if aln.stats.identity >= min_ident
        && aln.stats.cov_a >= min_cov
        && aln.stats.cov_b >= min_cov
    {
        Some(aln.stats)
    } else {
        None
    }
}

/// Checks whether two protein sequences share at least `min_hits` exact 3-mers (1.16 KB bitset).
fn has_min_shared_exact_3mers(a: &[u8], b: &[u8], min_hits: usize) -> bool {
    let mut bits = [0u64; 145]; // 21^3 = 9261 bits -> 145 * 64 = 9280 bits
    for w in a.windows(3) {
        let code = (exact21(w[0]) as usize) * 441
            + (exact21(w[1]) as usize) * 21
            + (exact21(w[2]) as usize);
        bits[code >> 6] |= 1u64 << (code & 63);
    }
    let mut hits = 0usize;
    for w in b.windows(3) {
        let code = (exact21(w[0]) as usize) * 441
            + (exact21(w[1]) as usize) * 21
            + (exact21(w[2]) as usize);
        if (bits[code >> 6] & (1u64 << (code & 63))) != 0 {
            hits += 1;
            if hits >= min_hits {
                return true;
            }
        }
    }
    false
}

#[inline]
fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    let first = needle[0];
    let limit = haystack.len() - needle.len();
    let mut i = 0;
    while i <= limit {
        if haystack[i] == first && &haystack[i..i + needle.len()] == needle {
            return Some(i);
        }
        i += 1;
    }
    None
}

/// Banded Gotoh affine-gap global alignment using BLOSUM62.
/// Band half-width adapts to sequence length difference to guarantee `(0,0)` to `(m,n)` reachability.
pub fn banded_gotoh_global(a: &[u8], b: &[u8]) -> PairAlignment {
    let m = a.len();
    let n = b.len();
    if m == 0 && n == 0 {
        return PairAlignment {
            stats: PairAlignStats {
                score: 0,
                identity: 1.0,
                cov_a: 1.0,
                cov_b: 1.0,
                matches: 0,
                aligned_cols: 0,
            },
            aln_a: Vec::new(),
            aln_b: Vec::new(),
        };
    }
    if m == 0 {
        return PairAlignment {
            stats: PairAlignStats {
                score: -(GAP_OPEN + (n.saturating_sub(1) as i32) * GAP_EXT),
                identity: 0.0,
                cov_a: 0.0,
                cov_b: 0.0,
                matches: 0,
                aligned_cols: n,
            },
            aln_a: vec![b'-'; n],
            aln_b: b.to_vec(),
        };
    }
    if n == 0 {
        return PairAlignment {
            stats: PairAlignStats {
                score: -(GAP_OPEN + (m.saturating_sub(1) as i32) * GAP_EXT),
                identity: 0.0,
                cov_a: 0.0,
                cov_b: 0.0,
                matches: 0,
                aligned_cols: m,
            },
            aln_a: a.to_vec(),
            aln_b: vec![b'-'; m],
        };
    }

    let len_diff = m.abs_diff(n);
    let band = (len_diff + 24).min(m.max(n));
    let width = 2 * band + 1;

    // Band center for row `i` is `c(i) = (i * n) / m`.
    // Column `j` maps to slot `k = j - (c(i) - band)` when `j_lo <= j <= j_hi`.
    let row_bounds = |i: usize| -> (usize, usize, usize) {
        let center = (i * n) / m;
        let lo = center.saturating_sub(band);
        let hi = (center + band).min(n);
        (center, lo, hi)
    };

    let rows = m + 1;
    let total_cells = rows * width;

    let mut dp_m = vec![NEG_INF; total_cells];
    let mut dp_e = vec![NEG_INF; total_cells]; // gap in a (insertion in b, horizontal)
    let mut dp_f = vec![NEG_INF; total_cells]; // gap in b (deletion in b, vertical)

    // Packed traceback byte per cell:
    // bits 0..2: predecessor state for M (0=M, 1=E, 2=F)
    // bit 2: E came from E (1) vs M (0)
    // bit 3: F came from F (1) vs M (0)
    let mut tb = vec![0u8; total_cells];

    let slot = |i: usize, j: usize, lo: usize| -> usize { i * width + (j - lo) };

    // Initialize row 0.
    let (_, lo0, hi0) = row_bounds(0);
    dp_m[slot(0, 0, lo0)] = 0;
    for j in 1..=hi0 {
        let idx = slot(0, j, lo0);
        dp_e[idx] = -(GAP_OPEN + ((j - 1) as i32) * GAP_EXT);
        tb[idx] |= if j > 1 { 1 << 2 } else { 0 };
    }

    for i in 1..=m {
        let (_, prev_lo, prev_hi) = row_bounds(i - 1);
        let (_, lo, hi) = row_bounds(i);
        let ai = a[i - 1];

        for j in lo..=hi {
            let idx = slot(i, j, lo);
            let mut flags = 0u8;

            // F(i, j): vertical move from (i-1, j)
            if j >= prev_lo && j <= prev_hi {
                let up = slot(i - 1, j, prev_lo);
                let from_m = dp_m[up].saturating_sub(GAP_OPEN);
                let from_f = dp_f[up].saturating_sub(GAP_EXT);
                if from_f >= from_m {
                    dp_f[idx] = from_f;
                    flags |= 1 << 3;
                } else {
                    dp_f[idx] = from_m;
                }
                if j == 0 {
                    dp_f[idx] = -(GAP_OPEN + ((i - 1) as i32) * GAP_EXT);
                    if i > 1 {
                        flags |= 1 << 3;
                    } else {
                        flags &= !(1 << 3);
                    }
                }
            }

            // E(i, j): horizontal move from (i, j-1)
            if j > lo {
                let left = slot(i, j - 1, lo);
                let from_m = dp_m[left].saturating_sub(GAP_OPEN);
                let from_e = dp_e[left].saturating_sub(GAP_EXT);
                if from_e >= from_m {
                    dp_e[idx] = from_e;
                    flags |= 1 << 2;
                } else {
                    dp_e[idx] = from_m;
                }
            }

            // M(i, j): diagonal move from (i-1, j-1)
            if j > 0 && (j - 1) >= prev_lo && (j - 1) <= prev_hi {
                let diag = slot(i - 1, j - 1, prev_lo);
                let sub = blosum62_score(ai, b[j - 1]) as i32;
                let vm = dp_m[diag];
                let ve = dp_e[diag];
                let vf = dp_f[diag];
                let (best_prev, pred_state) = if vm >= ve && vm >= vf {
                    (vm, 0u8)
                } else if ve >= vf {
                    (ve, 1u8)
                } else {
                    (vf, 2u8)
                };
                if best_prev > NEG_INF / 2 {
                    dp_m[idx] = best_prev + sub;
                    flags |= pred_state;
                }
            }

            tb[idx] = flags;
        }
    }

    // Select best ending state at (m, n).
    let (_, lom, _) = row_bounds(m);
    let end_idx = slot(m, n, lom);
    let (best_score, mut state) = {
        let vm = dp_m[end_idx];
        let ve = dp_e[end_idx];
        let vf = dp_f[end_idx];
        if vm >= ve && vm >= vf {
            (vm, 0u8)
        } else if ve >= vf {
            (ve, 1u8)
        } else {
            (vf, 2u8)
        }
    };

    // Traceback from (m, n) to (0, 0).
    let mut aln_a = Vec::with_capacity(m + n);
    let mut aln_b = Vec::with_capacity(m + n);
    let mut i = m;
    let mut j = n;

    while i > 0 || j > 0 {
        let (_, lo, _) = row_bounds(i);
        let idx = slot(i, j, lo);
        let flags = tb[idx];
        match state {
            0 => {
                // Match/mismatch
                if i == 0 || j == 0 {
                    break;
                }
                aln_a.push(a[i - 1]);
                aln_b.push(b[j - 1]);
                state = flags & 0x3;
                i -= 1;
                j -= 1;
            }
            1 => {
                // Gap in a (consume b[j-1])
                if j == 0 {
                    state = 2;
                    continue;
                }
                aln_a.push(b'-');
                aln_b.push(b[j - 1]);
                state = if (flags & (1 << 2)) != 0 { 1 } else { 0 };
                j -= 1;
            }
            _ => {
                // Gap in b (consume a[i-1])
                if i == 0 {
                    state = 1;
                    continue;
                }
                aln_a.push(a[i - 1]);
                aln_b.push(b'-');
                state = if (flags & (1 << 3)) != 0 { 2 } else { 0 };
                i -= 1;
            }
        }
    }

    aln_a.reverse();
    aln_b.reverse();

    // Compute identity and bidirectional coverage over the non-overhang aligned core span.
    let first_paired = aln_a
        .iter()
        .zip(aln_b.iter())
        .position(|(&x, &y)| x != b'-' && y != b'-');
    let last_paired = aln_a
        .iter()
        .zip(aln_b.iter())
        .rposition(|(&x, &y)| x != b'-' && y != b'-');

    let (matches, aligned_cols, cov_a, cov_b) = match (first_paired, last_paired) {
        (Some(s), Some(e)) if s <= e => {
            let mut mat = 0usize;
            let mut non_gap_a = 0usize;
            let mut non_gap_b = 0usize;
            for k in s..=e {
                let xa = aln_a[k];
                let xb = aln_b[k];
                if xa != b'-' {
                    non_gap_a += 1;
                }
                if xb != b'-' {
                    non_gap_b += 1;
                }
                if xa != b'-' && xa == xb {
                    mat += 1;
                }
            }
            let cols = e - s + 1;
            (mat, cols, non_gap_a as f64 / m as f64, non_gap_b as f64 / n as f64)
        }
        _ => (0, 0, 0.0, 0.0),
    };

    let identity = if aligned_cols > 0 {
        matches as f64 / aligned_cols as f64
    } else {
        0.0
    };

    PairAlignment {
        stats: PairAlignStats {
            score: best_score,
            identity,
            cov_a,
            cov_b,
            matches,
            aligned_cols,
        },
        aln_a,
        aln_b,
    }
}

/// Aligns a single-copy core gene family across genomes using center-star alignment.
/// `seqs[g]` is `Some(&[u8])` if genome `g` has the gene, or `None` if absent (filled with `-`).
/// Returns equal-length aligned sequences for all genomes and the aligned column length.
pub fn align_family_star(seqs: &[Option<&[u8]>]) -> (Vec<Vec<u8>>, usize) {
    let n_genomes = seqs.len();
    let present: Vec<(usize, &[u8])> = seqs
        .iter()
        .enumerate()
        .filter_map(|(g, s)| s.map(|seq| (g, seq)))
        .collect();

    if present.is_empty() {
        return (vec![Vec::new(); n_genomes], 0);
    }

    // Fast path: all present sequences share the exact same length and high ungapped identity.
    let first_len = present[0].1.len();
    if present.iter().all(|(_, s)| s.len() == first_len) {
        let ref_seq = present[0].1;
        let all_ungapped_high = present.iter().all(|(_, s)| {
            let mat = ref_seq
                .iter()
                .zip(s.iter())
                .filter(|(x, y)| x == y)
                .count();
            mat * 10 >= first_len * 8
        });
        if all_ungapped_high {
            let mut out = vec![vec![b'-'; first_len]; n_genomes];
            for (g, s) in present {
                out[g] = s.to_vec();
            }
            return (out, first_len);
        }
    }

    // Select deterministic center sequence: median-length (or longest on tie) sequence.
    let mut order: Vec<usize> = (0..present.len()).collect();
    order.sort_by(|&a, &b| {
        present[a]
            .1
            .len()
            .cmp(&present[b].1.len())
            .then_with(|| present[a].1.cmp(present[b].1))
    });
    let center_pos = order[order.len() / 2];
    let center_seq = present[center_pos].1;
    let c_len = center_seq.len();

    // Align every present sequence to the center sequence.
    let mut pair_alns: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(present.len());
    // `max_ins[slot]` = maximum insertion length before center residue `slot` (slot `c_len` = after end).
    let mut max_ins = vec![0usize; c_len + 1];

    for (idx, &(_, seq)) in present.iter().enumerate() {
        if idx == center_pos || seq == center_seq {
            pair_alns.push((center_seq.to_vec(), seq.to_vec()));
            continue;
        }
        let aln = banded_gotoh_global(center_seq, seq);
        let mut slot = 0usize;
        let mut run = 0usize;
        for &ca in &aln.aln_a {
            if ca == b'-' {
                run += 1;
            } else {
                if run > max_ins[slot] {
                    max_ins[slot] = run;
                }
                run = 0;
                slot += 1;
            }
        }
        if run > max_ins[c_len] {
            max_ins[c_len] = run;
        }
        pair_alns.push((aln.aln_a, aln.aln_b));
    }

    let total_cols: usize = c_len + max_ins.iter().sum::<usize>();
    let mut out = vec![vec![b'-'; total_cols]; n_genomes];

    for (idx, &(g, _)) in present.iter().enumerate() {
        let (ref_aln, q_aln) = &pair_alns[idx];
        let mut row = Vec::with_capacity(total_cols);
        let mut slot = 0usize;
        let mut ins_buf: Vec<u8> = Vec::new();

        for (&ca, &cb) in ref_aln.iter().zip(q_aln.iter()) {
            if ca == b'-' {
                ins_buf.push(cb);
            } else {
                row.extend_from_slice(&ins_buf);
                let pad = max_ins[slot].saturating_sub(ins_buf.len());
                for _ in 0..pad {
                    row.push(b'-');
                }
                ins_buf.clear();
                row.push(cb);
                slot += 1;
            }
        }
        row.extend_from_slice(&ins_buf);
        let pad = max_ins[c_len].saturating_sub(ins_buf.len());
        for _ in 0..pad {
            row.push(b'-');
        }
        debug_assert_eq!(row.len(), total_cols);
        out[g] = row;
    }

    (out, total_cols)
}
