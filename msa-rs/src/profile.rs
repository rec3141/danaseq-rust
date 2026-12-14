//! Henikoff position-based sequence weights, compact frequency profiles, and gap-column utilities.

use crate::scoring::{Alphabet, ScoringParams, GAP_CODE, MAX_ALPHA};

/// Compact frequency profile for affine-gap profile-to-profile dynamic programming.
#[derive(Clone, Debug)]
pub struct Profile {
    pub alphabet: Alphabet,
    pub len: usize,
    /// Stride (`5` for DNA, `21` for Protein).
    pub alpha_size: usize,
    /// Weighted residue frequencies stored column-major (`len * alpha_size`).
    /// For each column `i`, `sum_a freq[i * k + a] == occ[i]`.
    pub freq: Vec<f32>,
    /// Precomputed expectation score vectors `score_vec[i * k + b] = sum_a freq[i * k + a] * S(a, b)`.
    pub score_vec: Vec<f32>,
    /// Weighted non-gap occupancy per column (`1.0 - gap[i]`).
    pub occ: Vec<f32>,
    /// Weighted gap fraction per column.
    pub gap: Vec<f32>,
    /// Position-specific gap-open weight multiplier at every boundary `0..=len`.
    /// Boundary `0` and `len` are terminal boundaries; boundary `j` lies between columns `j - 1` and `j`.
    pub open_weight: Vec<f32>,
}

/// Computes Henikoff & Henikoff (1994) position-based sequence weights normalized to sum to `1.0`.
pub fn henikoff_weights(aligned_codes: &[Vec<u8>], _alphabet: Alphabet) -> Vec<f32> {
    let m = aligned_codes.len();
    if m == 0 {
        return Vec::new();
    }
    if m == 1 {
        return vec![1.0];
    }
    if m == 2 {
        return vec![0.5, 0.5];
    }

    let len = aligned_codes[0].len();
    let mut weights = vec![0.0f64; m];
    let mut counts = [0u32; MAX_ALPHA];
    let mut informative_cols = 0usize;

    for c in 0..len {
        counts.fill(0);
        let mut distinct = 0u32;
        for seq in aligned_codes {
            let code = seq[c];
            if code != GAP_CODE {
                let idx = code as usize;
                if counts[idx] == 0 {
                    distinct += 1;
                }
                counts[idx] += 1;
            }
        }
        if distinct >= 2 {
            informative_cols += 1;
            let inv_r = 1.0 / (distinct as f64);
            for (s, seq) in aligned_codes.iter().enumerate() {
                let code = seq[c];
                if code != GAP_CODE {
                    weights[s] += inv_r / (counts[code as usize] as f64);
                }
            }
        }
    }

    let total: f64 = weights.iter().sum();
    if informative_cols == 0 || total <= 1e-12 {
        let uniform = 1.0 / (m as f32);
        return vec![uniform; m];
    }
    weights.into_iter().map(|w| (w / total) as f32).collect()
}

impl Profile {
    /// Builds a Henikoff-weighted frequency profile from a sub-alignment.
    /// Precomputes `score_vec` when `compute_score_vec` is true (needed for the query/left profile in DP).
    pub fn from_alignment(
        aligned_codes: &[Vec<u8>],
        scoring: &ScoringParams,
        compute_score_vec: bool,
    ) -> Self {
        let alphabet = scoring.alphabet;
        let k = alphabet.size();
        let len = aligned_codes.first().map(|s| s.len()).unwrap_or(0);

        let weights = henikoff_weights(aligned_codes, alphabet);
        let mut freq = vec![0.0f32; len * k];
        let mut occ = vec![0.0f32; len];
        let mut gap = vec![0.0f32; len];

        for (s, seq) in aligned_codes.iter().enumerate() {
            let w = weights[s];
            for (c, &code) in seq.iter().enumerate() {
                if code == GAP_CODE {
                    gap[c] += w;
                } else {
                    freq[c * k + code as usize] += w;
                    occ[c] += w;
                }
            }
        }

        // Compute position-specific gap-open boundary weights across `0..=len`.
        let mut open_weight = vec![1.0f32; len + 1];
        open_weight[0] = scoring.terminal_open_scale;
        if len > 0 {
            open_weight[len] = scoring.terminal_open_scale;
        }
        if len >= 2 {
            for j in 1..len {
                // Weighted fraction of sequences spanning a gap across boundary `(j-1, j)`.
                let mut span_gap = 0.0f32;
                for (s, seq) in aligned_codes.iter().enumerate() {
                    if seq[j - 1] == GAP_CODE && seq[j] == GAP_CODE {
                        span_gap += weights[s];
                    }
                }
                let adj_gap = 0.5 * (gap[j - 1] + gap[j]);
                let non_span_adj = (adj_gap - span_gap).max(0.0);
                // Opening a gap is cheaper where sequences already span or border a gap,
                // while retaining a floor above single-residue mismatch penalties.
                open_weight[j] = (1.0 - 0.50 * span_gap - 0.15 * non_span_adj).clamp(0.45, 1.0);
            }
        }

        let score_vec = if compute_score_vec {
            let mut sv = vec![0.0f32; len * k];
            for c in 0..len {
                let f_row = &freq[c * k..(c + 1) * k];
                let s_row = &mut sv[c * k..(c + 1) * k];
                for a in 0..k {
                    let fa = f_row[a];
                    if fa == 0.0 {
                        continue;
                    }
                    let mat_row = &scoring.matrix[a];
                    for b in 0..k {
                        s_row[b] += fa * mat_row[b];
                    }
                }
            }
            sv
        } else {
            Vec::new()
        };

        Self {
            alphabet,
            len,
            alpha_size: k,
            freq,
            score_vec,
            occ,
            gap,
            open_weight,
        }
    }
}

/// Removes columns where every sequence in `seqs` has a gap (`GAP_CODE`).
pub fn strip_all_gap_columns(seqs: &[Vec<u8>]) -> Vec<Vec<u8>> {
    let m = seqs.len();
    if m == 0 {
        return Vec::new();
    }
    let len = seqs[0].len();
    let mut keep = Vec::with_capacity(len);
    for c in 0..len {
        if seqs.iter().any(|s| s[c] != GAP_CODE) {
            keep.push(c);
        }
    }
    if keep.len() == len {
        return seqs.to_vec();
    }
    let mut out = Vec::with_capacity(m);
    for s in seqs {
        let mut row = Vec::with_capacity(keep.len());
        for &c in &keep {
            row.push(s[c]);
        }
        out.push(row);
    }
    out
}

/// Trims columns whose gap fraction strictly exceeds `max_gap_frac` (`0.0..=1.0`).
/// Returns `(trimmed_seqs, kept_columns)`. Works on raw ASCII aligned bytes (`b'-'` as gap).
pub fn trim_gap_columns_ascii(aligned: &[Vec<u8>], max_gap_frac: f64) -> (Vec<Vec<u8>>, usize) {
    let m = aligned.len();
    if m == 0 {
        return (Vec::new(), 0);
    }
    let len = aligned[0].len();
    let mut keep = Vec::with_capacity(len);
    for c in 0..len {
        let mut gaps = 0usize;
        for s in aligned {
            if s[c] == b'-' {
                gaps += 1;
            }
        }
        let frac = gaps as f64 / m as f64;
        if frac <= max_gap_frac + 1e-12 {
            keep.push(c);
        }
    }
    let kept = keep.len();
    let mut out = Vec::with_capacity(m);
    for s in aligned {
        let mut row = Vec::with_capacity(kept);
        for &c in &keep {
            row.push(s[c]);
        }
        out.push(row);
    }
    (out, kept)
}

/// Reconstructs ASCII aligned sequences preserving original ungapped residue bytes verbatim.
pub fn materialize_ascii_alignment(
    aligned_codes: &[Vec<u8>],
    orig_seqs: &[Vec<u8>],
) -> Vec<Vec<u8>> {
    assert_eq!(aligned_codes.len(), orig_seqs.len());
    let mut out = Vec::with_capacity(aligned_codes.len());
    for (codes, orig) in aligned_codes.iter().zip(orig_seqs.iter()) {
        let mut ascii = Vec::with_capacity(codes.len());
        let mut pos = 0usize;
        for &c in codes {
            if c == GAP_CODE {
                ascii.push(b'-');
            } else {
                ascii.push(orig[pos]);
                pos += 1;
            }
        }
        debug_assert_eq!(pos, orig.len(), "aligned residue count mismatch");
        out.push(ascii);
    }
    out
}
