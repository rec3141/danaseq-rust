//! Henikoff position-based sequence weights, compact frequency profiles, and gap-column utilities.

use crate::scoring::{Alphabet, ScoringParams, DNA_ALPHA, GAP_CODE, MAX_ALPHA, PROT_ALPHA};

/// Padded per-column float stride for DNA profiles (`5` symbols + `occ`/`gap` slots + pad).
pub const DNA_STRIDE: usize = 8;
/// Padded per-column float stride for Protein profiles (`21` symbols + `occ`/`gap` slots + pad).
pub const PROT_STRIDE: usize = 24;

#[inline]
pub fn profile_stride(alphabet: Alphabet) -> usize {
    match alphabet {
        Alphabet::Dna => DNA_STRIDE,
        Alphabet::Protein => PROT_STRIDE,
    }
}

/// Compact frequency profile for affine-gap profile-to-profile dynamic programming.
#[derive(Clone, Debug)]
pub struct Profile {
    pub alphabet: Alphabet,
    pub len: usize,
    /// Active alphabet symbol count (`5` for DNA, `21` for Protein).
    pub alpha_size: usize,
    /// Padded float stride per column (`8` for DNA, `24` for Protein).
    pub stride: usize,
    /// Weighted residue frequencies stored column-major (`len * stride`).
    /// For each column `c`: `[0..k]` hold residue frequencies summing to `occ[c]`,
    /// `[k]` holds `occ[c]`, `[k + 1]` holds `gap[c]`, and trailing pad lanes are `0.0`.
    pub freq: Vec<f32>,
    /// Precomputed expectation score vectors (`len * stride`).
    /// For each column `c`: `[0..k]` hold `sum_a freq[c][a] * S(a, b)`,
    /// `[k]` holds `gap[c] * gap_extend`, `[k + 1]` holds `occ[c] * gap_extend`, and trailing lanes are `0.0`.
    /// Together with `freq`, a single `stride`-wide dot product computes the exact column match score
    /// including gap-vs-residue extension terms.
    pub score_vec: Vec<f32>,
    /// Weighted non-gap occupancy per column (`1.0 - gap[i]`).
    pub occ: Vec<f32>,
    /// Weighted gap fraction per column.
    pub gap: Vec<f32>,
    /// Position-specific gap-open weight multiplier at every boundary `0..=len`.
    /// Boundary `0` and `len` are terminal boundaries; boundary `j` lies between columns `j - 1` and `j`.
    pub open_weight: Vec<f32>,
    /// Ungapped residue codes when the profile represents a single gap-free sequence.
    pub single_seq: Option<Vec<u8>>,
}

/// Computes Henikoff & Henikoff (1994) position-based sequence weights normalized to sum to `1.0`.
pub fn henikoff_weights(aligned_codes: &[Vec<u8>], alphabet: Alphabet) -> Vec<f32> {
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
    let k = alphabet.size();
    let mut counts = vec![0u32; len * k];

    // Row-major pass 1: count residue occurrences per column.
    for seq in aligned_codes {
        for (c, &code) in seq.iter().enumerate() {
            if code != GAP_CODE {
                counts[c * k + code as usize] += 1;
            }
        }
    }

    // Precompute per-column per-symbol Henikoff contributions to eliminate divisions in the N x L pass.
    let mut contrib = vec![0.0f64; len * k];
    let mut informative_cols = 0usize;
    for c in 0..len {
        let row = &counts[c * k..(c + 1) * k];
        let mut distinct = 0u32;
        for &cnt in row {
            if cnt > 0 {
                distinct += 1;
            }
        }
        if distinct >= 2 {
            informative_cols += 1;
            let inv_r = 1.0 / (distinct as f64);
            let out_row = &mut contrib[c * k..(c + 1) * k];
            for a in 0..k {
                let cnt = row[a];
                if cnt > 0 {
                    out_row[a] = inv_r / (cnt as f64);
                }
            }
        }
    }

    if informative_cols == 0 {
        let uniform = 1.0 / (m as f32);
        return vec![uniform; m];
    }

    // Row-major pass 2: accumulate sequence weights without divisions.
    let mut weights = vec![0.0f64; m];
    let mut total = 0.0f64;
    for (s, seq) in aligned_codes.iter().enumerate() {
        let mut w = 0.0f64;
        for (c, &code) in seq.iter().enumerate() {
            if code != GAP_CODE {
                w += contrib[c * k + code as usize];
            }
        }
        weights[s] = w;
        total += w;
    }

    if total <= 1e-12 {
        let uniform = 1.0 / (m as f32);
        return vec![uniform; m];
    }
    let inv_total = 1.0 / total;
    weights.into_iter().map(|w| (w * inv_total) as f32).collect()
}

fn fill_score_vec(
    freq: &[f32],
    occ: &[f32],
    gap: &[f32],
    len: usize,
    k: usize,
    stride: usize,
    scoring: &ScoringParams,
) -> Vec<f32> {
    let mut sv = vec![0.0f32; len * stride];
    let g_ext = scoring.gap_extend;
    for c in 0..len {
        let f_row = &freq[c * stride..c * stride + k];
        let s_row = &mut sv[c * stride..(c + 1) * stride];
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
        s_row[k] = gap[c] * g_ext;
        s_row[k + 1] = occ[c] * g_ext;
    }
    sv
}

fn build_single_seq_profile(
    codes: Vec<u8>,
    scoring: &ScoringParams,
    compute_score_vec: bool,
) -> Profile {
    let alphabet = scoring.alphabet;
    let k = alphabet.size();
    let stride = profile_stride(alphabet);
    let len = codes.len();
    let g_ext = scoring.gap_extend;

    let mut freq = vec![0.0f32; len * stride];
    let occ = vec![1.0f32; len];
    let gap = vec![0.0f32; len];
    for (c, &code) in codes.iter().enumerate() {
        let base = c * stride;
        freq[base + code as usize] = 1.0;
        freq[base + k] = 1.0;
    }

    let mut open_weight = vec![1.0f32; len + 1];
    open_weight[0] = scoring.terminal_open_scale;
    if len > 0 {
        open_weight[len] = scoring.terminal_open_scale;
    }

    let score_vec = if compute_score_vec {
        let mut sv = vec![0.0f32; len * stride];
        for (c, &code) in codes.iter().enumerate() {
            let s_row = &mut sv[c * stride..(c + 1) * stride];
            let mat_row = &scoring.matrix[code as usize];
            s_row[..k].copy_from_slice(&mat_row[..k]);
            s_row[k] = 0.0;
            s_row[k + 1] = g_ext;
        }
        sv
    } else {
        Vec::new()
    };

    Profile {
        alphabet,
        len,
        alpha_size: k,
        stride,
        freq,
        score_vec,
        occ,
        gap,
        open_weight,
        single_seq: Some(codes),
    }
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
        let stride = profile_stride(alphabet);
        let len = aligned_codes.first().map(|s| s.len()).unwrap_or(0);

        if aligned_codes.len() == 1 && !aligned_codes[0].contains(&GAP_CODE) {
            return build_single_seq_profile(aligned_codes[0].clone(), scoring, compute_score_vec);
        }

        let weights = henikoff_weights(aligned_codes, alphabet);
        let mut freq = vec![0.0f32; len * stride];
        let mut occ = vec![0.0f32; len];
        let mut gap = vec![0.0f32; len];
        let mut span_gap = vec![0.0f32; len];

        for (s, seq) in aligned_codes.iter().enumerate() {
            let w = weights[s];
            let mut prev_gap = false;
            for (c, &code) in seq.iter().enumerate() {
                if code == GAP_CODE {
                    gap[c] += w;
                    if prev_gap {
                        span_gap[c] += w;
                    }
                    prev_gap = true;
                } else {
                    freq[c * stride + code as usize] += w;
                    occ[c] += w;
                    prev_gap = false;
                }
            }
        }

        for c in 0..len {
            let base = c * stride;
            freq[base + k] = occ[c];
            freq[base + k + 1] = gap[c];
        }

        // Compute position-specific gap-open boundary weights across `0..=len`.
        let mut open_weight = vec![1.0f32; len + 1];
        open_weight[0] = scoring.terminal_open_scale;
        if len > 0 {
            open_weight[len] = scoring.terminal_open_scale;
        }
        if len >= 2 {
            for j in 1..len {
                let sg = span_gap[j];
                let adj_gap = 0.5 * (gap[j - 1] + gap[j]);
                let non_span_adj = (adj_gap - sg).max(0.0);
                // Opening a gap is cheaper where sequences already span or border a gap,
                // while retaining a floor above single-residue mismatch penalties.
                open_weight[j] = (1.0 - 0.50 * sg - 0.15 * non_span_adj).clamp(0.45, 1.0);
            }
        }

        let score_vec = if compute_score_vec {
            fill_score_vec(&freq, &occ, &gap, len, k, stride, scoring)
        } else {
            Vec::new()
        };

        Self {
            alphabet,
            len,
            alpha_size: k,
            stride,
            freq,
            score_vec,
            occ,
            gap,
            open_weight,
            single_seq: None,
        }
    }

    /// Builds a profile directly from a subset of sequences `group` and their non-all-gap column
    /// indices `cols`, avoiding intermediate sub-alignment copies during iterative refinement.
    pub fn from_subset(
        aligned_codes: &[Vec<u8>],
        group: &[usize],
        cols: &[usize],
        counts_full: &[u32],
        scoring: &ScoringParams,
        compute_score_vec: bool,
    ) -> Self {
        let alphabet = scoring.alphabet;
        let k = alphabet.size();
        let stride = profile_stride(alphabet);
        let len = cols.len();
        let m = group.len();

        if m == 1 {
            let seq = &aligned_codes[group[0]];
            let codes: Vec<u8> = cols.iter().map(|&c| seq[c]).collect();
            return build_single_seq_profile(codes, scoring, compute_score_vec);
        }

        // Compute Henikoff weights from pre-accumulated full-MSA subset column counts.
        let weights: Vec<f32> = if m == 0 {
            Vec::new()
        } else if m == 2 {
            vec![0.5, 0.5]
        } else {
            let mut contrib = vec![0.0f64; len * k];
            let mut informative_cols = 0usize;
            for (ci, &orig_c) in cols.iter().enumerate() {
                let row = &counts_full[orig_c * k..(orig_c + 1) * k];
                let mut distinct = 0u32;
                for &cnt in row {
                    if cnt > 0 {
                        distinct += 1;
                    }
                }
                if distinct >= 2 {
                    informative_cols += 1;
                    let inv_r = 1.0 / (distinct as f64);
                    let out_row = &mut contrib[ci * k..(ci + 1) * k];
                    for a in 0..k {
                        let cnt = row[a];
                        if cnt > 0 {
                            out_row[a] = inv_r / (cnt as f64);
                        }
                    }
                }
            }
            if informative_cols == 0 {
                vec![1.0 / (m as f32); m]
            } else {
                let mut w_raw = vec![0.0f64; m];
                let mut total = 0.0f64;
                for (si, &seq_idx) in group.iter().enumerate() {
                    let seq = &aligned_codes[seq_idx];
                    let mut w = 0.0f64;
                    for (ci, &orig_c) in cols.iter().enumerate() {
                        let code = seq[orig_c];
                        if code != GAP_CODE {
                            w += contrib[ci * k + code as usize];
                        }
                    }
                    w_raw[si] = w;
                    total += w;
                }
                if total <= 1e-12 {
                    vec![1.0 / (m as f32); m]
                } else {
                    let inv_total = 1.0 / total;
                    w_raw.into_iter().map(|w| (w * inv_total) as f32).collect()
                }
            }
        };

        let mut freq = vec![0.0f32; len * stride];
        let mut occ = vec![0.0f32; len];
        let mut gap = vec![0.0f32; len];
        let mut span_gap = vec![0.0f32; len];

        for (si, &seq_idx) in group.iter().enumerate() {
            let seq = &aligned_codes[seq_idx];
            let w = weights[si];
            let mut prev_gap = false;
            for (ci, &orig_c) in cols.iter().enumerate() {
                let code = seq[orig_c];
                if code == GAP_CODE {
                    gap[ci] += w;
                    if prev_gap {
                        span_gap[ci] += w;
                    }
                    prev_gap = true;
                } else {
                    freq[ci * stride + code as usize] += w;
                    occ[ci] += w;
                    prev_gap = false;
                }
            }
        }

        for c in 0..len {
            let base = c * stride;
            freq[base + k] = occ[c];
            freq[base + k + 1] = gap[c];
        }

        let mut open_weight = vec![1.0f32; len + 1];
        open_weight[0] = scoring.terminal_open_scale;
        if len > 0 {
            open_weight[len] = scoring.terminal_open_scale;
        }
        if len >= 2 {
            for j in 1..len {
                let sg = span_gap[j];
                let adj_gap = 0.5 * (gap[j - 1] + gap[j]);
                let non_span_adj = (adj_gap - sg).max(0.0);
                open_weight[j] = (1.0 - 0.50 * sg - 0.15 * non_span_adj).clamp(0.45, 1.0);
            }
        }

        let score_vec = if compute_score_vec {
            fill_score_vec(&freq, &occ, &gap, len, k, stride, scoring)
        } else {
            Vec::new()
        };

        Self {
            alphabet,
            len,
            alpha_size: k,
            stride,
            freq,
            score_vec,
            occ,
            gap,
            open_weight,
            single_seq: None,
        }
    }
}

/// Ensures padded profile strides stay strictly wide enough for symbols plus `occ`/`gap` slots.
const _: () = {
    assert!(DNA_STRIDE >= DNA_ALPHA + 2);
    assert!(PROT_STRIDE >= PROT_ALPHA + 2);
    assert!(MAX_ALPHA <= PROT_ALPHA);
};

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
