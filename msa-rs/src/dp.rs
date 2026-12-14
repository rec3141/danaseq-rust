//! Exact Gotoh and adaptive Banded Gotoh affine-gap profile-to-profile dynamic programming.

use crate::profile::Profile;
use crate::scoring::{Alphabet, ScoringParams, DNA_ALPHA, GAP_CODE, PROT_ALPHA};

const NEG_INF: f32 = -1.0e30;

/// Single column edit operation merging profile A and profile B.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignOp {
    /// Align next column of A with next column of B.
    Match,
    /// Emit next column of A aligned against a gap column in B.
    GapInB,
    /// Emit a gap column in A aligned against next column of B.
    GapInA,
}

/// Optional DP banding control.
#[derive(Clone, Copy, Debug)]
pub enum BandConfig {
    /// Automatically choose banded DP for long similar profiles and full DP for short/divergent profiles.
    Auto,
    /// Force full exact DP without banding.
    Full,
    /// Use a fixed initial half-bandwidth (still widens/falls back if the optimal path touches the boundary).
    Fixed(usize),
}

#[inline(always)]
fn dot_score(alphabet: Alphabet, a_score: &[f32], b_freq: &[f32]) -> f32 {
    match alphabet {
        Alphabet::Dna => {
            a_score[0] * b_freq[0]
                + a_score[1] * b_freq[1]
                + a_score[2] * b_freq[2]
                + a_score[3] * b_freq[3]
                + a_score[4] * b_freq[4]
        }
        Alphabet::Protein => {
            let mut sum = 0.0f32;
            for idx in 0..PROT_ALPHA {
                sum += a_score[idx] * b_freq[idx];
            }
            sum
        }
    }
}

#[inline(always)]
fn argmax3(a: f32, b: f32, c: f32) -> (f32, u8) {
    if a >= b && a >= c {
        (a, 0)
    } else if b >= c {
        (b, 1)
    } else {
        (c, 2)
    }
}

/// Aligns two sub-alignments `align_a` and `align_b` via affine-gap profile-to-profile DP,
/// returning the merged alignment (`align_a` rows followed by `align_b` rows).
pub fn align_subalignments(
    align_a: &[Vec<u8>],
    align_b: &[Vec<u8>],
    scoring: &ScoringParams,
    branch_dist: f32,
    band_cfg: BandConfig,
) -> Vec<Vec<u8>> {
    let prof_a = Profile::from_alignment(align_a, scoring, true);
    let prof_b = Profile::from_alignment(align_b, scoring, false);
    let ops = align_profiles(&prof_a, &prof_b, scoring, branch_dist, band_cfg);
    merge_alignments(align_a, align_b, &ops)
}

/// Computes the optimal edit script aligning `prof_a` and `prof_b`.
pub fn align_profiles(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
    branch_dist: f32,
    band_cfg: BandConfig,
) -> Vec<AlignOp> {
    let m = prof_a.len;
    let n = prof_b.len;
    if m == 0 {
        return vec![AlignOp::GapInA; n];
    }
    if n == 0 {
        return vec![AlignOp::GapInB; m];
    }

    let max_len = m.max(n);
    let min_len = m.min(n);

    let initial_half_band: Option<usize> = match band_cfg {
        BandConfig::Full => None,
        BandConfig::Fixed(w) => {
            // The band tracks the proportional diagonal `j = i * n / m`, so `half_band` is
            // independent of `|m - n|` and automatically widens if the path touches a wall.
            if w * 2 >= n {
                None
            } else {
                Some(w)
            }
        }
        BandConfig::Auto => {
            // Use full exact DP for short or divergent profiles; banded DP for long, similar profiles.
            if max_len <= 512 || branch_dist > 0.35 || min_len * 2 < max_len {
                None
            } else {
                let w = ((max_len as f32 * 0.14) as usize).max(128);
                if w * 2 >= n {
                    None
                } else {
                    Some(w)
                }
            }
        }
    };

    if let Some(mut half_band) = initial_half_band {
        for _attempt in 0..2 {
            if half_band * 2 >= n {
                break;
            }
            if let Some(ops) = align_profiles_banded(prof_a, prof_b, scoring, half_band) {
                return ops;
            }
            half_band *= 2;
        }
    }

    align_profiles_full(prof_a, prof_b, scoring)
}

/// Exact full-matrix Gotoh affine-gap profile-to-profile dynamic programming.
pub fn align_profiles_full(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
) -> Vec<AlignOp> {
    let m = prof_a.len;
    let n = prof_b.len;
    let k = match prof_a.alphabet {
        Alphabet::Dna => DNA_ALPHA,
        Alphabet::Protein => PROT_ALPHA,
    };
    let g_open = scoring.gap_open;
    let g_ext = scoring.gap_extend;
    let t_ext = scoring.terminal_extend_scale;

    let stride = n + 1;
    let mut trace = vec![0u8; (m + 1) * stride];

    let mut prev_m = vec![NEG_INF; stride];
    let mut prev_x = vec![NEG_INF; stride];
    let mut prev_y = vec![NEG_INF; stride];
    let mut curr_m = vec![NEG_INF; stride];
    let mut curr_x = vec![NEG_INF; stride];
    let mut curr_y = vec![NEG_INF; stride];

    prev_m[0] = 0.0;

    // Row i = 0: leading terminal gap in A across columns of B.
    let open_a0 = prof_a.open_weight[0];
    for j in 1..=n {
        let occ_b = prof_b.occ[j - 1];
        let ext_b = occ_b * g_ext * t_ext;
        if j == 1 {
            prev_y[1] = occ_b * open_a0 * g_open + ext_b;
            trace[1] = 0u8 << 4; // Y -> M
        } else {
            prev_y[j] = prev_y[j - 1] + ext_b;
            trace[j] = 2u8 << 4; // Y -> Y
        }
    }

    for i in 1..=m {
        let row_off = i * stride;
        let occ_a = prof_a.occ[i - 1];
        let gap_a = prof_a.gap[i - 1];
        let open_a_i = prof_a.open_weight[i];
        let ext_scale_a = if i == m { t_ext } else { 1.0 };
        let a_score = &prof_a.score_vec[(i - 1) * k..i * k];

        // Column j = 0: leading terminal gap in B.
        curr_m[0] = NEG_INF;
        curr_y[0] = NEG_INF;
        let ext_a0 = occ_a * g_ext * t_ext;
        if i == 1 {
            curr_x[0] = occ_a * prof_b.open_weight[0] * g_open + ext_a0;
            trace[row_off] = 0u8 << 2; // X -> M
        } else {
            curr_x[0] = prev_x[0] + ext_a0;
            trace[row_off] = 1u8 << 2; // X -> X
        }

        for j in 1..=n {
            let occ_b = prof_b.occ[j - 1];
            let gap_b = prof_b.gap[j - 1];
            let b_freq = &prof_b.freq[(j - 1) * k..j * k];

            // State M(i, j): match column (i-1) of A with column (j-1) of B.
            let sub = dot_score(prof_a.alphabet, a_score, b_freq)
                + (occ_a * gap_b + gap_a * occ_b) * g_ext;
            let (best_m_prev, pred_m) = argmax3(prev_m[j - 1], prev_x[j - 1], prev_y[j - 1]);
            curr_m[j] = best_m_prev + sub;

            // State X(i, j): column (i-1) of A vs gap in B at boundary j.
            let ext_scale_b = if j == n { t_ext } else { 1.0 };
            let open_x = occ_a * prof_b.open_weight[j] * g_open;
            let ext_x = occ_a * g_ext * ext_scale_b;
            let (best_x_prev, pred_x) =
                argmax3(prev_m[j] + open_x, prev_x[j], prev_y[j] + open_x);
            curr_x[j] = best_x_prev + ext_x;

            // State Y(i, j): gap in A at boundary i vs column (j-1) of B.
            let open_y = occ_b * open_a_i * g_open;
            let ext_y = occ_b * g_ext * ext_scale_a;
            let (best_y_prev, pred_y) =
                argmax3(curr_m[j - 1] + open_y, curr_x[j - 1] + open_y, curr_y[j - 1]);
            curr_y[j] = best_y_prev + ext_y;

            trace[row_off + j] = pred_m | (pred_x << 2) | (pred_y << 4);
        }

        std::mem::swap(&mut prev_m, &mut curr_m);
        std::mem::swap(&mut prev_x, &mut curr_x);
        std::mem::swap(&mut prev_y, &mut curr_y);
    }

    // Traceback from (m, n).
    let (_, mut state) = argmax3(prev_m[n], prev_x[n], prev_y[n]);
    let mut i = m;
    let mut j = n;
    let mut ops = Vec::with_capacity(m + n);

    while i > 0 || j > 0 {
        let cell = trace[i * stride + j];
        match state {
            0 => {
                ops.push(AlignOp::Match);
                state = cell & 0x03;
                i -= 1;
                j -= 1;
            }
            1 => {
                ops.push(AlignOp::GapInB);
                state = (cell >> 2) & 0x03;
                i -= 1;
            }
            _ => {
                ops.push(AlignOp::GapInA);
                state = (cell >> 4) & 0x03;
                j -= 1;
            }
        }
    }
    ops.reverse();
    ops
}

/// Banded Gotoh affine-gap profile-to-profile DP centered along the proportional diagonal.
/// Returns `None` if the optimal path touches an interior band wall, signaling a wider band or full DP.
pub fn align_profiles_banded(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
    half_band: usize,
) -> Option<Vec<AlignOp>> {
    let m = prof_a.len;
    let n = prof_b.len;
    let k = match prof_a.alphabet {
        Alphabet::Dna => DNA_ALPHA,
        Alphabet::Protein => PROT_ALPHA,
    };
    let g_open = scoring.gap_open;
    let g_ext = scoring.gap_extend;
    let t_ext = scoring.terminal_extend_scale;

    let band_stride = 2 * half_band + 1;
    let mut trace = vec![0u8; (m + 1) * band_stride];
    let mut row_lo = vec![0usize; m + 1];
    let mut row_hi = vec![0usize; m + 1];

    for i in 0..=m {
        let center = ((i as u64 * n as u64) / m.max(1) as u64) as usize;
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        row_lo[i] = lo;
        row_hi[i] = hi;
    }

    // Score rows use full length `n + 1` (only ~8-16 KB) so indexing is branch-free and fast.
    let mut prev_m = vec![NEG_INF; n + 1];
    let mut prev_x = vec![NEG_INF; n + 1];
    let mut prev_y = vec![NEG_INF; n + 1];
    let mut curr_m = vec![NEG_INF; n + 1];
    let mut curr_x = vec![NEG_INF; n + 1];
    let mut curr_y = vec![NEG_INF; n + 1];

    prev_m[0] = 0.0;
    let open_a0 = prof_a.open_weight[0];
    for j in 1..=row_hi[0] {
        let occ_b = prof_b.occ[j - 1];
        let ext_b = occ_b * g_ext * t_ext;
        if j == 1 {
            prev_y[1] = occ_b * open_a0 * g_open + ext_b;
            trace[1] = 0u8 << 4;
        } else {
            prev_y[j] = prev_y[j - 1] + ext_b;
            trace[j] = 2u8 << 4;
        }
    }

    for i in 1..=m {
        let lo = row_lo[i];
        let hi = row_hi[i];
        let prev_lo = row_lo[i - 1];
        let prev_hi = row_hi[i - 1];
        let row_off = i * band_stride;

        // Clear left sentinel just outside current band so `j - 1` reads NEG_INF at band edge.
        if lo > 0 {
            curr_m[lo - 1] = NEG_INF;
            curr_x[lo - 1] = NEG_INF;
            curr_y[lo - 1] = NEG_INF;
        }

        let occ_a = prof_a.occ[i - 1];
        let gap_a = prof_a.gap[i - 1];
        let open_a_i = prof_a.open_weight[i];
        let ext_scale_a = if i == m { t_ext } else { 1.0 };
        let a_score = &prof_a.score_vec[(i - 1) * k..i * k];

        let j_start = if lo == 0 {
            curr_m[0] = NEG_INF;
            curr_y[0] = NEG_INF;
            let ext_a0 = occ_a * g_ext * t_ext;
            if i == 1 {
                curr_x[0] = occ_a * prof_b.open_weight[0] * g_open + ext_a0;
                trace[row_off] = 0u8 << 2;
            } else {
                curr_x[0] = prev_x[0] + ext_a0;
                trace[row_off] = 1u8 << 2;
            }
            1
        } else {
            lo
        };

        for j in j_start..=hi {
            let occ_b = prof_b.occ[j - 1];
            let gap_b = prof_b.gap[j - 1];
            let b_freq = &prof_b.freq[(j - 1) * k..j * k];

            // State M(i, j): predecessor (i-1, j-1) is valid iff in previous row's band.
            let (pm_diag, px_diag, py_diag) = if j - 1 >= prev_lo && j - 1 <= prev_hi {
                (prev_m[j - 1], prev_x[j - 1], prev_y[j - 1])
            } else {
                (NEG_INF, NEG_INF, NEG_INF)
            };
            let sub = dot_score(prof_a.alphabet, a_score, b_freq)
                + (occ_a * gap_b + gap_a * occ_b) * g_ext;
            let (best_m_prev, pred_m) = argmax3(pm_diag, px_diag, py_diag);
            curr_m[j] = best_m_prev + sub;

            // State X(i, j): predecessor (i-1, j) is valid iff j <= prev_hi.
            let ext_scale_b = if j == n { t_ext } else { 1.0 };
            let open_x = occ_a * prof_b.open_weight[j] * g_open;
            let ext_x = occ_a * g_ext * ext_scale_b;
            let (pm_up, px_up, py_up) = if j >= prev_lo && j <= prev_hi {
                (prev_m[j] + open_x, prev_x[j], prev_y[j] + open_x)
            } else {
                (NEG_INF, NEG_INF, NEG_INF)
            };
            let (best_x_prev, pred_x) = argmax3(pm_up, px_up, py_up);
            curr_x[j] = best_x_prev + ext_x;

            // State Y(i, j): predecessor (i, j-1) is valid iff j > lo.
            let open_y = occ_b * open_a_i * g_open;
            let ext_y = occ_b * g_ext * ext_scale_a;
            let (best_y_prev, pred_y) = if j > lo {
                argmax3(curr_m[j - 1] + open_y, curr_x[j - 1] + open_y, curr_y[j - 1])
            } else {
                (NEG_INF, 0)
            };
            curr_y[j] = best_y_prev + ext_y;

            trace[row_off + (j - lo)] = pred_m | (pred_x << 2) | (pred_y << 4);
        }

        // Clear previous row entries outside the band before swapping? Only valid indices are read
        // because prev_lo..=prev_hi is checked explicitly above.
        std::mem::swap(&mut prev_m, &mut curr_m);
        std::mem::swap(&mut prev_x, &mut curr_x);
        std::mem::swap(&mut prev_y, &mut curr_y);
    }

    let (best_end, mut state) = argmax3(prev_m[n], prev_x[n], prev_y[n]);
    if best_end <= NEG_INF * 0.5 {
        return None;
    }

    let mut i = m;
    let mut j = n;
    let mut ops = Vec::with_capacity(m + n);

    while i > 0 || j > 0 {
        let lo = row_lo[i];
        let hi = row_hi[i];
        if j < lo || j > hi {
            return None;
        }
        // Detect if traceback touches an interior band wall (not the true matrix border).
        if i > 0 && i < m && ((j == lo && lo > 0) || (j == hi && hi < n)) {
            return None;
        }
        let cell = trace[i * band_stride + (j - lo)];
        match state {
            0 => {
                ops.push(AlignOp::Match);
                state = cell & 0x03;
                i -= 1;
                j -= 1;
            }
            1 => {
                ops.push(AlignOp::GapInB);
                state = (cell >> 2) & 0x03;
                i -= 1;
            }
            _ => {
                ops.push(AlignOp::GapInA);
                state = (cell >> 4) & 0x03;
                j -= 1;
            }
        }
    }
    ops.reverse();
    Some(ops)
}

/// Merges two sub-alignments according to the edit script `ops`.
pub fn merge_alignments(
    align_a: &[Vec<u8>],
    align_b: &[Vec<u8>],
    ops: &[AlignOp],
) -> Vec<Vec<u8>> {
    let out_len = ops.len();
    let mut merged = Vec::with_capacity(align_a.len() + align_b.len());

    for seq in align_a {
        let mut row = Vec::with_capacity(out_len);
        let mut ia = 0usize;
        for &op in ops {
            match op {
                AlignOp::Match | AlignOp::GapInB => {
                    row.push(seq[ia]);
                    ia += 1;
                }
                AlignOp::GapInA => {
                    row.push(GAP_CODE);
                }
            }
        }
        debug_assert_eq!(ia, seq.len());
        merged.push(row);
    }

    for seq in align_b {
        let mut row = Vec::with_capacity(out_len);
        let mut ib = 0usize;
        for &op in ops {
            match op {
                AlignOp::Match | AlignOp::GapInA => {
                    row.push(seq[ib]);
                    ib += 1;
                }
                AlignOp::GapInB => {
                    row.push(GAP_CODE);
                }
            }
        }
        debug_assert_eq!(ib, seq.len());
        merged.push(row);
    }

    merged
}
