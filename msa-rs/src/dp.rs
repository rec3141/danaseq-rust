//! Exact Gotoh and adaptive Banded Gotoh affine-gap profile-to-profile dynamic programming.

use crate::profile::{Profile, DNA_STRIDE, PROT_STRIDE};
use crate::scoring::{Alphabet, ScoringParams, GAP_CODE};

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

/// Reusable scratch buffers for profile-to-profile DP to avoid repeated heap allocations.
#[derive(Default)]
pub struct DpWorkspace {
    trace: Vec<u8>,
    row_lo: Vec<usize>,
    row_hi: Vec<usize>,
    prev_m: Vec<f32>,
    prev_x: Vec<f32>,
    prev_y: Vec<f32>,
    curr_m: Vec<f32>,
    curr_x: Vec<f32>,
    curr_y: Vec<f32>,
    sub_row: Vec<f32>,
}

impl DpWorkspace {
    pub fn new() -> Self {
        Self::default()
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

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn compute_sub_row_prot_avx2(
    a_score: *const f32,
    b_freq: *const f32,
    sub_out: *mut f32,
    j_start: usize,
    hi: usize,
) {
    use std::arch::x86_64::*;

    let a0 = _mm256_loadu_ps(a_score);
    let a1 = _mm256_loadu_ps(a_score.add(8));
    let a2 = _mm256_loadu_ps(a_score.add(16));

    let mut j = j_start;
    while j + 3 <= hi {
        let bp0 = b_freq.add((j - 1) * PROT_STRIDE);
        let bp1 = b_freq.add(j * PROT_STRIDE);
        let bp2 = b_freq.add((j + 1) * PROT_STRIDE);
        let bp3 = b_freq.add((j + 2) * PROT_STRIDE);

        let s0 = _mm256_fmadd_ps(
            a2,
            _mm256_loadu_ps(bp0.add(16)),
            _mm256_fmadd_ps(
                a1,
                _mm256_loadu_ps(bp0.add(8)),
                _mm256_mul_ps(a0, _mm256_loadu_ps(bp0)),
            ),
        );
        let s1 = _mm256_fmadd_ps(
            a2,
            _mm256_loadu_ps(bp1.add(16)),
            _mm256_fmadd_ps(
                a1,
                _mm256_loadu_ps(bp1.add(8)),
                _mm256_mul_ps(a0, _mm256_loadu_ps(bp1)),
            ),
        );
        let s2 = _mm256_fmadd_ps(
            a2,
            _mm256_loadu_ps(bp2.add(16)),
            _mm256_fmadd_ps(
                a1,
                _mm256_loadu_ps(bp2.add(8)),
                _mm256_mul_ps(a0, _mm256_loadu_ps(bp2)),
            ),
        );
        let s3 = _mm256_fmadd_ps(
            a2,
            _mm256_loadu_ps(bp3.add(16)),
            _mm256_fmadd_ps(
                a1,
                _mm256_loadu_ps(bp3.add(8)),
                _mm256_mul_ps(a0, _mm256_loadu_ps(bp3)),
            ),
        );

        let h01 = _mm256_hadd_ps(s0, s1);
        let h23 = _mm256_hadd_ps(s2, s3);
        let h = _mm256_hadd_ps(h01, h23);
        let sums = _mm_add_ps(_mm256_castps256_ps128(h), _mm256_extractf128_ps(h, 1));
        _mm_storeu_ps(sub_out.add(j), sums);
        j += 4;
    }

    while j <= hi {
        let bp = b_freq.add((j - 1) * PROT_STRIDE);
        let s = _mm256_fmadd_ps(
            a2,
            _mm256_loadu_ps(bp.add(16)),
            _mm256_fmadd_ps(
                a1,
                _mm256_loadu_ps(bp.add(8)),
                _mm256_mul_ps(a0, _mm256_loadu_ps(bp)),
            ),
        );
        let v4 = _mm_add_ps(_mm256_castps256_ps128(s), _mm256_extractf128_ps(s, 1));
        let v2 = _mm_add_ps(v4, _mm_movehl_ps(v4, v4));
        let v1 = _mm_add_ss(v2, _mm_shuffle_ps(v2, v2, 1));
        *sub_out.add(j) = _mm_cvtss_f32(v1);
        j += 1;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn compute_sub_row_dna_avx2(
    a_score: *const f32,
    b_freq: *const f32,
    sub_out: *mut f32,
    j_start: usize,
    hi: usize,
) {
    use std::arch::x86_64::*;

    let a0 = _mm256_loadu_ps(a_score);
    let mut j = j_start;
    while j + 3 <= hi {
        let bp0 = b_freq.add((j - 1) * DNA_STRIDE);
        let bp1 = b_freq.add(j * DNA_STRIDE);
        let bp2 = b_freq.add((j + 1) * DNA_STRIDE);
        let bp3 = b_freq.add((j + 2) * DNA_STRIDE);

        let s0 = _mm256_mul_ps(a0, _mm256_loadu_ps(bp0));
        let s1 = _mm256_mul_ps(a0, _mm256_loadu_ps(bp1));
        let s2 = _mm256_mul_ps(a0, _mm256_loadu_ps(bp2));
        let s3 = _mm256_mul_ps(a0, _mm256_loadu_ps(bp3));

        let h01 = _mm256_hadd_ps(s0, s1);
        let h23 = _mm256_hadd_ps(s2, s3);
        let h = _mm256_hadd_ps(h01, h23);
        let sums = _mm_add_ps(_mm256_castps256_ps128(h), _mm256_extractf128_ps(h, 1));
        _mm_storeu_ps(sub_out.add(j), sums);
        j += 4;
    }

    while j <= hi {
        let bp = b_freq.add((j - 1) * DNA_STRIDE);
        let s = _mm256_mul_ps(a0, _mm256_loadu_ps(bp));
        let v4 = _mm_add_ps(_mm256_castps256_ps128(s), _mm256_extractf128_ps(s, 1));
        let v2 = _mm_add_ps(v4, _mm_movehl_ps(v4, v4));
        let v1 = _mm_add_ss(v2, _mm_shuffle_ps(v2, v2, 1));
        *sub_out.add(j) = _mm_cvtss_f32(v1);
        j += 1;
    }
}

#[inline]
fn compute_sub_row(
    prof_a: &Profile,
    prof_b: &Profile,
    i: usize,
    j_start: usize,
    hi: usize,
    sub_row: &mut [f32],
    use_avx2_fma: bool,
) {
    if j_start > hi {
        return;
    }
    let stride = prof_a.stride;
    let a_score = &prof_a.score_vec[(i - 1) * stride..i * stride];

    if let Some(b_codes) = prof_b.single_seq.as_deref() {
        let gap_term = a_score[prof_a.alpha_size];
        for j in j_start..=hi {
            sub_row[j] = a_score[b_codes[j - 1] as usize] + gap_term;
        }
        return;
    }

    match prof_a.alphabet {
        Alphabet::Protein => {
            #[cfg(target_arch = "x86_64")]
            if use_avx2_fma {
                unsafe {
                    compute_sub_row_prot_avx2(
                        a_score.as_ptr(),
                        prof_b.freq.as_ptr(),
                        sub_row.as_mut_ptr(),
                        j_start,
                        hi,
                    );
                }
                return;
            }
            let _ = use_avx2_fma;
            for j in j_start..=hi {
                let b_freq = &prof_b.freq[(j - 1) * PROT_STRIDE..j * PROT_STRIDE];
                let mut s0 = 0.0f32;
                let mut s1 = 0.0f32;
                let mut s2 = 0.0f32;
                let mut s3 = 0.0f32;
                for idx in (0..PROT_STRIDE).step_by(4) {
                    s0 += a_score[idx] * b_freq[idx];
                    s1 += a_score[idx + 1] * b_freq[idx + 1];
                    s2 += a_score[idx + 2] * b_freq[idx + 2];
                    s3 += a_score[idx + 3] * b_freq[idx + 3];
                }
                sub_row[j] = (s0 + s1) + (s2 + s3);
            }
        }
        Alphabet::Dna => {
            #[cfg(target_arch = "x86_64")]
            if use_avx2_fma {
                unsafe {
                    compute_sub_row_dna_avx2(
                        a_score.as_ptr(),
                        prof_b.freq.as_ptr(),
                        sub_row.as_mut_ptr(),
                        j_start,
                        hi,
                    );
                }
                return;
            }
            let _ = use_avx2_fma;
            for j in j_start..=hi {
                let b_freq = &prof_b.freq[(j - 1) * DNA_STRIDE..j * DNA_STRIDE];
                sub_row[j] = (a_score[0] * b_freq[0] + a_score[1] * b_freq[1])
                    + (a_score[2] * b_freq[2] + a_score[3] * b_freq[3])
                    + (a_score[4] * b_freq[4] + a_score[5] * b_freq[5])
                    + (a_score[6] * b_freq[6] + a_score[7] * b_freq[7]);
            }
        }
    }
}

#[inline]
fn has_avx2_fma() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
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
    let mut ws = DpWorkspace::new();
    align_subalignments_with_ws(align_a, align_b, scoring, branch_dist, band_cfg, &mut ws)
}

/// Aligns two sub-alignments using a caller-owned reusable `DpWorkspace`.
pub fn align_subalignments_with_ws(
    align_a: &[Vec<u8>],
    align_b: &[Vec<u8>],
    scoring: &ScoringParams,
    branch_dist: f32,
    band_cfg: BandConfig,
    ws: &mut DpWorkspace,
) -> Vec<Vec<u8>> {
    let prof_a = Profile::from_alignment(align_a, scoring, true);
    let prof_b = Profile::from_alignment(align_b, scoring, false);
    let ops = align_profiles_with_ws(&prof_a, &prof_b, scoring, branch_dist, band_cfg, ws);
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
    let mut ws = DpWorkspace::new();
    align_profiles_with_ws(prof_a, prof_b, scoring, branch_dist, band_cfg, &mut ws)
}

/// Computes the optimal edit script aligning `prof_a` and `prof_b` using a reusable `DpWorkspace`.
pub fn align_profiles_with_ws(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
    branch_dist: f32,
    band_cfg: BandConfig,
    ws: &mut DpWorkspace,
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
            // Use full exact DP for short or highly divergent profiles; banded DP with automatic
            // widening and full-DP fallback otherwise.
            if max_len <= 192 || branch_dist > 0.75 || min_len * 2 < max_len {
                None
            } else {
                let len_diff = m.abs_diff(n);
                let w = ((max_len as f32 * 0.14) as usize)
                    .max(64)
                    .max(len_diff + 32);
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
            if let Some(ops) = align_profiles_banded_with_ws(prof_a, prof_b, scoring, half_band, ws)
            {
                return ops;
            }
            half_band *= 2;
        }
    }

    align_profiles_full_with_ws(prof_a, prof_b, scoring, ws)
}

/// Exact full-matrix Gotoh affine-gap profile-to-profile dynamic programming.
pub fn align_profiles_full(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
) -> Vec<AlignOp> {
    let mut ws = DpWorkspace::new();
    align_profiles_full_with_ws(prof_a, prof_b, scoring, &mut ws)
}

pub fn align_profiles_full_with_ws(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
    ws: &mut DpWorkspace,
) -> Vec<AlignOp> {
    let m = prof_a.len;
    let n = prof_b.len;
    let g_open = scoring.gap_open;
    let g_ext = scoring.gap_extend;
    let t_ext = scoring.terminal_extend_scale;
    let use_avx2_fma = has_avx2_fma();

    let stride = n + 1;
    let trace_len = (m + 1) * stride;
    ws.trace.resize(trace_len, 0);

    ws.prev_m.clear();
    ws.prev_m.resize(stride, NEG_INF);
    ws.prev_x.clear();
    ws.prev_x.resize(stride, NEG_INF);
    ws.prev_y.clear();
    ws.prev_y.resize(stride, NEG_INF);
    ws.curr_m.resize(stride, NEG_INF);
    ws.curr_x.resize(stride, NEG_INF);
    ws.curr_y.resize(stride, NEG_INF);
    ws.sub_row.resize(stride, 0.0);

    ws.prev_m[0] = 0.0;

    // Row i = 0: leading terminal gap in A across columns of B.
    let open_a0 = prof_a.open_weight[0];
    for j in 1..=n {
        let occ_b = prof_b.occ[j - 1];
        let ext_b = occ_b * g_ext * t_ext;
        if j == 1 {
            ws.prev_y[1] = occ_b * open_a0 * g_open + ext_b;
            ws.trace[1] = 0u8 << 4; // Y -> M
        } else {
            ws.prev_y[j] = ws.prev_y[j - 1] + ext_b;
            ws.trace[j] = 2u8 << 4; // Y -> Y
        }
    }

    let b_occ = &prof_b.occ;
    let b_open_weight = &prof_b.open_weight;

    for i in 1..=m {
        let row_off = i * stride;
        let occ_a = prof_a.occ[i - 1];
        let open_a_i = prof_a.open_weight[i];
        let ext_scale_a = if i == m { t_ext } else { 1.0 };

        compute_sub_row(prof_a, prof_b, i, 1, n, &mut ws.sub_row, use_avx2_fma);

        // Column j = 0: leading terminal gap in B.
        ws.curr_m[0] = NEG_INF;
        ws.curr_y[0] = NEG_INF;
        let ext_a0 = occ_a * g_ext * t_ext;
        let cx0 = if i == 1 {
            ws.trace[row_off] = 0u8 << 2; // X -> M
            occ_a * b_open_weight[0] * g_open + ext_a0
        } else {
            ws.trace[row_off] = 1u8 << 2; // X -> X
            ws.prev_x[0] + ext_a0
        };
        ws.curr_x[0] = cx0;

        let occ_a_g_open = occ_a * g_open;
        let ext_x_int = occ_a * g_ext;
        let ext_x_term = ext_x_int * t_ext;
        let open_a_i_g_open = open_a_i * g_open;
        let g_ext_scale_a = g_ext * ext_scale_a;

        let mut cm_prev = NEG_INF;
        let mut cx_prev = cx0;
        let mut cy_prev = NEG_INF;

        let prev_m = &ws.prev_m;
        let prev_x = &ws.prev_x;
        let prev_y = &ws.prev_y;
        let curr_m = &mut ws.curr_m;
        let curr_x = &mut ws.curr_x;
        let curr_y = &mut ws.curr_y;
        let sub_row = &ws.sub_row;
        let trace_row = &mut ws.trace[row_off..row_off + stride];

        for j in 1..=n {
            let (best_m_prev, pred_m) = argmax3(prev_m[j - 1], prev_x[j - 1], prev_y[j - 1]);
            let cm = best_m_prev + sub_row[j];

            let open_x = occ_a_g_open * b_open_weight[j];
            let ext_x = if j == n { ext_x_term } else { ext_x_int };
            let (best_x_prev, pred_x) =
                argmax3(prev_m[j] + open_x, prev_x[j], prev_y[j] + open_x);
            let cx = best_x_prev + ext_x;

            let occ_b = b_occ[j - 1];
            let open_y = occ_b * open_a_i_g_open;
            let ext_y = occ_b * g_ext_scale_a;
            let (best_y_prev, pred_y) = argmax3(cm_prev + open_y, cx_prev + open_y, cy_prev);
            let cy = best_y_prev + ext_y;

            curr_m[j] = cm;
            curr_x[j] = cx;
            curr_y[j] = cy;
            cm_prev = cm;
            cx_prev = cx;
            cy_prev = cy;

            trace_row[j] = pred_m | (pred_x << 2) | (pred_y << 4);
        }

        std::mem::swap(&mut ws.prev_m, &mut ws.curr_m);
        std::mem::swap(&mut ws.prev_x, &mut ws.curr_x);
        std::mem::swap(&mut ws.prev_y, &mut ws.curr_y);
    }

    // Traceback from (m, n).
    let (_, mut state) = argmax3(ws.prev_m[n], ws.prev_x[n], ws.prev_y[n]);
    let mut i = m;
    let mut j = n;
    let mut ops = Vec::with_capacity(m + n);

    while i > 0 || j > 0 {
        let cell = ws.trace[i * stride + j];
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
    let mut ws = DpWorkspace::new();
    align_profiles_banded_with_ws(prof_a, prof_b, scoring, half_band, &mut ws)
}

pub fn align_profiles_banded_with_ws(
    prof_a: &Profile,
    prof_b: &Profile,
    scoring: &ScoringParams,
    half_band: usize,
    ws: &mut DpWorkspace,
) -> Option<Vec<AlignOp>> {
    let m = prof_a.len;
    let n = prof_b.len;
    let g_open = scoring.gap_open;
    let g_ext = scoring.gap_extend;
    let t_ext = scoring.terminal_extend_scale;
    let use_avx2_fma = has_avx2_fma();

    let band_stride = 2 * half_band + 1;
    let trace_len = (m + 1) * band_stride;
    ws.trace.resize(trace_len, 0);
    ws.row_lo.resize(m + 1, 0);
    ws.row_hi.resize(m + 1, 0);

    for i in 0..=m {
        let center = ((i as u64 * n as u64) / m.max(1) as u64) as usize;
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        ws.row_lo[i] = lo;
        ws.row_hi[i] = hi;
    }

    // Score rows use full length `n + 1` initialized to `NEG_INF` so all reads outside the
    // monotonically advancing band hit `NEG_INF` without per-cell boundary branches.
    let stride = n + 1;
    ws.prev_m.clear();
    ws.prev_m.resize(stride, NEG_INF);
    ws.prev_x.clear();
    ws.prev_x.resize(stride, NEG_INF);
    ws.prev_y.clear();
    ws.prev_y.resize(stride, NEG_INF);
    ws.curr_m.clear();
    ws.curr_m.resize(stride, NEG_INF);
    ws.curr_x.clear();
    ws.curr_x.resize(stride, NEG_INF);
    ws.curr_y.clear();
    ws.curr_y.resize(stride, NEG_INF);
    ws.sub_row.resize(stride, 0.0);

    ws.prev_m[0] = 0.0;
    let open_a0 = prof_a.open_weight[0];
    let hi0 = ws.row_hi[0];
    for j in 1..=hi0 {
        let occ_b = prof_b.occ[j - 1];
        let ext_b = occ_b * g_ext * t_ext;
        if j == 1 {
            ws.prev_y[1] = occ_b * open_a0 * g_open + ext_b;
            ws.trace[1] = 0u8 << 4;
        } else {
            ws.prev_y[j] = ws.prev_y[j - 1] + ext_b;
            ws.trace[j] = 2u8 << 4;
        }
    }

    let b_occ = &prof_b.occ;
    let b_open_weight = &prof_b.open_weight;

    for i in 1..=m {
        let lo = ws.row_lo[i];
        let hi = ws.row_hi[i];
        let prev_lo = ws.row_lo[i - 1];
        let row_off = i * band_stride;

        // Clear left sentinel outside previous band so diagonal lookup `j - 1` at `j == prev_lo`
        // reads `NEG_INF`. Right-side entries beyond `row_hi[i - 1]` remain `NEG_INF` by monotonicity.
        if prev_lo > 0 {
            ws.prev_m[prev_lo - 1] = NEG_INF;
            ws.prev_x[prev_lo - 1] = NEG_INF;
            ws.prev_y[prev_lo - 1] = NEG_INF;
        }

        let occ_a = prof_a.occ[i - 1];
        let open_a_i = prof_a.open_weight[i];
        let ext_scale_a = if i == m { t_ext } else { 1.0 };

        let (j_start, mut cm_prev, mut cx_prev, mut cy_prev) = if lo == 0 {
            ws.curr_m[0] = NEG_INF;
            ws.curr_y[0] = NEG_INF;
            let ext_a0 = occ_a * g_ext * t_ext;
            let cx0 = if i == 1 {
                ws.trace[row_off] = 0u8 << 2;
                occ_a * b_open_weight[0] * g_open + ext_a0
            } else {
                ws.trace[row_off] = 1u8 << 2;
                ws.prev_x[0] + ext_a0
            };
            ws.curr_x[0] = cx0;
            (1usize, NEG_INF, cx0, NEG_INF)
        } else {
            (lo, NEG_INF, NEG_INF, NEG_INF)
        };

        compute_sub_row(prof_a, prof_b, i, j_start, hi, &mut ws.sub_row, use_avx2_fma);

        let occ_a_g_open = occ_a * g_open;
        let ext_x_int = occ_a * g_ext;
        let ext_x_term = ext_x_int * t_ext;
        let open_a_i_g_open = open_a_i * g_open;
        let g_ext_scale_a = g_ext * ext_scale_a;

        let prev_m = &ws.prev_m;
        let prev_x = &ws.prev_x;
        let prev_y = &ws.prev_y;
        let curr_m = &mut ws.curr_m;
        let curr_x = &mut ws.curr_x;
        let curr_y = &mut ws.curr_y;
        let sub_row = &ws.sub_row;
        let trace_row = &mut ws.trace[row_off..row_off + band_stride];

        for j in j_start..=hi {
            let (best_m_prev, pred_m) = argmax3(prev_m[j - 1], prev_x[j - 1], prev_y[j - 1]);
            let cm = best_m_prev + sub_row[j];

            let open_x = occ_a_g_open * b_open_weight[j];
            let ext_x = if j == n { ext_x_term } else { ext_x_int };
            let (best_x_prev, pred_x) =
                argmax3(prev_m[j] + open_x, prev_x[j], prev_y[j] + open_x);
            let cx = best_x_prev + ext_x;

            let occ_b = b_occ[j - 1];
            let open_y = occ_b * open_a_i_g_open;
            let ext_y = occ_b * g_ext_scale_a;
            let (best_y_prev, pred_y) = argmax3(cm_prev + open_y, cx_prev + open_y, cy_prev);
            let cy = best_y_prev + ext_y;

            curr_m[j] = cm;
            curr_x[j] = cx;
            curr_y[j] = cy;
            cm_prev = cm;
            cx_prev = cx;
            cy_prev = cy;

            trace_row[j - lo] = pred_m | (pred_x << 2) | (pred_y << 4);
        }

        std::mem::swap(&mut ws.prev_m, &mut ws.curr_m);
        std::mem::swap(&mut ws.prev_x, &mut ws.curr_x);
        std::mem::swap(&mut ws.prev_y, &mut ws.curr_y);
    }

    let (best_end, mut state) = argmax3(ws.prev_m[n], ws.prev_x[n], ws.prev_y[n]);
    if best_end <= NEG_INF * 0.5 {
        return None;
    }

    let mut i = m;
    let mut j = n;
    let mut ops = Vec::with_capacity(m + n);

    while i > 0 || j > 0 {
        let lo = ws.row_lo[i];
        let hi = ws.row_hi[i];
        if j < lo || j > hi {
            return None;
        }
        // Detect if traceback touches an interior band wall (not the true matrix border).
        if i > 0 && i < m && ((j == lo && lo > 0) || (j == hi && hi < n)) {
            return None;
        }
        let cell = ws.trace[i * band_stride + (j - lo)];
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
