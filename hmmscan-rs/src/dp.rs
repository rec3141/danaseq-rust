//! HMMER3 Plan-7 3-stage acceleration pipeline (MSV -> Viterbi -> Forward)
//! plus Backward, Null2 composition bias correction, and domain envelope evaluation.

use std::sync::OnceLock;

use crate::fasta::ALPH_SIZE;
use crate::hmm::{Align16U8, Align32F32, Align32U8, EvdStats, Profile, NEG_INF};

const INV_LN2: f64 = std::f64::consts::LOG2_E;
const INV_LN2_F32: f32 = std::f64::consts::LOG2_E as f32;

/// HMMER3 Null2 prior weight (`p7_NULL2_OMEGA = 1/256`).
const NULL2_OMEGA: f64 = 1.0 / 256.0;

/// Fast `ln(1 + exp(-x))` lookup table for Stage 3 Forward (8193 entries = 32 KB, fits in L1 cache).
const LOGSUM_MAX_DIFF: f32 = 16.0;
const LOGSUM_SCALE: f32 = 512.0;
const LOGSUM_TBL_LEN: usize = (LOGSUM_MAX_DIFF * LOGSUM_SCALE) as usize + 1;

static LOGSUM_LUT: OnceLock<Box<[f32; LOGSUM_TBL_LEN]>> = OnceLock::new();

#[inline]
fn logsum_lut() -> &'static [f32; LOGSUM_TBL_LEN] {
    LOGSUM_LUT.get_or_init(|| {
        let mut tbl = Box::new([0.0_f32; LOGSUM_TBL_LEN]);
        for (i, slot) in tbl.iter_mut().enumerate() {
            let d = (i as f64) / (LOGSUM_SCALE as f64);
            *slot = (-d).exp().ln_1p() as f32;
        }
        tbl[LOGSUM_TBL_LEN - 1] = 0.0;
        tbl
    })
}

/// Branchless table-backed `log(exp(a) + exp(b))` for Forward and Backward DP.
#[inline(always)]
pub fn logsumexp_fast(a: f32, b: f32, lut: &[f32; LOGSUM_TBL_LEN]) -> f32 {
    let hi = if a > b { a } else { b };
    let lo = if a > b { b } else { a };
    let diff = (hi - lo).min(LOGSUM_MAX_DIFF).max(0.0);
    let idx = (diff * LOGSUM_SCALE) as usize;
    hi + unsafe { *lut.get_unchecked(idx) }
}

/// Exact `f64` `log(exp(a) + exp(b))` used in Null2 bias correction.
#[inline(always)]
pub fn logsumexp_exact(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    if a >= b {
        let d = b - a;
        if d < -40.0 { a } else { a + d.exp().ln_1p() }
    } else {
        let d = a - b;
        if d < -40.0 { b } else { b + d.exp().ln_1p() }
    }
}

/// HMMER3 Null1 model log-probability in nats for a sequence of length `L`.
#[inline(always)]
pub fn null1_nats(len: usize) -> f64 {
    let l = len as f64;
    let p1 = l / (l + 1.0);
    l * p1.ln() + (1.0 - p1).ln()
}

/// Cached `(msv_null_offset_bits(l), msv_tjb_bits(l))` for common sequence lengths `l < 2048`
/// so Stage 1 MSV avoids 5 transcendental `ln`/`log2` calls per `(model, protein)` pair.
const MSV_LEN_LUT_SIZE: usize = 2048;
static MSV_LEN_LUT: OnceLock<Box<[(f32, f32); MSV_LEN_LUT_SIZE]>> = OnceLock::new();

#[inline]
fn msv_len_lut() -> &'static [(f32, f32); MSV_LEN_LUT_SIZE] {
    MSV_LEN_LUT.get_or_init(|| {
        let mut tbl = Box::new([(0.0_f32, 0.0_f32); MSV_LEN_LUT_SIZE]);
        for l in 1..MSV_LEN_LUT_SIZE {
            let lf = l as f64;
            let loop_p = lf / (lf + 3.0);
            let move_p = 3.0 / (lf + 3.0);
            let model_null = lf * loop_p.ln() + 2.0 * move_p.ln();
            let null_off = ((model_null - null1_nats(l)) * INV_LN2) as f32;
            let tjb = ((lf + 3.0) / 3.0).log2() as f32;
            tbl[l] = (null_off, tjb);
        }
        tbl
    })
}

/// Length-dependent `N/C/J` vs Null1 offset and `J -> B` move penalty in bits for MSV calibration.
#[inline(always)]
fn msv_len_params(len: usize) -> (f32, f32) {
    if len < MSV_LEN_LUT_SIZE {
        return unsafe { *msv_len_lut().get_unchecked(len) };
    }
    let l = len as f64;
    let loop_p = l / (l + 3.0);
    let move_p = 3.0 / (l + 3.0);
    let model_null = l * loop_p.ln() + 2.0 * move_p.ln();
    let null_off = ((model_null - null1_nats(len)) * INV_LN2) as f32;
    let tjb = ((l + 3.0) / 3.0).log2() as f32;
    (null_off, tjb)
}

#[inline(always)]
fn msv_null_offset_bits(len: usize) -> f32 {
    msv_len_params(len).0
}

#[inline(always)]
fn msv_tjb_bits(len: usize) -> f32 {
    msv_len_params(len).1
}

/// Gumbel survival function `P(S >= x) = 1 - exp(-exp(-lambda * (x - mu)))`.
#[inline(always)]
pub fn gumbel_pvalue(score_bits: f64, stats: EvdStats) -> f64 {
    let z = stats.lambda * (score_bits - stats.param1);
    if z > 500.0 {
        return 0.0;
    }
    if z < -20.0 {
        return 1.0;
    }
    let e = (-z).exp();
    if e < 1e-6 {
        // First-order Taylor expansion avoids catastrophic cancellation for tiny P-values.
        e * (1.0 - 0.5 * e)
    } else {
        -((-e).exp_m1())
    }
}

/// Inverse Gumbel survival function: minimum bitscore achieving `P(S >= x) <= p_thresh`.
#[inline(always)]
pub fn gumbel_inv_pvalue(p_thresh: f64, stats: EvdStats) -> f64 {
    if p_thresh >= 1.0 {
        return f64::NEG_INFINITY;
    }
    if p_thresh <= 0.0 {
        return f64::INFINITY;
    }
    let inner = -((1.0 - p_thresh).ln());
    stats.param1 - inner.ln() / stats.lambda
}

/// Exponential survival function `P(S >= x) = min(1, exp(-lambda * (x - tau)))` for Forward.
#[inline(always)]
pub fn exp_pvalue(score_bits: f64, stats: EvdStats) -> f64 {
    if score_bits <= stats.param1 {
        return 1.0;
    }
    let z = stats.lambda * (score_bits - stats.param1);
    if z > 745.0 {
        0.0
    } else {
        (-z).exp()
    }
}

/// Result of Stage 1 MSV prefilter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MsvOutcome {
    /// Quantized accumulator saturated (unconditionally passes Stage 1).
    Overflow,
    /// Calibrated MSV score in bits.
    Score(f32),
}

/// Detailed post-processed hit statistics for a sequence passing Stage 3 Forward.
#[derive(Debug, Clone)]
pub struct HitEval {
    pub raw_fwd_bits: f64,
    pub seq_score: f64,
    pub seq_bias: f64,
    pub seq_evalue: f64,
    pub dom_score: f64,
    pub dom_bias: f64,
    pub dom_evalue: f64,
    pub exp_dom: f64,
    pub reg: u32,
    pub clu: u32,
    pub ov: u32,
    pub env: u32,
    pub dom: u32,
    pub rep: u32,
    pub inc: u32,
}

/// Reusable per-thread DP scratch buffers so hot loops perform zero heap allocations.
pub struct DpWorkspace {
    msv_dp32: Vec<Align32U8>,
    msv_dp16: Vec<Align16U8>,
    msv_scalar: Vec<f32>,

    vit_m8: Vec<Align32F32>,
    vit_i8: Vec<Align32F32>,
    vit_d8: Vec<Align32F32>,
    vit_m_prev: Vec<f32>,
    vit_i_prev: Vec<f32>,
    vit_d_prev: Vec<f32>,
    vit_m_cur: Vec<f32>,
    vit_i_cur: Vec<f32>,
    vit_d_cur: Vec<f32>,

    fwd_m_prev: Vec<f32>,
    fwd_i_prev: Vec<f32>,
    fwd_d_prev: Vec<f32>,
    fwd_m_cur: Vec<f32>,
    fwd_i_cur: Vec<f32>,
    fwd_d_cur: Vec<f32>,

    // Full Forward + Backward matrices for scalar fallback post-processing.
    fb_fm: Vec<f32>,
    fb_fi: Vec<f32>,
    fb_fd: Vec<f32>,
    fb_bm: Vec<f32>,
    fb_bi: Vec<f32>,
    fb_bd: Vec<f32>,
    fb_fn: Vec<f32>,
    fb_fb: Vec<f32>,
    fb_fe: Vec<f32>,
    fb_fj: Vec<f32>,
    fb_fc: Vec<f32>,
    fb_be: Vec<f32>,
    p_align: Vec<f32>,
    p_j: Vec<f32>,

    // Striped AVX2 probability-space Forward/Backward buffers (`(L+1) * q8` for FM/FI, `q8` for 1-row B).
    fb_fm8: Vec<Align32F32>,
    fb_fi8: Vec<Align32F32>,
    fb_scales: Vec<f32>,
    bwd_bm8: Vec<Align32F32>,
    bwd_bi8: Vec<Align32F32>,
    bwd_bd8: Vec<Align32F32>,
    bwd_vm8: Vec<Align32F32>,
    null2_pm8: Vec<Align32F32>,
    null2_pm_scalar: Vec<f64>,
}

impl DpWorkspace {
    pub fn new(max_m: usize) -> Self {
        let m1 = max_m + 1;
        let q32 = (max_m + 31) / 32;
        let q16 = (max_m + 15) / 16;
        let q8 = (max_m + 7) / 8;
        Self {
            msv_dp32: vec![Align32U8([0u8; 32]); q32.max(1)],
            msv_dp16: vec![Align16U8([0u8; 16]); q16.max(1)],
            msv_scalar: vec![0.0_f32; m1],
            vit_m8: vec![Align32F32([NEG_INF; 8]); q8.max(1)],
            vit_i8: vec![Align32F32([NEG_INF; 8]); q8.max(1)],
            vit_d8: vec![Align32F32([NEG_INF; 8]); q8.max(1)],
            vit_m_prev: vec![NEG_INF; m1],
            vit_i_prev: vec![NEG_INF; m1],
            vit_d_prev: vec![NEG_INF; m1],
            vit_m_cur: vec![NEG_INF; m1],
            vit_i_cur: vec![NEG_INF; m1],
            vit_d_cur: vec![NEG_INF; m1],
            fwd_m_prev: vec![NEG_INF; m1],
            fwd_i_prev: vec![NEG_INF; m1],
            fwd_d_prev: vec![NEG_INF; m1],
            fwd_m_cur: vec![NEG_INF; m1],
            fwd_i_cur: vec![NEG_INF; m1],
            fwd_d_cur: vec![NEG_INF; m1],
            fb_fm: Vec::new(),
            fb_fi: Vec::new(),
            fb_fd: Vec::new(),
            fb_bm: Vec::new(),
            fb_bi: Vec::new(),
            fb_bd: Vec::new(),
            fb_fn: Vec::new(),
            fb_fb: Vec::new(),
            fb_fe: Vec::new(),
            fb_fj: Vec::new(),
            fb_fc: Vec::new(),
            fb_be: Vec::new(),
            p_align: Vec::new(),
            p_j: Vec::new(),
            fb_fm8: Vec::new(),
            fb_fi8: Vec::new(),
            fb_scales: Vec::new(),
            bwd_bm8: vec![Align32F32([0.0; 8]); q8.max(1)],
            bwd_bi8: vec![Align32F32([0.0; 8]); q8.max(1)],
            bwd_bd8: vec![Align32F32([0.0; 8]); q8.max(1)],
            bwd_vm8: vec![Align32F32([0.0; 8]); q8.max(1)],
            null2_pm8: vec![Align32F32([0.0; 8]); q8.max(1)],
            null2_pm_scalar: vec![0.0_f64; m1],
        }
    }

    fn ensure_m(&mut self, m: usize) {
        let m1 = m + 1;
        let q32 = (m + 31) / 32;
        let q16 = (m + 15) / 16;
        let q8 = (m + 7) / 8;
        if self.msv_dp32.len() < q32 {
            self.msv_dp32.resize(q32, Align32U8([0u8; 32]));
        }
        if self.msv_dp16.len() < q16 {
            self.msv_dp16.resize(q16, Align16U8([0u8; 16]));
        }
        if self.msv_scalar.len() < m1 {
            self.msv_scalar.resize(m1, 0.0);
        }
        if self.vit_m8.len() < q8 {
            self.vit_m8.resize(q8, Align32F32([NEG_INF; 8]));
            self.vit_i8.resize(q8, Align32F32([NEG_INF; 8]));
            self.vit_d8.resize(q8, Align32F32([NEG_INF; 8]));
            self.bwd_bm8.resize(q8, Align32F32([0.0; 8]));
            self.bwd_bi8.resize(q8, Align32F32([0.0; 8]));
            self.bwd_bd8.resize(q8, Align32F32([0.0; 8]));
            self.bwd_vm8.resize(q8, Align32F32([0.0; 8]));
            self.null2_pm8.resize(q8, Align32F32([0.0; 8]));
        }
        if self.fwd_m_prev.len() < m1 {
            self.vit_m_prev.resize(m1, NEG_INF);
            self.vit_i_prev.resize(m1, NEG_INF);
            self.vit_d_prev.resize(m1, NEG_INF);
            self.vit_m_cur.resize(m1, NEG_INF);
            self.vit_i_cur.resize(m1, NEG_INF);
            self.vit_d_cur.resize(m1, NEG_INF);
            self.fwd_m_prev.resize(m1, NEG_INF);
            self.fwd_i_prev.resize(m1, NEG_INF);
            self.fwd_d_prev.resize(m1, NEG_INF);
            self.fwd_m_cur.resize(m1, NEG_INF);
            self.fwd_i_cur.resize(m1, NEG_INF);
            self.fwd_d_cur.resize(m1, NEG_INF);
            self.null2_pm_scalar.resize(m1, 0.0);
        }
    }

    fn ensure_fb(&mut self, l: usize, m: usize) {
        let cells = (l + 1) * (m + 1);
        if self.fb_fm.len() < cells {
            self.fb_fm.resize(cells, NEG_INF);
            self.fb_fi.resize(cells, NEG_INF);
            self.fb_fd.resize(cells, NEG_INF);
            self.fb_bm.resize(cells, NEG_INF);
            self.fb_bi.resize(cells, NEG_INF);
            self.fb_bd.resize(cells, NEG_INF);
        }
        if self.fb_fn.len() < l + 1 {
            self.fb_fn.resize(l + 1, NEG_INF);
            self.fb_fb.resize(l + 1, NEG_INF);
            self.fb_fe.resize(l + 1, NEG_INF);
            self.fb_fj.resize(l + 1, NEG_INF);
            self.fb_fc.resize(l + 1, NEG_INF);
            self.fb_be.resize(l + 1, NEG_INF);
            self.p_align.resize(l + 1, 0.0);
            self.p_j.resize(l + 1, 0.0);
        }
    }

    #[cfg(target_arch = "x86_64")]
    fn ensure_fb_avx2(&mut self, l: usize, q8: usize) {
        let blocks = (l + 1) * q8;
        if self.fb_fm8.len() < blocks {
            self.fb_fm8.resize(blocks, Align32F32([0.0; 8]));
            self.fb_fi8.resize(blocks, Align32F32([0.0; 8]));
        }
        if self.fb_scales.len() < l + 1 {
            self.fb_scales.resize(l + 1, 1.0);
        }
        if self.fb_fn.len() < l + 1 {
            self.fb_fn.resize(l + 1, 0.0);
            self.fb_fb.resize(l + 1, 0.0);
            self.fb_fe.resize(l + 1, 0.0);
            self.fb_fj.resize(l + 1, 0.0);
            self.fb_fc.resize(l + 1, 0.0);
            self.fb_be.resize(l + 1, 0.0);
            self.p_align.resize(l + 1, 0.0);
            self.p_j.resize(l + 1, 0.0);
        }
    }
}

/// Stage 1 MSV prefilter with automatic AVX2 / SSE2 / scalar dispatch.
#[inline]
pub fn msv_score(
    prof: &Profile,
    seq: &[u8],
    ws: &mut DpWorkspace,
    pass_thresh_bits: f32,
) -> MsvOutcome {
    if seq.is_empty() || prof.length == 0 {
        return MsvOutcome::Score(NEG_INF);
    }
    ws.ensure_m(prof.length);

    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            return unsafe { msv_avx2(prof, seq, ws, pass_thresh_bits) };
        }
        if is_x86_feature_detected!("sse2") {
            return unsafe { msv_sse2(prof, seq, ws, pass_thresh_bits) };
        }
    }

    MsvOutcome::Score(msv_score_scalar(prof, seq, ws))
}

/// Portable scalar `f32` Multi-Segment Ungapped Viterbi (reference & fallback).
pub fn msv_score_scalar(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f32 {
    let m = prof.length;
    let l = seq.len();
    if l == 0 || m == 0 {
        return NEG_INF;
    }
    ws.ensure_m(m);
    let stride = m + 1;
    let tbm_tej = prof.msv_tbm_bits + 1.0 + msv_tjb_bits(l);

    let dp = &mut ws.msv_scalar[..=m];
    dp.fill(0.0);

    let mut x_j = 0.0_f32;
    let mut best_e = 0.0_f32;

    for &a in seq {
        let em = &prof.em_lod[(a as usize) * stride..];
        let mut prev = 0.0_f32;
        let mut row_max = 0.0_f32;
        for k in 1..=m {
            let cur_old = dp[k];
            let base = if prev > x_j { prev } else { x_j };
            let val = (base + em[k] * INV_LN2_F32).max(0.0);
            dp[k] = val;
            if val > row_max {
                row_max = val;
            }
            prev = cur_old;
        }
        if row_max > best_e {
            best_e = row_max;
        }
        let next_j = row_max - tbm_tej;
        if next_j > x_j {
            x_j = next_j;
        }
    }

    best_e - prof.msv_tbm_bits - prof.msv_tec_bits + msv_null_offset_bits(l)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn hmax_epu8_avx2(v: std::arch::x86_64::__m256i) -> u8 {
    use std::arch::x86_64::*;
    let hi = _mm256_extracti128_si256::<1>(v);
    let lo = _mm256_castsi256_si128(v);
    let m = _mm_max_epu8(lo, hi);
    let m = _mm_max_epu8(m, _mm_srli_si128::<8>(m));
    let m = _mm_max_epu8(m, _mm_srli_si128::<4>(m));
    let m = _mm_max_epu8(m, _mm_srli_si128::<2>(m));
    let m = _mm_max_epu8(m, _mm_srli_si128::<1>(m));
    (_mm_cvtsi128_si32(m) & 0xff) as u8
}

/// AVX2 32-wide striped `u8` SSV fast path with register-resident kernels (`q32 <= 8`),
/// disjoint ping-pong unrolled SSV (`q32 > 8`), and exact multi-segment MSV fallback.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn msv_avx2(
    prof: &Profile,
    seq: &[u8],
    ws: &mut DpWorkspace,
    pass_thresh_bits: f32,
) -> MsvOutcome {
    use std::arch::x86_64::*;

    #[inline(always)]
    unsafe fn shift_l1(v: __m256i, zero: __m256i) -> __m256i {
        let carry = _mm256_permute2x128_si256::<0x08>(v, zero);
        _mm256_alignr_epi8::<15>(v, carry)
    }

    #[inline(always)]
    unsafe fn step(prev: __m256i, bias: __m256i, rbv: *const __m256i) -> __m256i {
        _mm256_subs_epu8(_mm256_adds_epu8(prev, bias), _mm256_load_si256(rbv))
    }

    let q32 = prof.q32;
    let l = seq.len();
    let rbv_base = prof.rbv32.as_ptr() as *const __m256i;
    let zero = _mm256_setzero_si256();
    let bias_v = _mm256_set1_epi8(prof.msv_bias_b as i8);

    // Phase A: Single-Segment Viterbi (SSV).
    let xe_v = match q32 {
        1 => {
            let mut d0 = zero;
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add(a as usize);
                d0 = step(shift_l1(d0, zero), bias_v, row);
                xe = _mm256_max_epu8(xe, d0);
            }
            xe
        }
        2 => {
            let (mut d0, mut d1) = (zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 2);
                let n0 = step(shift_l1(d1, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(n0, n1));
                d0 = n0;
                d1 = n1;
            }
            xe
        }
        3 => {
            let (mut d0, mut d1, mut d2) = (zero, zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 3);
                let n0 = step(shift_l1(d2, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                let n2 = step(d1, bias_v, row.add(2));
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(_mm256_max_epu8(n0, n1), n2));
                d0 = n0;
                d1 = n1;
                d2 = n2;
            }
            xe
        }
        4 => {
            let (mut d0, mut d1, mut d2, mut d3) = (zero, zero, zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 4);
                let n0 = step(shift_l1(d3, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                let n2 = step(d1, bias_v, row.add(2));
                let n3 = step(d2, bias_v, row.add(3));
                let m01 = _mm256_max_epu8(n0, n1);
                let m23 = _mm256_max_epu8(n2, n3);
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(m01, m23));
                d0 = n0;
                d1 = n1;
                d2 = n2;
                d3 = n3;
            }
            xe
        }
        5 => {
            let (mut d0, mut d1, mut d2, mut d3, mut d4) = (zero, zero, zero, zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 5);
                let n0 = step(shift_l1(d4, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                let n2 = step(d1, bias_v, row.add(2));
                let n3 = step(d2, bias_v, row.add(3));
                let n4 = step(d3, bias_v, row.add(4));
                let m01 = _mm256_max_epu8(n0, n1);
                let m23 = _mm256_max_epu8(n2, n3);
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(_mm256_max_epu8(m01, m23), n4));
                d0 = n0;
                d1 = n1;
                d2 = n2;
                d3 = n3;
                d4 = n4;
            }
            xe
        }
        6 => {
            let (mut d0, mut d1, mut d2, mut d3, mut d4, mut d5) =
                (zero, zero, zero, zero, zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 6);
                let n0 = step(shift_l1(d5, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                let n2 = step(d1, bias_v, row.add(2));
                let n3 = step(d2, bias_v, row.add(3));
                let n4 = step(d3, bias_v, row.add(4));
                let n5 = step(d4, bias_v, row.add(5));
                let m01 = _mm256_max_epu8(n0, n1);
                let m23 = _mm256_max_epu8(n2, n3);
                let m45 = _mm256_max_epu8(n4, n5);
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(_mm256_max_epu8(m01, m23), m45));
                d0 = n0;
                d1 = n1;
                d2 = n2;
                d3 = n3;
                d4 = n4;
                d5 = n5;
            }
            xe
        }
        7 => {
            let (mut d0, mut d1, mut d2, mut d3, mut d4, mut d5, mut d6) =
                (zero, zero, zero, zero, zero, zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 7);
                let n0 = step(shift_l1(d6, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                let n2 = step(d1, bias_v, row.add(2));
                let n3 = step(d2, bias_v, row.add(3));
                let n4 = step(d3, bias_v, row.add(4));
                let n5 = step(d4, bias_v, row.add(5));
                let n6 = step(d5, bias_v, row.add(6));
                let m01 = _mm256_max_epu8(n0, n1);
                let m23 = _mm256_max_epu8(n2, n3);
                let m45 = _mm256_max_epu8(n4, n5);
                let m03 = _mm256_max_epu8(m01, m23);
                let m46 = _mm256_max_epu8(m45, n6);
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(m03, m46));
                d0 = n0;
                d1 = n1;
                d2 = n2;
                d3 = n3;
                d4 = n4;
                d5 = n5;
                d6 = n6;
            }
            xe
        }
        8 => {
            let (mut d0, mut d1, mut d2, mut d3, mut d4, mut d5, mut d6, mut d7) =
                (zero, zero, zero, zero, zero, zero, zero, zero);
            let mut xe = zero;
            for &a in seq {
                let row = rbv_base.add((a as usize) * 8);
                let n0 = step(shift_l1(d7, zero), bias_v, row);
                let n1 = step(d0, bias_v, row.add(1));
                let n2 = step(d1, bias_v, row.add(2));
                let n3 = step(d2, bias_v, row.add(3));
                let n4 = step(d3, bias_v, row.add(4));
                let n5 = step(d4, bias_v, row.add(5));
                let n6 = step(d5, bias_v, row.add(6));
                let n7 = step(d6, bias_v, row.add(7));
                let m01 = _mm256_max_epu8(n0, n1);
                let m23 = _mm256_max_epu8(n2, n3);
                let m45 = _mm256_max_epu8(n4, n5);
                let m67 = _mm256_max_epu8(n6, n7);
                let m03 = _mm256_max_epu8(m01, m23);
                let m47 = _mm256_max_epu8(m45, m67);
                xe = _mm256_max_epu8(xe, _mm256_max_epu8(m03, m47));
                d0 = n0;
                d1 = n1;
                d2 = n2;
                d3 = n3;
                d4 = n4;
                d5 = n5;
                d6 = n6;
                d7 = n7;
            }
            xe
        }
        _ => {
            // 4-row wavefront register-tiled in-place SSV (`q32 >= 9`):
            // precomputes the 3 wrap-around stripe-(q32-1) values before sweeping `q = 0..q32` once
            // per 4 residues, cutting DP loads/stores by 4x and exposing 4 independent AVX2 chains.
            let dp_ptr = ws.msv_dp32.as_mut_ptr() as *mut __m256i;
            for q in 0..q32 {
                _mm256_store_si256(dp_ptr.add(q), zero);
            }
            let mut xe0 = zero;
            let mut xe1 = zero;

            let mut i = 0usize;
            while i + 4 <= l {
                let r0 = rbv_base.add((seq[i] as usize) * q32);
                let r1 = rbv_base.add((seq[i + 1] as usize) * q32);
                let r2 = rbv_base.add((seq[i + 2] as usize) * q32);
                let r3 = rbv_base.add((seq[i + 3] as usize) * q32);

                // Precompute stripe `q32 - 1` for rows i, i+1, i+2 (safe because `q32 >= 9 >= 4`).
                let pm1 = _mm256_load_si256(dp_ptr.add(q32 - 1));
                let pm2 = _mm256_load_si256(dp_ptr.add(q32 - 2));
                let pm3 = _mm256_load_si256(dp_ptr.add(q32 - 3));
                let pm4 = _mm256_load_si256(dp_ptr.add(q32 - 4));

                let d0_last = step(pm2, bias_v, r0.add(q32 - 1));
                let d0_m2 = step(pm3, bias_v, r0.add(q32 - 2));
                let d1_last = step(d0_m2, bias_v, r1.add(q32 - 1));
                let d0_m3 = step(pm4, bias_v, r0.add(q32 - 3));
                let d1_m2 = step(d0_m3, bias_v, r1.add(q32 - 2));
                let d2_last = step(d1_m2, bias_v, r2.add(q32 - 1));

                let mut c0 = shift_l1(pm1, zero);
                let mut c1 = shift_l1(d0_last, zero);
                let mut c2 = shift_l1(d1_last, zero);
                let mut c3 = shift_l1(d2_last, zero);

                for q in 0..q32 {
                    let old = _mm256_load_si256(dp_ptr.add(q));
                    let v0 = step(c0, bias_v, r0.add(q));
                    let v1 = step(c1, bias_v, r1.add(q));
                    let v2 = step(c2, bias_v, r2.add(q));
                    let v3 = step(c3, bias_v, r3.add(q));
                    _mm256_store_si256(dp_ptr.add(q), v3);
                    xe0 = _mm256_max_epu8(xe0, v0);
                    xe1 = _mm256_max_epu8(xe1, v1);
                    xe0 = _mm256_max_epu8(xe0, v2);
                    xe1 = _mm256_max_epu8(xe1, v3);
                    c0 = old;
                    c1 = v0;
                    c2 = v1;
                    c3 = v2;
                }
                i += 4;
            }
            while i < l {
                let row = rbv_base.add((seq[i] as usize) * q32);
                let mut c0 = shift_l1(_mm256_load_si256(dp_ptr.add(q32 - 1)), zero);
                for q in 0..q32 {
                    let old = _mm256_load_si256(dp_ptr.add(q));
                    let v0 = step(c0, bias_v, row.add(q));
                    _mm256_store_si256(dp_ptr.add(q), v0);
                    xe0 = _mm256_max_epu8(xe0, v0);
                    c0 = old;
                }
                i += 1;
            }
            _mm256_max_epu8(xe0, xe1)
        }
    };

    let xe_max = hmax_epu8_avx2(xe_v);
    if xe_max.saturating_add(prof.msv_bias_b) == 255 {
        return MsvOutcome::Overflow;
    }

    let (null_off, tjb_bits) = msv_len_params(l);
    let ssv_bits = (xe_max as f32) / prof.msv_scale - prof.msv_tbm_bits - prof.msv_tec_bits + null_off;

    // If SSV already exceeds the Stage 1 pass threshold, or if no segment reached tbm+tej+tjb (so J stays 0),
    // SSV is already decisive and exact.
    let tjb_b = (tjb_bits * prof.msv_scale).round().clamp(0.0, 200.0) as u8;
    let tbm_tej = prof.msv_tbm_b.saturating_add(prof.msv_tej_b).saturating_add(tjb_b);
    if ssv_bits >= pass_thresh_bits || xe_max <= tbm_tej {
        return MsvOutcome::Score(ssv_bits);
    }

    // Phase B: Full Multi-Segment Viterbi (MSV) with `E -> J -> B` loop updates.
    let dp_ptr = ws.msv_dp32.as_mut_ptr() as *mut __m256i;
    for q in 0..q32 {
        _mm256_store_si256(dp_ptr.add(q), zero);
    }
    let mut xj: u8 = 0;
    let mut xb_v = zero;
    let mut best_e: u8 = 0;
    let sat_limit = 255u8.saturating_sub(prof.msv_bias_b);

    for &a in seq {
        let row = rbv_base.add((a as usize) * q32);
        let last = _mm256_load_si256(dp_ptr.add(q32 - 1));
        let mut sv = shift_l1(last, zero);
        let mut row_e = zero;

        for q in 0..q32 {
            sv = _mm256_max_epu8(sv, xb_v);
            sv = _mm256_adds_epu8(sv, bias_v);
            sv = _mm256_subs_epu8(sv, _mm256_load_si256(row.add(q)));
            row_e = _mm256_max_epu8(row_e, sv);
            let old = _mm256_load_si256(dp_ptr.add(q));
            _mm256_store_si256(dp_ptr.add(q), sv);
            sv = old;
        }

        let re = hmax_epu8_avx2(row_e);
        if re >= sat_limit {
            return MsvOutcome::Overflow;
        }
        if re > best_e {
            best_e = re;
        }
        let next_j = re.saturating_sub(tbm_tej);
        if next_j > xj {
            xj = next_j;
            xb_v = _mm256_set1_epi8(xj as i8);
        }
    }

    let msv_bits = (best_e as f32) / prof.msv_scale - prof.msv_tbm_bits - prof.msv_tec_bits + null_off;
    MsvOutcome::Score(msv_bits)
}

/// SSE2 16-wide striped `u8` SSV+MSV fallback for x86_64 CPUs without AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
unsafe fn msv_sse2(
    prof: &Profile,
    seq: &[u8],
    ws: &mut DpWorkspace,
    pass_thresh_bits: f32,
) -> MsvOutcome {
    use std::arch::x86_64::*;

    let q16 = prof.q16;
    let l = seq.len();
    let dp_ptr = ws.msv_dp16.as_mut_ptr() as *mut __m128i;
    let rbv_base = prof.rbv16.as_ptr() as *const __m128i;
    let zero = _mm_setzero_si128();
    let bias_v = _mm_set1_epi8(prof.msv_bias_b as i8);

    let hmax16 = |v: __m128i| -> u8 {
        let m = _mm_max_epu8(v, _mm_srli_si128::<8>(v));
        let m = _mm_max_epu8(m, _mm_srli_si128::<4>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<2>(m));
        let m = _mm_max_epu8(m, _mm_srli_si128::<1>(m));
        (_mm_cvtsi128_si32(m) & 0xff) as u8
    };

    for q in 0..q16 {
        _mm_store_si128(dp_ptr.add(q), zero);
    }
    let mut xe_v = zero;

    for &a in seq {
        let row = rbv_base.add((a as usize) * q16);
        let last = _mm_load_si128(dp_ptr.add(q16 - 1));
        let mut sv = _mm_slli_si128::<1>(last);
        for q in 0..q16 {
            sv = _mm_adds_epu8(sv, bias_v);
            sv = _mm_subs_epu8(sv, _mm_load_si128(row.add(q)));
            xe_v = _mm_max_epu8(xe_v, sv);
            let old = _mm_load_si128(dp_ptr.add(q));
            _mm_store_si128(dp_ptr.add(q), sv);
            sv = old;
        }
    }

    let xe_max = hmax16(xe_v);
    if xe_max.saturating_add(prof.msv_bias_b) == 255 {
        return MsvOutcome::Overflow;
    }

    let null_off = msv_null_offset_bits(l);
    let ssv_bits = (xe_max as f32) / prof.msv_scale - prof.msv_tbm_bits - prof.msv_tec_bits + null_off;
    let tjb_b = (msv_tjb_bits(l) * prof.msv_scale).round().clamp(0.0, 200.0) as u8;
    let tbm_tej = prof.msv_tbm_b.saturating_add(prof.msv_tej_b).saturating_add(tjb_b);
    if ssv_bits >= pass_thresh_bits || xe_max <= tbm_tej {
        return MsvOutcome::Score(ssv_bits);
    }

    for q in 0..q16 {
        _mm_store_si128(dp_ptr.add(q), zero);
    }
    let mut xj: u8 = 0;
    let mut xb_v = zero;
    let mut best_e: u8 = 0;
    let sat_limit = 255u8.saturating_sub(prof.msv_bias_b);

    for &a in seq {
        let row = rbv_base.add((a as usize) * q16);
        let last = _mm_load_si128(dp_ptr.add(q16 - 1));
        let mut sv = _mm_slli_si128::<1>(last);
        let mut row_e = zero;
        for q in 0..q16 {
            sv = _mm_max_epu8(sv, xb_v);
            sv = _mm_adds_epu8(sv, bias_v);
            sv = _mm_subs_epu8(sv, _mm_load_si128(row.add(q)));
            row_e = _mm_max_epu8(row_e, sv);
            let old = _mm_load_si128(dp_ptr.add(q));
            _mm_store_si128(dp_ptr.add(q), sv);
            sv = old;
        }
        let re = hmax16(row_e);
        if re >= sat_limit {
            return MsvOutcome::Overflow;
        }
        if re > best_e {
            best_e = re;
        }
        let next_j = re.saturating_sub(tbm_tej);
        if next_j > xj {
            xj = next_j;
            xb_v = _mm_set1_epi8(xj as i8);
        }
    }

    let msv_bits = (best_e as f32) / prof.msv_scale - prof.msv_tbm_bits - prof.msv_tec_bits + null_off;
    MsvOutcome::Score(msv_bits)
}

/// HMMER3 2-state composition bias filter score in bits (`p7_bg_FilterScore`).
/// State 0 emits background `f` (odds ratio `1.0`, exit `p01 = 1/L`);
/// State 1 emits model average composition `COMPO` (`compo_ratio`, exit `p10 = 8/(M+8)`).
/// Shared geometric length factors `p1 = L/(L+1)` and exit `1 - p1` cancel against Null1.
/// Uses exact `f64` probability-space propagation with periodic rescaling (zero `exp()`/`ln_1p()`),
/// with exact log-space fallback on extreme numeric inputs.
pub fn bias_filter_bits(prof: &Profile, seq: &[u8]) -> f64 {
    let l = seq.len();
    if l == 0 || prof.length == 0 {
        return 0.0;
    }
    let lf = (l as f64).max(2.0);
    let mf = prof.length as f64;
    let p01 = 1.0 / lf;
    let p00 = 1.0 - p01;
    let p10 = 8.0 / (mf + 8.0);
    let p11 = 1.0 - p10;

    // Start in background state 0 before residue 0 (equivalent to pi0 = 1 - 1/L, pi1 = 1/L).
    let mut p0 = 1.0_f64;
    let mut p1 = 0.0_f64;
    let mut log_scale = 0.0_f64;
    let mut ok = true;
    for &a in seq {
        let r = prof.compo_ratio[a as usize];
        let np0 = p0 * p00 + p1 * p10;
        let np1 = (p0 * p01 + p1 * p11) * r;
        let s = np0 + np1;
        if !(s > 0.0) || !s.is_finite() {
            ok = false;
            break;
        }
        if s > 1e100 || s < 1e-100 {
            let inv = 1.0 / s;
            p0 = np0 * inv;
            p1 = np1 * inv;
            log_scale += s.ln();
        } else {
            p0 = np0;
            p1 = np1;
        }
    }
    if ok {
        let tot = log_scale + (p0 + p1).ln();
        if tot.is_finite() {
            return (tot * INV_LN2).max(0.0);
        }
    }

    // Exact log-space fallback.
    let lp00 = p00.ln();
    let lp01 = p01.ln();
    let lp10 = p10.ln();
    let lp11 = p11.ln();
    let mut s0 = 0.0_f64;
    let mut s1 = f64::NEG_INFINITY;
    for &a in seq {
        let sc = prof.compo_lod[a as usize] as f64;
        let ns0 = logsumexp_exact(s0 + lp00, s1 + lp10);
        let ns1 = logsumexp_exact(s0 + lp01, s1 + lp11) + sc;
        s0 = ns0;
        s1 = ns1;
    }
    let tot = logsumexp_exact(s0, s1);
    (tot * INV_LN2).max(0.0)
}

/// Stage 2: Plan-7 Local Viterbi with AVX2 8-wide striped `f32` acceleration and exact scalar fallback.
#[inline]
pub fn viterbi_score(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f64 {
    if seq.is_empty() || prof.length == 0 {
        return f64::NEG_INFINITY;
    }
    ws.ensure_m(prof.length);

    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            return unsafe { viterbi_avx2(prof, seq, ws) };
        }
    }

    viterbi_score_scalar(prof, seq, ws)
}

/// Exact scalar `f32` Plan-7 Local Viterbi returning calibrated bitscore.
pub fn viterbi_score_scalar(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f64 {
    let m = prof.length;
    let l = seq.len();
    if l == 0 || m == 0 {
        return f64::NEG_INFINITY;
    }
    ws.ensure_m(m);
    let stride = m + 1;

    let lf = l as f64;
    let t_loop = (lf / (lf + 3.0)).ln() as f32;
    let t_move = (3.0 / (lf + 3.0)).ln() as f32;
    let t_ej = (0.5_f64).ln() as f32;
    let t_ec = t_ej;

    ws.vit_m_prev[..=m].fill(NEG_INF);
    ws.vit_i_prev[..=m].fill(NEG_INF);
    ws.vit_d_prev[..=m].fill(NEG_INF);

    let mut x_n = 0.0_f32;
    let mut x_b = t_move;
    let mut x_j = NEG_INF;
    let mut x_c = NEG_INF;

    for &a in seq {
        let em = &prof.em_lod[(a as usize) * stride..];
        let ei = &prof.ei_lod[(a as usize) * stride..];
        let m_prev = &ws.vit_m_prev;
        let i_prev = &ws.vit_i_prev;
        let d_prev = &ws.vit_d_prev;
        let m_cur = &mut ws.vit_m_cur;
        let i_cur = &mut ws.vit_i_cur;
        let d_cur = &mut ws.vit_d_cur;

        m_cur[0] = NEG_INF;
        i_cur[0] = NEG_INF;
        d_cur[0] = NEG_INF;
        d_cur[1] = NEG_INF;

        let mut x_e = NEG_INF;
        for k in 1..=m {
            let mut v = x_b + prof.t_bm[k];
            let v_mm = m_prev[k - 1] + prof.t_mm[k - 1];
            if v_mm > v {
                v = v_mm;
            }
            let v_im = i_prev[k - 1] + prof.t_im[k - 1];
            if v_im > v {
                v = v_im;
            }
            let v_dm = d_prev[k - 1] + prof.t_dm[k - 1];
            if v_dm > v {
                v = v_dm;
            }
            let mk = v + em[k];
            m_cur[k] = mk;
            if mk > x_e {
                x_e = mk;
            }

            if k < m {
                let vi_m = m_prev[k] + prof.t_mi[k];
                let vi_i = i_prev[k] + prof.t_ii[k];
                i_cur[k] = (if vi_m > vi_i { vi_m } else { vi_i }) + ei[k];
            } else {
                i_cur[k] = NEG_INF;
            }

            if k >= 2 {
                let vd_m = m_cur[k - 1] + prof.t_md[k - 1];
                let vd_d = d_cur[k - 1] + prof.t_dd[k - 1];
                let dk = if vd_m > vd_d { vd_m } else { vd_d };
                d_cur[k] = dk;
                if dk > x_e {
                    x_e = dk;
                }
            }
        }

        let j_cur = (x_j + t_loop).max(x_e + t_ej);
        let c_cur = (x_c + t_loop).max(x_e + t_ec);
        let n_cur = x_n + t_loop;
        let b_cur = (n_cur + t_move).max(j_cur + t_move);

        x_n = n_cur;
        x_b = b_cur;
        x_j = j_cur;
        x_c = c_cur;

        std::mem::swap(&mut ws.vit_m_prev, &mut ws.vit_m_cur);
        std::mem::swap(&mut ws.vit_i_prev, &mut ws.vit_i_cur);
        std::mem::swap(&mut ws.vit_d_prev, &mut ws.vit_d_cur);
    }

    let tot_nats = (x_c + t_move) as f64;
    (tot_nats - null1_nats(l)) * INV_LN2
}

/// Exact AVX2 8-wide striped `f32` Plan-7 Local Viterbi with lazy-D propagation.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn viterbi_avx2(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f64 {
    use std::arch::x86_64::*;

    let q8 = prof.q8;
    let l = seq.len();

    let lf = l as f64;
    let t_loop = (lf / (lf + 3.0)).ln() as f32;
    let t_move = (3.0 / (lf + 3.0)).ln() as f32;
    let t_ej = (0.5_f64).ln() as f32;
    let t_ec = t_ej;

    let neg_v = _mm256_set1_ps(NEG_INF);
    let m_ptr = ws.vit_m8.as_mut_ptr() as *mut __m256;
    let i_ptr = ws.vit_i8.as_mut_ptr() as *mut __m256;
    let d_ptr = ws.vit_d8.as_mut_ptr() as *mut __m256;

    for q in 0..q8 {
        _mm256_store_ps(m_ptr.add(q) as *mut f32, neg_v);
        _mm256_store_ps(i_ptr.add(q) as *mut f32, neg_v);
        _mm256_store_ps(d_ptr.add(q) as *mut f32, neg_v);
    }

    let vt_ptr = prof.vit_trans.as_ptr() as *const f32;
    let tmd_ptr = prof.vit_tmd.as_ptr() as *const f32;
    let tdd_ptr = prof.vit_tdd.as_ptr() as *const f32;
    let em_base = prof.vit_em.as_ptr() as *const f32;

    #[inline(always)]
    unsafe fn shift_left_1_f32(v: __m256, neg: __m256) -> __m256 {
        let carry = _mm256_permute2f128_ps::<0x02>(v, neg);
        _mm256_castsi256_ps(_mm256_alignr_epi8::<12>(
            _mm256_castps_si256(v),
            _mm256_castps_si256(carry),
        ))
    }

    #[inline(always)]
    unsafe fn hmax_f32(v: __m256) -> f32 {
        let hi = _mm256_extractf128_ps::<1>(v);
        let lo = _mm256_castps256_ps128(v);
        let m = _mm_max_ps(lo, hi);
        let m = _mm_max_ps(m, _mm_movehl_ps(m, m));
        let m = _mm_max_ps(m, _mm_shuffle_ps::<0x55>(m, m));
        _mm_cvtss_f32(m)
    }

    let mut x_n = 0.0_f32;
    let mut x_b = t_move;
    let mut x_j = NEG_INF;
    let mut x_c = NEG_INF;

    for &a in seq {
        let em_row = em_base.add((a as usize) * q8 * 8);
        let xb_v = _mm256_set1_ps(x_b);

        let mut mp = shift_left_1_f32(_mm256_load_ps(m_ptr.add(q8 - 1) as *const f32), neg_v);
        let mut ip = shift_left_1_f32(_mm256_load_ps(i_ptr.add(q8 - 1) as *const f32), neg_v);
        let mut dp = shift_left_1_f32(_mm256_load_ps(d_ptr.add(q8 - 1) as *const f32), neg_v);

        let mut xe_v = neg_v;
        // `d_run` carries `D[i][k-1]` (or `M[i][k-1]` -> `D[i][k]`) forward within row `i`.
        let mut d_prev_m = neg_v;
        let mut d_prev_d = neg_v;

        for q in 0..q8 {
            let off = q * 8;
            let tp = vt_ptr.add(q * 64);
            let old_m = _mm256_load_ps(m_ptr.add(q) as *const f32);
            let old_i = _mm256_load_ps(i_ptr.add(q) as *const f32);
            let old_d = _mm256_load_ps(d_ptr.add(q) as *const f32);

            // M[i][k] (interleaved transitions: 0=tbm, 1=tmm, 2=tim, 3=tdm, 4=tmi, 5=tii, 6=tmd, 7=tdd)
            let mut mv = _mm256_add_ps(xb_v, _mm256_load_ps(tp));
            mv = _mm256_max_ps(mv, _mm256_add_ps(mp, _mm256_load_ps(tp.add(8))));
            mv = _mm256_max_ps(mv, _mm256_add_ps(ip, _mm256_load_ps(tp.add(16))));
            mv = _mm256_max_ps(mv, _mm256_add_ps(dp, _mm256_load_ps(tp.add(24))));
            mv = _mm256_add_ps(mv, _mm256_load_ps(em_row.add(off)));
            _mm256_store_ps(m_ptr.add(q) as *mut f32, mv);

            // I[i][k] (insert emission log-odds are hardwired to 0.0; node M & padding transitions are NEG_INF).
            let iv = _mm256_max_ps(
                _mm256_add_ps(old_m, _mm256_load_ps(tp.add(32))),
                _mm256_add_ps(old_i, _mm256_load_ps(tp.add(40))),
            );
            _mm256_store_ps(i_ptr.add(q) as *mut f32, iv);

            // Initial pass for D[i][k] from M[i][k-1] and D[i][k-1].
            let dv = _mm256_max_ps(
                _mm256_add_ps(d_prev_m, _mm256_load_ps(tp.add(48))),
                _mm256_add_ps(d_prev_d, _mm256_load_ps(tp.add(56))),
            );
            _mm256_store_ps(d_ptr.add(q) as *mut f32, dv);
            xe_v = _mm256_max_ps(xe_v, _mm256_max_ps(mv, dv));
            d_prev_m = mv;
            d_prev_d = dv;

            mp = old_m;
            ip = old_i;
            dp = old_d;
        }

        // Lazy-D loop across stripe boundaries (exact Farrar propagation for `M -> D` and `D -> D`).
        let m_wrap = shift_left_1_f32(d_prev_m, neg_v);
        let mut d_wrap = shift_left_1_f32(d_prev_d, neg_v);

        // First wrap includes both `m_wrap + t_md[0]` and `d_wrap + t_dd[0]`.
        let mut cand = _mm256_max_ps(
            _mm256_add_ps(m_wrap, _mm256_load_ps(tmd_ptr)),
            _mm256_add_ps(d_wrap, _mm256_load_ps(tdd_ptr)),
        );
        let mut q = 0usize;
        let mut cur_d = _mm256_load_ps(d_ptr as *const f32);
        let mut mask = _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(cand, cur_d));
        while mask != 0 {
            let updated = _mm256_max_ps(cur_d, cand);
            _mm256_store_ps(d_ptr.add(q) as *mut f32, updated);
            xe_v = _mm256_max_ps(xe_v, updated);
            q += 1;
            if q == q8 {
                q = 0;
                d_wrap = shift_left_1_f32(updated, neg_v);
                cand = _mm256_add_ps(d_wrap, _mm256_load_ps(tdd_ptr));
            } else {
                cand = _mm256_add_ps(updated, _mm256_load_ps(tdd_ptr.add(q * 8)));
            }
            cur_d = _mm256_load_ps(d_ptr.add(q) as *const f32);
            mask = _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(cand, cur_d));
        }

        let x_e = hmax_f32(xe_v);
        let j_cur = (x_j + t_loop).max(x_e + t_ej);
        let c_cur = (x_c + t_loop).max(x_e + t_ec);
        let n_cur = x_n + t_loop;
        let b_cur = (n_cur + t_move).max(j_cur + t_move);

        x_n = n_cur;
        x_b = b_cur;
        x_j = j_cur;
        x_c = c_cur;
    }

    let tot_nats = (x_c + t_move) as f64;
    (tot_nats - null1_nats(l)) * INV_LN2
}

/// Scoped per-thread MXCSR FTZ+DAZ guard that flushes `f32` subnormals to zero during
/// probability-space AVX2 Forward/Backward DP, avoiding x86_64 microcode assist stalls
/// while restoring the caller's exact MXCSR state on drop.
#[cfg(target_arch = "x86_64")]
struct FtzDazGuard {
    saved: u32,
}

#[cfg(target_arch = "x86_64")]
impl FtzDazGuard {
    #[inline(never)]
    unsafe fn enter() -> Self {
        let mut saved: u32 = 0;
        std::arch::asm!(
            "stmxcsr [{}]",
            in(reg) &mut saved,
            options(nostack, preserves_flags),
        );
        let next = saved | 0x8040;
        std::arch::asm!(
            "ldmxcsr [{}]",
            in(reg) &next,
            options(nostack, preserves_flags),
        );
        Self { saved }
    }
}

#[cfg(target_arch = "x86_64")]
impl Drop for FtzDazGuard {
    #[inline(never)]
    fn drop(&mut self) {
        unsafe {
            std::arch::asm!(
                "ldmxcsr [{}]",
                in(reg) &self.saved,
                options(nostack, preserves_flags),
            );
        }
    }
}

/// Stage 3a: Row-only Plan-7 Local Forward returning exact raw bitscore (`O(M)` memory).
/// Uses AVX2+FMA probability-space 8-wide striped Forward when available, with exact scalar fallback.
#[inline]
pub fn forward_score_fast(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f64 {
    if seq.is_empty() || prof.length == 0 {
        return f64::NEG_INFINITY;
    }
    ws.ensure_m(prof.length);

    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
            let _ftz = unsafe { FtzDazGuard::enter() };
            let sc = unsafe { forward_avx2(prof, seq, ws) };
            if sc.is_finite() {
                return sc;
            }
        }
    }

    forward_score_scalar(prof, seq, ws)
}

/// Probability-space AVX2+FMA 8-wide striped Plan-7 Local Forward (`p7_ForwardParser` essence).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn forward_avx2(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f64 {
    use std::arch::x86_64::*;

    #[inline(always)]
    unsafe fn shift_l1_zero(v: __m256, zero: __m256) -> __m256 {
        let carry = _mm256_permute2f128_ps::<0x08>(v, zero);
        _mm256_castsi256_ps(_mm256_alignr_epi8::<12>(
            _mm256_castps_si256(v),
            _mm256_castps_si256(carry),
        ))
    }

    #[inline(always)]
    unsafe fn hsum_ps(v: __m256) -> f32 {
        let hi = _mm256_extractf128_ps::<1>(v);
        let lo = _mm256_castps256_ps128(v);
        let s = _mm_add_ps(lo, hi);
        let s = _mm_add_ps(s, _mm_movehl_ps(s, s));
        let s = _mm_add_ss(s, _mm_shuffle_ps::<0x55>(s, s));
        _mm_cvtss_f32(s)
    }

    let q8 = prof.q8;
    let l = seq.len();

    let lf = l as f64;
    let loop_p = (lf / (lf + 3.0)) as f32;
    let move_p = (3.0 / (lf + 3.0)) as f32;

    let zero = _mm256_setzero_ps();
    let m_ptr = ws.vit_m8.as_mut_ptr() as *mut __m256;
    let i_ptr = ws.vit_i8.as_mut_ptr() as *mut __m256;
    let d_ptr = ws.vit_d8.as_mut_ptr() as *mut __m256;

    for q in 0..q8 {
        _mm256_store_ps(m_ptr.add(q) as *mut f32, zero);
        _mm256_store_ps(i_ptr.add(q) as *mut f32, zero);
        _mm256_store_ps(d_ptr.add(q) as *mut f32, zero);
    }

    let tmm_ptr = prof.fwd_tmm.as_ptr() as *const f32;
    let tmi_ptr = prof.fwd_tmi.as_ptr() as *const f32;
    let tmd_ptr = prof.fwd_tmd.as_ptr() as *const f32;
    let tim_ptr = prof.fwd_tim.as_ptr() as *const f32;
    let tii_ptr = prof.fwd_tii.as_ptr() as *const f32;
    let tdm_ptr = prof.fwd_tdm.as_ptr() as *const f32;
    let tdd_ptr = prof.fwd_tdd.as_ptr() as *const f32;
    let tbm_ptr = prof.fwd_tbm.as_ptr() as *const f32;
    let em_base = prof.fwd_em.as_ptr() as *const f32;

    let mut x_n = 1.0_f32;
    let mut x_b = move_p;
    let mut x_j = 0.0_f32;
    let mut x_c = 0.0_f32;
    let mut log_scale = 0.0_f64;

    let rel_eps = _mm256_set1_ps(1e-6_f32);
    let abs_eps = _mm256_set1_ps(1e-30_f32);

    for &a in seq {
        let em_row = em_base.add((a as usize) * q8 * 8);
        let xb_v = _mm256_set1_ps(x_b);

        let mut mp = shift_l1_zero(_mm256_load_ps(m_ptr.add(q8 - 1) as *const f32), zero);
        let mut ip = shift_l1_zero(_mm256_load_ps(i_ptr.add(q8 - 1) as *const f32), zero);
        let mut dp = shift_l1_zero(_mm256_load_ps(d_ptr.add(q8 - 1) as *const f32), zero);

        let mut xe_v = zero;
        let mut d_prev_m = zero;
        let mut d_prev_d = zero;

        for q in 0..q8 {
            let off = q * 8;
            let old_m = _mm256_load_ps(m_ptr.add(q) as *const f32);
            let old_i = _mm256_load_ps(i_ptr.add(q) as *const f32);
            let old_d = _mm256_load_ps(d_ptr.add(q) as *const f32);

            let mut mv = _mm256_mul_ps(xb_v, _mm256_load_ps(tbm_ptr.add(off)));
            mv = _mm256_fmadd_ps(mp, _mm256_load_ps(tmm_ptr.add(off)), mv);
            mv = _mm256_fmadd_ps(ip, _mm256_load_ps(tim_ptr.add(off)), mv);
            mv = _mm256_fmadd_ps(dp, _mm256_load_ps(tdm_ptr.add(off)), mv);
            mv = _mm256_mul_ps(mv, _mm256_load_ps(em_row.add(off)));
            _mm256_store_ps(m_ptr.add(q) as *mut f32, mv);

            // Insert emissions are hardwired to background odds ratio 1.0 (0.0 at node M via tmi/tii = 0).
            let iv = _mm256_fmadd_ps(
                old_m,
                _mm256_load_ps(tmi_ptr.add(off)),
                _mm256_mul_ps(old_i, _mm256_load_ps(tii_ptr.add(off))),
            );
            _mm256_store_ps(i_ptr.add(q) as *mut f32, iv);

            let dv = _mm256_fmadd_ps(
                d_prev_m,
                _mm256_load_ps(tmd_ptr.add(off)),
                _mm256_mul_ps(d_prev_d, _mm256_load_ps(tdd_ptr.add(off))),
            );
            _mm256_store_ps(d_ptr.add(q) as *mut f32, dv);
            xe_v = _mm256_add_ps(xe_v, _mm256_add_ps(mv, dv));
            d_prev_m = mv;
            d_prev_d = dv;

            mp = old_m;
            ip = old_i;
            dp = old_d;
        }

        // Propagate cross-stripe D contributions linearly until converged.
        let m_wrap = shift_l1_zero(d_prev_m, zero);
        let d_wrap = shift_l1_zero(d_prev_d, zero);
        let mut d_carry = _mm256_fmadd_ps(
            m_wrap,
            _mm256_load_ps(tmd_ptr),
            _mm256_mul_ps(d_wrap, _mm256_load_ps(tdd_ptr)),
        );
        let mut q = 0usize;
        for _iter in 0..(q8 * 8) {
            let cur_d = _mm256_load_ps(d_ptr.add(q) as *const f32);
            let thresh = _mm256_fmadd_ps(cur_d, rel_eps, abs_eps);
            if _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(d_carry, thresh)) == 0 {
                break;
            }
            let updated = _mm256_add_ps(cur_d, d_carry);
            _mm256_store_ps(d_ptr.add(q) as *mut f32, updated);
            xe_v = _mm256_add_ps(xe_v, d_carry);
            q += 1;
            if q == q8 {
                q = 0;
                d_carry = _mm256_mul_ps(shift_l1_zero(d_carry, zero), _mm256_load_ps(tdd_ptr));
            } else {
                d_carry = _mm256_mul_ps(d_carry, _mm256_load_ps(tdd_ptr.add(q * 8)));
            }
        }

        let x_e = hsum_ps(xe_v);
        let j_cur = x_j * loop_p + x_e * 0.5_f32;
        let c_cur = x_c * loop_p + x_e * 0.5_f32;
        let n_cur = x_n * loop_p;
        let b_cur = (n_cur + j_cur) * move_p;

        x_n = n_cur;
        x_b = b_cur;
        x_j = j_cur;
        x_c = c_cur;

        let scale = x_n + x_j + x_c + x_e;
        if !(scale > 0.0) || !scale.is_finite() {
            return f64::NAN;
        }
        if scale > 1e6_f32 || scale < 1e-6_f32 {
            let inv = 1.0_f32 / scale;
            let inv_v = _mm256_set1_ps(inv);
            for q2 in 0..q8 {
                let mq = _mm256_mul_ps(_mm256_load_ps(m_ptr.add(q2) as *const f32), inv_v);
                let iq = _mm256_mul_ps(_mm256_load_ps(i_ptr.add(q2) as *const f32), inv_v);
                let dq = _mm256_mul_ps(_mm256_load_ps(d_ptr.add(q2) as *const f32), inv_v);
                _mm256_store_ps(m_ptr.add(q2) as *mut f32, mq);
                _mm256_store_ps(i_ptr.add(q2) as *mut f32, iq);
                _mm256_store_ps(d_ptr.add(q2) as *mut f32, dq);
            }
            x_n *= inv;
            x_b *= inv;
            x_j *= inv;
            x_c *= inv;
            log_scale += (scale as f64).ln();
        }
    }

    let end_p = (x_c as f64) * (move_p as f64);
    if !(end_p > 0.0) || !end_p.is_finite() {
        return f64::NAN;
    }
    let tot_nats = log_scale + end_p.ln();
    (tot_nats - null1_nats(l)) * INV_LN2
}

/// Exact scalar log-space Plan-7 Local Forward (portable reference & fallback).
pub fn forward_score_scalar(prof: &Profile, seq: &[u8], ws: &mut DpWorkspace) -> f64 {
    let m = prof.length;
    let l = seq.len();
    if l == 0 || m == 0 {
        return f64::NEG_INFINITY;
    }
    ws.ensure_m(m);
    let stride = m + 1;
    let lut = logsum_lut();

    let lf = l as f64;
    let t_loop = (lf / (lf + 3.0)).ln() as f32;
    let t_move = (3.0 / (lf + 3.0)).ln() as f32;
    let t_ej = (0.5_f64).ln() as f32;
    let t_ec = t_ej;

    ws.fwd_m_prev[..=m].fill(NEG_INF);
    ws.fwd_i_prev[..=m].fill(NEG_INF);
    ws.fwd_d_prev[..=m].fill(NEG_INF);

    let mut x_n = 0.0_f32;
    let mut x_b = t_move;
    let mut x_j = NEG_INF;
    let mut x_c = NEG_INF;

    for &a in seq {
        let em = &prof.em_lod[(a as usize) * stride..];
        let ei = &prof.ei_lod[(a as usize) * stride..];
        let m_prev = &ws.fwd_m_prev;
        let i_prev = &ws.fwd_i_prev;
        let d_prev = &ws.fwd_d_prev;
        let m_cur = &mut ws.fwd_m_cur;
        let i_cur = &mut ws.fwd_i_cur;
        let d_cur = &mut ws.fwd_d_cur;

        m_cur[0] = NEG_INF;
        i_cur[0] = NEG_INF;
        d_cur[0] = NEG_INF;
        d_cur[1] = NEG_INF;

        let mut x_e = NEG_INF;
        for k in 1..=m {
            let mut v = logsumexp_fast(x_b + prof.t_bm[k], m_prev[k - 1] + prof.t_mm[k - 1], lut);
            v = logsumexp_fast(v, i_prev[k - 1] + prof.t_im[k - 1], lut);
            v = logsumexp_fast(v, d_prev[k - 1] + prof.t_dm[k - 1], lut);
            let mk = v + em[k];
            m_cur[k] = mk;
            x_e = logsumexp_fast(x_e, mk, lut);

            if k < m {
                let vi = logsumexp_fast(m_prev[k] + prof.t_mi[k], i_prev[k] + prof.t_ii[k], lut);
                i_cur[k] = vi + ei[k];
            } else {
                i_cur[k] = NEG_INF;
            }

            if k >= 2 {
                let dk = logsumexp_fast(m_cur[k - 1] + prof.t_md[k - 1], d_cur[k - 1] + prof.t_dd[k - 1], lut);
                d_cur[k] = dk;
                x_e = logsumexp_fast(x_e, dk, lut);
            }
        }

        let j_cur = logsumexp_fast(x_j + t_loop, x_e + t_ej, lut);
        let c_cur = logsumexp_fast(x_c + t_loop, x_e + t_ec, lut);
        let n_cur = x_n + t_loop;
        let b_cur = logsumexp_fast(n_cur + t_move, j_cur + t_move, lut);

        x_n = n_cur;
        x_b = b_cur;
        x_j = j_cur;
        x_c = c_cur;

        std::mem::swap(&mut ws.fwd_m_prev, &mut ws.fwd_m_cur);
        std::mem::swap(&mut ws.fwd_i_prev, &mut ws.fwd_i_cur);
        std::mem::swap(&mut ws.fwd_d_prev, &mut ws.fwd_d_cur);
    }

    let tot_nats = (x_c + t_move) as f64;
    (tot_nats - null1_nats(l)) * INV_LN2
}

/// Probability-space AVX2+FMA 8-wide striped isolated-domain Forward for `forward_envelope_bits`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn forward_envelope_avx2(
    prof: &Profile,
    subseq: &[u8],
    full_len: usize,
    ws: &mut DpWorkspace,
) -> f64 {
    use std::arch::x86_64::*;

    #[inline(always)]
    unsafe fn shift_l1_zero(v: __m256, zero: __m256) -> __m256 {
        let carry = _mm256_permute2f128_ps::<0x08>(v, zero);
        _mm256_castsi256_ps(_mm256_alignr_epi8::<12>(
            _mm256_castps_si256(v),
            _mm256_castps_si256(carry),
        ))
    }

    #[inline(always)]
    unsafe fn hsum_ps(v: __m256) -> f32 {
        let hi = _mm256_extractf128_ps::<1>(v);
        let lo = _mm256_castps256_ps128(v);
        let s = _mm_add_ps(lo, hi);
        let s = _mm_add_ps(s, _mm_movehl_ps(s, s));
        let s = _mm_add_ss(s, _mm_shuffle_ps::<0x55>(s, s));
        _mm_cvtss_f32(s)
    }

    let q8 = prof.q8;
    let ld = subseq.len();
    if ld == 0 || prof.length == 0 || full_len == 0 {
        return f64::NEG_INFINITY;
    }

    let lf = full_len as f64;
    let loop_p_f64 = lf / (lf + 3.0);
    let loop_p = loop_p_f64 as f32;
    let move_p = (3.0 / (lf + 3.0)) as f32;

    let zero = _mm256_setzero_ps();
    let m_ptr = ws.vit_m8.as_mut_ptr() as *mut __m256;
    let i_ptr = ws.vit_i8.as_mut_ptr() as *mut __m256;
    let d_ptr = ws.vit_d8.as_mut_ptr() as *mut __m256;

    for q in 0..q8 {
        _mm256_store_ps(m_ptr.add(q) as *mut f32, zero);
        _mm256_store_ps(i_ptr.add(q) as *mut f32, zero);
        _mm256_store_ps(d_ptr.add(q) as *mut f32, zero);
    }

    let tmm_ptr = prof.fwd_tmm.as_ptr() as *const f32;
    let tmi_ptr = prof.fwd_tmi.as_ptr() as *const f32;
    let tmd_ptr = prof.fwd_tmd.as_ptr() as *const f32;
    let tim_ptr = prof.fwd_tim.as_ptr() as *const f32;
    let tii_ptr = prof.fwd_tii.as_ptr() as *const f32;
    let tdm_ptr = prof.fwd_tdm.as_ptr() as *const f32;
    let tdd_ptr = prof.fwd_tdd.as_ptr() as *const f32;
    let tbm_ptr = prof.fwd_tbm.as_ptr() as *const f32;
    let em_base = prof.fwd_em.as_ptr() as *const f32;

    let mut x_n = 1.0_f32;
    let mut x_b = move_p;
    let mut x_c = 0.0_f32;
    let mut log_scale = 0.0_f64;

    let rel_eps = _mm256_set1_ps(1e-6_f32);
    let abs_eps = _mm256_set1_ps(1e-30_f32);

    for &a in subseq {
        let em_row = em_base.add((a as usize) * q8 * 8);
        let xb_v = _mm256_set1_ps(x_b);

        let mut mp = shift_l1_zero(_mm256_load_ps(m_ptr.add(q8 - 1) as *const f32), zero);
        let mut ip = shift_l1_zero(_mm256_load_ps(i_ptr.add(q8 - 1) as *const f32), zero);
        let mut dp = shift_l1_zero(_mm256_load_ps(d_ptr.add(q8 - 1) as *const f32), zero);

        let mut xe_v = zero;
        let mut d_prev_m = zero;
        let mut d_prev_d = zero;

        for q in 0..q8 {
            let off = q * 8;
            let old_m = _mm256_load_ps(m_ptr.add(q) as *const f32);
            let old_i = _mm256_load_ps(i_ptr.add(q) as *const f32);
            let old_d = _mm256_load_ps(d_ptr.add(q) as *const f32);

            let mut mv = _mm256_mul_ps(xb_v, _mm256_load_ps(tbm_ptr.add(off)));
            mv = _mm256_fmadd_ps(mp, _mm256_load_ps(tmm_ptr.add(off)), mv);
            mv = _mm256_fmadd_ps(ip, _mm256_load_ps(tim_ptr.add(off)), mv);
            mv = _mm256_fmadd_ps(dp, _mm256_load_ps(tdm_ptr.add(off)), mv);
            mv = _mm256_mul_ps(mv, _mm256_load_ps(em_row.add(off)));
            _mm256_store_ps(m_ptr.add(q) as *mut f32, mv);

            let iv = _mm256_fmadd_ps(
                old_m,
                _mm256_load_ps(tmi_ptr.add(off)),
                _mm256_mul_ps(old_i, _mm256_load_ps(tii_ptr.add(off))),
            );
            _mm256_store_ps(i_ptr.add(q) as *mut f32, iv);

            let dv = _mm256_fmadd_ps(
                d_prev_m,
                _mm256_load_ps(tmd_ptr.add(off)),
                _mm256_mul_ps(d_prev_d, _mm256_load_ps(tdd_ptr.add(off))),
            );
            _mm256_store_ps(d_ptr.add(q) as *mut f32, dv);
            xe_v = _mm256_add_ps(xe_v, _mm256_add_ps(mv, dv));
            d_prev_m = mv;
            d_prev_d = dv;

            mp = old_m;
            ip = old_i;
            dp = old_d;
        }

        let m_wrap = shift_l1_zero(d_prev_m, zero);
        let d_wrap = shift_l1_zero(d_prev_d, zero);
        let mut d_carry = _mm256_fmadd_ps(
            m_wrap,
            _mm256_load_ps(tmd_ptr),
            _mm256_mul_ps(d_wrap, _mm256_load_ps(tdd_ptr)),
        );
        let mut q = 0usize;
        for _iter in 0..(q8 * 8) {
            let cur_d = _mm256_load_ps(d_ptr.add(q) as *const f32);
            let thresh = _mm256_fmadd_ps(cur_d, rel_eps, abs_eps);
            if _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(d_carry, thresh)) == 0 {
                break;
            }
            let updated = _mm256_add_ps(cur_d, d_carry);
            _mm256_store_ps(d_ptr.add(q) as *mut f32, updated);
            xe_v = _mm256_add_ps(xe_v, d_carry);
            q += 1;
            if q == q8 {
                q = 0;
                d_carry = _mm256_mul_ps(shift_l1_zero(d_carry, zero), _mm256_load_ps(tdd_ptr));
            } else {
                d_carry = _mm256_mul_ps(d_carry, _mm256_load_ps(tdd_ptr.add(q * 8)));
            }
        }

        let x_e = hsum_ps(xe_v);
        let c_cur = x_c * loop_p + x_e * 0.5_f32;
        let n_cur = x_n * loop_p;
        let b_cur = n_cur * move_p;

        x_n = n_cur;
        x_b = b_cur;
        x_c = c_cur;

        let scale = x_n + x_c + x_e;
        if !(scale > 0.0) || !scale.is_finite() {
            return f64::NAN;
        }
        if scale > 1e6_f32 || scale < 1e-6_f32 {
            let inv = 1.0_f32 / scale;
            let inv_v = _mm256_set1_ps(inv);
            for q2 in 0..q8 {
                let mq = _mm256_mul_ps(_mm256_load_ps(m_ptr.add(q2) as *const f32), inv_v);
                let iq = _mm256_mul_ps(_mm256_load_ps(i_ptr.add(q2) as *const f32), inv_v);
                let dq = _mm256_mul_ps(_mm256_load_ps(d_ptr.add(q2) as *const f32), inv_v);
                _mm256_store_ps(m_ptr.add(q2) as *mut f32, mq);
                _mm256_store_ps(i_ptr.add(q2) as *mut f32, iq);
                _mm256_store_ps(d_ptr.add(q2) as *mut f32, dq);
            }
            x_n *= inv;
            x_b *= inv;
            x_c *= inv;
            log_scale += (scale as f64).ln();
        }
    }

    let end_p = (x_c as f64) * (move_p as f64);
    if !(end_p > 0.0) || !end_p.is_finite() {
        return f64::NAN;
    }
    let flank_nats = (full_len.saturating_sub(ld) as f64) * loop_p_f64.ln();
    let tot_nats = log_scale + end_p.ln() + flank_nats;
    (tot_nats - null1_nats(full_len)) * INV_LN2
}

/// Isolated-domain Forward score in bits on envelope subsequence `subseq` (length `Ld`)
/// inside a target sequence of full length `full_len` (`L`).
/// Matches HMMER3 `p7_domaindef.c`: evaluates a single domain (`E -> C` with `0.5`, no `J` loop)
/// using the full-length `N/C` loop transitions `L/(L+3)` and `3/(L+3)`, adds
/// `(L - Ld) * ln(L / (L + 3))` for flanking residues outside the envelope, and subtracts
/// full-length `null1_nats(L)`.
fn forward_envelope_bits(
    prof: &Profile,
    subseq: &[u8],
    full_len: usize,
    ws: &mut DpWorkspace,
) -> f64 {
    let m = prof.length;
    let ld = subseq.len();
    if ld == 0 || m == 0 || full_len == 0 {
        return f64::NEG_INFINITY;
    }
    let stride = m + 1;
    let lut = logsum_lut();

    let lf = full_len as f64;
    let t_loop_f64 = (lf / (lf + 3.0)).ln();
    let t_loop = t_loop_f64 as f32;
    let t_move = (3.0 / (lf + 3.0)).ln() as f32;
    let t_ec = (0.5_f64).ln() as f32;

    ws.fwd_m_prev[..=m].fill(NEG_INF);
    ws.fwd_i_prev[..=m].fill(NEG_INF);
    ws.fwd_d_prev[..=m].fill(NEG_INF);

    let mut x_n = 0.0_f32;
    let mut x_b = t_move;
    let mut x_c = NEG_INF;

    for &a in subseq {
        let em = &prof.em_lod[(a as usize) * stride..];
        let ei = &prof.ei_lod[(a as usize) * stride..];
        let m_prev = &ws.fwd_m_prev;
        let i_prev = &ws.fwd_i_prev;
        let d_prev = &ws.fwd_d_prev;
        let m_cur = &mut ws.fwd_m_cur;
        let i_cur = &mut ws.fwd_i_cur;
        let d_cur = &mut ws.fwd_d_cur;

        m_cur[0] = NEG_INF;
        i_cur[0] = NEG_INF;
        d_cur[0] = NEG_INF;
        d_cur[1] = NEG_INF;

        let mut x_e = NEG_INF;
        for k in 1..=m {
            let mut v = logsumexp_fast(x_b + prof.t_bm[k], m_prev[k - 1] + prof.t_mm[k - 1], lut);
            v = logsumexp_fast(v, i_prev[k - 1] + prof.t_im[k - 1], lut);
            v = logsumexp_fast(v, d_prev[k - 1] + prof.t_dm[k - 1], lut);
            let mk = v + em[k];
            m_cur[k] = mk;
            x_e = logsumexp_fast(x_e, mk, lut);

            if k < m {
                let vi = logsumexp_fast(m_prev[k] + prof.t_mi[k], i_prev[k] + prof.t_ii[k], lut);
                i_cur[k] = vi + ei[k];
            } else {
                i_cur[k] = NEG_INF;
            }

            if k >= 2 {
                let dk = logsumexp_fast(m_cur[k - 1] + prof.t_md[k - 1], d_cur[k - 1] + prof.t_dd[k - 1], lut);
                d_cur[k] = dk;
                x_e = logsumexp_fast(x_e, dk, lut);
            }
        }

        let c_cur = logsumexp_fast(x_c + t_loop, x_e + t_ec, lut);
        let n_cur = x_n + t_loop;
        let b_cur = n_cur + t_move;

        x_n = n_cur;
        x_b = b_cur;
        x_c = c_cur;

        std::mem::swap(&mut ws.fwd_m_prev, &mut ws.fwd_m_cur);
        std::mem::swap(&mut ws.fwd_i_prev, &mut ws.fwd_i_cur);
        std::mem::swap(&mut ws.fwd_d_prev, &mut ws.fwd_d_cur);
    }

    let env_tot_nats = (x_c + t_move) as f64;
    let flank_nats = (full_len.saturating_sub(ld) as f64) * t_loop_f64;
    (env_tot_nats + flank_nats - null1_nats(full_len)) * INV_LN2
}

/// Stage 3b: Full Forward + Backward + Null2 composition bias + domain envelope post-processing.
/// Uses AVX2+FMA scaled probability-space Forward/Backward with `BN[0]` self-verification and
/// exact scalar log-space fallback on numerical edge cases or non-AVX2 hosts.
#[inline]
pub fn evaluate_hit_full(
    prof: &Profile,
    seq: &[u8],
    n_seqs: usize,
    use_bias: bool,
    dom_inc_thresh: Option<f64>,
    ws: &mut DpWorkspace,
) -> HitEval {
    #[cfg(target_arch = "x86_64")]
    {
        if !seq.is_empty()
            && prof.length > 0
            && is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("fma")
        {
            let _ftz = unsafe { FtzDazGuard::enter() };
            if let Some(ev) =
                unsafe { evaluate_hit_full_avx2(prof, seq, n_seqs, use_bias, dom_inc_thresh, ws) }
            {
                return ev;
            }
        }
    }

    evaluate_hit_full_scalar(prof, seq, n_seqs, use_bias, dom_inc_thresh, ws)
}

/// AVX2+FMA probability-space Forward + fused 1-row Backward/Posterior + `O(L*q8 + 20*M)` Null2
/// + domain envelope evaluation. Returns `None` if any row scale or the `BN[0] == 1` conservation
/// invariant fails, triggering the exact scalar log-space fallback.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn evaluate_hit_full_avx2(
    prof: &Profile,
    seq: &[u8],
    n_seqs: usize,
    use_bias: bool,
    dom_inc_thresh: Option<f64>,
    ws: &mut DpWorkspace,
) -> Option<HitEval> {
    use std::arch::x86_64::*;

    #[inline(always)]
    unsafe fn shift_l1_zero(v: __m256, zero: __m256) -> __m256 {
        let carry = _mm256_permute2f128_ps::<0x08>(v, zero);
        _mm256_castsi256_ps(_mm256_alignr_epi8::<12>(
            _mm256_castps_si256(v),
            _mm256_castps_si256(carry),
        ))
    }

    #[inline(always)]
    unsafe fn shift_r1_zero(v: __m256, zero: __m256) -> __m256 {
        let carry = _mm256_permute2f128_ps::<0x81>(v, zero);
        _mm256_castsi256_ps(_mm256_alignr_epi8::<4>(
            _mm256_castps_si256(carry),
            _mm256_castps_si256(v),
        ))
    }

    #[inline(always)]
    unsafe fn hsum_ps(v: __m256) -> f32 {
        let hi = _mm256_extractf128_ps::<1>(v);
        let lo = _mm256_castps256_ps128(v);
        let s = _mm_add_ps(lo, hi);
        let s = _mm_add_ps(s, _mm_movehl_ps(s, s));
        let s = _mm_add_ss(s, _mm_shuffle_ps::<0x55>(s, s));
        _mm_cvtss_f32(s)
    }

    let m = prof.length;
    let q8 = prof.q8;
    let l = seq.len();
    let stride = m + 1;
    ws.ensure_m(m);
    ws.ensure_fb_avx2(l, q8);

    let lf = l as f64;
    let loop_p = (lf / (lf + 3.0)) as f32;
    let move_p = (3.0 / (lf + 3.0)) as f32;

    let zero = _mm256_setzero_ps();
    let rel_eps = _mm256_set1_ps(1e-6_f32);
    let abs_eps = _mm256_set1_ps(1e-30_f32);

    let fm_base = ws.fb_fm8.as_mut_ptr() as *mut __m256;
    let fi_base = ws.fb_fi8.as_mut_ptr() as *mut __m256;
    let d_ptr = ws.vit_d8.as_mut_ptr() as *mut __m256;

    // Row 0 initialization.
    for q in 0..q8 {
        _mm256_store_ps(fm_base.add(q) as *mut f32, zero);
        _mm256_store_ps(fi_base.add(q) as *mut f32, zero);
        _mm256_store_ps(d_ptr.add(q) as *mut f32, zero);
    }
    ws.fb_fn[0] = 1.0;
    ws.fb_fb[0] = move_p;
    ws.fb_fe[0] = 0.0;
    ws.fb_fj[0] = 0.0;
    ws.fb_fc[0] = 0.0;
    ws.fb_scales[0] = 1.0;

    let tmm_ptr = prof.fwd_tmm.as_ptr() as *const f32;
    let tmi_ptr = prof.fwd_tmi.as_ptr() as *const f32;
    let tmd_ptr = prof.fwd_tmd.as_ptr() as *const f32;
    let tim_ptr = prof.fwd_tim.as_ptr() as *const f32;
    let tii_ptr = prof.fwd_tii.as_ptr() as *const f32;
    let tdm_ptr = prof.fwd_tdm.as_ptr() as *const f32;
    let tdd_ptr = prof.fwd_tdd.as_ptr() as *const f32;
    let tbm_ptr = prof.fwd_tbm.as_ptr() as *const f32;
    let em_base = prof.fwd_em.as_ptr() as *const f32;

    // Forward pass with per-row scaling so `F_hat[i] = F_true[i] / prod_{t=1..=i} scale[t]`.
    let mut log_scale_sum = 0.0_f64;
    for i in 1..=l {
        let a = seq[i - 1] as usize;
        let em_row = em_base.add(a * q8 * 8);
        let prev_m = fm_base.add((i - 1) * q8);
        let prev_i = fi_base.add((i - 1) * q8);
        let cur_m = fm_base.add(i * q8);
        let cur_i = fi_base.add(i * q8);
        let xb_v = _mm256_set1_ps(ws.fb_fb[i - 1]);

        let mut mp = shift_l1_zero(_mm256_load_ps(prev_m.add(q8 - 1) as *const f32), zero);
        let mut ip = shift_l1_zero(_mm256_load_ps(prev_i.add(q8 - 1) as *const f32), zero);
        let mut dp = shift_l1_zero(_mm256_load_ps(d_ptr.add(q8 - 1) as *const f32), zero);

        let mut xe_v = zero;
        let mut d_prev_m = zero;
        let mut d_prev_d = zero;

        for q in 0..q8 {
            let off = q * 8;
            let old_m = _mm256_load_ps(prev_m.add(q) as *const f32);
            let old_i = _mm256_load_ps(prev_i.add(q) as *const f32);
            let old_d = _mm256_load_ps(d_ptr.add(q) as *const f32);

            let mut mv = _mm256_mul_ps(xb_v, _mm256_load_ps(tbm_ptr.add(off)));
            mv = _mm256_fmadd_ps(mp, _mm256_load_ps(tmm_ptr.add(off)), mv);
            mv = _mm256_fmadd_ps(ip, _mm256_load_ps(tim_ptr.add(off)), mv);
            mv = _mm256_fmadd_ps(dp, _mm256_load_ps(tdm_ptr.add(off)), mv);
            mv = _mm256_mul_ps(mv, _mm256_load_ps(em_row.add(off)));
            _mm256_store_ps(cur_m.add(q) as *mut f32, mv);

            let iv = _mm256_fmadd_ps(
                old_m,
                _mm256_load_ps(tmi_ptr.add(off)),
                _mm256_mul_ps(old_i, _mm256_load_ps(tii_ptr.add(off))),
            );
            _mm256_store_ps(cur_i.add(q) as *mut f32, iv);

            let dv = _mm256_fmadd_ps(
                d_prev_m,
                _mm256_load_ps(tmd_ptr.add(off)),
                _mm256_mul_ps(d_prev_d, _mm256_load_ps(tdd_ptr.add(off))),
            );
            _mm256_store_ps(d_ptr.add(q) as *mut f32, dv);
            xe_v = _mm256_add_ps(xe_v, _mm256_add_ps(mv, dv));
            d_prev_m = mv;
            d_prev_d = dv;

            mp = old_m;
            ip = old_i;
            dp = old_d;
        }

        let m_wrap = shift_l1_zero(d_prev_m, zero);
        let d_wrap = shift_l1_zero(d_prev_d, zero);
        let mut d_carry = _mm256_fmadd_ps(
            m_wrap,
            _mm256_load_ps(tmd_ptr),
            _mm256_mul_ps(d_wrap, _mm256_load_ps(tdd_ptr)),
        );
        let mut q = 0usize;
        for _iter in 0..(q8 * 8) {
            let cur_d = _mm256_load_ps(d_ptr.add(q) as *const f32);
            let thresh = _mm256_fmadd_ps(cur_d, rel_eps, abs_eps);
            if _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(d_carry, thresh)) == 0 {
                break;
            }
            let updated = _mm256_add_ps(cur_d, d_carry);
            _mm256_store_ps(d_ptr.add(q) as *mut f32, updated);
            xe_v = _mm256_add_ps(xe_v, d_carry);
            q += 1;
            if q == q8 {
                q = 0;
                d_carry = _mm256_mul_ps(shift_l1_zero(d_carry, zero), _mm256_load_ps(tdd_ptr));
            } else {
                d_carry = _mm256_mul_ps(d_carry, _mm256_load_ps(tdd_ptr.add(q * 8)));
            }
        }

        let x_e = hsum_ps(xe_v);
        let j_cur = ws.fb_fj[i - 1] * loop_p + x_e * 0.5_f32;
        let c_cur = ws.fb_fc[i - 1] * loop_p + x_e * 0.5_f32;
        let n_cur = ws.fb_fn[i - 1] * loop_p;
        let b_cur = (n_cur + j_cur) * move_p;

        let scale = n_cur + j_cur + c_cur + x_e;
        if !(scale > 0.0) || !scale.is_finite() {
            return None;
        }
        let inv = 1.0_f32 / scale;
        let inv_v = _mm256_set1_ps(inv);
        for q2 in 0..q8 {
            let mq = _mm256_mul_ps(_mm256_load_ps(cur_m.add(q2) as *const f32), inv_v);
            let iq = _mm256_mul_ps(_mm256_load_ps(cur_i.add(q2) as *const f32), inv_v);
            let dq = _mm256_mul_ps(_mm256_load_ps(d_ptr.add(q2) as *const f32), inv_v);
            _mm256_store_ps(cur_m.add(q2) as *mut f32, mq);
            _mm256_store_ps(cur_i.add(q2) as *mut f32, iq);
            _mm256_store_ps(d_ptr.add(q2) as *mut f32, dq);
        }
        ws.fb_fn[i] = n_cur * inv;
        ws.fb_fb[i] = b_cur * inv;
        ws.fb_fe[i] = x_e * inv;
        ws.fb_fj[i] = j_cur * inv;
        ws.fb_fc[i] = c_cur * inv;
        ws.fb_scales[i] = scale;
        log_scale_sum += (scale as f64).ln();
    }

    let end_p = (ws.fb_fc[l] as f64) * (move_p as f64);
    if !(end_p > 0.0) || !end_p.is_finite() {
        return None;
    }
    let tot_nats = log_scale_sum + end_p.ln();
    let raw_fwd_bits = (tot_nats - null1_nats(l)) * INV_LN2;

    // Fused Backward + Posterior pass.
    // Scaling `B_hat[L]` by `1 / (FC_hat[L] * move_p)` and dividing by `scale[i + 1]` at each step
    // guarantees `F_hat[X, i] * B_hat[X, i] == P(X at i | seq)` directly with zero `exp()` calls.
    let bm_ptr = ws.bwd_bm8.as_mut_ptr() as *mut __m256;
    let bi_ptr = ws.bwd_bi8.as_mut_ptr() as *mut __m256;
    let bd_ptr = ws.bwd_bd8.as_mut_ptr() as *mut __m256;
    let vm_ptr = ws.bwd_vm8.as_mut_ptr() as *mut __m256;

    let btmm_ptr = prof.bwd_tmm.as_ptr() as *const f32;
    let btmd_ptr = prof.bwd_tmd.as_ptr() as *const f32;
    let btim_ptr = prof.bwd_tim.as_ptr() as *const f32;
    let btdm_ptr = prof.bwd_tdm.as_ptr() as *const f32;
    let btdd_ptr = prof.bwd_tdd.as_ptr() as *const f32;
    let bval_ptr = prof.bwd_valid.as_ptr() as *const f32;
    let bvald_ptr = prof.bwd_valid_d.as_ptr() as *const f32;

    let mut b_c = 1.0_f32 / ws.fb_fc[l];
    if !b_c.is_finite() {
        return None;
    }
    let mut b_j = 0.0_f32;
    let mut b_n = 0.0_f32;
    let b_e_l = b_c * 0.5_f32;

    // Row L Backward + Posterior.
    {
        let be_v = _mm256_set1_ps(b_e_l);
        let mut bd_next = zero;
        for q in (0..q8).rev() {
            let off = q * 8;
            let bd_cur = _mm256_fmadd_ps(
                _mm256_load_ps(btdd_ptr.add(off)),
                bd_next,
                _mm256_mul_ps(be_v, _mm256_load_ps(bvald_ptr.add(off))),
            );
            _mm256_store_ps(bd_ptr.add(q) as *mut f32, bd_cur);
            bd_next = bd_cur;
        }
        let mut d_carry = _mm256_mul_ps(
            shift_r1_zero(bd_next, zero),
            _mm256_load_ps(btdd_ptr.add((q8 - 1) * 8)),
        );
        let mut q = q8 - 1;
        for _iter in 0..(q8 * 8) {
            let cur_d = _mm256_load_ps(bd_ptr.add(q) as *const f32);
            let thresh = _mm256_fmadd_ps(cur_d, rel_eps, abs_eps);
            if _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(d_carry, thresh)) == 0 {
                break;
            }
            _mm256_store_ps(bd_ptr.add(q) as *mut f32, _mm256_add_ps(cur_d, d_carry));
            if q == 0 {
                q = q8 - 1;
                d_carry = _mm256_mul_ps(
                    shift_r1_zero(d_carry, zero),
                    _mm256_load_ps(btdd_ptr.add((q8 - 1) * 8)),
                );
            } else {
                q -= 1;
                d_carry = _mm256_mul_ps(d_carry, _mm256_load_ps(btdd_ptr.add(q * 8)));
            }
        }

        let bd0_shr1 = shift_r1_zero(_mm256_load_ps(bd_ptr as *const f32), zero);
        let fm_row = fm_base.add(l * q8);
        let mut sum_pm = zero;
        for q in 0..q8 {
            let off = q * 8;
            let bd_nq = if q + 1 < q8 {
                _mm256_load_ps(bd_ptr.add(q + 1) as *const f32)
            } else {
                bd0_shr1
            };
            let bm_cur = _mm256_fmadd_ps(
                _mm256_load_ps(btmd_ptr.add(off)),
                bd_nq,
                _mm256_mul_ps(be_v, _mm256_load_ps(bval_ptr.add(off))),
            );
            _mm256_store_ps(bm_ptr.add(q) as *mut f32, bm_cur);
            _mm256_store_ps(bi_ptr.add(q) as *mut f32, zero);

            let pm_vec = _mm256_mul_ps(_mm256_load_ps(fm_row.add(q) as *const f32), bm_cur);
            _mm256_store_ps(fm_row.add(q) as *mut f32, pm_vec);
            sum_pm = _mm256_add_ps(sum_pm, pm_vec);
        }
        ws.p_align[l] = hsum_ps(sum_pm).clamp(0.0, 1.0);
        ws.p_j[l] = 0.0;
    }

    let mut exp_dom = (ws.fb_fe[l] * b_e_l) as f64;
    let mut bn_zero = 0.0_f32;

    for i in (0..l).rev() {
        let a = seq[i] as usize;
        let em_row = em_base.add(a * q8 * 8);
        let inv_s = 1.0_f32 / ws.fb_scales[i + 1];
        let inv_v = _mm256_set1_ps(inv_s);

        let mut bb_v = zero;
        for q in 0..q8 {
            let off = q * 8;
            let vm = _mm256_mul_ps(
                _mm256_mul_ps(_mm256_load_ps(bm_ptr.add(q) as *const f32), inv_v),
                _mm256_load_ps(em_row.add(off)),
            );
            _mm256_store_ps(vm_ptr.add(q) as *mut f32, vm);
            bb_v = _mm256_fmadd_ps(_mm256_load_ps(tbm_ptr.add(off)), vm, bb_v);
        }
        let b_b = hsum_ps(bb_v);
        let b_n_cur = (b_n * inv_s) * loop_p + b_b * move_p;
        let b_j_cur = (b_j * inv_s) * loop_p + b_b * move_p;
        let b_c_cur = (b_c * inv_s) * loop_p;
        let b_e_cur = (b_c_cur + b_j_cur) * 0.5_f32;

        if i == 0 {
            bn_zero = b_n_cur;
            break;
        }

        let be_v = _mm256_set1_ps(b_e_cur);
        let vm0_shr1 = shift_r1_zero(_mm256_load_ps(vm_ptr as *const f32), zero);

        // Pass 1 for BD[i] from q = q8 - 1 down to 0.
        let mut bd_next = zero;
        for q in (0..q8).rev() {
            let off = q * 8;
            let vm_nq = if q + 1 < q8 {
                _mm256_load_ps(vm_ptr.add(q + 1) as *const f32)
            } else {
                vm0_shr1
            };
            let base = _mm256_fmadd_ps(
                _mm256_load_ps(btdm_ptr.add(off)),
                vm_nq,
                _mm256_mul_ps(be_v, _mm256_load_ps(bvald_ptr.add(off))),
            );
            let bd_cur = _mm256_fmadd_ps(_mm256_load_ps(btdd_ptr.add(off)), bd_next, base);
            _mm256_store_ps(bd_ptr.add(q) as *mut f32, bd_cur);
            bd_next = bd_cur;
        }

        // Cross-stripe BD carry propagation.
        let mut d_carry = _mm256_mul_ps(
            shift_r1_zero(bd_next, zero),
            _mm256_load_ps(btdd_ptr.add((q8 - 1) * 8)),
        );
        let mut q = q8 - 1;
        for _iter in 0..(q8 * 8) {
            let cur_d = _mm256_load_ps(bd_ptr.add(q) as *const f32);
            let thresh = _mm256_fmadd_ps(cur_d, rel_eps, abs_eps);
            if _mm256_movemask_ps(_mm256_cmp_ps::<_CMP_GT_OQ>(d_carry, thresh)) == 0 {
                break;
            }
            _mm256_store_ps(bd_ptr.add(q) as *mut f32, _mm256_add_ps(cur_d, d_carry));
            if q == 0 {
                q = q8 - 1;
                d_carry = _mm256_mul_ps(
                    shift_r1_zero(d_carry, zero),
                    _mm256_load_ps(btdd_ptr.add((q8 - 1) * 8)),
                );
            } else {
                q -= 1;
                d_carry = _mm256_mul_ps(d_carry, _mm256_load_ps(btdd_ptr.add(q * 8)));
            }
        }

        // Compute BM[i], BI[i], overwrite FM[i] with posterior P(M_i), and sum P(M_i), P(I_i).
        let bd0_shr1 = shift_r1_zero(_mm256_load_ps(bd_ptr as *const f32), zero);
        let fm_row = fm_base.add(i * q8);
        let fi_row = fi_base.add(i * q8);
        let mut sum_pm = zero;
        let mut sum_pi = zero;

        for q in 0..q8 {
            let off = q * 8;
            let vm_nq = if q + 1 < q8 {
                _mm256_load_ps(vm_ptr.add(q + 1) as *const f32)
            } else {
                vm0_shr1
            };
            let bd_nq = if q + 1 < q8 {
                _mm256_load_ps(bd_ptr.add(q + 1) as *const f32)
            } else {
                bd0_shr1
            };
            let bi_ns = _mm256_mul_ps(_mm256_load_ps(bi_ptr.add(q) as *const f32), inv_v);

            let mut bm_cur = _mm256_mul_ps(be_v, _mm256_load_ps(bval_ptr.add(off)));
            bm_cur = _mm256_fmadd_ps(_mm256_load_ps(btmm_ptr.add(off)), vm_nq, bm_cur);
            bm_cur = _mm256_fmadd_ps(_mm256_load_ps(tmi_ptr.add(off)), bi_ns, bm_cur);
            bm_cur = _mm256_fmadd_ps(_mm256_load_ps(btmd_ptr.add(off)), bd_nq, bm_cur);

            let bi_cur = _mm256_fmadd_ps(
                _mm256_load_ps(tii_ptr.add(off)),
                bi_ns,
                _mm256_mul_ps(_mm256_load_ps(btim_ptr.add(off)), vm_nq),
            );

            _mm256_store_ps(bm_ptr.add(q) as *mut f32, bm_cur);
            _mm256_store_ps(bi_ptr.add(q) as *mut f32, bi_cur);

            let pm_vec = _mm256_mul_ps(_mm256_load_ps(fm_row.add(q) as *const f32), bm_cur);
            let pi_vec = _mm256_mul_ps(_mm256_load_ps(fi_row.add(q) as *const f32), bi_cur);
            _mm256_store_ps(fm_row.add(q) as *mut f32, pm_vec);
            sum_pm = _mm256_add_ps(sum_pm, pm_vec);
            sum_pi = _mm256_add_ps(sum_pi, pi_vec);
        }

        let p_m_i = hsum_ps(sum_pm);
        let p_i_i = hsum_ps(sum_pi);
        ws.p_align[i] = (p_m_i + p_i_i).clamp(0.0, 1.0);
        ws.p_j[i] = (ws.fb_fj[i] * b_j_cur).clamp(0.0, 1.0);
        exp_dom += (ws.fb_fe[i] * b_e_cur) as f64;

        b_n = b_n_cur;
        b_j = b_j_cur;
        b_c = b_c_cur;
    }

    // Conservation check: `FN_hat[0] * BN_hat[0] == 1.0`. Any drift triggers exact scalar fallback.
    if !bn_zero.is_finite() || (bn_zero - 1.0_f32).abs() > 0.05_f32 || !exp_dom.is_finite() {
        return None;
    }

    // Segment contiguous domain envelopes from posterior aligned probabilities `p_align[1..=l]`.
    let envelopes = segment_envelopes(&ws.p_align, &ws.p_j, l);

    // Evaluate each domain envelope with full-length-normalized Forward and envelope-local Null2.
    let n_env = envelopes.len() as u32;
    let mut best_dom_score = f64::NEG_INFINITY;
    let mut best_dom_bias = 0.0_f64;
    let mut best_dom_evalue = f64::INFINITY;
    let mut inc_count = 0u32;
    let mut seq_null2_ll = 0.0_f64;
    let omega_ln = NULL2_OMEGA.ln();

    for &(env_a, env_b) in &envelopes {
        let subseq = &seq[env_a - 1..env_b];
        let env_raw_avx = forward_envelope_avx2(prof, subseq, l, ws);
        let env_raw = if env_raw_avx.is_finite() {
            env_raw_avx
        } else {
            forward_envelope_bits(prof, subseq, l, ws)
        };

        // Envelope-local Null2 (`p7_GNull2_ByExpectation`): sum per-node match posteriors
        // across `env_a..=env_b` in AVX2, then dot-product once against `em_ratio` (`O(L*q8 + 20*M)`).
        let (env_ll, env_bias) = if !use_bias {
            (0.0, 0.0)
        } else {
            let ld = (env_b - env_a + 1) as f64;
            let pm_acc = ws.null2_pm8.as_mut_ptr() as *mut __m256;
            for q in 0..q8 {
                _mm256_store_ps(pm_acc.add(q) as *mut f32, zero);
            }
            let fm_ro = ws.fb_fm8.as_ptr() as *const __m256;
            for pos in env_a..=env_b {
                let row_ptr = fm_ro.add(pos * q8);
                for q in 0..q8 {
                    let s = _mm256_add_ps(
                        _mm256_load_ps(pm_acc.add(q) as *const f32),
                        _mm256_load_ps(row_ptr.add(q) as *const f32),
                    );
                    _mm256_store_ps(pm_acc.add(q) as *mut f32, s);
                }
            }

            let pm_scalar = &mut ws.null2_pm_scalar;
            let mut z_match = 0.0_f64;
            for q in 0..q8 {
                let lanes = ws.null2_pm8[q].0;
                for r in 0..8 {
                    let k0 = r * q8 + q;
                    if k0 < m {
                        let v = lanes[r] as f64;
                        pm_scalar[k0 + 1] = v;
                        z_match += v;
                    }
                }
            }
            if z_match <= 1e-6 {
                (0.0, 0.0)
            } else {
                let mut n2 = [0.0_f64; ALPH_SIZE];
                for a in 0..ALPH_SIZE {
                    let em_r = &prof.em_ratio[a * stride..];
                    let mut acc = 0.0_f64;
                    for k in 1..=m {
                        acc += pm_scalar[k] * (em_r[k] as f64);
                    }
                    n2[a] = acc;
                }
                let xfactor = (ld - z_match).max(0.0);
                let inv_denom = 1.0 / (z_match + xfactor);
                let mut ll = 0.0_f64;
                for pos in env_a..=env_b {
                    let a = seq[pos - 1] as usize;
                    let ratio = if a < ALPH_SIZE {
                        ((n2[a] + xfactor) * inv_denom).max(1e-30)
                    } else {
                        1.0
                    };
                    ll += ratio.ln();
                }
                let bias_nats = logsumexp_exact(0.0, omega_ln + ll);
                (ll, (bias_nats * INV_LN2).max(0.0))
            }
        };

        seq_null2_ll += env_ll;

        let d_score = env_raw - env_bias;
        let d_eval = (n_seqs as f64) * exp_pvalue(d_score, prof.stats_fwd);

        if let Some(dt) = dom_inc_thresh {
            if d_score >= dt {
                inc_count += 1;
            }
        } else if d_eval <= 0.01 {
            inc_count += 1;
        }

        if d_score > best_dom_score {
            best_dom_score = d_score;
            best_dom_bias = env_bias;
            best_dom_evalue = d_eval;
        }
    }

    // Sequence-level Null2 bias aggregates envelope Null2 log-likelihoods with a single omega prior.
    let mut seq_bias = if use_bias {
        (logsumexp_exact(0.0, omega_ln + seq_null2_ll) * INV_LN2).max(0.0)
    } else {
        0.0
    };
    let mut seq_score = raw_fwd_bits - seq_bias;
    // Full-sequence score is never below the best single-domain score (HMMER3 p7_domaindef.c).
    if best_dom_score > seq_score {
        seq_score = best_dom_score;
        seq_bias = best_dom_bias;
    }
    let seq_evalue = (n_seqs as f64) * exp_pvalue(seq_score, prof.stats_fwd);

    Some(HitEval {
        raw_fwd_bits,
        seq_score,
        seq_bias,
        seq_evalue,
        dom_score: best_dom_score,
        dom_bias: best_dom_bias,
        dom_evalue: best_dom_evalue,
        exp_dom,
        reg: n_env,
        clu: 0,
        ov: 0,
        env: n_env,
        dom: n_env,
        rep: n_env,
        inc: inc_count,
    })
}

/// Scalar log-space Stage 3b Forward + Backward + Null2 + domain evaluation (reference & fallback).
pub fn evaluate_hit_full_scalar(
    prof: &Profile,
    seq: &[u8],
    n_seqs: usize,
    use_bias: bool,
    dom_inc_thresh: Option<f64>,
    ws: &mut DpWorkspace,
) -> HitEval {
    let m = prof.length;
    let l = seq.len();
    let stride = m + 1;
    let lut = logsum_lut();
    ws.ensure_m(m);
    ws.ensure_fb(l, m);

    let lf = l as f64;
    let t_loop = (lf / (lf + 3.0)).ln() as f32;
    let t_move = (3.0 / (lf + 3.0)).ln() as f32;
    let t_ej = (0.5_f64).ln() as f32;
    let t_ec = t_ej;

    let cells = (l + 1) * stride;
    ws.fb_fm[..cells].fill(NEG_INF);
    ws.fb_fi[..cells].fill(NEG_INF);
    ws.fb_fd[..cells].fill(NEG_INF);
    ws.fb_bm[..cells].fill(NEG_INF);
    ws.fb_bi[..cells].fill(NEG_INF);
    ws.fb_bd[..cells].fill(NEG_INF);
    ws.fb_fn[..=l].fill(NEG_INF);
    ws.fb_fb[..=l].fill(NEG_INF);
    ws.fb_fe[..=l].fill(NEG_INF);
    ws.fb_fj[..=l].fill(NEG_INF);
    ws.fb_fc[..=l].fill(NEG_INF);
    ws.fb_be[..=l].fill(NEG_INF);

    // Forward pass storing all rows (L1 LUT matches HMMER3 p7_FLogsum precision without subnormals).
    ws.fb_fn[0] = 0.0;
    ws.fb_fb[0] = t_move;

    for i in 1..=l {
        let a = seq[i - 1] as usize;
        let em = &prof.em_lod[a * stride..];
        let ei = &prof.ei_lod[a * stride..];
        let prev_row = (i - 1) * stride;
        let cur_row = i * stride;
        let xb = ws.fb_fb[i - 1];
        let mut xe = NEG_INF;

        for k in 1..=m {
            let mut v = logsumexp_fast(xb + prof.t_bm[k], ws.fb_fm[prev_row + k - 1] + prof.t_mm[k - 1], lut);
            v = logsumexp_fast(v, ws.fb_fi[prev_row + k - 1] + prof.t_im[k - 1], lut);
            v = logsumexp_fast(v, ws.fb_fd[prev_row + k - 1] + prof.t_dm[k - 1], lut);
            let mk = v + em[k];
            ws.fb_fm[cur_row + k] = mk;
            xe = logsumexp_fast(xe, mk, lut);

            if k < m {
                let vi = logsumexp_fast(
                    ws.fb_fm[prev_row + k] + prof.t_mi[k],
                    ws.fb_fi[prev_row + k] + prof.t_ii[k],
                    lut,
                );
                ws.fb_fi[cur_row + k] = vi + ei[k];
            }
            if k >= 2 {
                let dk = logsumexp_fast(
                    ws.fb_fm[cur_row + k - 1] + prof.t_md[k - 1],
                    ws.fb_fd[cur_row + k - 1] + prof.t_dd[k - 1],
                    lut,
                );
                ws.fb_fd[cur_row + k] = dk;
                xe = logsumexp_fast(xe, dk, lut);
            }
        }
        ws.fb_fe[i] = xe;
        ws.fb_fj[i] = logsumexp_fast(ws.fb_fj[i - 1] + t_loop, xe + t_ej, lut);
        ws.fb_fc[i] = logsumexp_fast(ws.fb_fc[i - 1] + t_loop, xe + t_ec, lut);
        ws.fb_fn[i] = ws.fb_fn[i - 1] + t_loop;
        ws.fb_fb[i] = logsumexp_fast(ws.fb_fn[i] + t_move, ws.fb_fj[i] + t_move, lut);
    }

    let tot = (ws.fb_fc[l] + t_move) as f64;
    let raw_fwd_bits = (tot - null1_nats(l)) * INV_LN2;

    // Backward pass.
    let mut b_c = t_move;
    let mut b_j = NEG_INF;
    let mut b_n = NEG_INF;
    let b_e_l = b_c + t_ec;
    ws.fb_be[l] = b_e_l;
    let last_row = l * stride;
    for k in (1..=m).rev() {
        let mut vm = b_e_l;
        if k < m {
            vm = logsumexp_fast(vm, ws.fb_bd[last_row + k + 1] + prof.t_md[k], lut);
        }
        ws.fb_bm[last_row + k] = vm;
        if k >= 2 {
            let mut vd = b_e_l;
            if k < m {
                vd = logsumexp_fast(vd, ws.fb_bd[last_row + k + 1] + prof.t_dd[k], lut);
            }
            ws.fb_bd[last_row + k] = vd;
        }
    }

    // Track `P(J at i)` for domain boundary splitting while stepping backward.
    ws.p_j[l] = 0.0;
    for i in (0..l).rev() {
        let a = seq[i] as usize; // residue i + 1
        let em = &prof.em_lod[a * stride..];
        let ei = &prof.ei_lod[a * stride..];
        let cur_row = i * stride;
        let next_row = (i + 1) * stride;

        let mut b_b = NEG_INF;
        for k in 1..=m {
            b_b = logsumexp_fast(b_b, prof.t_bm[k] + em[k] + ws.fb_bm[next_row + k], lut);
        }
        let b_n_cur = logsumexp_fast(b_n + t_loop, b_b + t_move, lut);
        let b_j_cur = logsumexp_fast(b_j + t_loop, b_b + t_move, lut);
        let b_c_cur = b_c + t_loop;
        let b_e_cur = logsumexp_fast(b_c_cur + t_ec, b_j_cur + t_ej, lut);
        ws.fb_be[i] = b_e_cur;

        if i >= 1 {
            let diff_j = (ws.fb_fj[i] as f64) + (b_j_cur as f64) - tot;
            ws.p_j[i] = if diff_j > -20.0 {
                diff_j.exp().clamp(0.0, 1.0) as f32
            } else {
                0.0
            };
        }

        for k in (1..=m).rev() {
            let mut vm = b_e_cur;
            if k < m {
                vm = logsumexp_fast(vm, prof.t_mm[k] + em[k + 1] + ws.fb_bm[next_row + k + 1], lut);
                vm = logsumexp_fast(vm, prof.t_mi[k] + ei[k] + ws.fb_bi[next_row + k], lut);
                vm = logsumexp_fast(vm, prof.t_md[k] + ws.fb_bd[cur_row + k + 1], lut);
            }
            ws.fb_bm[cur_row + k] = vm;

            if k < m {
                ws.fb_bi[cur_row + k] = logsumexp_fast(
                    prof.t_im[k] + em[k + 1] + ws.fb_bm[next_row + k + 1],
                    prof.t_ii[k] + ei[k] + ws.fb_bi[next_row + k],
                    lut,
                );
            }

            if k >= 2 {
                let mut vd = b_e_cur;
                if k < m {
                    vd = logsumexp_fast(vd, prof.t_dm[k] + em[k + 1] + ws.fb_bm[next_row + k + 1], lut);
                    vd = logsumexp_fast(vd, prof.t_dd[k] + ws.fb_bd[cur_row + k + 1], lut);
                }
                ws.fb_bd[cur_row + k] = vd;
            }
        }

        b_n = b_n_cur;
        b_j = b_j_cur;
        b_c = b_c_cur;
    }

    // Posterior aligned probabilities and expected domain count.
    // Guarding `diff > -27.6` avoids calling `exp()` on negligible/subnormal cells (>99% of matrix).
    let mut exp_dom = 0.0_f64;

    for i in 1..=l {
        let diff_e = (ws.fb_fe[i] as f64) + (ws.fb_be[i] as f64) - tot;
        if diff_e > -27.6 {
            exp_dom += diff_e.exp();
        }
        let row = i * stride;
        let mut pm_sum = 0.0_f64;
        let mut pi_sum = 0.0_f64;
        for k in 1..=m {
            let diff_m = (ws.fb_fm[row + k] as f64) + (ws.fb_bm[row + k] as f64) - tot;
            if diff_m > -27.6 {
                pm_sum += diff_m.exp();
            }
            if k < m {
                let diff_i = (ws.fb_fi[row + k] as f64) + (ws.fb_bi[row + k] as f64) - tot;
                if diff_i > -27.6 {
                    pi_sum += diff_i.exp();
                }
            }
        }
        ws.p_align[i] = (pm_sum + pi_sum).clamp(0.0, 1.0) as f32;
    }

    // Segment contiguous domain envelopes from posterior aligned probabilities `p_align[1..=l]`.
    let envelopes = segment_envelopes(&ws.p_align, &ws.p_j, l);

    // Evaluate each domain envelope with full-length-normalized Forward and envelope-local Null2.
    let n_env = envelopes.len() as u32;
    let mut best_dom_score = f64::NEG_INFINITY;
    let mut best_dom_bias = 0.0_f64;
    let mut best_dom_evalue = f64::INFINITY;
    let mut inc_count = 0u32;
    let mut seq_null2_ll = 0.0_f64;
    let omega_ln = NULL2_OMEGA.ln();

    for &(env_a, env_b) in &envelopes {
        let env_raw = forward_envelope_bits(prof, &seq[env_a - 1..env_b], l, ws);

        // Envelope-local Null2 (`p7_GNull2_ByExpectation`): match-state posterior mixture
        // inside `env_a..=env_b` with background weight (odds ratio 1.0) for non-match states.
        let (env_ll, env_bias) = if !use_bias {
            (0.0, 0.0)
        } else {
            let ld = (env_b - env_a + 1) as f64;
            ws.null2_pm_scalar[..=m].fill(0.0);
            let mut z_match = 0.0_f64;
            for pos in env_a..=env_b {
                let row = pos * stride;
                for k in 1..=m {
                    let diff_m = (ws.fb_fm[row + k] as f64) + (ws.fb_bm[row + k] as f64) - tot;
                    if diff_m > -27.6 {
                        let pm = diff_m.exp();
                        z_match += pm;
                        ws.null2_pm_scalar[k] += pm;
                    }
                }
            }
            if z_match <= 1e-6 {
                (0.0, 0.0)
            } else {
                let mut n2 = [0.0_f64; ALPH_SIZE];
                for a in 0..ALPH_SIZE {
                    let em_r = &prof.em_ratio[a * stride..];
                    let mut acc = 0.0_f64;
                    for k in 1..=m {
                        acc += ws.null2_pm_scalar[k] * (em_r[k] as f64);
                    }
                    n2[a] = acc;
                }
                let xfactor = (ld - z_match).max(0.0);
                let inv_denom = 1.0 / (z_match + xfactor);
                let mut ll = 0.0_f64;
                for pos in env_a..=env_b {
                    let a = seq[pos - 1] as usize;
                    let ratio = if a < ALPH_SIZE {
                        ((n2[a] + xfactor) * inv_denom).max(1e-30)
                    } else {
                        1.0
                    };
                    ll += ratio.ln();
                }
                let bias_nats = logsumexp_exact(0.0, omega_ln + ll);
                (ll, (bias_nats * INV_LN2).max(0.0))
            }
        };

        seq_null2_ll += env_ll;

        let d_score = env_raw - env_bias;
        let d_eval = (n_seqs as f64) * exp_pvalue(d_score, prof.stats_fwd);

        if let Some(dt) = dom_inc_thresh {
            if d_score >= dt {
                inc_count += 1;
            }
        } else if d_eval <= 0.01 {
            inc_count += 1;
        }

        if d_score > best_dom_score {
            best_dom_score = d_score;
            best_dom_bias = env_bias;
            best_dom_evalue = d_eval;
        }
    }

    // Sequence-level Null2 bias aggregates envelope Null2 log-likelihoods with a single omega prior.
    let mut seq_bias = if use_bias {
        (logsumexp_exact(0.0, omega_ln + seq_null2_ll) * INV_LN2).max(0.0)
    } else {
        0.0
    };
    let mut seq_score = raw_fwd_bits - seq_bias;
    // Full-sequence score is never below the best single-domain score (HMMER3 p7_domaindef.c).
    if best_dom_score > seq_score {
        seq_score = best_dom_score;
        seq_bias = best_dom_bias;
    }
    let seq_evalue = (n_seqs as f64) * exp_pvalue(seq_score, prof.stats_fwd);

    HitEval {
        raw_fwd_bits,
        seq_score,
        seq_bias,
        seq_evalue,
        dom_score: best_dom_score,
        dom_bias: best_dom_bias,
        dom_evalue: best_dom_evalue,
        exp_dom,
        reg: n_env,
        clu: 0,
        ov: 0,
        env: n_env,
        dom: n_env,
        rep: n_env,
        inc: inc_count,
    }
}

/// Segments contiguous domain envelopes from 1-based posterior probabilities `p_align[1..=l]`
/// and inter-domain J-state probabilities `p_j[1..=l]`.
/// Residues with `p_j[i] >= 0.50` belong to inter-domain linkers and never open or extend
/// an envelope.
pub fn segment_envelopes(p_align: &[f32], p_j: &[f32], l: usize) -> Vec<(usize, usize)> {
    let mut envelopes: Vec<(usize, usize)> = Vec::new();
    let mut i = 1usize;
    while i <= l {
        if p_align[i] >= 0.10 && p_j[i] < 0.50 {
            let start = i;
            let mut peak = p_align[i];
            let mut end = i;
            i += 1;
            while i <= l {
                if p_align[i] >= 0.10 && p_j[i] < 0.50 {
                    if p_align[i] > peak {
                        peak = p_align[i];
                    }
                    end = i;
                    i += 1;
                } else {
                    break;
                }
            }
            if peak >= 0.35 {
                envelopes.push((start, end));
            }
        } else {
            i += 1;
        }
    }
    if envelopes.is_empty() && l > 0 {
        envelopes.push((1, l));
    }
    envelopes
}
