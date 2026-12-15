//! Ungapped BLOSUM62 X-drop extension and banded Gotoh affine-gap Smith-Waterman alignment.

use crate::blosum::{BLOSUM62, GAP_EXTEND, GAP_OPEN};

/// Raw score penalty for opening a 1-residue gap (`gapopen + gapextend = 12`).
const GAP_FIRST: i32 = GAP_OPEN + GAP_EXTEND;
/// Negative infinity sentinel large enough to avoid overflow under gap penalties.
const NEG_INF: i32 = -1_000_000_000;

/// Result of a bidirectional ungapped BLOSUM62 X-drop extension along a single diagonal.
#[derive(Debug, Clone, Copy)]
pub struct UngappedHit {
    pub q_start: u32,
    pub q_end: u32,
    pub s_start: u32,
    pub s_end: u32,
    pub score: i32,
    pub diag: i32,
}

/// Extends an alignment without gaps left and right from `(q_pos, s_pos)` using BLOSUM62
/// with X-drop termination.
#[inline]
pub fn ungapped_extend(
    q: &[u8],
    s: &[u8],
    q_pos: usize,
    s_pos: usize,
    x_drop: i32,
) -> UngappedHit {
    // Extend right starting at (q_pos, s_pos)
    let mut r_score = 0i32;
    let mut r_best = 0i32;
    let mut r_best_len = 0usize;
    let max_right = (q.len() - q_pos).min(s.len() - s_pos);
    let q_right = &q[q_pos..q_pos + max_right];
    let s_right = &s[s_pos..s_pos + max_right];
    for (k, (&qa, &sa)) in q_right.iter().zip(s_right.iter()).enumerate() {
        let sc = BLOSUM62[qa as usize][sa as usize] as i32;
        r_score += sc;
        if r_score > r_best {
            r_best = r_score;
            r_best_len = k + 1;
        } else if r_score < r_best - x_drop {
            break;
        }
    }

    // Extend left starting at (q_pos - 1, s_pos - 1)
    let mut l_score = 0i32;
    let mut l_best = 0i32;
    let mut l_best_len = 0usize;
    let max_left = q_pos.min(s_pos);
    let q_left = &q[q_pos - max_left..q_pos];
    let s_left = &s[s_pos - max_left..s_pos];
    for (d0, (&qa, &sa)) in q_left.iter().rev().zip(s_left.iter().rev()).enumerate() {
        let sc = BLOSUM62[qa as usize][sa as usize] as i32;
        l_score += sc;
        if l_score > l_best {
            l_best = l_score;
            l_best_len = d0 + 1;
        } else if l_score < l_best - x_drop {
            break;
        }
    }

    UngappedHit {
        q_start: (q_pos - l_best_len) as u32,
        q_end: (q_pos + r_best_len) as u32,
        s_start: (s_pos - l_best_len) as u32,
        s_end: (s_pos + r_best_len) as u32,
        score: l_best + r_best,
        diag: s_pos as i32 - q_pos as i32,
    }
}

/// Complete local gapped alignment produced by banded Gotoh Smith-Waterman.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GappedAlignment {
    pub score: i32,
    /// 0-based inclusive start and exclusive end on query.
    pub q_start: usize,
    pub q_end: usize,
    /// 0-based inclusive start and exclusive end on subject.
    pub s_start: usize,
    pub s_end: usize,
    /// Total alignment columns (matches + mismatches + gap positions).
    pub aln_len: usize,
    /// Exact amino-acid identities.
    pub ident: usize,
    /// Substitutions (non-gap mismatches).
    pub mismatches: usize,
    /// Number of gap-opening events.
    pub gap_opens: usize,
}

impl GappedAlignment {
    #[inline]
    pub fn pident(&self) -> f64 {
        if self.aln_len == 0 {
            0.0
        } else {
            100.0 * (self.ident as f64) / (self.aln_len as f64)
        }
    }

    #[inline]
    pub fn qcov(&self, qlen: usize) -> f64 {
        if qlen == 0 {
            0.0
        } else {
            100.0 * ((self.q_end - self.q_start) as f64) / (qlen as f64)
        }
    }

    #[inline]
    pub fn scov(&self, slen: usize) -> f64 {
        if slen == 0 {
            0.0
        } else {
            100.0 * ((self.s_end - self.s_start) as f64) / (slen as f64)
        }
    }
}

/// Reusable DP scratch buffers so per-pair Gotoh alignment performs zero heap allocations in steady state.
#[derive(Default)]
pub struct AlignScratch {
    h_prev: Vec<i32>,
    h_curr: Vec<i32>,
    f_prev: Vec<i32>,
    f_curr: Vec<i32>,
    h_prev16: Vec<i16>,
    h_curr16: Vec<i16>,
    f_prev16: Vec<i16>,
    f_curr16: Vec<i16>,
    tb: Vec<u8>,
}

/// Maximum shorter-sequence length where BLOSUM62 scores (`<= 11 * min(m, n)`) cannot overflow `i16`.
#[cfg(target_arch = "x86_64")]
const SIMD_I16_MAX_LEN: usize = 2900;

/// Fast score-only banded Gotoh returning only the optimal raw score (no endpoint coordinates).
#[inline]
pub fn banded_gotoh_max_score(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> i32 {
    #[cfg(target_arch = "x86_64")]
    {
        if q.len().min(s.len()) <= SIMD_I16_MAX_LEN && std::arch::is_x86_feature_detected!("avx2") {
            return unsafe { banded_gotoh_max_score_avx2(q, s, diag_lo, diag_hi, scratch) };
        }
    }
    banded_gotoh_score_only_scalar(q, s, diag_lo, diag_hi, scratch).0
}

/// Fast L1-cache-friendly score-only banded Gotoh affine-gap local alignment.
///
/// Evaluates all cells `(i, j)` with `1 <= i <= q.len()`, `1 <= j <= s.len()`, and
/// `diag_lo <= j - i <= diag_hi`.
/// Returns `(best_score, best_end_i, best_end_j)` (1-based indices).
pub fn banded_gotoh_score_only(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> (i32, usize, usize) {
    #[cfg(target_arch = "x86_64")]
    {
        if q.len().min(s.len()) <= SIMD_I16_MAX_LEN && std::arch::is_x86_feature_detected!("avx2") {
            return unsafe { banded_gotoh_score_only_avx2(q, s, diag_lo, diag_hi, scratch) };
        }
    }
    banded_gotoh_score_only_scalar(q, s, diag_lo, diag_hi, scratch)
}

/// Scalar `i32` reference implementation of score-only banded Gotoh alignment.
pub fn banded_gotoh_score_only_scalar(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> (i32, usize, usize) {
    let m = q.len();
    let n = s.len();
    if m == 0 || n == 0 || diag_lo > diag_hi {
        return (0, 0, 0);
    }

    let d_lo = diag_lo.max(-(m as i32));
    let d_hi = diag_hi.min(n as i32);
    if d_lo > d_hi {
        return (0, 0, 0);
    }
    let width = (d_hi - d_lo + 1) as usize;
    // Pad by 2 sentinel columns (index 0 = left of band, index width+1 = right of band).
    let stride = width + 2;

    scratch.h_prev.clear();
    scratch.h_prev.resize(stride, 0);
    scratch.h_curr.clear();
    scratch.h_curr.resize(stride, 0);
    scratch.f_prev.clear();
    scratch.f_prev.resize(stride, NEG_INF);
    scratch.f_curr.clear();
    scratch.f_curr.resize(stride, NEG_INF);

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    // Band column index `c` (1..=width) for cell `(i, j)` corresponds to diagonal `d = j - i = d_lo + (c - 1)`.
    // Notice:
    // - `(i-1, j-1)` has the SAME diagonal `d` -> index `c` in `prev`
    // - `(i-1, j)` has diagonal `d + 1` -> index `c + 1` in `prev`
    // - `(i, j-1)` has diagonal `d - 1` -> index `c - 1` in `curr`
    for i in 1..=m {
        let q_row = &BLOSUM62[q[i - 1] as usize];
        let j_min_i = (i as i32) + d_lo;
        let j_max_i = (i as i32) + d_hi;
        if j_max_i < 1 || j_min_i > n as i32 {
            scratch.h_prev.fill(0);
            scratch.f_prev.fill(NEG_INF);
            continue;
        }
        let j_min = j_min_i.max(1) as usize;
        let j_max = j_max_i.min(n as i32) as usize;
        let c_start = (j_min as i32 - i as i32 - d_lo + 1) as usize;
        let c_end = (j_max as i32 - i as i32 - d_lo + 1) as usize;

        let h_prev = &scratch.h_prev;
        let f_prev = &scratch.f_prev;
        let h_curr = &mut scratch.h_curr;
        let f_curr = &mut scratch.f_curr;

        // Zero/NEG_INF boundaries immediately outside the active range of this row.
        h_curr[c_start - 1] = 0;
        f_curr[c_start - 1] = NEG_INF;
        if c_end < width {
            h_curr[c_end + 1] = 0;
            f_curr[c_end + 1] = NEG_INF;
        }

        let mut e_val = NEG_INF;
        let s_slice = &s[j_min - 1..j_max];
        let mut c = c_start;
        for (offset, &s_aa) in s_slice.iter().enumerate() {
            // F(i, j): gap in subject from (i-1, j) at column c+1 in prev row.
            let f_open = h_prev[c + 1] - GAP_FIRST;
            let f_ext = f_prev[c + 1] - GAP_EXTEND;
            let f_val = f_open.max(f_ext);
            f_curr[c] = f_val;

            // E(i, j): gap in query from (i, j-1) at column c-1 in curr row.
            let e_open = h_curr[c - 1] - GAP_FIRST;
            let e_ext = e_val - GAP_EXTEND;
            e_val = e_open.max(e_ext);

            let m_val = h_prev[c] + q_row[s_aa as usize] as i32;
            let h_val = 0.max(m_val).max(e_val).max(f_val);
            h_curr[c] = h_val;

            if h_val > best_score {
                best_score = h_val;
                best_i = i;
                best_j = j_min + offset;
            }
            c += 1;
        }

        std::mem::swap(&mut scratch.h_prev, &mut scratch.h_curr);
        std::mem::swap(&mut scratch.f_prev, &mut scratch.f_curr);
    }

    (best_score, best_i, best_j)
}

/// Full 3-state banded Gotoh affine-gap Smith-Waterman local alignment with exact traceback.
///
/// Traceback encoding per cell:
/// - Bits `0..2`: `H` state source (`0` = stop/0, `1` = diag match/mismatch, `2` = `E`, `3` = `F`)
/// - Bit `2` (`0x04`): `1` if `E(i,j)` extended `E(i,j-1)`, `0` if opened from `H(i,j-1)`
/// - Bit `3` (`0x08`): `1` if `F(i,j)` extended `F(i-1,j)`, `0` if opened from `H(i-1,j)`
pub fn banded_gotoh_align(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> Option<GappedAlignment> {
    #[cfg(target_arch = "x86_64")]
    {
        if q.len().min(s.len()) <= SIMD_I16_MAX_LEN && std::arch::is_x86_feature_detected!("avx2") {
            return unsafe { banded_gotoh_align_avx2(q, s, diag_lo, diag_hi, scratch) };
        }
    }
    banded_gotoh_align_scalar(q, s, diag_lo, diag_hi, scratch)
}

/// Scalar `i32` reference implementation of banded Gotoh alignment with exact traceback.
pub fn banded_gotoh_align_scalar(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> Option<GappedAlignment> {
    let m = q.len();
    let n = s.len();
    if m == 0 || n == 0 || diag_lo > diag_hi {
        return None;
    }

    let d_lo = diag_lo.max(-(m as i32));
    let d_hi = diag_hi.min(n as i32);
    if d_lo > d_hi {
        return None;
    }
    let width = (d_hi - d_lo + 1) as usize;
    let stride = width + 2;

    scratch.h_prev.clear();
    scratch.h_prev.resize(stride, 0);
    scratch.h_curr.clear();
    scratch.h_curr.resize(stride, 0);
    scratch.f_prev.clear();
    scratch.f_prev.resize(stride, NEG_INF);
    scratch.f_curr.clear();
    scratch.f_curr.resize(stride, NEG_INF);

    let tb_size = (m + 1) * width;
    if scratch.tb.len() < tb_size {
        scratch.tb.resize(tb_size, 0);
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=m {
        let q_row = &BLOSUM62[q[i - 1] as usize];
        let j_min = ((i as i32) + d_lo).max(1) as usize;
        let j_max = ((i as i32) + d_hi).min(n as i32);
        if (j_min as i32) > j_max {
            scratch.h_prev.fill(0);
            scratch.f_prev.fill(NEG_INF);
            continue;
        }
        let j_max = j_max as usize;
        let c_start = (j_min as i32 - i as i32 - d_lo + 1) as usize;
        let c_end = (j_max as i32 - i as i32 - d_lo + 1) as usize;

        scratch.h_curr[0] = 0;
        if c_start > 1 {
            scratch.h_curr[c_start - 1] = 0;
        }
        scratch.f_curr[stride - 1] = NEG_INF;

        let mut e_val = NEG_INF;
        let h_prev = &scratch.h_prev;
        let f_prev = &scratch.f_prev;
        let h_curr = &mut scratch.h_curr;
        let f_curr = &mut scratch.f_curr;
        let tb_row = &mut scratch.tb[i * width..(i + 1) * width];

        let mut j = j_min;
        for c in c_start..=c_end {
            let f_open = h_prev[c + 1] - GAP_FIRST;
            let f_ext = f_prev[c + 1] - GAP_EXTEND;
            let (f_val, f_flag) = if f_ext > f_open {
                (f_ext, 0x08u8)
            } else {
                (f_open, 0u8)
            };
            f_curr[c] = f_val;

            let e_open = h_curr[c - 1] - GAP_FIRST;
            let e_ext = e_val - GAP_EXTEND;
            let (new_e, e_flag) = if e_ext > e_open {
                (e_ext, 0x04u8)
            } else {
                (e_open, 0u8)
            };
            e_val = new_e;

            let m_val = h_prev[c] + q_row[s[j - 1] as usize] as i32;
            let mut h_val = 0i32;
            let mut h_dir = 0u8;
            if m_val > h_val {
                h_val = m_val;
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
            h_curr[c] = h_val;
            tb_row[c - 1] = h_dir | e_flag | f_flag;

            if h_val > best_score {
                best_score = h_val;
                best_i = i;
                best_j = j;
            }
            j += 1;
        }

        for c in 1..c_start {
            scratch.h_curr[c] = 0;
            scratch.f_curr[c] = NEG_INF;
        }
        for c in (c_end + 1)..=width {
            scratch.h_curr[c] = 0;
            scratch.f_curr[c] = NEG_INF;
        }
        std::mem::swap(&mut scratch.h_prev, &mut scratch.h_curr);
        std::mem::swap(&mut scratch.f_prev, &mut scratch.f_curr);
    }

    if best_score <= 0 {
        return None;
    }

    // 3-state affine-gap traceback from (best_i, best_j)
    let mut i = best_i;
    let mut j = best_j;
    let mut state = 0u8; // 0 = H, 1 = E (gap in query), 2 = F (gap in subject)
    let mut aln_len = 0usize;
    let mut ident = 0usize;
    let mut mismatches = 0usize;
    let mut gap_opens = 0usize;

    while i > 0 && j > 0 {
        let diag = j as i32 - i as i32;
        if diag < d_lo || diag > d_hi {
            break;
        }
        let col = (diag - d_lo) as usize;
        let flag = scratch.tb[i * width + col];
        match state {
            0 => match flag & 0x03 {
                0 => break,
                1 => {
                    aln_len += 1;
                    if q[i - 1] == s[j - 1] {
                        ident += 1;
                    } else {
                        mismatches += 1;
                    }
                    i -= 1;
                    j -= 1;
                }
                2 => state = 1,
                3 => state = 2,
                _ => unreachable!(),
            },
            1 => {
                // Gap in query: consumes subject residue s[j-1]
                aln_len += 1;
                j -= 1;
                if (flag & 0x04) == 0 {
                    gap_opens += 1;
                    state = 0;
                }
            }
            2 => {
                // Gap in subject: consumes query residue q[i-1]
                aln_len += 1;
                i -= 1;
                if (flag & 0x08) == 0 {
                    gap_opens += 1;
                    state = 0;
                }
            }
            _ => unreachable!(),
        }
    }

    Some(GappedAlignment {
        score: best_score,
        q_start: i,
        q_end: best_i,
        s_start: j,
        s_end: best_j,
        aln_len,
        ident,
        mismatches,
        gap_opens,
    })
}

#[cfg(target_arch = "x86_64")]
const BLOSUM62_SIMD_LO: [[i8; 16]; 24] = {
    let mut tbl = [[0i8; 16]; 24];
    let mut r = 0;
    while r < 24 {
        let mut c = 0;
        while c < 16 {
            tbl[r][c] = BLOSUM62[r][c];
            c += 1;
        }
        r += 1;
    }
    tbl
};

#[cfg(target_arch = "x86_64")]
const BLOSUM62_SIMD_HI: [[i8; 16]; 24] = {
    let mut tbl = [[0i8; 16]; 24];
    let mut r = 0;
    while r < 24 {
        let mut c = 0;
        while c < 8 {
            tbl[r][c] = BLOSUM62[r][16 + c];
            c += 1;
        }
        r += 1;
    }
    tbl
};

/// Lane masks for partial final 16-lane chunks (`TAIL_MASK[rem]` keeps lanes `0..rem`).
#[cfg(target_arch = "x86_64")]
const TAIL_MASK_I16: [[i16; 16]; 17] = {
    let mut tbl = [[0i16; 16]; 17];
    let mut rem = 0;
    while rem <= 16 {
        let mut lane = 0;
        while lane < rem {
            tbl[rem][lane] = -1;
            lane += 1;
        }
        rem += 1;
    }
    tbl
};

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn load_sub_scores_avx2(
    s: &[u8],
    j0: usize,
    lo_lut: std::arch::x86_64::__m128i,
    hi_lut: std::arch::x86_64::__m128i,
    v_15: std::arch::x86_64::__m128i,
) -> std::arch::x86_64::__m256i {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let s_vec = if j0 + 16 <= s.len() {
        _mm_loadu_si128(s.as_ptr().add(j0) as *const __m128i)
    } else {
        let mut tmp = [22u8; 16];
        let avail = s.len() - j0;
        std::ptr::copy_nonoverlapping(s.as_ptr().add(j0), tmp.as_mut_ptr(), avail);
        _mm_loadu_si128(tmp.as_ptr() as *const __m128i)
    };
    let v_lo = _mm_shuffle_epi8(lo_lut, s_vec);
    let v_hi = _mm_shuffle_epi8(hi_lut, s_vec);
    let hi_mask = _mm_cmpgt_epi8(s_vec, v_15);
    let scores_i8 = _mm_blendv_epi8(v_lo, v_hi, hi_mask);
    _mm256_cvtepi8_epi16(scores_i8)
}

#[cfg(target_arch = "x86_64")]
#[inline]
#[target_feature(enable = "avx2")]
unsafe fn hmax_epi16_avx2(v: std::arch::x86_64::__m256i) -> i16 {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let lo = _mm256_castsi256_si128(v);
    let hi = _mm256_extracti128_si256::<1>(v);
    let mut m = _mm_max_epi16(lo, hi);
    m = _mm_max_epi16(m, _mm_srli_si128::<8>(m));
    m = _mm_max_epi16(m, _mm_srli_si128::<4>(m));
    m = _mm_max_epi16(m, _mm_srli_si128::<2>(m));
    _mm_extract_epi16::<0>(m) as i16
}

/// Exact 16-wide AVX2 `i16` prefix-scan banded Gotoh returning only the optimal local score.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn banded_gotoh_max_score_avx2(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> i32 {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let m = q.len();
    let n = s.len();
    if m == 0 || n == 0 || diag_lo > diag_hi {
        return 0;
    }
    let d_lo = diag_lo.max(-(m as i32));
    let d_hi = diag_hi.min(n as i32);
    if d_lo > d_hi {
        return 0;
    }
    let width = (d_hi - d_lo + 1) as usize;
    let stride = width + 18;

    let i_start = (1 - d_hi).max(1) as usize;
    let i_end = (n as i32 - d_lo).min(m as i32);
    if (i_start as i32) > i_end {
        return 0;
    }
    let i_end = i_end as usize;

    scratch.h_prev16.clear();
    scratch.h_prev16.resize(stride, 0);
    scratch.h_curr16.clear();
    scratch.h_curr16.resize(stride, 0);
    scratch.f_prev16.clear();
    scratch.f_prev16.resize(stride, 0);
    scratch.f_curr16.clear();
    scratch.f_curr16.resize(stride, 0);

    let v_zero = _mm256_setzero_si256();
    let v_15 = _mm_set1_epi8(15);
    let v_gap_first = _mm256_set1_epi16(GAP_FIRST as i16);
    let v_1 = _mm256_set1_epi16(GAP_EXTEND as i16);
    let v_2 = _mm256_set1_epi16((2 * GAP_EXTEND) as i16);
    let v_4 = _mm256_set1_epi16((4 * GAP_EXTEND) as i16);
    let v_dec_both = _mm256_setr_epi16(
        0, GAP_EXTEND as i16, (2 * GAP_EXTEND) as i16, (3 * GAP_EXTEND) as i16,
        (4 * GAP_EXTEND) as i16, (5 * GAP_EXTEND) as i16, (6 * GAP_EXTEND) as i16, (7 * GAP_EXTEND) as i16,
        0, GAP_EXTEND as i16, (2 * GAP_EXTEND) as i16, (3 * GAP_EXTEND) as i16,
        (4 * GAP_EXTEND) as i16, (5 * GAP_EXTEND) as i16, (6 * GAP_EXTEND) as i16, (7 * GAP_EXTEND) as i16,
    );

    let mut v_global_best = v_zero;

    for i in i_start..=i_end {
        let q_aa = q[i - 1] as usize;
        let lo_lut = _mm_loadu_si128(BLOSUM62_SIMD_LO[q_aa].as_ptr() as *const __m128i);
        let hi_lut = _mm_loadu_si128(BLOSUM62_SIMD_HI[q_aa].as_ptr() as *const __m128i);

        let j_min = ((i as i32) + d_lo).max(1) as usize;
        let j_max = ((i as i32) + d_hi).min(n as i32) as usize;
        let c_start = (j_min as i32 - i as i32 - d_lo + 1) as usize;
        let c_end = (j_max as i32 - i as i32 - d_lo + 1) as usize;

        let hp = scratch.h_prev16.as_ptr();
        let fp = scratch.f_prev16.as_ptr();
        let hc = scratch.h_curr16.as_mut_ptr();
        let fc = scratch.f_curr16.as_mut_ptr();

        *hc.add(c_start - 1) = 0;
        *fc.add(c_start - 1) = 0;

        let mut e_at_0 = 0i32;
        let mut c = c_start;
        let mut j0 = j_min - 1;

        while c <= c_end {
            let sub = load_sub_scores_avx2(s, j0, lo_lut, hi_lut, v_15);

            let h_prev_c1 = _mm256_loadu_si256(hp.add(c + 1) as *const __m256i);
            let f_prev_c1 = _mm256_loadu_si256(fp.add(c + 1) as *const __m256i);
            let f_val = _mm256_max_epi16(
                _mm256_subs_epu16(h_prev_c1, v_gap_first),
                _mm256_subs_epu16(f_prev_c1, v_1),
            );

            let h_prev_c = _mm256_loadu_si256(hp.add(c) as *const __m256i);
            let m_val = _mm256_add_epi16(h_prev_c, sub);
            let v0 = _mm256_max_epi16(_mm256_max_epi16(v_zero, m_val), f_val);

            // Decoupled exact prefix-max scan: intra-half scan has zero dependency on e_at_0.
            let v0_open = _mm256_subs_epu16(v0, v_gap_first);
            let mut e_loc = _mm256_slli_si256::<2>(v0_open);
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<2>(e_loc), v_1));
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<4>(e_loc), v_2));
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<8>(e_loc), v_4));

            let carry_loc = _mm256_max_epi16(v0_open, _mm256_subs_epu16(e_loc, v_1));
            let c_lo = _mm_extract_epi16::<7>(_mm256_castsi256_si128(carry_loc));
            let c_hi = _mm_extract_epi16::<7>(_mm256_extracti128_si256::<1>(carry_loc));

            let e_0 = e_at_0;
            let e_8 = c_lo.max((e_0 - 8 * GAP_EXTEND).max(0));
            e_at_0 = c_hi.max((e_8 - 8 * GAP_EXTEND).max(0));

            let bcast = _mm256_set_m128i(_mm_set1_epi16(e_8 as i16), _mm_set1_epi16(e_0 as i16));
            let e = _mm256_max_epi16(e_loc, _mm256_subs_epu16(bcast, v_dec_both));

            let h = _mm256_max_epi16(v0, e);

            if c + 15 <= c_end {
                _mm256_storeu_si256(fc.add(c) as *mut __m256i, f_val);
                _mm256_storeu_si256(hc.add(c) as *mut __m256i, h);
                v_global_best = _mm256_max_epi16(v_global_best, h);
            } else {
                let rem = c_end - c + 1;
                let mask = _mm256_loadu_si256(TAIL_MASK_I16[rem].as_ptr() as *const __m256i);
                let f_m = _mm256_and_si256(f_val, mask);
                let h_m = _mm256_and_si256(h, mask);
                _mm256_storeu_si256(fc.add(c) as *mut __m256i, f_m);
                _mm256_storeu_si256(hc.add(c) as *mut __m256i, h_m);
                v_global_best = _mm256_max_epi16(v_global_best, h_m);
            }

            c += 16;
            j0 += 16;
        }

        // Clear right boundary sentinel for next row (in case c_end shrunk by 1 from previous row).
        *hc.add(c_end + 1) = 0;
        *fc.add(c_end + 1) = 0;

        std::mem::swap(&mut scratch.h_prev16, &mut scratch.h_curr16);
        std::mem::swap(&mut scratch.f_prev16, &mut scratch.f_curr16);
    }

    hmax_epi16_avx2(v_global_best) as i32
}

/// Exact 16-wide AVX2 `i16` score-only banded Gotoh returning `(best_score, best_i, best_j)`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn banded_gotoh_score_only_avx2(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> (i32, usize, usize) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let m = q.len();
    let n = s.len();
    if m == 0 || n == 0 || diag_lo > diag_hi {
        return (0, 0, 0);
    }
    let d_lo = diag_lo.max(-(m as i32));
    let d_hi = diag_hi.min(n as i32);
    if d_lo > d_hi {
        return (0, 0, 0);
    }
    let width = (d_hi - d_lo + 1) as usize;
    let stride = width + 18;

    let i_start = (1 - d_hi).max(1) as usize;
    let i_end = (n as i32 - d_lo).min(m as i32);
    if (i_start as i32) > i_end {
        return (0, 0, 0);
    }
    let i_end = i_end as usize;

    scratch.h_prev16.clear();
    scratch.h_prev16.resize(stride, 0);
    scratch.h_curr16.clear();
    scratch.h_curr16.resize(stride, 0);
    scratch.f_prev16.clear();
    scratch.f_prev16.resize(stride, 0);
    scratch.f_curr16.clear();
    scratch.f_curr16.resize(stride, 0);

    let v_zero = _mm256_setzero_si256();
    let v_15 = _mm_set1_epi8(15);
    let v_gap_first = _mm256_set1_epi16(GAP_FIRST as i16);
    let v_1 = _mm256_set1_epi16(GAP_EXTEND as i16);
    let v_2 = _mm256_set1_epi16((2 * GAP_EXTEND) as i16);
    let v_4 = _mm256_set1_epi16((4 * GAP_EXTEND) as i16);
    let v_dec_both = _mm256_setr_epi16(
        0, GAP_EXTEND as i16, (2 * GAP_EXTEND) as i16, (3 * GAP_EXTEND) as i16,
        (4 * GAP_EXTEND) as i16, (5 * GAP_EXTEND) as i16, (6 * GAP_EXTEND) as i16, (7 * GAP_EXTEND) as i16,
        0, GAP_EXTEND as i16, (2 * GAP_EXTEND) as i16, (3 * GAP_EXTEND) as i16,
        (4 * GAP_EXTEND) as i16, (5 * GAP_EXTEND) as i16, (6 * GAP_EXTEND) as i16, (7 * GAP_EXTEND) as i16,
    );

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    let mut v_best = v_zero;

    for i in i_start..=i_end {
        let q_aa = q[i - 1] as usize;
        let lo_lut = _mm_loadu_si128(BLOSUM62_SIMD_LO[q_aa].as_ptr() as *const __m128i);
        let hi_lut = _mm_loadu_si128(BLOSUM62_SIMD_HI[q_aa].as_ptr() as *const __m128i);

        let j_min = ((i as i32) + d_lo).max(1) as usize;
        let j_max = ((i as i32) + d_hi).min(n as i32) as usize;
        let c_start = (j_min as i32 - i as i32 - d_lo + 1) as usize;
        let c_end = (j_max as i32 - i as i32 - d_lo + 1) as usize;

        let hp = scratch.h_prev16.as_ptr();
        let fp = scratch.f_prev16.as_ptr();
        let hc = scratch.h_curr16.as_mut_ptr();
        let fc = scratch.f_curr16.as_mut_ptr();

        *hc.add(c_start - 1) = 0;
        *fc.add(c_start - 1) = 0;

        let mut e_at_0 = 0i32;
        let mut c = c_start;
        let mut j0 = j_min - 1;

        while c <= c_end {
            let sub = load_sub_scores_avx2(s, j0, lo_lut, hi_lut, v_15);

            let h_prev_c1 = _mm256_loadu_si256(hp.add(c + 1) as *const __m256i);
            let f_prev_c1 = _mm256_loadu_si256(fp.add(c + 1) as *const __m256i);
            let f_val = _mm256_max_epi16(
                _mm256_subs_epu16(h_prev_c1, v_gap_first),
                _mm256_subs_epu16(f_prev_c1, v_1),
            );

            let h_prev_c = _mm256_loadu_si256(hp.add(c) as *const __m256i);
            let m_val = _mm256_add_epi16(h_prev_c, sub);
            let v0 = _mm256_max_epi16(_mm256_max_epi16(v_zero, m_val), f_val);

            let v0_open = _mm256_subs_epu16(v0, v_gap_first);
            let mut e_loc = _mm256_slli_si256::<2>(v0_open);
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<2>(e_loc), v_1));
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<4>(e_loc), v_2));
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<8>(e_loc), v_4));

            let carry_loc = _mm256_max_epi16(v0_open, _mm256_subs_epu16(e_loc, v_1));
            let c_lo = _mm_extract_epi16::<7>(_mm256_castsi256_si128(carry_loc));
            let c_hi = _mm_extract_epi16::<7>(_mm256_extracti128_si256::<1>(carry_loc));

            let e_0 = e_at_0;
            let e_8 = c_lo.max((e_0 - 8 * GAP_EXTEND).max(0));
            e_at_0 = c_hi.max((e_8 - 8 * GAP_EXTEND).max(0));

            let bcast = _mm256_set_m128i(_mm_set1_epi16(e_8 as i16), _mm_set1_epi16(e_0 as i16));
            let e = _mm256_max_epi16(e_loc, _mm256_subs_epu16(bcast, v_dec_both));

            let h = _mm256_max_epi16(v0, e);

            let (h_store, lane_count) = if c + 15 <= c_end {
                _mm256_storeu_si256(fc.add(c) as *mut __m256i, f_val);
                _mm256_storeu_si256(hc.add(c) as *mut __m256i, h);
                (h, 16usize)
            } else {
                let rem = c_end - c + 1;
                let mask = _mm256_loadu_si256(TAIL_MASK_I16[rem].as_ptr() as *const __m256i);
                let f_m = _mm256_and_si256(f_val, mask);
                let h_m = _mm256_and_si256(h, mask);
                _mm256_storeu_si256(fc.add(c) as *mut __m256i, f_m);
                _mm256_storeu_si256(hc.add(c) as *mut __m256i, h_m);
                (h_m, rem)
            };

            if _mm256_movemask_epi8(_mm256_cmpgt_epi16(h_store, v_best)) != 0 {
                for lane in 0..lane_count {
                    let hv = *hc.add(c + lane) as i32;
                    if hv > best_score {
                        best_score = hv;
                        best_i = i;
                        best_j = j0 + 1 + lane;
                    }
                }
                v_best = _mm256_set1_epi16(best_score as i16);
            }

            c += 16;
            j0 += 16;
        }

        *hc.add(c_end + 1) = 0;
        *fc.add(c_end + 1) = 0;

        std::mem::swap(&mut scratch.h_prev16, &mut scratch.h_curr16);
        std::mem::swap(&mut scratch.f_prev16, &mut scratch.f_curr16);
    }

    (best_score, best_i, best_j)
}

/// Exact 16-wide AVX2 `i16` banded Gotoh alignment with packed 3-state affine-gap traceback.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn banded_gotoh_align_avx2(
    q: &[u8],
    s: &[u8],
    diag_lo: i32,
    diag_hi: i32,
    scratch: &mut AlignScratch,
) -> Option<GappedAlignment> {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let m = q.len();
    let n = s.len();
    if m == 0 || n == 0 || diag_lo > diag_hi {
        return None;
    }
    let d_lo = diag_lo.max(-(m as i32));
    let d_hi = diag_hi.min(n as i32);
    if d_lo > d_hi {
        return None;
    }
    let width = (d_hi - d_lo + 1) as usize;
    let stride = width + 18;
    let tb_stride = width + 16;

    let i_start = (1 - d_hi).max(1) as usize;
    let i_end = (n as i32 - d_lo).min(m as i32);
    if (i_start as i32) > i_end {
        return None;
    }
    let i_end = i_end as usize;

    scratch.h_prev16.clear();
    scratch.h_prev16.resize(stride, 0);
    scratch.h_curr16.clear();
    scratch.h_curr16.resize(stride, 0);
    scratch.f_prev16.clear();
    scratch.f_prev16.resize(stride, 0);
    scratch.f_curr16.clear();
    scratch.f_curr16.resize(stride, 0);

    let tb_size = (m + 1) * tb_stride;
    if scratch.tb.len() < tb_size {
        scratch.tb.resize(tb_size, 0);
    }

    let v_zero = _mm256_setzero_si256();
    let v_15 = _mm_set1_epi8(15);
    let v_gap_first = _mm256_set1_epi16(GAP_FIRST as i16);
    let v_1 = _mm256_set1_epi16(GAP_EXTEND as i16);
    let v_2 = _mm256_set1_epi16((2 * GAP_EXTEND) as i16);
    let v_4 = _mm256_set1_epi16((4 * GAP_EXTEND) as i16);
    let v_dir1 = _mm256_set1_epi16(1);
    let v_dir2 = _mm256_set1_epi16(2);
    let v_dir3 = _mm256_set1_epi16(3);
    let v_eflag = _mm256_set1_epi16(0x04);
    let v_fflag = _mm256_set1_epi16(0x08);
    let v_dec_both = _mm256_setr_epi16(
        0, GAP_EXTEND as i16, (2 * GAP_EXTEND) as i16, (3 * GAP_EXTEND) as i16,
        (4 * GAP_EXTEND) as i16, (5 * GAP_EXTEND) as i16, (6 * GAP_EXTEND) as i16, (7 * GAP_EXTEND) as i16,
        0, GAP_EXTEND as i16, (2 * GAP_EXTEND) as i16, (3 * GAP_EXTEND) as i16,
        (4 * GAP_EXTEND) as i16, (5 * GAP_EXTEND) as i16, (6 * GAP_EXTEND) as i16, (7 * GAP_EXTEND) as i16,
    );

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    let mut v_best = v_zero;

    for i in i_start..=i_end {
        let q_aa = q[i - 1] as usize;
        let lo_lut = _mm_loadu_si128(BLOSUM62_SIMD_LO[q_aa].as_ptr() as *const __m128i);
        let hi_lut = _mm_loadu_si128(BLOSUM62_SIMD_HI[q_aa].as_ptr() as *const __m128i);

        let j_min = ((i as i32) + d_lo).max(1) as usize;
        let j_max = ((i as i32) + d_hi).min(n as i32) as usize;
        let c_start = (j_min as i32 - i as i32 - d_lo + 1) as usize;
        let c_end = (j_max as i32 - i as i32 - d_lo + 1) as usize;

        let hp = scratch.h_prev16.as_ptr();
        let fp = scratch.f_prev16.as_ptr();
        let hc = scratch.h_curr16.as_mut_ptr();
        let fc = scratch.f_curr16.as_mut_ptr();
        let tb_row = scratch.tb.as_mut_ptr().add(i * tb_stride);

        *hc.add(c_start - 1) = 0;
        *fc.add(c_start - 1) = 0;

        let mut e_at_0 = 0i32;
        let mut e_prev_scalar = 0i32;
        let mut v0_open_prev_scalar = 0i32;
        let mut c = c_start;
        let mut j0 = j_min - 1;

        while c <= c_end {
            let sub = load_sub_scores_avx2(s, j0, lo_lut, hi_lut, v_15);

            let h_prev_c1 = _mm256_loadu_si256(hp.add(c + 1) as *const __m256i);
            let f_prev_c1 = _mm256_loadu_si256(fp.add(c + 1) as *const __m256i);
            let f_open = _mm256_subs_epu16(h_prev_c1, v_gap_first);
            let f_ext = _mm256_subs_epu16(f_prev_c1, v_1);
            let f_val = _mm256_max_epi16(f_open, f_ext);
            let f_flag = _mm256_and_si256(_mm256_cmpgt_epi16(f_ext, f_open), v_fflag);

            let h_prev_c = _mm256_loadu_si256(hp.add(c) as *const __m256i);
            let m_val = _mm256_add_epi16(h_prev_c, sub);
            let v0 = _mm256_max_epi16(_mm256_max_epi16(v_zero, m_val), f_val);

            // Decoupled exact prefix-max scan: intra-half scan has zero dependency on previous chunk.
            let v0_open = _mm256_subs_epu16(v0, v_gap_first);
            let mut e_loc = _mm256_slli_si256::<2>(v0_open);
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<2>(e_loc), v_1));
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<4>(e_loc), v_2));
            e_loc = _mm256_max_epi16(e_loc, _mm256_subs_epu16(_mm256_slli_si256::<8>(e_loc), v_4));

            let carry_loc = _mm256_max_epi16(v0_open, _mm256_subs_epu16(e_loc, v_1));
            let c_lo = _mm_extract_epi16::<7>(_mm256_castsi256_si128(carry_loc));
            let c_hi = _mm_extract_epi16::<7>(_mm256_extracti128_si256::<1>(carry_loc));

            let e_0 = e_at_0;
            let e_8 = c_lo.max((e_0 - 8 * GAP_EXTEND).max(0));
            e_at_0 = c_hi.max((e_8 - 8 * GAP_EXTEND).max(0));

            let bcast = _mm256_set_m128i(_mm_set1_epi16(e_8 as i16), _mm_set1_epi16(e_0 as i16));
            let e = _mm256_max_epi16(e_loc, _mm256_subs_epu16(bcast, v_dec_both));

            // Exact scalar tie-breaking order: 0 < m_val (1) < e (2) < f_val (3).
            let gt_m = _mm256_cmpgt_epi16(m_val, v_zero);
            let h1 = _mm256_max_epi16(v_zero, m_val);
            let mut h_dir = _mm256_and_si256(gt_m, v_dir1);

            let gt_e = _mm256_cmpgt_epi16(e, h1);
            let h2 = _mm256_max_epi16(h1, e);
            h_dir = _mm256_blendv_epi8(h_dir, v_dir2, gt_e);

            let gt_f = _mm256_cmpgt_epi16(f_val, h2);
            let h = _mm256_max_epi16(h2, f_val);
            h_dir = _mm256_blendv_epi8(h_dir, v_dir3, gt_f);

            // Compute E extension vs open flag: E(c-1) - GAP_EXTEND > V0(c-1) - GAP_FIRST.
            let e_shift_hi = _mm256_insert_epi16::<7>(
                _mm256_permute2x128_si256::<0x08>(e, e),
                e_prev_scalar as i16,
            );
            let e_left = _mm256_alignr_epi8::<14>(e, e_shift_hi);
            let v0o_shift_hi = _mm256_insert_epi16::<7>(
                _mm256_permute2x128_si256::<0x08>(v0_open, v0_open),
                v0_open_prev_scalar as i16,
            );
            let e_open = _mm256_alignr_epi8::<14>(v0_open, v0o_shift_hi);
            let e_ext = _mm256_subs_epu16(e_left, v_1);
            let e_flag = _mm256_and_si256(_mm256_cmpgt_epi16(e_ext, e_open), v_eflag);

            let tb16 = _mm256_or_si256(h_dir, _mm256_or_si256(e_flag, f_flag));
            let packed = _mm256_packus_epi16(tb16, tb16);
            let ordered = _mm256_permute4x64_epi64::<0xD8>(packed);
            _mm_storeu_si128(
                tb_row.add(c - 1) as *mut __m128i,
                _mm256_castsi256_si128(ordered),
            );

            let (h_store, lane_count) = if c + 15 <= c_end {
                _mm256_storeu_si256(fc.add(c) as *mut __m256i, f_val);
                _mm256_storeu_si256(hc.add(c) as *mut __m256i, h);
                e_prev_scalar = _mm_extract_epi16::<7>(_mm256_extracti128_si256::<1>(e));
                v0_open_prev_scalar = _mm_extract_epi16::<7>(_mm256_extracti128_si256::<1>(v0_open));
                (h, 16usize)
            } else {
                let rem = c_end - c + 1;
                let mask = _mm256_loadu_si256(TAIL_MASK_I16[rem].as_ptr() as *const __m256i);
                let f_m = _mm256_and_si256(f_val, mask);
                let h_m = _mm256_and_si256(h, mask);
                _mm256_storeu_si256(fc.add(c) as *mut __m256i, f_m);
                _mm256_storeu_si256(hc.add(c) as *mut __m256i, h_m);
                (h_m, rem)
            };

            if _mm256_movemask_epi8(_mm256_cmpgt_epi16(h_store, v_best)) != 0 {
                for lane in 0..lane_count {
                    let hv = *hc.add(c + lane) as i32;
                    if hv > best_score {
                        best_score = hv;
                        best_i = i;
                        best_j = j0 + 1 + lane;
                    }
                }
                v_best = _mm256_set1_epi16(best_score as i16);
            }

            c += 16;
            j0 += 16;
        }

        *hc.add(c_end + 1) = 0;
        *fc.add(c_end + 1) = 0;

        std::mem::swap(&mut scratch.h_prev16, &mut scratch.h_curr16);
        std::mem::swap(&mut scratch.f_prev16, &mut scratch.f_curr16);
    }

    if best_score <= 0 {
        return None;
    }

    // 3-state affine-gap traceback from (best_i, best_j)
    let mut i = best_i;
    let mut j = best_j;
    let mut state = 0u8;
    let mut aln_len = 0usize;
    let mut ident = 0usize;
    let mut mismatches = 0usize;
    let mut gap_opens = 0usize;

    while i > 0 && j > 0 {
        let diag = j as i32 - i as i32;
        if diag < d_lo || diag > d_hi {
            break;
        }
        let col = (diag - d_lo) as usize;
        let flag = scratch.tb[i * tb_stride + col];
        match state {
            0 => match flag & 0x03 {
                0 => break,
                1 => {
                    aln_len += 1;
                    if q[i - 1] == s[j - 1] {
                        ident += 1;
                    } else {
                        mismatches += 1;
                    }
                    i -= 1;
                    j -= 1;
                }
                2 => state = 1,
                3 => state = 2,
                _ => unreachable!(),
            },
            1 => {
                aln_len += 1;
                j -= 1;
                if (flag & 0x04) == 0 {
                    gap_opens += 1;
                    state = 0;
                }
            }
            2 => {
                aln_len += 1;
                i -= 1;
                if (flag & 0x08) == 0 {
                    gap_opens += 1;
                    state = 0;
                }
            }
            _ => unreachable!(),
        }
    }

    Some(GappedAlignment {
        score: best_score,
        q_start: i,
        q_end: best_i,
        s_start: j,
        s_end: best_j,
        aln_len,
        ident,
        mismatches,
        gap_opens,
    })
}
