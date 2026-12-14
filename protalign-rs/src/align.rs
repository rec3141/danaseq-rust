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
    let mut k = 0usize;
    while k < max_right {
        let sc = BLOSUM62[q[q_pos + k] as usize][s[s_pos + k] as usize] as i32;
        r_score += sc;
        if r_score > r_best {
            r_best = r_score;
            r_best_len = k + 1;
        } else if r_score < r_best - x_drop {
            break;
        }
        k += 1;
    }

    // Extend left starting at (q_pos - 1, s_pos - 1)
    let mut l_score = 0i32;
    let mut l_best = 0i32;
    let mut l_best_len = 0usize;
    let max_left = q_pos.min(s_pos);
    let mut d = 1usize;
    while d <= max_left {
        let sc = BLOSUM62[q[q_pos - d] as usize][s[s_pos - d] as usize] as i32;
        l_score += sc;
        if l_score > l_best {
            l_best = l_score;
            l_best_len = d;
        } else if l_score < l_best - x_drop {
            break;
        }
        d += 1;
    }

    // Re-sweep from the left endpoint if the best segment doesn't cross (q_pos, s_pos) cleanly
    // (already optimal for any segment crossing (q_pos, s_pos) because left and right halves are independent).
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
    tb: Vec<u8>,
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
    scratch.tb.clear();
    scratch.tb.resize(tb_size, 0);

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
