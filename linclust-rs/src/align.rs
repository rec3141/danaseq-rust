//! Fast ungapped diagonal filter and banded local Gotoh alignment verification
//! with exact sequence identity (`n_ident / aln_len`) and MMseqs2-style coverage modes.

use crate::blosum::{
    blosum62_score, nucl_score, revcomp_encoded, BLOSUM62_PADDED, NUCL_GAP_EXTEND, NUCL_GAP_OPEN,
    PROT_GAP_EXTEND, PROT_GAP_OPEN,
};
use crate::fasta::SeqType;

const NEG_INF: i32 = i32::MIN / 4;

/// Alignment coverage mode matching MMseqs2 `-c --cov-mode`.
/// In MMseqs2 clustering, the longer representative (`seq_t`) is the query and the
/// shorter cluster member (`seq_q`) is the target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CovMode {
    /// Bidirectional: `aln_t / len_t >= c && aln_q / len_q >= c`.
    Bidirectional = 0,
    /// Target (MMseqs2 cluster member / shorter fragment `seq_q`) coverage: `aln_q / len_q >= c`.
    Target = 1,
    /// Query (MMseqs2 cluster representative `seq_t`) coverage: `aln_t / len_t >= c`.
    Query = 2,
}

impl CovMode {
    pub fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(CovMode::Bidirectional),
            1 => Some(CovMode::Target),
            2 => Some(CovMode::Query),
            _ => None,
        }
    }

    pub fn as_u8(self) -> u8 {
        self as u8
    }

    #[inline(always)]
    pub fn check(self, t_aln: usize, t_len: usize, q_aln: usize, q_len: usize, min_cov: f64) -> bool {
        if t_len == 0 || q_len == 0 {
            return false;
        }
        let cov_t = t_aln as f64 / t_len as f64;
        let cov_q = q_aln as f64 / q_len as f64;
        const EPS: f64 = 1e-12;
        match self {
            CovMode::Bidirectional => cov_t + EPS >= min_cov && cov_q + EPS >= min_cov,
            CovMode::Target => cov_q + EPS >= min_cov,
            CovMode::Query => cov_t + EPS >= min_cov,
        }
    }
}

/// Verified pairwise alignment statistics.
#[derive(Debug, Clone, Copy)]
pub struct AlignResult {
    pub score: i32,
    pub n_ident: u32,
    pub aln_len: u32,
    pub t_aln: u32,
    pub q_aln: u32,
    pub seq_id: f64,
    pub cov_t: f64,
    pub cov_q: f64,
}

/// Reusable per-thread scratch workspace avoiding heap allocations during Stage 3.
pub struct GotohWorkspace {
    h_prev: Vec<i32>,
    h_cur: Vec<i32>,
    f_prev: Vec<i32>,
    f_cur: Vec<i32>,
    tb: Vec<u8>,
    rc_buf: Vec<u8>,
}

impl GotohWorkspace {
    pub fn new() -> Self {
        Self {
            h_prev: Vec::with_capacity(512),
            h_cur: Vec::with_capacity(512),
            f_prev: Vec::with_capacity(512),
            f_cur: Vec::with_capacity(512),
            tb: Vec::with_capacity(64 * 1024),
            rc_buf: Vec::with_capacity(4096),
        }
    }
}

impl Default for GotohWorkspace {
    fn default() -> Self {
        Self::new()
    }
}

/// Exact length-ratio prefilter returning `false` when no alignment can mathematically
/// satisfy both `min_seq_id` and `min_cov` for `len_t >= len_q`.
#[inline(always)]
pub fn length_ratio_possible(
    len_t: usize,
    len_q: usize,
    min_seq_id: f64,
    min_cov: f64,
    cov_mode: CovMode,
) -> bool {
    if len_t == 0 || len_q == 0 {
        return false;
    }
    match cov_mode {
        CovMode::Bidirectional | CovMode::Query => {
            // Since n_ident <= len_q and n_ident / aln_len >= min_seq_id,
            // aln_t <= aln_len <= len_q / min_seq_id. Requiring aln_t / len_t >= min_cov
            // forces len_q >= len_t * min_cov * min_seq_id.
            let min_ratio = min_cov * min_seq_id.max(0.01);
            (len_q as f64) + 1.0 >= (len_t as f64) * min_ratio - 1e-9
        }
        CovMode::Target => true,
    }
}

/// Verifies a candidate pair `(seq_t, seq_q)` anchored on `diag = pos_t - pos_q`
/// (with `seq_q` reverse-complemented when `is_rev` is true for nucleotides).
/// Returns `Some(AlignResult)` strictly when both `seq_id >= min_seq_id` and `cov_mode` pass.
pub fn verify_pair(
    ws: &mut GotohWorkspace,
    seq_t: &[u8],
    seq_q_raw: &[u8],
    is_rev: bool,
    diag: i32,
    seq_type: SeqType,
    min_seq_id: f64,
    min_cov: f64,
    cov_mode: CovMode,
) -> Option<AlignResult> {
    let t_len = seq_t.len();
    let q_len = seq_q_raw.len();
    if !length_ratio_possible(t_len, q_len, min_seq_id, min_cov, cov_mode) {
        return None;
    }

    // Prepare oriented query sequence.
    let rc_buf_ptr: *const Vec<u8> = if is_rev && seq_type == SeqType::Nucleotide {
        revcomp_encoded(seq_q_raw, &mut ws.rc_buf);
        &ws.rc_buf as *const Vec<u8>
    } else {
        std::ptr::null()
    };
    let seq_q: &[u8] = if rc_buf_ptr.is_null() {
        seq_q_raw
    } else {
        // Safety: `ws.rc_buf` is not mutated for the rest of `verify_pair`.
        unsafe { (*rc_buf_ptr).as_slice() }
    };

    // Fast path 1: ungapped X-drop diagonal scan on `diag`.
    let (ungap_score, seg_len, seg_ident, fast_accept) = ungapped_diagonal_scan(
        seq_t,
        seq_q,
        diag,
        seq_type,
        min_seq_id,
        min_cov,
        cov_mode,
    );
    if let Some(res) = fast_accept {
        return Some(res);
    }

    // Fast reject 1: length-scaled ungapped diagonal score rules out random k-mer collisions
    // before invoking banded Gotoh DP.
    let min_len = t_len.min(q_len);
    let min_ungap = match seq_type {
        SeqType::Protein => {
            let cap = if min_seq_id >= 0.80 { 64 } else { 42 };
            ((min_len as f64 * min_cov * min_seq_id * 0.55) as i32)
                .min(cap)
                .max(12)
        }
        SeqType::Nucleotide => {
            let cap = if min_seq_id >= 0.90 { 120 } else { 56 };
            ((min_len as f64 * min_cov * min_seq_id * 0.35) as i32)
                .min(cap)
                .max(18)
        }
    };
    if ungap_score < min_ungap {
        return None;
    }

    // Fast reject 2: reject homologous pairs whose continuous X-drop ungapped segment on the
    // seed diagonal already has identity far below `min_seq_id`.
    if seg_len >= 20 {
        let seg_id = seg_ident as f64 / seg_len as f64;
        let margin = if seg_len >= 40 { 0.15 } else { 0.22 };
        if seg_id + margin < min_seq_id {
            return None;
        }
    }

    // Banded local Gotoh verification with exact traceback.
    let need_q = match cov_mode {
        CovMode::Bidirectional | CovMode::Target => (q_len as f64 * min_cov).floor() as usize,
        CovMode::Query => 0,
    };
    let res = banded_gotoh_local(ws, seq_t, seq_q, diag, seq_type, min_seq_id, need_q)?;
    const EPS: f64 = 1e-12;
    if res.seq_id + EPS >= min_seq_id
        && cov_mode.check(
            res.t_aln as usize,
            t_len,
            res.q_aln as usize,
            q_len,
            min_cov,
        )
    {
        Some(res)
    } else {
        None
    }
}

/// Scans diagonal `diag = pos_t - pos_q` without gaps using X-drop Kadane scoring to obtain
/// `(best_score, seg_len, seg_ident)` and fast-accepts gapless full-overlap alignments with
/// isolated mismatches only (guaranteed optimal under Gotoh DP).
fn ungapped_diagonal_scan(
    seq_t: &[u8],
    seq_q: &[u8],
    diag: i32,
    seq_type: SeqType,
    min_seq_id: f64,
    min_cov: f64,
    cov_mode: CovMode,
) -> (i32, usize, u32, Option<AlignResult>) {
    let t_len = seq_t.len();
    let q_len = seq_q.len();
    let t_start = diag.max(0) as usize;
    let q_start = (-diag).max(0) as usize;
    if t_start >= t_len || q_start >= q_len {
        return (0, 0, 0, None);
    }
    let ov_len = (t_len - t_start).min(q_len - q_start);
    if ov_len == 0 {
        return (0, 0, 0, None);
    }

    let ts = &seq_t[t_start..t_start + ov_len];
    let qs = &seq_q[q_start..q_start + ov_len];

    let mut ov_ident: u32 = 0;
    let mut ov_score: i32 = 0;
    let mut cur_score: i32 = 0;
    let mut cur_peak: i32 = 0;
    let mut cur_start: usize = 0;
    let mut cur_ident: u32 = 0;
    let mut best_score: i32 = 0;
    let mut best_start: usize = 0;
    let mut best_end: usize = 0;
    let mut best_ident: u32 = 0;
    let mut cur_mm_run: u32 = 0;
    let mut max_mm_run: u32 = 0;
    const X_DROP: i32 = 40;

    match seq_type {
        SeqType::Protein => {
            for i in 0..ov_len {
                let a = ts[i];
                let b = qs[i];
                let is_id = a == b && a < 20;
                let s = blosum62_score(a, b);
                if is_id {
                    ov_ident += 1;
                    cur_mm_run = 0;
                } else {
                    cur_mm_run += 1;
                    if cur_mm_run > max_mm_run {
                        max_mm_run = cur_mm_run;
                    }
                }
                ov_score += s;

                let next = cur_score + s;
                if next > 0 && cur_peak - next <= X_DROP {
                    cur_score = next;
                    if is_id {
                        cur_ident += 1;
                    }
                    if cur_score > cur_peak {
                        cur_peak = cur_score;
                        if cur_score > best_score {
                            best_score = cur_score;
                            best_start = cur_start;
                            best_end = i + 1;
                            best_ident = cur_ident;
                        }
                    }
                } else {
                    cur_score = 0;
                    cur_peak = 0;
                    cur_start = i + 1;
                    cur_ident = 0;
                }
            }
        }
        SeqType::Nucleotide => {
            for i in 0..ov_len {
                let a = ts[i];
                let b = qs[i];
                let is_id = a == b && a < 4;
                let s = nucl_score(a, b);
                if is_id {
                    ov_ident += 1;
                    cur_mm_run = 0;
                } else {
                    cur_mm_run += 1;
                    if cur_mm_run > max_mm_run {
                        max_mm_run = cur_mm_run;
                    }
                }
                ov_score += s;

                let next = cur_score + s;
                if next > 0 && cur_peak - next <= X_DROP {
                    cur_score = next;
                    if is_id {
                        cur_ident += 1;
                    }
                    if cur_score > cur_peak {
                        cur_peak = cur_score;
                        if cur_score > best_score {
                            best_score = cur_score;
                            best_start = cur_start;
                            best_end = i + 1;
                            best_ident = cur_ident;
                        }
                    }
                } else {
                    cur_score = 0;
                    cur_peak = 0;
                    cur_start = i + 1;
                    cur_ident = 0;
                }
            }
        }
    }

    const EPS: f64 = 1e-12;
    let seg_len = best_end - best_start;

    // Fast-accept only when the optimal local ungapped segment spans the full overlap
    // (no unaligned overhangs) with isolated mismatches only (no indel can beat gapless).
    if seg_len == ov_len && max_mm_run <= 1 && ov_score == best_score {
        let seq_id = ov_ident as f64 / ov_len as f64;
        if seq_id + EPS >= min_seq_id && cov_mode.check(ov_len, t_len, ov_len, q_len, min_cov) {
            return (
                best_score,
                seg_len,
                best_ident,
                Some(AlignResult {
                    score: best_score,
                    n_ident: ov_ident,
                    aln_len: ov_len as u32,
                    t_aln: ov_len as u32,
                    q_aln: ov_len as u32,
                    seq_id,
                    cov_t: ov_len as f64 / t_len as f64,
                    cov_q: ov_len as f64 / q_len as f64,
                }),
            );
        }
    }

    (best_score, seg_len, best_ident, None)
}

/// Banded local Gotoh alignment around anchor diagonal `diag = pos_t - pos_q` with
/// exact 3-state affine-gap traceback.
pub fn banded_gotoh_local(
    ws: &mut GotohWorkspace,
    seq_t: &[u8],
    seq_q: &[u8],
    diag: i32,
    seq_type: SeqType,
    min_seq_id: f64,
    need_q: usize,
) -> Option<AlignResult> {
    let t_len = seq_t.len();
    let q_len = seq_q.len();
    if t_len == 0 || q_len == 0 {
        return None;
    }

    let half_band: usize = match seq_type {
        SeqType::Protein => {
            if min_seq_id >= 0.90 {
                (q_len / 16).clamp(16, 32)
            } else if min_seq_id >= 0.80 {
                (q_len / 12).clamp(16, 48)
            } else {
                (q_len / 8).clamp(20, 64)
            }
        }
        SeqType::Nucleotide => {
            if min_seq_id >= 0.90 {
                (q_len / 24).clamp(24, 48)
            } else if q_len > 20_000 {
                48
            } else {
                (q_len / 16).clamp(24, 80)
            }
        }
    };
    let band_width = 2 * half_band + 1;

    // Slice target around the band covering query so DP memory depends only on `q_len`.
    let t_lo = (diag - half_band as i32 - 2).max(0) as usize;
    let t_hi = (diag + q_len as i32 + half_band as i32 + 2)
        .min(t_len as i32)
        .max(t_lo as i32) as usize;
    let t_sub = &seq_t[t_lo..t_hi];
    let t_sub_len = t_sub.len();
    if t_sub_len == 0 {
        return None;
    }
    let d_rel = diag - t_lo as i32;

    let (gap_open, gap_extend) = match seq_type {
        SeqType::Protein => (PROT_GAP_OPEN, PROT_GAP_EXTEND),
        SeqType::Nucleotide => (NUCL_GAP_OPEN, NUCL_GAP_EXTEND),
    };

    // Allocate one trailing sentinel (`NEG_INF`) at index `band_width` so `k + 1` reads in F
    // require no boundary branch inside the inner DP loop.
    ws.h_prev.clear();
    ws.h_prev.resize(band_width + 1, 0);
    ws.h_prev[band_width] = NEG_INF;
    ws.h_cur.clear();
    ws.h_cur.resize(band_width + 1, 0);
    ws.h_cur[band_width] = NEG_INF;
    ws.f_prev.clear();
    ws.f_prev.resize(band_width + 1, NEG_INF);
    ws.f_cur.clear();
    ws.f_cur.resize(band_width + 1, NEG_INF);

    // Traceback visits only cells written within `k_lo..k_hi` of rows `1..=best_i`, so
    // growing `ws.tb` on demand avoids per-call zeroing.
    let tb_size = (q_len + 1) * band_width;
    if ws.tb.len() < tb_size {
        ws.tb.resize(tb_size, 0);
    }

    let mut best_score: i32 = 0;
    let mut best_i: usize = 0;
    let mut best_k: usize = 0;

    for i in 1..=q_len {
        let q_res = seq_q[i - 1];
        // 1-based target coordinate for band offset k is `j = j_base + k`.
        let j_base = i as i32 + d_rel - half_band as i32;
        let k_lo = (1 - j_base).max(0).min(band_width as i32) as usize;
        let k_hi = (t_sub_len as i32 + 1 - j_base)
            .max(0)
            .min(band_width as i32) as usize;

        for v in &mut ws.h_cur[..k_lo] {
            *v = 0;
        }
        for v in &mut ws.f_cur[..k_lo] {
            *v = NEG_INF;
        }
        for v in &mut ws.h_cur[k_hi..band_width] {
            *v = 0;
        }
        for v in &mut ws.f_cur[k_hi..band_width] {
            *v = NEG_INF;
        }

        let len = k_hi - k_lo;
        let mut row_max: i32 = 0;

        if len > 0 {
            let t_off = (j_base + k_lo as i32 - 1) as usize;
            let t_slice = &t_sub[t_off..t_off + len];
            let h_prev_s = &ws.h_prev[k_lo..k_hi];
            let h_prev_p1 = &ws.h_prev[k_lo + 1..k_hi + 1];
            let f_prev_p1 = &ws.f_prev[k_lo + 1..k_hi + 1];
            let h_cur_s = &mut ws.h_cur[k_lo..k_hi];
            let f_cur_s = &mut ws.f_cur[k_lo..k_hi];
            let tb_s = &mut ws.tb[i * band_width + k_lo..i * band_width + k_hi];

            let mut e_cur = NEG_INF;
            let mut h_left = NEG_INF;

            match seq_type {
                SeqType::Protein => {
                    let row_scores = &BLOSUM62_PADDED[q_res as usize];
                    for idx in 0..len {
                        let sub = row_scores[(t_slice[idx] & 31) as usize] as i32;
                        let diag_val = h_prev_s[idx] + sub;

                        // E(i, j): gap in query (comes from left: `(i, k - 1)`).
                        let e_open = h_left - gap_open;
                        let e_ext = e_cur - gap_extend;
                        let (e_val, e_tb) = if e_ext >= e_open {
                            (e_ext, 0x04u8)
                        } else {
                            (e_open, 0u8)
                        };
                        e_cur = e_val;

                        // F(i, j): gap in target (comes from up: `(i - 1, k + 1)`).
                        let f_open = h_prev_p1[idx] - gap_open;
                        let f_ext = f_prev_p1[idx] - gap_extend;
                        let (f_val, f_tb) = if f_ext >= f_open {
                            (f_ext, 0x08u8)
                        } else {
                            (f_open, 0u8)
                        };
                        f_cur_s[idx] = f_val;

                        let mut h_val = 0;
                        let mut h_dir: u8 = 0;
                        if diag_val > h_val {
                            h_val = diag_val;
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
                        h_cur_s[idx] = h_val;
                        h_left = h_val;
                        tb_s[idx] = e_tb | f_tb | h_dir;

                        if h_val > row_max {
                            row_max = h_val;
                            if h_val > best_score {
                                best_score = h_val;
                                best_i = i;
                                best_k = k_lo + idx;
                            }
                        }
                    }
                }
                SeqType::Nucleotide => {
                    for idx in 0..len {
                        let sub = nucl_score(t_slice[idx], q_res);
                        let diag_val = h_prev_s[idx] + sub;

                        let e_open = h_left - gap_open;
                        let e_ext = e_cur - gap_extend;
                        let (e_val, e_tb) = if e_ext >= e_open {
                            (e_ext, 0x04u8)
                        } else {
                            (e_open, 0u8)
                        };
                        e_cur = e_val;

                        let f_open = h_prev_p1[idx] - gap_open;
                        let f_ext = f_prev_p1[idx] - gap_extend;
                        let (f_val, f_tb) = if f_ext >= f_open {
                            (f_ext, 0x08u8)
                        } else {
                            (f_open, 0u8)
                        };
                        f_cur_s[idx] = f_val;

                        let mut h_val = 0;
                        let mut h_dir: u8 = 0;
                        if diag_val > h_val {
                            h_val = diag_val;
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
                        h_cur_s[idx] = h_val;
                        h_left = h_val;
                        tb_s[idx] = e_tb | f_tb | h_dir;

                        if h_val > row_max {
                            row_max = h_val;
                            if h_val > best_score {
                                best_score = h_val;
                                best_i = i;
                                best_k = k_lo + idx;
                            }
                        }
                    }
                }
            }
        }

        // Exact early exit: if no local alignment crosses row `i` (`row_max == 0`) and
        // fewer than `need_q` query residues remain, no later alignment can pass `min_cov`.
        if row_max == 0 && need_q > 0 && (q_len - i) < need_q {
            break;
        }

        std::mem::swap(&mut ws.h_prev, &mut ws.h_cur);
        std::mem::swap(&mut ws.f_prev, &mut ws.f_cur);
    }

    if best_score <= 0 || best_i == 0 {
        return None;
    }

    // Exact 3-state Gotoh traceback from `(best_i, best_k)`.
    let best_j = (best_i as i32 + d_rel - half_band as i32 + best_k as i32) as usize;
    let mut i = best_i;
    let mut k = best_k;
    let mut state: u8 = 0; // 0 = H, 1 = E, 2 = F
    let mut n_ident: u32 = 0;
    let mut aln_len: u32 = 0;

    while i > 0 {
        let j_i32 = i as i32 + d_rel - half_band as i32 + k as i32;
        if j_i32 <= 0 || k >= band_width {
            break;
        }
        let j = j_i32 as usize;
        let code = ws.tb[i * band_width + k];
        match state {
            0 => match code & 0x03 {
                0 => break,
                1 => {
                    let a = t_sub[j - 1];
                    let b = seq_q[i - 1];
                    let is_id = match seq_type {
                        SeqType::Protein => a == b && a < 20,
                        SeqType::Nucleotide => a == b && a < 4,
                    };
                    if is_id {
                        n_ident += 1;
                    }
                    aln_len += 1;
                    i -= 1;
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
                // Gap in query: advance j backward (`k -= 1`).
                aln_len += 1;
                let extend = (code & 0x04) != 0;
                if k == 0 {
                    break;
                }
                k -= 1;
                if !extend {
                    state = 0;
                }
            }
            2 => {
                // Gap in target: advance i backward (`i -= 1, k += 1`).
                aln_len += 1;
                let extend = (code & 0x08) != 0;
                i -= 1;
                k += 1;
                if !extend {
                    state = 0;
                }
            }
            _ => break,
        }
    }

    if aln_len == 0 {
        return None;
    }

    let start_i = i;
    let start_j = (i as i32 + d_rel - half_band as i32 + k as i32).max(0) as usize;
    let q_aln = best_i.saturating_sub(start_i);
    let t_aln = best_j.saturating_sub(start_j);
    let seq_id = n_ident as f64 / aln_len as f64;

    Some(AlignResult {
        score: best_score,
        n_ident,
        aln_len,
        t_aln: t_aln as u32,
        q_aln: q_aln as u32,
        seq_id,
        cov_t: t_aln as f64 / t_len as f64,
        cov_q: q_aln as f64 / q_len as f64,
    })
}

/// Performs full-range verification for two sequences without a known anchor diagonal
/// (used only for rare transitive rescue / member re-verification).
pub fn verify_pair_no_diag(
    ws: &mut GotohWorkspace,
    seq_t: &[u8],
    seq_q: &[u8],
    seq_type: SeqType,
    min_seq_id: f64,
    min_cov: f64,
    cov_mode: CovMode,
) -> Option<AlignResult> {
    if !length_ratio_possible(seq_t.len(), seq_q.len(), min_seq_id, min_cov, cov_mode) {
        return None;
    }
    // Try diagonal 0 first (most common when sequences have similar starts).
    if let Some(res) = verify_pair(ws, seq_t, seq_q, false, 0, seq_type, min_seq_id, min_cov, cov_mode) {
        return Some(res);
    }
    if seq_type == SeqType::Nucleotide {
        if let Some(res) = verify_pair(ws, seq_t, seq_q, true, 0, seq_type, min_seq_id, min_cov, cov_mode) {
            return Some(res);
        }
    }
    // Find a shared seed diagonal quickly if diagonal 0 did not align.
    if let Some((is_rev, diag)) = find_seed_diagonal(seq_t, seq_q, seq_type) {
        return verify_pair(ws, seq_t, seq_q, is_rev, diag, seq_type, min_seq_id, min_cov, cov_mode);
    }
    None
}

/// Finds an anchor diagonal between `seq_t` and `seq_q` via fast exact 5-mer (protein)
/// or 11-mer (nucleotide, both strands) lookup.
fn find_seed_diagonal(seq_t: &[u8], seq_q: &[u8], seq_type: SeqType) -> Option<(bool, i32)> {
    use std::collections::HashMap;
    match seq_type {
        SeqType::Protein => {
            let k = 5usize;
            if seq_t.len() < k || seq_q.len() < k {
                return Some((false, 0));
            }
            let mut map: HashMap<u32, u32> = HashMap::with_capacity(seq_q.len());
            for (p, w) in seq_q.windows(k).enumerate() {
                let mut code = 0u32;
                let mut ok = true;
                for &b in w {
                    if b >= 20 {
                        ok = false;
                        break;
                    }
                    code = code * 20 + b as u32;
                }
                if ok {
                    map.entry(code).or_insert(p as u32);
                }
            }
            let mut diag_counts: HashMap<i32, u32> = HashMap::new();
            for (pt, w) in seq_t.windows(k).enumerate() {
                let mut code = 0u32;
                let mut ok = true;
                for &b in w {
                    if b >= 20 {
                        ok = false;
                        break;
                    }
                    code = code * 20 + b as u32;
                }
                if ok {
                    if let Some(&pq) = map.get(&code) {
                        let d = pt as i32 - pq as i32;
                        *diag_counts.entry(d).or_insert(0) += 1;
                    }
                }
            }
            diag_counts
                .into_iter()
                .max_by(|(da, ca), (db, cb)| ca.cmp(cb).then_with(|| db.cmp(da)))
                .map(|(d, _)| (false, d))
        }
        SeqType::Nucleotide => {
            let k = 11usize;
            if seq_t.len() < k || seq_q.len() < k {
                return Some((false, 0));
            }
            let mask = (1u32 << (2 * k)) - 1;
            let rc_shift = 2 * (k - 1);
            let mut map: HashMap<u32, u32> = HashMap::with_capacity(seq_q.len());
            let mut fwd = 0u32;
            let mut rev = 0u32;
            let mut valid = 0usize;
            for (i, &b) in seq_q.iter().enumerate() {
                if b >= 4 {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                    continue;
                }
                fwd = ((fwd << 2) | b as u32) & mask;
                rev = (rev >> 2) | (((3 - b) as u32) << rc_shift);
                valid += 1;
                if valid >= k {
                    let is_r = rev < fwd;
                    let canon = if is_r { rev } else { fwd };
                    let pos = (i + 1 - k) as u32;
                    map.entry(canon).or_insert((pos << 1) | (is_r as u32));
                }
            }
            let mut diag_counts: HashMap<(bool, i32), u32> = HashMap::new();
            fwd = 0;
            rev = 0;
            valid = 0;
            let q_len = seq_q.len() as i32;
            for (i, &b) in seq_t.iter().enumerate() {
                if b >= 4 {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                    continue;
                }
                fwd = ((fwd << 2) | b as u32) & mask;
                rev = (rev >> 2) | (((3 - b) as u32) << rc_shift);
                valid += 1;
                if valid >= k {
                    let is_r = rev < fwd;
                    let canon = if is_r { rev } else { fwd };
                    if let Some(&q_ps) = map.get(&canon) {
                        let pt = (i + 1 - k) as i32;
                        let pq = (q_ps >> 1) as i32;
                        let q_rev = (q_ps & 1) != 0;
                        let same_strand = is_r == q_rev;
                        let diag = if same_strand {
                            pt - pq
                        } else {
                            pt - (q_len - k as i32 - pq)
                        };
                        *diag_counts.entry((!same_strand, diag)).or_insert(0) += 1;
                    }
                }
            }
            diag_counts
                .into_iter()
                .max_by(|((ra, da), ca), ((rb, db), cb)| {
                    ca.cmp(cb)
                        .then_with(|| rb.cmp(ra))
                        .then_with(|| db.cmp(da))
                })
                .map(|(k_diag, _)| k_diag)
        }
    }
}
