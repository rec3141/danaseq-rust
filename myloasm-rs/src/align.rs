//! Fast anchor-guided narrow-band sequence alignment for overlap identity,
//! substitution diff extraction (Stage 2 SNP filtering), and pileup consensus.

use crate::io::{base_to_2bit, comp_base};

/// Zero-copy oriented view of a DNA read sequence.
#[derive(Clone, Copy)]
pub struct SeqView<'a> {
    pub seq: &'a [u8],
    pub rev: bool,
}

impl<'a> SeqView<'a> {
    #[inline(always)]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline(always)]
    pub fn get(&self, idx: usize) -> u8 {
        if self.rev {
            comp_base(self.seq[self.seq.len() - 1 - idx])
        } else {
            self.seq[idx]
        }
    }

    #[inline(always)]
    pub fn get_2bit(&self, idx: usize) -> u8 {
        base_to_2bit(self.get(idx))
    }
}

/// Packs `(pos, code)` into a `u32` where `code ∈ 0..4` (`A=0, C=1, G=2, T=3, gap/masked=4`).
#[inline(always)]
pub fn pack_diff(pos: u32, code: u8) -> u32 {
    (pos << 3) | ((code as u32) & 0x7)
}

/// Unpacks `(pos, code)` from a packed diff `u32`.
#[inline(always)]
pub fn unpack_diff(packed: u32) -> (u32, u8) {
    (packed >> 3, (packed & 0x7) as u8)
}

/// Result of anchor-guided overlap alignment.
pub struct OverlapAlignResult {
    pub matches: u32,
    pub aln_len: u32,
    pub identity: f32,
    /// Packed `(q_pos << 3) | t_code` sorted ascending by `q_pos` (forward coords of `q`).
    pub q_diffs: Vec<u32>,
    /// Packed `(t_fwd_pos << 3) | q_fwd_code` sorted ascending by `t_fwd_pos` (forward coords of `t`).
    pub t_diffs: Vec<u32>,
}

/// Snaps an HPC minimizer midpoint anchor `(q_p, t_p)` to an exact 7-mer match within `±6 bp`.
#[inline]
fn snap_anchor(q: SeqView<'_>, t: SeqView<'_>, q_p: usize, t_p: usize) -> Option<(usize, usize)> {
    let ql = q.len();
    let tl = t.len();
    if q_p < 3 || q_p + 4 > ql {
        return None;
    }
    let mut best_delta: Option<isize> = None;
    for d_abs in 0..=6isize {
        let candidates = if d_abs == 0 { [0, 0] } else { [d_abs, -d_abs] };
        let n_cand = if d_abs == 0 { 1 } else { 2 };
        for &d in &candidates[..n_cand] {
            let tp_i = t_p as isize + d;
            if tp_i < 3 || (tp_i as usize) + 4 > tl {
                continue;
            }
            let tp = tp_i as usize;
            let mut ok = true;
            for k in 0..7usize {
                if q.get(q_p - 3 + k) != t.get(tp - 3 + k) {
                    ok = false;
                    break;
                }
            }
            if ok {
                best_delta = Some(d);
                break;
            }
        }
        if best_delta.is_some() {
            break;
        }
    }
    best_delta.map(|d| (q_p, (t_p as isize + d) as usize))
}

/// Banded Needleman-Wunsch alignment for a short interval `q[q_s..q_e]` vs `t[t_s..t_e]`.
///
/// Updates `matches`, `aln_len`, and appends substitution/gap-masked diffs when `collect_diffs`
/// is true. Masks bases within 2 bp of any gap so homopolymer/indel jitter never triggers
/// spurious SNP calls.
fn banded_nw_interval(
    q: SeqView<'_>,
    t: SeqView<'_>,
    q_s: usize,
    q_e: usize,
    t_s: usize,
    t_e: usize,
    collect_diffs: bool,
    matches: &mut u32,
    aln_len: &mut u32,
    q_diffs: &mut Vec<u32>,
    t_diffs: &mut Vec<u32>,
) {
    let n = q_e - q_s;
    let m = t_e - t_s;
    if n == 0 && m == 0 {
        return;
    }
    if n == 0 {
        *aln_len += m as u32;
        if collect_diffs {
            for j in 0..m {
                t_diffs.push(pack_diff((t_s + j) as u32, 4));
            }
        }
        return;
    }
    if m == 0 {
        *aln_len += n as u32;
        if collect_diffs {
            for i in 0..n {
                q_diffs.push(pack_diff((q_s + i) as u32, 4));
            }
        }
        return;
    }

    // For very long unanchored intervals, split proportionally so DP stays bounded.
    if n > 800 || m > 800 {
        let steps = ((n.max(m) + 399) / 400).max(2);
        for s in 0..steps {
            let qs0 = q_s + (n * s) / steps;
            let qs1 = q_s + (n * (s + 1)) / steps;
            let ts0 = t_s + (m * s) / steps;
            let ts1 = t_s + (m * (s + 1)) / steps;
            banded_nw_interval(
                q,
                t,
                qs0,
                qs1,
                ts0,
                ts1,
                collect_diffs,
                matches,
                aln_len,
                q_diffs,
                t_diffs,
            );
        }
        return;
    }

    // Band half-width around the line connecting (0,0) to (n,m).
    let diff_nm = n.abs_diff(m);
    let band = (diff_nm + 12).min(64);
    let width = 2 * band + 1;
    let neg_inf: i32 = -1_000_000_000;

    // Direction bits: 0 = diag, 1 = up (del in t / gap in t), 2 = left (ins in t / gap in q).
    let mut prev = vec![neg_inf; width];
    let mut curr = vec![neg_inf; width];
    let mut trace = vec![0u8; (n + 1) * width];

    let gap_pen: i32 = -4;
    let match_sc: i32 = 2;
    let mismatch_sc: i32 = -3;

    // Row 0 initialization: center(0) = 0.
    for j in 0..=m.min(band) {
        let col = band + j;
        prev[col] = (j as i32) * gap_pen;
        trace[col] = 2;
    }
    trace[band] = 0;

    let ratio = (m as f64) / (n as f64);
    let mut prev_center = 0isize;

    for i in 1..=n {
        let center = ((i as f64) * ratio).round() as isize;
        let j_min = (center - band as isize).max(0) as usize;
        let j_max = (center + band as isize).min(m as isize) as usize;
        let row_off = i * width;
        let qb = q.get(q_s + i - 1);

        for v in curr.iter_mut() {
            *v = neg_inf;
        }

        for j in j_min..=j_max {
            let col = (j as isize - center + band as isize) as usize;
            let mut best = neg_inf;
            let mut dir = 0u8;

            // Diagonal from (i-1, j-1).
            if j > 0 {
                let p_col_i = (j as isize - 1) - prev_center + band as isize;
                if p_col_i >= 0 && (p_col_i as usize) < width {
                    let ps = prev[p_col_i as usize];
                    if ps > neg_inf / 2 {
                        let tb = t.get(t_s + j - 1);
                        let sc = ps + if qb == tb && qb != b'N' { match_sc } else { mismatch_sc };
                        if sc > best {
                            best = sc;
                            dir = 0;
                        }
                    }
                }
            }

            // Up from (i-1, j) -> q[i-1] aligned to gap in t.
            let up_col_i = (j as isize) - prev_center + band as isize;
            if up_col_i >= 0 && (up_col_i as usize) < width {
                let ps = prev[up_col_i as usize];
                if ps > neg_inf / 2 {
                    let sc = ps + gap_pen;
                    if sc > best {
                        best = sc;
                        dir = 1;
                    }
                }
            }

            // Left from (i, j-1) -> gap in q aligned to t[j-1].
            if j > j_min {
                let ps = curr[col - 1];
                if ps > neg_inf / 2 {
                    let sc = ps + gap_pen;
                    if sc > best {
                        best = sc;
                        dir = 2;
                    }
                }
            }

            curr[col] = best;
            trace[row_off + col] = dir;
        }

        std::mem::swap(&mut prev, &mut curr);
        prev_center = center;
    }

    // Backtrack from (n, m).
    let mut ops: Vec<(u8, usize, usize)> = Vec::with_capacity(n + m);
    let mut i = n;
    let mut j = m;
    while i > 0 || j > 0 {
        let center = if i == 0 {
            0isize
        } else {
            ((i as f64) * ratio).round() as isize
        };
        let col_i = j as isize - center + band as isize;
        let dir = if col_i >= 0 && (col_i as usize) < width {
            trace[i * width + col_i as usize]
        } else if i > 0 && j > 0 {
            0
        } else if i > 0 {
            1
        } else {
            2
        };

        match dir {
            0 if i > 0 && j > 0 => {
                ops.push((0, i - 1, j - 1));
                i -= 1;
                j -= 1;
            }
            1 if i > 0 => {
                ops.push((1, i - 1, j));
                i -= 1;
            }
            _ if j > 0 => {
                ops.push((2, i, j - 1));
                j -= 1;
            }
            _ => {
                if i > 0 {
                    ops.push((1, i - 1, j));
                    i -= 1;
                } else {
                    break;
                }
            }
        }
    }
    ops.reverse();

    let n_ops = ops.len();
    for (idx, &(op, qi, tj)) in ops.iter().enumerate() {
        *aln_len += 1;
        match op {
            0 => {
                let qb = q.get_2bit(q_s + qi);
                let tb = t.get_2bit(t_s + tj);
                if qb == tb && qb < 4 {
                    *matches += 1;
                }
                if collect_diffs {
                    // Mask bases within 2 columns of an indel to avoid indel-edge SNP noise.
                    let near_gap = (idx >= 1 && ops[idx - 1].0 != 0)
                        || (idx >= 2 && ops[idx - 2].0 != 0)
                        || (idx + 1 < n_ops && ops[idx + 1].0 != 0)
                        || (idx + 2 < n_ops && ops[idx + 2].0 != 0);
                    if near_gap {
                        q_diffs.push(pack_diff((q_s + qi) as u32, 4));
                        t_diffs.push(pack_diff((t_s + tj) as u32, 4));
                    } else if qb != tb || qb >= 4 {
                        q_diffs.push(pack_diff((q_s + qi) as u32, tb));
                        t_diffs.push(pack_diff((t_s + tj) as u32, qb));
                    }
                }
            }
            1 => {
                if collect_diffs {
                    q_diffs.push(pack_diff((q_s + qi) as u32, 4));
                }
            }
            _ => {
                if collect_diffs {
                    t_diffs.push(pack_diff((t_s + tj) as u32, 4));
                }
            }
        }
    }
}

/// Computes base-level overlap identity and optional substitution diffs using minimizer anchors.
///
/// `anchors` are `(q_pos, t_view_pos)` sorted ascending by `q_pos`.
/// `q_ovl_s..q_ovl_e` and `t_ovl_s..t_ovl_e` are the extrapolated overlap bounds in `q` and `t_view`.
pub fn align_anchored_overlap(
    q_seq: &[u8],
    t_seq: &[u8],
    rev: bool,
    anchors: &[(u32, u32)],
    q_ovl_s: usize,
    q_ovl_e: usize,
    t_ovl_s: usize,
    t_ovl_e: usize,
    collect_diffs: bool,
) -> OverlapAlignResult {
    let q = SeqView {
        seq: q_seq,
        rev: false,
    };
    let t = SeqView { seq: t_seq, rev };

    // Snap anchors to exact 7-mer matches while enforcing strict collinearity.
    let mut snapped: Vec<(usize, usize)> = Vec::with_capacity(anchors.len() + 2);
    snapped.push((q_ovl_s, t_ovl_s));
    let mut last_q = q_ovl_s;
    let mut last_t = t_ovl_s;

    for &(qp_u32, tp_u32) in anchors {
        let qp = qp_u32 as usize;
        let tp = tp_u32 as usize;
        if qp <= last_q || qp >= q_ovl_e || tp <= last_t || tp >= t_ovl_e {
            continue;
        }
        if let Some((sq, st)) = snap_anchor(q, t, qp, tp) {
            if sq > last_q && sq < q_ovl_e && st > last_t && st < t_ovl_e {
                snapped.push((sq, st));
                last_q = sq;
                last_t = st;
            }
        }
    }
    if q_ovl_e > last_q || t_ovl_e > last_t {
        snapped.push((q_ovl_e, t_ovl_e));
    }

    let mut matches: u32 = 0;
    let mut aln_len: u32 = 0;
    let mut q_diffs: Vec<u32> = Vec::new();
    let mut t_diffs_view: Vec<u32> = Vec::new();

    for win in snapped.windows(2) {
        let (qa, ta) = win[0];
        let (qb, tb) = win[1];
        let dq = qb - qa;
        let dt = tb - ta;
        if dq == 0 && dt == 0 {
            continue;
        }

        // Fast direct comparison when interval lengths match and mismatch density is low.
        if dq == dt {
            let mut mm = 0usize;
            for k in 0..dq {
                if q.get(qa + k) != t.get(ta + k) {
                    mm += 1;
                }
            }
            if dq <= 12 || mm * 5 <= dq {
                matches += (dq - mm) as u32;
                aln_len += dq as u32;
                if collect_diffs && mm > 0 {
                    for k in 0..dq {
                        let q_code = q.get_2bit(qa + k);
                        let t_code = t.get_2bit(ta + k);
                        if q_code != t_code || q_code >= 4 {
                            q_diffs.push(pack_diff((qa + k) as u32, t_code));
                            t_diffs_view.push(pack_diff((ta + k) as u32, q_code));
                        }
                    }
                }
                continue;
            }
        }

        banded_nw_interval(
            q,
            t,
            qa,
            qb,
            ta,
            tb,
            collect_diffs,
            &mut matches,
            &mut aln_len,
            &mut q_diffs,
            &mut t_diffs_view,
        );
    }

    let identity = if aln_len > 0 {
        (matches as f32) / (aln_len as f32)
    } else {
        0.0
    };

    // Convert `t_diffs_view` into forward coordinates of `t_seq`.
    let t_diffs = if collect_diffs {
        if !rev {
            t_diffs_view
        } else {
            let tl = t_seq.len() as u32;
            let mut fwd = Vec::with_capacity(t_diffs_view.len());
            for &packed in t_diffs_view.iter().rev() {
                let (tp, q_code) = unpack_diff(packed);
                let fwd_pos = tl - 1 - tp;
                let fwd_code = if q_code < 4 { 3 - q_code } else { 4 };
                fwd.push(pack_diff(fwd_pos, fwd_code));
            }
            fwd
        }
    } else {
        Vec::new()
    };

    OverlapAlignResult {
        matches,
        aln_len,
        identity,
        q_diffs,
        t_diffs,
    }
}

/// Pileup vote recorder for consensus polishing of a draft sequence of length `L`.
pub struct PileupBuffer {
    pub len: usize,
    pub circular: bool,
    /// `[A, C, G, T, DEL]` counts per draft coordinate.
    pub counts: Vec<[u32; 5]>,
    /// Insertions occurring immediately after draft coordinate `pos`: `(pos, inserted_bytes)`.
    pub insertions: Vec<(u32, Vec<u8>)>,
}

impl PileupBuffer {
    pub fn new(len: usize, circular: bool) -> Self {
        Self {
            len,
            circular,
            counts: vec![[0u32; 5]; len],
            insertions: Vec::new(),
        }
    }

    #[inline(always)]
    fn wrap_pos(&self, p: usize) -> usize {
        if self.circular {
            p % self.len
        } else {
            p
        }
    }

    /// Aligns an oriented read `read_seq` positioned near `approx_draft_start` against `draft`
    /// and accumulates base/deletion/insertion votes into this pileup buffer.
    pub fn add_read(&mut self, draft: &[u8], read_seq: &[u8], approx_draft_start: isize) {
        let dlen = draft.len();
        let rlen = read_seq.len();
        if dlen == 0 || rlen < 30 {
            return;
        }

        // Extract a linearized slice of `draft` covering `[approx_draft_start - pad, approx_draft_start + rlen + pad]`.
        let pad: isize = 200;
        let win_start_signed = if self.circular {
            approx_draft_start - pad
        } else {
            (approx_draft_start - pad).max(0)
        };
        let win_end_signed = if self.circular {
            approx_draft_start + rlen as isize + pad
        } else {
            (approx_draft_start + rlen as isize + pad).min(dlen as isize)
        };
        if win_end_signed <= win_start_signed + 20 {
            return;
        }
        let win_len = (win_end_signed - win_start_signed) as usize;
        let mut d_win = Vec::with_capacity(win_len);
        for k in 0..win_len {
            let p_signed = win_start_signed + k as isize;
            let p = if self.circular {
                ((p_signed % dlen as isize) + dlen as isize) as usize % dlen
            } else {
                p_signed as usize
            };
            d_win.push(draft[p]);
        }

        // Find exact 15-mer anchors between `read_seq` and `d_win` around expected diagonal.
        let expected_diag = (approx_draft_start - win_start_signed) as isize;
        let mut anchors: Vec<(usize, usize)> = Vec::new();
        let mut cur_diag = expected_diag;
        let step = 32usize;
        let kmer = 15usize;
        let mut r_pos = 0usize;

        while r_pos + kmer <= rlen {
            let probe = &read_seq[r_pos..r_pos + kmer];
            let mut found = None;
            let max_shift = if anchors.is_empty() { 180isize } else { 48isize };
            'search: for delta_abs in 0..=max_shift {
                let cands = if delta_abs == 0 {
                    [0, 0]
                } else {
                    [delta_abs, -delta_abs]
                };
                let nc = if delta_abs == 0 { 1 } else { 2 };
                for &delta in &cands[..nc] {
                    let dp = r_pos as isize + cur_diag + delta;
                    if dp >= 0 && (dp as usize) + kmer <= win_len {
                        let dpu = dp as usize;
                        if &d_win[dpu..dpu + kmer] == probe {
                            found = Some(dpu);
                            break 'search;
                        }
                    }
                }
            }
            if let Some(dpu) = found {
                let ok_order = match anchors.last() {
                    Some(&(lr, ld)) => r_pos > lr && dpu > ld,
                    None => true,
                };
                if ok_order {
                    anchors.push((r_pos, dpu));
                    cur_diag = dpu as isize - r_pos as isize;
                }
            }
            r_pos += step;
        }

        if anchors.len() < 4 {
            return;
        }

        // Extend ends softly up to read/window boundary if within 150 bp.
        let (first_r, first_d) = anchors[0];
        let ext_l = first_r.min(first_d).min(150);
        if ext_l > 0 {
            anchors.insert(0, (first_r - ext_l, first_d - ext_l));
        }
        let (last_r, last_d) = *anchors.last().unwrap();
        let ext_r = (rlen - last_r).min(win_len - last_d).min(150);
        if ext_r > 0 {
            anchors.push((last_r + ext_r, last_d + ext_r));
        }

        // Accumulate pileup votes between consecutive anchors.
        for pair in anchors.windows(2) {
            let (ra, da) = pair[0];
            let (rb, db) = pair[1];
            let dr = rb - ra;
            let dd = db - da;
            if dr == 0 && dd == 0 {
                continue;
            }
            if dr == dd {
                let mut mm = 0usize;
                for k in 0..dr {
                    if read_seq[ra + k] != d_win[da + k] {
                        mm += 1;
                    }
                }
                if dr <= 12 || mm * 5 <= dr {
                    for k in 0..dr {
                        let code = base_to_2bit(read_seq[ra + k]);
                        if code < 4 {
                            let d_signed = win_start_signed + (da + k) as isize;
                            let d_idx = if self.circular {
                                ((d_signed % dlen as isize) + dlen as isize) as usize % dlen
                            } else {
                                d_signed as usize
                            };
                            self.counts[d_idx][code as usize] += 1;
                        }
                    }
                    continue;
                }
            }
            self.pileup_banded_interval(
                &d_win[da..db],
                &read_seq[ra..rb],
                win_start_signed + da as isize,
            );
        }
    }

    fn pileup_banded_interval(&mut self, d_sub: &[u8], r_sub: &[u8], d_start_signed: isize) {
        let n = d_sub.len();
        let m = r_sub.len();
        if n == 0 || m == 0 || n > 600 || m > 600 {
            return;
        }
        let band = (n.abs_diff(m) + 10).min(48);
        let width = 2 * band + 1;
        let neg_inf: i32 = -1_000_000_000;
        let mut prev = vec![neg_inf; width];
        let mut curr = vec![neg_inf; width];
        let mut trace = vec![0u8; (n + 1) * width];

        for j in 0..=m.min(band) {
            prev[band + j] = (j as i32) * -4;
            trace[band + j] = 2;
        }
        trace[band] = 0;

        let ratio = (m as f64) / (n as f64);
        let mut prev_center = 0isize;

        for i in 1..=n {
            let center = ((i as f64) * ratio).round() as isize;
            let j_min = (center - band as isize).max(0) as usize;
            let j_max = (center + band as isize).min(m as isize) as usize;
            let row_off = i * width;
            let db = d_sub[i - 1];
            for v in curr.iter_mut() {
                *v = neg_inf;
            }
            for j in j_min..=j_max {
                let col = (j as isize - center + band as isize) as usize;
                let mut best = neg_inf;
                let mut dir = 0u8;
                if j > 0 {
                    let pcol = (j as isize - 1) - prev_center + band as isize;
                    if pcol >= 0 && (pcol as usize) < width && prev[pcol as usize] > neg_inf / 2 {
                        let sc = prev[pcol as usize] + if db == r_sub[j - 1] { 2 } else { -3 };
                        if sc > best {
                            best = sc;
                            dir = 0;
                        }
                    }
                }
                let ucol = (j as isize) - prev_center + band as isize;
                if ucol >= 0 && (ucol as usize) < width && prev[ucol as usize] > neg_inf / 2 {
                    let sc = prev[ucol as usize] - 4;
                    if sc > best {
                        best = sc;
                        dir = 1;
                    }
                }
                if j > j_min && curr[col - 1] > neg_inf / 2 {
                    let sc = curr[col - 1] - 4;
                    if sc > best {
                        best = sc;
                        dir = 2;
                    }
                }
                curr[col] = best;
                trace[row_off + col] = dir;
            }
            std::mem::swap(&mut prev, &mut curr);
            prev_center = center;
        }

        // Backtrack to emit votes: 0 = aligned base, 1 = deletion of draft base, 2 = insertion after previous draft base.
        let mut ops: Vec<(u8, usize, usize)> = Vec::with_capacity(n + m);
        let mut i = n;
        let mut j = m;
        while i > 0 || j > 0 {
            let center = if i == 0 {
                0isize
            } else {
                ((i as f64) * ratio).round() as isize
            };
            let col = j as isize - center + band as isize;
            let dir = if col >= 0 && (col as usize) < width {
                trace[i * width + col as usize]
            } else if i > 0 && j > 0 {
                0
            } else if i > 0 {
                1
            } else {
                2
            };
            match dir {
                0 if i > 0 && j > 0 => {
                    ops.push((0, i - 1, j - 1));
                    i -= 1;
                    j -= 1;
                }
                1 if i > 0 => {
                    ops.push((1, i - 1, j));
                    i -= 1;
                }
                _ if j > 0 => {
                    ops.push((2, i, j - 1));
                    j -= 1;
                }
                _ => break,
            }
        }
        ops.reverse();

        let dlen = self.len as isize;
        let mut idx = 0;
        while idx < ops.len() {
            let (op, di, rj) = ops[idx];
            match op {
                0 => {
                    let code = base_to_2bit(r_sub[rj]);
                    if code < 4 {
                        let p = self.wrap_pos(
                            (((d_start_signed + di as isize) % dlen) + dlen) as usize % self.len,
                        );
                        self.counts[p][code as usize] += 1;
                    }
                    idx += 1;
                }
                1 => {
                    let p = self.wrap_pos(
                        (((d_start_signed + di as isize) % dlen) + dlen) as usize % self.len,
                    );
                    self.counts[p][4] += 1;
                    idx += 1;
                }
                _ => {
                    // Collect contiguous insertion run after draft base `di - 1`.
                    let anchor_signed = d_start_signed + (di as isize) - 1;
                    let mut ins = Vec::new();
                    while idx < ops.len() && ops[idx].0 == 2 {
                        ins.push(r_sub[ops[idx].2]);
                        idx += 1;
                    }
                    if ins.len() <= 20 && (self.circular || anchor_signed >= 0) {
                        let p = self.wrap_pos(
                            (((anchor_signed % dlen) + dlen) as usize) % self.len,
                        );
                        self.insertions.push((p as u32, ins));
                    }
                }
            }
        }
    }
}
