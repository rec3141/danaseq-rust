//! Anchor-guided piecewise banded Gotoh affine-gap alignment and Z-drop terminal extension.

use crate::chain::Chain;
use crate::index::MinimizerIndex;
use crate::seq::{get_4bit_code, unpack_4bit_codes, NT4_TABLE};

pub const CIGAR_M: u8 = 0;
pub const CIGAR_I: u8 = 1;
pub const CIGAR_D: u8 = 2;
pub const CIGAR_S: u8 = 4;
pub const CIGAR_H: u8 = 5;

const NEG_INF: i32 = i32::MIN / 4;
pub const MAX_GAP_ALIGN_LEN: usize = 1500;

/// Affine-gap alignment scoring parameters.
#[derive(Clone, Copy, Debug)]
pub struct AlignParams {
    pub match_sc: i32,
    pub mismatch_pen: i32,
    pub gap_open: i32,
    pub gap_ext: i32,
    pub zdrop: i32,
    pub max_band: usize,
    pub max_ext_len: usize,
}

/// Reusable DP scratch buffers per worker thread to avoid per-gap heap allocations.
#[derive(Default)]
pub struct AlignScratch {
    pub q_codes: Vec<u8>,
    pub r_buf: Vec<u8>,
    pub q_ext: Vec<u8>,
    pub r_ext: Vec<u8>,
    pub gap_ops: Vec<u32>,
    pub rev_ops: Vec<u32>,
    pub h_prev: Vec<i32>,
    pub f_prev: Vec<i32>,
    pub h_cur: Vec<i32>,
    pub e_cur: Vec<i32>,
    pub f_cur: Vec<i32>,
    pub row_lo: Vec<usize>,
    pub tb: Vec<u8>,
}

/// Complete base-level alignment result derived from a chain.
#[derive(Clone, Debug)]
pub struct Alignment {
    pub ref_id: u32,
    pub strand: u8,
    /// Forward-strand 0-based half-open query span `[qs, qe)`.
    pub qs: u32,
    pub qe: u32,
    /// Orientation-specific 0-based half-open query span `[qs_oriented, qe_oriented)`.
    pub qs_oriented: u32,
    pub qe_oriented: u32,
    /// 0-based half-open reference span `[rs, re)`.
    pub rs: u32,
    pub re: u32,
    pub chain_score: i32,
    pub sub_score: i32,
    pub aln_score: i32,
    pub max_dp_score: i32,
    pub n_anchors: u32,
    pub mapq: u8,
    pub mlen: u32,
    pub blen: u32,
    pub nm: u32,
    pub nn: u32,
    pub rl: u32,
    pub de: f32,
    pub dv: f32,
    pub is_primary: bool,
    pub is_supplementary: bool,
    /// Packed CIGAR operations `(len << 4) | op` covering `[rs, re)` vs `[qs_oriented, qe_oriented)` (no terminal clips).
    pub cigar: Vec<u32>,
}

/// Splits a chain into sub-chains at any inter-anchor gap exceeding `MAX_GAP_ALIGN_LEN`
/// or `params.max_band`, preventing fabricated unaligned bridge CIGARs and turning
/// large structural/divergent breaks into proper supplementary alignments.
pub fn split_chain_on_large_gaps(
    chain: Chain,
    index: &MinimizerIndex,
    qlen: u32,
    params: &AlignParams,
    min_cnt: usize,
) -> Vec<Chain> {
    if chain.anchors.len() <= 1 {
        return vec![chain];
    }
    let k = index.k as u32;
    let rlen = index.refs[chain.ref_id as usize].len;

    let mut split_points: Vec<usize> = Vec::new();
    let (a0_r_end, a0_q_end) = chain.anchors[0];
    let a0_rs = (a0_r_end + 1).saturating_sub(k);
    let a0_qs = (a0_q_end + 1).saturating_sub(k);
    let a0_re = (a0_r_end + 1).min(rlen);
    let a0_qe = (a0_q_end + 1).min(qlen);
    let a0_len = (a0_re - a0_rs).min(a0_qe - a0_qs);
    let mut cur_r = a0_rs + a0_len;
    let mut cur_q = a0_qs + a0_len;

    for (idx, &(next_r_end, next_q_end)) in chain.anchors.iter().enumerate().skip(1) {
        let next_rs = (next_r_end + 1).saturating_sub(k);
        let next_qs = (next_q_end + 1).saturating_sub(k);
        let next_re = (next_r_end + 1).min(rlen);
        let next_qe = (next_q_end + 1).min(qlen);
        let next_len = (next_re - next_rs).min(next_qe - next_qs);
        let next_re = next_rs + next_len;
        let next_qe = next_qs + next_len;

        if next_re <= cur_r && next_qe <= cur_q {
            continue;
        }
        let mut trim = 0u32;
        if next_rs < cur_r {
            trim = trim.max(cur_r - next_rs);
        }
        if next_qs < cur_q {
            trim = trim.max(cur_q - next_qs);
        }
        if trim >= next_len {
            continue;
        }
        let adj_rs = next_rs + trim;
        let adj_qs = next_qs + trim;
        let adj_len = next_len - trim;
        let gap_r = (adj_rs - cur_r) as usize;
        let gap_q = (adj_qs - cur_q) as usize;

        if gap_r.max(gap_q) > MAX_GAP_ALIGN_LEN || gap_r.abs_diff(gap_q) > params.max_band {
            split_points.push(idx);
        }

        cur_r = adj_rs + adj_len;
        cur_q = adj_qs + adj_len;
    }

    if split_points.is_empty() {
        return vec![chain];
    }

    let total_seed_mlen = chain.seed_mlen.max(1) as i64;
    let mut seg_bounds: Vec<(usize, usize)> = Vec::with_capacity(split_points.len() + 1);
    let mut seg_start = 0usize;
    for sp in split_points {
        seg_bounds.push((seg_start, sp));
        seg_start = sp;
    }
    seg_bounds.push((seg_start, chain.anchors.len()));

    let mut sub_chains: Vec<Chain> = Vec::with_capacity(seg_bounds.len());
    for (lo, hi) in seg_bounds {
        let slice = &chain.anchors[lo..hi];
        if slice.is_empty() {
            continue;
        }
        let first = slice[0];
        let last = *slice.last().unwrap();
        let rs = (first.0 + 1).saturating_sub(k);
        let re = (last.0 + 1).min(rlen);
        let qs_oriented = (first.1 + 1).saturating_sub(k);
        let qe_oriented = (last.1 + 1).min(qlen);
        let (qs, qe) = if chain.strand == 0 {
            (qs_oriented, qe_oriented)
        } else {
            (
                qlen.saturating_sub(qe_oriented),
                qlen.saturating_sub(qs_oriented),
            )
        };

        let mut seed_mlen: u32 = k;
        let mut prev_r = first.0;
        let mut prev_q = first.1;
        for &(r_pos, q_pos) in &slice[1..] {
            let dr = r_pos.saturating_sub(prev_r);
            let dq = q_pos.saturating_sub(prev_q);
            seed_mlen += dr.min(dq).min(k);
            prev_r = r_pos;
            prev_q = q_pos;
        }
        let seed_blen = re.saturating_sub(rs).max(qe.saturating_sub(qs)).max(seed_mlen);
        let score = (((chain.score as i64) * (seed_mlen as i64)) / total_seed_mlen).max(1) as i32;

        sub_chains.push(Chain {
            ref_id: chain.ref_id,
            strand: chain.strand,
            qs,
            qe,
            qs_oriented,
            qe_oriented,
            rs,
            re,
            score,
            sub_score: chain.sub_score,
            n_sub: chain.n_sub,
            n_anchors: slice.len() as u32,
            seed_mlen,
            seed_blen,
            mapq: chain.mapq,
            dv: chain.dv,
            is_primary: chain.is_primary,
            is_supplementary: chain.is_supplementary,
            anchors: slice.to_vec(),
        });
    }

    let min_keep = min_cnt.max(1);
    let has_valid = sub_chains.iter().any(|c| c.anchors.len() >= min_keep);
    if has_valid {
        sub_chains.retain(|c| c.anchors.len() >= min_keep);
    } else if let Some(best_idx) = sub_chains
        .iter()
        .enumerate()
        .max_by_key(|(_, c)| (c.seed_mlen, c.anchors.len()))
        .map(|(i, _)| i)
    {
        let best = sub_chains.swap_remove(best_idx);
        sub_chains.clear();
        sub_chains.push(best);
    }

    sub_chains.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| b.seed_mlen.cmp(&a.seed_mlen))
            .then_with(|| a.rs.cmp(&b.rs))
    });

    if chain.is_primary && !chain.is_supplementary {
        for (i, c) in sub_chains.iter_mut().enumerate() {
            c.is_primary = true;
            c.is_supplementary = i > 0;
        }
    }

    sub_chains
}

/// Appends `(len, op)` to a packed CIGAR vector, merging consecutive identical ops.
#[inline]
pub fn push_cigar(ops: &mut Vec<u32>, op: u8, len: u32) {
    if len == 0 {
        return;
    }
    if let Some(last) = ops.last_mut() {
        if (*last & 0xf) as u8 == op {
            let new_len = (*last >> 4) + len;
            *last = (new_len << 4) | (op as u32);
            return;
        }
    }
    ops.push((len << 4) | (op as u32));
}

/// Formats packed CIGAR operations into standard SAM/PAF CIGAR ASCII text.
pub fn format_cigar(ops: &[u32], out: &mut String) {
    const OP_CHARS: [char; 8] = ['M', 'I', 'D', 'N', 'S', 'H', 'P', '='];
    for &word in ops {
        let len = word >> 4;
        let op = (word & 0xf) as usize;
        use std::fmt::Write;
        let _ = write!(out, "{}{}", len, OP_CHARS[op.min(7)]);
    }
}

/// Converts a DNA ASCII slice to `0..=4` base codes in the requested orientation.
pub fn encode_query_oriented(seq: &[u8], strand: u8, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    if strand == 0 {
        for &b in seq {
            out.push(NT4_TABLE[b as usize]);
        }
    } else {
        for &b in seq.iter().rev() {
            let c = NT4_TABLE[b as usize];
            out.push(if c < 4 { 3 ^ c } else { 4 });
        }
    }
}

/// Performs lightweight Z-drop terminal coordinate extension on a chain for fast PAF mode.
pub fn refine_chain_ends(
    index: &MinimizerIndex,
    q_seq: &[u8],
    chain: &Chain,
    params: &AlignParams,
    scratch: &mut AlignScratch,
) -> Alignment {
    let qlen = q_seq.len() as u32;
    let rinfo = &index.refs[chain.ref_id as usize];
    let rlen = rinfo.len;

    let mut rs = chain.rs;
    let mut re = chain.re;
    let mut qs_o = chain.qs_oriented;
    let mut qe_o = chain.qe_oriented;

    let ext_cap = params.max_ext_len.min(256);
    let band = params.max_band.min(24);

    // Left terminal extension.
    let left_q_avail = (qs_o as usize).min(ext_cap);
    let left_r_avail = (rs as usize).min(left_q_avail + band + 8).min(ext_cap);
    if left_r_avail > 0 && left_q_avail > 0 {
        scratch.r_ext.clear();
        for d in 0..left_r_avail {
            let rp = rs as u64 - 1 - d as u64;
            scratch
                .r_ext
                .push(get_4bit_code(&index.ref_4bit, rinfo.offset + rp));
        }
        scratch.q_ext.clear();
        for d in 0..left_q_avail {
            let qp = qs_o as usize - 1 - d;
            scratch.q_ext.push(query_oriented_code(q_seq, chain.strand, qp));
        }
        let eff_band = band.min(left_q_avail.max(left_r_avail) + 4);
        let (ext_r, ext_q, _) = banded_gotoh_extend_coords(params, eff_band, scratch);
        rs -= ext_r as u32;
        qs_o -= ext_q as u32;
    }

    // Right terminal extension.
    let right_q_avail = ((qlen - qe_o) as usize).min(ext_cap);
    let right_r_avail = ((rlen - re) as usize)
        .min(right_q_avail + band + 8)
        .min(ext_cap);
    if right_r_avail > 0 && right_q_avail > 0 {
        scratch.r_ext.clear();
        for d in 0..right_r_avail {
            let rp = re as u64 + d as u64;
            scratch
                .r_ext
                .push(get_4bit_code(&index.ref_4bit, rinfo.offset + rp));
        }
        scratch.q_ext.clear();
        for d in 0..right_q_avail {
            let qp = qe_o as usize + d;
            scratch.q_ext.push(query_oriented_code(q_seq, chain.strand, qp));
        }
        let eff_band = band.min(right_q_avail.max(right_r_avail) + 4);
        let (ext_r, ext_q, _) = banded_gotoh_extend_coords(params, eff_band, scratch);
        re += ext_r as u32;
        qe_o += ext_q as u32;
    }

    let (qs, qe) = if chain.strand == 0 {
        (qs_o, qe_o)
    } else {
        (qlen.saturating_sub(qe_o), qlen.saturating_sub(qs_o))
    };

    let added_span = (chain.rs - rs).max(chain.qs_oriented - qs_o)
        + (re - chain.re).max(qe_o - chain.qe_oriented);
    let blen = re.saturating_sub(rs).max(qe.saturating_sub(qs)).max(1);
    let est_ext_match = ((added_span as f32) * (1.0 - chain.dv).clamp(0.5, 1.0)) as u32;
    let mlen = (chain.seed_mlen + est_ext_match).min(blen);

    Alignment {
        ref_id: chain.ref_id,
        strand: chain.strand,
        qs,
        qe,
        qs_oriented: qs_o,
        qe_oriented: qe_o,
        rs,
        re,
        chain_score: chain.score,
        sub_score: chain.sub_score,
        aln_score: chain.score,
        max_dp_score: chain.score,
        n_anchors: chain.n_anchors,
        mapq: chain.mapq,
        mlen,
        blen,
        nm: blen.saturating_sub(mlen),
        nn: 0,
        rl: 0,
        de: chain.dv,
        dv: chain.dv,
        is_primary: chain.is_primary,
        is_supplementary: chain.is_supplementary,
        cigar: Vec::new(),
    }
}

/// Builds a full base-level CIGAR alignment for a chain using anchor-guided piecewise
/// banded Gotoh DP and Z-drop terminal extension.
pub fn align_chain_cigar(
    index: &MinimizerIndex,
    q_seq: &[u8],
    chain: &Chain,
    params: &AlignParams,
    scratch: &mut AlignScratch,
) -> Alignment {
    let k = index.k as u32;
    let qlen = q_seq.len() as u32;
    let rinfo = &index.refs[chain.ref_id as usize];
    let rlen = rinfo.len;

    encode_query_oriented(q_seq, chain.strand, &mut scratch.q_codes);

    let mut cigar: Vec<u32> = Vec::with_capacity(64);

    // First anchor spans `[a0_rs .. a0_re)` and `[a0_qs .. a0_qe)`.
    let (a0_r_end, a0_q_end) = chain.anchors[0];
    let a0_rs = (a0_r_end + 1).saturating_sub(k);
    let a0_qs = (a0_q_end + 1).saturating_sub(k);
    let a0_re = (a0_r_end + 1).min(rlen);
    let a0_qe = (a0_q_end + 1).min(qlen);
    let a0_len = (a0_re - a0_rs).min(a0_qe - a0_qs);

    // 1. Left terminal Z-drop extension before the first anchor.
    let mut rs = a0_rs;
    let mut qs_o = a0_qs;
    let ext_band_max = params.max_band.min(32);
    let left_q_avail = (a0_qs as usize).min(params.max_ext_len);
    let left_r_avail = (a0_rs as usize)
        .min(left_q_avail + ext_band_max + 8)
        .min(params.max_ext_len);
    if left_r_avail > 0 && left_q_avail > 0 {
        scratch.r_ext.clear();
        for d in 0..left_r_avail {
            let rp = a0_rs as u64 - 1 - d as u64;
            scratch
                .r_ext
                .push(get_4bit_code(&index.ref_4bit, rinfo.offset + rp));
        }
        scratch.q_ext.clear();
        for d in 0..left_q_avail {
            scratch.q_ext.push(scratch.q_codes[a0_qs as usize - 1 - d]);
        }
        let eff_band = ext_band_max.min(left_q_avail.max(left_r_avail) + 4);
        let (ext_r, ext_q, _) = banded_gotoh_extend(params, eff_band, scratch);
        // Tracing reversed slices from `(best_i, best_j)` back to `(0, 0)` yields forward order.
        for &op_word in &scratch.gap_ops {
            push_cigar(&mut cigar, (op_word & 0xf) as u8, op_word >> 4);
        }
        rs -= ext_r as u32;
        qs_o -= ext_q as u32;
    }

    // Emit the first anchor's exact match.
    push_cigar(&mut cigar, CIGAR_M, a0_len);
    let mut cur_r = a0_rs + a0_len;
    let mut cur_q = a0_qs + a0_len;

    // 2. Piecewise alignment between consecutive anchors.
    for &(next_r_end, next_q_end) in &chain.anchors[1..] {
        let next_rs = (next_r_end + 1).saturating_sub(k);
        let next_qs = (next_q_end + 1).saturating_sub(k);
        let next_re = (next_r_end + 1).min(rlen);
        let next_qe = (next_q_end + 1).min(qlen);
        let next_len = (next_re - next_rs).min(next_qe - next_qs);
        let next_re = next_rs + next_len;
        let next_qe = next_qs + next_len;

        if next_re <= cur_r && next_qe <= cur_q {
            continue;
        }

        // Handle overlapping anchor start coordinates.
        let mut trim = 0u32;
        if next_rs < cur_r {
            trim = trim.max(cur_r - next_rs);
        }
        if next_qs < cur_q {
            trim = trim.max(cur_q - next_qs);
        }
        if trim >= next_len {
            continue;
        }
        let adj_rs = next_rs + trim;
        let adj_qs = next_qs + trim;
        let adj_len = next_len - trim;

        let gap_r = adj_rs - cur_r;
        let gap_q = adj_qs - cur_q;

        if gap_r == 0 && gap_q == 0 {
            push_cigar(&mut cigar, CIGAR_M, adj_len);
        } else if gap_r == 0 {
            push_cigar(&mut cigar, CIGAR_I, gap_q);
            push_cigar(&mut cigar, CIGAR_M, adj_len);
        } else if gap_q == 0 {
            push_cigar(&mut cigar, CIGAR_D, gap_r);
            push_cigar(&mut cigar, CIGAR_M, adj_len);
        } else {
            unpack_4bit_codes(
                &index.ref_4bit,
                rinfo.offset + cur_r as u64,
                gap_r as usize,
                &mut scratch.r_buf,
            );
            let q_lo = cur_q as usize;
            let q_hi = adj_qs as usize;

            // Fast path: when `gap_r == gap_q` and substitution cost cannot exceed opening
            // a compensating insertion + deletion pair, ungapped `M` is provably optimal.
            if gap_r == gap_q && ungapped_is_optimal(&scratch.r_buf, &scratch.q_codes[q_lo..q_hi], params) {
                push_cigar(&mut cigar, CIGAR_M, gap_r + adj_len);
            } else {
                banded_gotoh_global_scratch(q_lo, q_hi, params, scratch);
                for &op_word in &scratch.gap_ops {
                    push_cigar(&mut cigar, (op_word & 0xf) as u8, op_word >> 4);
                }
                push_cigar(&mut cigar, CIGAR_M, adj_len);
            }
        }

        cur_r = adj_rs + adj_len;
        cur_q = adj_qs + adj_len;
    }

    // 3. Right terminal Z-drop extension after the last anchor.
    let mut re = cur_r;
    let mut qe_o = cur_q;
    let right_q_avail = ((qlen - cur_q) as usize).min(params.max_ext_len);
    let right_r_avail = ((rlen - cur_r) as usize)
        .min(right_q_avail + ext_band_max + 8)
        .min(params.max_ext_len);
    if right_r_avail > 0 && right_q_avail > 0 {
        unpack_4bit_codes(
            &index.ref_4bit,
            rinfo.offset + cur_r as u64,
            right_r_avail,
            &mut scratch.r_ext,
        );
        scratch.q_ext.clear();
        scratch
            .q_ext
            .extend_from_slice(&scratch.q_codes[cur_q as usize..cur_q as usize + right_q_avail]);
        let eff_band = ext_band_max.min(right_q_avail.max(right_r_avail) + 4);
        let (ext_r, ext_q, _) = banded_gotoh_extend(params, eff_band, scratch);
        for &op_word in scratch.gap_ops.iter().rev() {
            push_cigar(&mut cigar, (op_word & 0xf) as u8, op_word >> 4);
        }
        re += ext_r as u32;
        qe_o += ext_q as u32;
    }

    // 4. Walk final CIGAR to compute exact `mlen`, `blen`, `nm`, `nn`, `de`, `aln_score`, and `max_dp_score`.
    let mut ri = rs as usize;
    let mut qi = qs_o as usize;
    let mut mlen = 0u32;
    let mut mismatches = 0u32;
    let mut blen = 0u32;
    let mut nm = 0u32;
    let mut nn = 0u32;
    let mut gap_events = 0u32;
    let mut aln_score = 0i32;
    let mut cur_seg_score = 0i32;
    let mut max_dp_score = 0i32;

    for &word in &cigar {
        let len = (word >> 4) as usize;
        let op = (word & 0xf) as u8;
        match op {
            CIGAR_M => {
                for _ in 0..len {
                    let rc = get_4bit_code(&index.ref_4bit, rinfo.offset + ri as u64);
                    let qc = scratch.q_codes[qi];
                    let delta = if rc < 4 && rc == qc {
                        mlen += 1;
                        params.match_sc
                    } else {
                        mismatches += 1;
                        nm += 1;
                        if rc >= 4 || qc >= 4 {
                            nn += 1;
                            -1
                        } else {
                            -params.mismatch_pen
                        }
                    };
                    aln_score += delta;
                    cur_seg_score = (cur_seg_score + delta).max(0);
                    if cur_seg_score > max_dp_score {
                        max_dp_score = cur_seg_score;
                    }
                    ri += 1;
                    qi += 1;
                }
                blen += len as u32;
            }
            CIGAR_I => {
                qi += len;
                nm += len as u32;
                blen += len as u32;
                gap_events += 1;
                let pen = params.gap_open + (len as i32) * params.gap_ext;
                aln_score -= pen;
                cur_seg_score = (cur_seg_score - pen).max(0);
            }
            CIGAR_D => {
                ri += len;
                nm += len as u32;
                blen += len as u32;
                gap_events += 1;
                let pen = params.gap_open + (len as i32) * params.gap_ext;
                aln_score -= pen;
                cur_seg_score = (cur_seg_score - pen).max(0);
            }
            _ => {}
        }
    }
    max_dp_score = max_dp_score.max(aln_score);

    debug_assert_eq!(ri, re as usize);
    debug_assert_eq!(qi, qe_o as usize);

    let de_denom = (mlen + mismatches + gap_events).max(1) as f32;
    let de = ((mismatches + gap_events) as f32) / de_denom;

    let (qs, qe) = if chain.strand == 0 {
        (qs_o, qe_o)
    } else {
        (qlen.saturating_sub(qe_o), qlen.saturating_sub(qs_o))
    };

    Alignment {
        ref_id: chain.ref_id,
        strand: chain.strand,
        qs,
        qe,
        qs_oriented: qs_o,
        qe_oriented: qe_o,
        rs,
        re,
        chain_score: chain.score,
        sub_score: chain.sub_score,
        aln_score,
        max_dp_score,
        n_anchors: chain.n_anchors,
        mapq: chain.mapq,
        mlen,
        blen: blen.max(1),
        nm,
        nn,
        rl: 0,
        de,
        dv: chain.dv,
        is_primary: chain.is_primary,
        is_supplementary: chain.is_supplementary,
        cigar,
    }
}

#[inline]
fn ungapped_is_optimal(r: &[u8], q: &[u8], params: &AlignParams) -> bool {
    let min_pair_gap_cost = 2 * (params.gap_open + params.gap_ext);
    let step_loss = params.match_sc + params.mismatch_pen;
    let mut loss = 0i32;
    for (&rc, &qc) in r.iter().zip(q.iter()) {
        if rc >= 4 || rc != qc {
            loss += step_loss;
            if loss > min_pair_gap_cost {
                return false;
            }
        }
    }
    true
}

#[inline(always)]
fn query_oriented_code(seq: &[u8], strand: u8, pos: usize) -> u8 {
    if strand == 0 {
        NT4_TABLE[seq[pos] as usize]
    } else {
        let c = NT4_TABLE[seq[seq.len() - 1 - pos] as usize];
        if c < 4 {
            3 ^ c
        } else {
            4
        }
    }
}

/// Standalone banded Gotoh affine-gap global alignment between `r` and `q`.
pub fn banded_gotoh_global(r: &[u8], q: &[u8], params: &AlignParams, out: &mut Vec<u32>) {
    let mut scratch = AlignScratch::default();
    scratch.r_buf.extend_from_slice(r);
    scratch.q_codes.extend_from_slice(q);
    banded_gotoh_global_scratch(0, q.len(), params, &mut scratch);
    for &op_word in &scratch.gap_ops {
        push_cigar(out, (op_word & 0xf) as u8, op_word >> 4);
    }
}

/// Banded Gotoh affine-gap global alignment using reusable `scratch` buffers.
/// Aligns `scratch.r_buf` (len `m`) against `scratch.q_codes[q_lo..q_hi]` (len `n`)
/// and stores packed forward CIGAR ops in `scratch.gap_ops`.
fn banded_gotoh_global_scratch(
    q_lo: usize,
    q_hi: usize,
    params: &AlignParams,
    scratch: &mut AlignScratch,
) {
    scratch.gap_ops.clear();
    let m = scratch.r_buf.len();
    let n = q_hi - q_lo;
    if m == 0 {
        push_cigar(&mut scratch.gap_ops, CIGAR_I, n as u32);
        return;
    }
    if n == 0 {
        push_cigar(&mut scratch.gap_ops, CIGAR_D, m as u32);
        return;
    }

    let diff = m.abs_diff(n);
    if m.max(n) > 1500 || diff > params.max_band {
        let common = m.min(n) as u32;
        push_cigar(&mut scratch.gap_ops, CIGAR_M, common);
        if m > n {
            push_cigar(&mut scratch.gap_ops, CIGAR_D, (m - n) as u32);
        } else if n > m {
            push_cigar(&mut scratch.gap_ops, CIGAR_I, (n - m) as u32);
        }
        return;
    }

    let margin = (m.max(n) / 10).clamp(6, 20);
    let band = (diff + margin).min(m.max(n)).min(params.max_band).max(diff + 4);
    let width = 2 * band + 1;
    let a = params.match_sc;
    let b = params.mismatch_pen;
    let qo = params.gap_open;
    let ge = params.gap_ext;

    ensure_neg_inf(&mut scratch.h_prev, n + 1);
    ensure_neg_inf(&mut scratch.f_prev, n + 1);
    ensure_neg_inf(&mut scratch.h_cur, n + 1);
    ensure_neg_inf(&mut scratch.e_cur, n + 1);
    ensure_neg_inf(&mut scratch.f_cur, n + 1);

    if scratch.row_lo.len() < m + 1 {
        scratch.row_lo.resize(m + 1, 0);
    }
    let tb_need = (m + 1) * width;
    if scratch.tb.len() < tb_need {
        scratch.tb.resize(tb_need, 0);
    }

    let r = &scratch.r_buf;
    let q = &scratch.q_codes[q_lo..q_hi];
    let h_prev = &mut scratch.h_prev;
    let f_prev = &mut scratch.f_prev;
    let h_cur = &mut scratch.h_cur;
    let e_cur = &mut scratch.e_cur;
    let f_cur = &mut scratch.f_cur;
    let row_lo = &mut scratch.row_lo;
    let tb = &mut scratch.tb;

    let j0_hi = band.min(n);
    row_lo[0] = 0;
    h_prev[0] = 0;
    f_prev[0] = NEG_INF;
    for j in 1..=j0_hi {
        let sc = -(qo + (j as i32) * ge);
        h_prev[j] = sc;
        f_prev[j] = NEG_INF;
        tb[j] = 1 | if j > 1 { 4 } else { 0 };
    }
    let mut pj_lo = 0usize;
    let mut pj_hi = j0_hi;

    for i in 1..=m {
        let center = (i * n) / m;
        let j_lo = center.saturating_sub(band);
        let j_hi = (center + band).min(n);
        row_lo[i] = j_lo;
        let row_off = i * width;
        let rc = r[i - 1];

        for j in j_lo..=j_hi {
            if j == 0 {
                let sc = -(qo + (i as i32) * ge);
                f_cur[0] = sc;
                h_cur[0] = sc;
                e_cur[0] = NEG_INF;
                tb[row_off] = 2 | if i > 1 { 8 } else { 0 };
                continue;
            }

            let (e_val, tb_e) = if j > j_lo {
                let open = h_cur[j - 1] - qo - ge;
                let ext = e_cur[j - 1] - ge;
                if ext >= open {
                    (ext, 4u8)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };

            let (f_val, tb_f) = if j >= pj_lo && j <= pj_hi {
                let open = h_prev[j] - qo - ge;
                let ext = f_prev[j] - ge;
                if ext >= open {
                    (ext, 8u8)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };

            let m_val = if j - 1 >= pj_lo && j - 1 <= pj_hi {
                let qc = q[j - 1];
                let sub = if rc < 4 && rc == qc {
                    a
                } else if rc >= 4 || qc >= 4 {
                    -1
                } else {
                    -b
                };
                h_prev[j - 1] + sub
            } else {
                NEG_INF
            };

            let mut h_val = m_val;
            let mut dir = 0u8;
            if e_val > h_val {
                h_val = e_val;
                dir = 1;
            }
            if f_val > h_val {
                h_val = f_val;
                dir = 2;
            }

            h_cur[j] = h_val;
            e_cur[j] = e_val;
            f_cur[j] = f_val;
            tb[row_off + (j - j_lo)] = dir | tb_e | tb_f;
        }

        for j in pj_lo..=pj_hi {
            h_prev[j] = NEG_INF;
            f_prev[j] = NEG_INF;
        }
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
        pj_lo = j_lo;
        pj_hi = j_hi;
    }

    for j in pj_lo..=pj_hi {
        h_prev[j] = NEG_INF;
        f_prev[j] = NEG_INF;
    }

    scratch.rev_ops.clear();
    let mut i = m;
    let mut j = n;
    let mut state = 0u8;
    while i > 0 || j > 0 {
        let j_lo = row_lo[i];
        let cell = tb[i * width + (j - j_lo)];
        match state {
            0 => {
                let dir = cell & 3;
                if dir == 0 {
                    push_cigar(&mut scratch.rev_ops, CIGAR_M, 1);
                    i -= 1;
                    j -= 1;
                } else if dir == 1 {
                    push_cigar(&mut scratch.rev_ops, CIGAR_I, 1);
                    state = if (cell & 4) != 0 { 1 } else { 0 };
                    j -= 1;
                } else {
                    push_cigar(&mut scratch.rev_ops, CIGAR_D, 1);
                    state = if (cell & 8) != 0 { 2 } else { 0 };
                    i -= 1;
                }
            }
            1 => {
                push_cigar(&mut scratch.rev_ops, CIGAR_I, 1);
                state = if (cell & 4) != 0 { 1 } else { 0 };
                j -= 1;
            }
            _ => {
                push_cigar(&mut scratch.rev_ops, CIGAR_D, 1);
                state = if (cell & 8) != 0 { 2 } else { 0 };
                i -= 1;
            }
        }
    }

    for &op_word in scratch.rev_ops.iter().rev() {
        push_cigar(&mut scratch.gap_ops, (op_word & 0xf) as u8, op_word >> 4);
    }
}

/// Banded Gotoh affine-gap Z-drop extension on `scratch.r_ext` vs `scratch.q_ext`,
/// placing traced-back CIGAR ops (ordered from `(best_i, best_j)` to `(0, 0)`) in `scratch.gap_ops`.
fn banded_gotoh_extend(
    params: &AlignParams,
    band: usize,
    scratch: &mut AlignScratch,
) -> (usize, usize, i32) {
    scratch.gap_ops.clear();
    let m = scratch.r_ext.len();
    let n = scratch.q_ext.len();
    if m == 0 || n == 0 {
        return (0, 0, 0);
    }

    let width = 2 * band + 1;
    let a = params.match_sc;
    let b = params.mismatch_pen;
    let qo = params.gap_open;
    let ge = params.gap_ext;
    let zdrop = params.zdrop;

    ensure_neg_inf(&mut scratch.h_prev, n + 1);
    ensure_neg_inf(&mut scratch.f_prev, n + 1);
    ensure_neg_inf(&mut scratch.h_cur, n + 1);
    ensure_neg_inf(&mut scratch.e_cur, n + 1);
    ensure_neg_inf(&mut scratch.f_cur, n + 1);
    if scratch.row_lo.len() < m + 1 {
        scratch.row_lo.resize(m + 1, 0);
    }
    let tb_need = (m + 1) * width;
    if scratch.tb.len() < tb_need {
        scratch.tb.resize(tb_need, 0);
    }

    let r = &scratch.r_ext;
    let q = &scratch.q_ext;
    let h_prev = &mut scratch.h_prev;
    let f_prev = &mut scratch.f_prev;
    let h_cur = &mut scratch.h_cur;
    let e_cur = &mut scratch.e_cur;
    let f_cur = &mut scratch.f_cur;
    let row_lo = &mut scratch.row_lo;
    let tb = &mut scratch.tb;

    let j0_hi = band.min(n);
    row_lo[0] = 0;
    h_prev[0] = 0;
    f_prev[0] = NEG_INF;
    for j in 1..=j0_hi {
        h_prev[j] = -(qo + (j as i32) * ge);
        f_prev[j] = NEG_INF;
        tb[j] = 1 | if j > 1 { 4 } else { 0 };
    }
    let mut pj_lo = 0usize;
    let mut pj_hi = j0_hi;

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=m {
        let j_lo = i.saturating_sub(band);
        let j_hi = (i + band).min(n);
        if j_lo > j_hi {
            break;
        }
        row_lo[i] = j_lo;
        let row_off = i * width;
        let rc = r[i - 1];
        let mut row_max = NEG_INF;
        let mut row_max_j = j_lo;

        for j in j_lo..=j_hi {
            if j == 0 {
                let sc = -(qo + (i as i32) * ge);
                f_cur[0] = sc;
                h_cur[0] = sc;
                e_cur[0] = NEG_INF;
                tb[row_off] = 2 | if i > 1 { 8 } else { 0 };
                if sc > row_max {
                    row_max = sc;
                    row_max_j = 0;
                }
                continue;
            }

            let (e_val, tb_e) = if j > j_lo {
                let open = h_cur[j - 1] - qo - ge;
                let ext = e_cur[j - 1] - ge;
                if ext >= open {
                    (ext, 4u8)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };

            let (f_val, tb_f) = if j >= pj_lo && j <= pj_hi {
                let open = h_prev[j] - qo - ge;
                let ext = f_prev[j] - ge;
                if ext >= open {
                    (ext, 8u8)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF, 0u8)
            };

            let m_val = if j - 1 >= pj_lo && j - 1 <= pj_hi {
                let qc = q[j - 1];
                let sub = if rc < 4 && rc == qc {
                    a
                } else if rc >= 4 || qc >= 4 {
                    -1
                } else {
                    -b
                };
                h_prev[j - 1] + sub
            } else {
                NEG_INF
            };

            let mut h_val = m_val;
            let mut dir = 0u8;
            if e_val > h_val {
                h_val = e_val;
                dir = 1;
            }
            if f_val > h_val {
                h_val = f_val;
                dir = 2;
            }

            h_cur[j] = h_val;
            e_cur[j] = e_val;
            f_cur[j] = f_val;
            tb[row_off + (j - j_lo)] = dir | tb_e | tb_f;

            if h_val > row_max {
                row_max = h_val;
                row_max_j = j;
            }
        }

        if row_max > best_score {
            best_score = row_max;
            best_i = i;
            best_j = row_max_j;
        } else if best_score - row_max > zdrop {
            for j in pj_lo..=pj_hi {
                h_prev[j] = NEG_INF;
                f_prev[j] = NEG_INF;
            }
            break;
        }

        for j in pj_lo..=pj_hi {
            h_prev[j] = NEG_INF;
            f_prev[j] = NEG_INF;
        }
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
        pj_lo = j_lo;
        pj_hi = j_hi;
    }

    for j in pj_lo..=pj_hi {
        h_prev[j] = NEG_INF;
        f_prev[j] = NEG_INF;
    }

    if best_score <= 0 {
        return (0, 0, 0);
    }

    let mut i = best_i;
    let mut j = best_j;
    let mut state = 0u8;
    while i > 0 || j > 0 {
        let j_lo = row_lo[i];
        let cell = tb[i * width + (j - j_lo)];
        match state {
            0 => {
                let dir = cell & 3;
                if dir == 0 {
                    push_cigar(&mut scratch.gap_ops, CIGAR_M, 1);
                    i -= 1;
                    j -= 1;
                } else if dir == 1 {
                    push_cigar(&mut scratch.gap_ops, CIGAR_I, 1);
                    state = if (cell & 4) != 0 { 1 } else { 0 };
                    j -= 1;
                } else {
                    push_cigar(&mut scratch.gap_ops, CIGAR_D, 1);
                    state = if (cell & 8) != 0 { 2 } else { 0 };
                    i -= 1;
                }
            }
            1 => {
                push_cigar(&mut scratch.gap_ops, CIGAR_I, 1);
                state = if (cell & 4) != 0 { 1 } else { 0 };
                j -= 1;
            }
            _ => {
                push_cigar(&mut scratch.gap_ops, CIGAR_D, 1);
                state = if (cell & 8) != 0 { 2 } else { 0 };
                i -= 1;
            }
        }
    }

    (best_i, best_j, best_score)
}

/// Score-only banded Gotoh Z-drop extension on `scratch.r_ext` vs `scratch.q_ext`.
fn banded_gotoh_extend_coords(
    params: &AlignParams,
    band: usize,
    scratch: &mut AlignScratch,
) -> (usize, usize, i32) {
    let m = scratch.r_ext.len();
    let n = scratch.q_ext.len();
    if m == 0 || n == 0 {
        return (0, 0, 0);
    }

    let a = params.match_sc;
    let b = params.mismatch_pen;
    let qo = params.gap_open;
    let ge = params.gap_ext;
    let zdrop = params.zdrop;

    ensure_neg_inf(&mut scratch.h_prev, n + 1);
    ensure_neg_inf(&mut scratch.f_prev, n + 1);
    ensure_neg_inf(&mut scratch.h_cur, n + 1);
    ensure_neg_inf(&mut scratch.e_cur, n + 1);
    ensure_neg_inf(&mut scratch.f_cur, n + 1);

    let r = &scratch.r_ext;
    let q = &scratch.q_ext;
    let h_prev = &mut scratch.h_prev;
    let f_prev = &mut scratch.f_prev;
    let h_cur = &mut scratch.h_cur;
    let e_cur = &mut scratch.e_cur;
    let f_cur = &mut scratch.f_cur;

    let j0_hi = band.min(n);
    h_prev[0] = 0;
    f_prev[0] = NEG_INF;
    for j in 1..=j0_hi {
        h_prev[j] = -(qo + (j as i32) * ge);
        f_prev[j] = NEG_INF;
    }
    let mut pj_lo = 0usize;
    let mut pj_hi = j0_hi;

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=m {
        let j_lo = i.saturating_sub(band);
        let j_hi = (i + band).min(n);
        if j_lo > j_hi {
            break;
        }
        let rc = r[i - 1];
        let mut row_max = NEG_INF;
        let mut row_max_j = j_lo;

        for j in j_lo..=j_hi {
            if j == 0 {
                let sc = -(qo + (i as i32) * ge);
                f_cur[0] = sc;
                h_cur[0] = sc;
                e_cur[0] = NEG_INF;
                if sc > row_max {
                    row_max = sc;
                    row_max_j = 0;
                }
                continue;
            }
            let e_val = if j > j_lo {
                (h_cur[j - 1] - qo - ge).max(e_cur[j - 1] - ge)
            } else {
                NEG_INF
            };
            let f_val = if j >= pj_lo && j <= pj_hi {
                (h_prev[j] - qo - ge).max(f_prev[j] - ge)
            } else {
                NEG_INF
            };
            let m_val = if j - 1 >= pj_lo && j - 1 <= pj_hi {
                let qc = q[j - 1];
                let sub = if rc < 4 && rc == qc {
                    a
                } else if rc >= 4 || qc >= 4 {
                    -1
                } else {
                    -b
                };
                h_prev[j - 1] + sub
            } else {
                NEG_INF
            };

            let h_val = m_val.max(e_val).max(f_val);
            h_cur[j] = h_val;
            e_cur[j] = e_val;
            f_cur[j] = f_val;
            if h_val > row_max {
                row_max = h_val;
                row_max_j = j;
            }
        }

        if row_max > best_score {
            best_score = row_max;
            best_i = i;
            best_j = row_max_j;
        } else if best_score - row_max > zdrop {
            for j in pj_lo..=pj_hi {
                h_prev[j] = NEG_INF;
                f_prev[j] = NEG_INF;
            }
            break;
        }

        for j in pj_lo..=pj_hi {
            h_prev[j] = NEG_INF;
            f_prev[j] = NEG_INF;
        }
        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
        pj_lo = j_lo;
        pj_hi = j_hi;
    }

    for j in pj_lo..=pj_hi {
        h_prev[j] = NEG_INF;
        f_prev[j] = NEG_INF;
    }

    if best_score <= 0 {
        (0, 0, 0)
    } else {
        (best_i, best_j, best_score)
    }
}

#[inline]
fn ensure_neg_inf(v: &mut Vec<i32>, needed: usize) {
    if v.len() < needed {
        v.resize(needed, NEG_INF);
    }
}
