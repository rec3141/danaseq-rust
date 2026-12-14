//! Collinear seed chaining DP (Li 2018 minimap2), primary/secondary classification, and MAPQ.

use crate::index::{unpack_posting, MinimizerIndex};
use crate::minimizer::Minimizer;

/// A single seed anchor matching a query minimizer to a reference posting.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Anchor {
    /// Packed `(ref_id << 33) | (strand << 32) | r_pos` (end coordinate on reference).
    pub x: u64,
    /// Query k-mer end coordinate (on forward query when `strand == 0`, on revcomp(query) when `strand == 1`).
    pub y: u32,
}

impl Anchor {
    #[inline(always)]
    pub fn tag(&self) -> u32 {
        (self.x >> 32) as u32
    }

    #[inline(always)]
    pub fn ref_id(&self) -> u32 {
        (self.x >> 33) as u32
    }

    #[inline(always)]
    pub fn strand(&self) -> u8 {
        ((self.x >> 32) & 1) as u8
    }

    #[inline(always)]
    pub fn r_pos(&self) -> u32 {
        (self.x & 0xffff_ffff) as u32
    }
}

/// Parameters controlling collinear seed chaining and chain selection.
#[derive(Clone, Debug)]
pub struct ChainParams {
    pub k: usize,
    pub bw: u32,
    pub max_dist_x: u32,
    pub max_dist_y: u32,
    pub min_cnt: usize,
    pub min_score: i32,
    pub lookback_h: usize,
    pub max_iter: usize,
    pub max_skip: usize,
    pub mask_level: f64,
    pub pri_ratio: f64,
    pub best_n: usize,
    pub emit_secondary: bool,
    pub chn_pen_gap: f32,
    pub chn_pen_skip: f32,
}

/// A traced collinear seed chain on a single `(ref_id, strand)`.
#[derive(Clone, Debug)]
pub struct Chain {
    pub ref_id: u32,
    /// `0` = forward (`+`), `1` = reverse complement (`-`).
    pub strand: u8,
    /// Forward-strand 0-based half-open query span `[qs, qe)`.
    pub qs: u32,
    pub qe: u32,
    /// Orientation-specific 0-based half-open query span (forward when strand=0, revcomp when strand=1).
    pub qs_oriented: u32,
    pub qe_oriented: u32,
    /// 0-based half-open reference span `[rs, re)`.
    pub rs: u32,
    pub re: u32,
    pub score: i32,
    pub sub_score: i32,
    pub n_sub: u32,
    pub n_anchors: u32,
    /// Non-overlapping seed residue matches estimated from anchors.
    pub seed_mlen: u32,
    /// Chain span block length `max(re - rs, qe - qs)`.
    pub seed_blen: u32,
    pub mapq: u8,
    /// Approximate per-base divergence estimated from chain minimizers.
    pub dv: f32,
    pub is_primary: bool,
    pub is_supplementary: bool,
    /// Ordered `(r_pos, q_oriented_pos)` anchor k-mer end coordinates along the chain.
    pub anchors: Vec<(u32, u32)>,
}

/// Reusable scratch buffers to avoid per-read heap churn across batches.
#[derive(Default)]
pub struct ChainScratch {
    pub q_mins: Vec<Minimizer>,
    pub anchors: Vec<Anchor>,
    pub f: Vec<i32>,
    pub p: Vec<i32>,
    pub used: Vec<bool>,
    pub endpoints: Vec<(i32, usize)>,
}

/// Collects and sorts all `(ref_id, strand, r_pos, q_pos)` seed anchors for a query's minimizers.
pub fn collect_anchors(
    index: &MinimizerIndex,
    q_mins: &[Minimizer],
    qlen: u32,
    out: &mut Vec<Anchor>,
) {
    out.clear();
    let k = index.k as u32;
    for m in q_mins {
        let posts = index.lookup(m.hash);
        if posts.is_empty() {
            continue;
        }
        let q_fwd = m.pos;
        // On revcomp(query), a k-mer ending at `q_fwd` covers `[qlen - 1 - q_fwd ..= qlen + k - 2 - q_fwd]`.
        let q_rc = qlen + k - 2 - q_fwd;
        for &word in posts {
            let (ref_id, r_pos, r_strand) = unpack_posting(word);
            let same_strand = m.strand == r_strand;
            let (strand, q_coord) = if same_strand {
                (0u64, q_fwd)
            } else {
                (1u64, q_rc)
            };
            let x = ((ref_id as u64) << 33) | (strand << 32) | (r_pos as u64);
            out.push(Anchor { x, y: q_coord });
        }
    }
    out.sort_unstable_by_key(|a| (a.x, a.y));
    out.dedup();
}

/// Runs minimap2's exact banded collinear chaining DP, backtracks chains, classifies
/// primary/supplementary/secondary chains, and computes chaining MAPQ and `dv`.
pub fn chain_anchors(
    index: &MinimizerIndex,
    qlen: u32,
    params: &ChainParams,
    scratch: &mut ChainScratch,
) -> Vec<Chain> {
    let q_mins = &scratch.q_mins;
    let anchors = &scratch.anchors;
    let n = anchors.len();
    if n < params.min_cnt {
        return Vec::new();
    }

    let k = params.k as u32;
    let k_i32 = params.k as i32;
    let k_f32 = params.k as f32;
    let bw = params.bw;
    let max_dist_x = params.max_dist_x;
    let max_dist_y = params.max_dist_y;
    let lookback_h = params.lookback_h;
    let max_iter = params.max_iter;
    let max_skip = params.max_skip;
    let gap_scale = 0.01 * params.chn_pen_gap * k_f32;
    let skip_scale = 0.01 * params.chn_pen_skip;

    scratch.f.clear();
    scratch.f.resize(n, k_i32);
    scratch.p.clear();
    scratch.p.resize(n, -1);

    let f = &mut scratch.f;
    let p = &mut scratch.p;

    for i in 0..n {
        let tag_i = anchors[i].tag();
        let r_i = anchors[i].r_pos();
        let q_i = anchors[i].y;

        let mut max_f = k_i32;
        let mut max_j: i32 = -1;
        let mut n_valid = 0usize;
        let mut n_skip = 0usize;
        let mut n_iter = 0usize;

        let mut j = i;
        while j > 0 {
            j -= 1;
            let aj = anchors[j];
            if aj.tag() != tag_i {
                break;
            }
            let dr = r_i - aj.r_pos();
            if dr > max_dist_x {
                break;
            }
            n_iter += 1;
            if n_iter > max_iter {
                break;
            }
            if dr == 0 {
                continue;
            }
            let q_j = aj.y;
            if q_j >= q_i {
                continue;
            }
            let dq = q_i - q_j;
            if dq > max_dist_y {
                continue;
            }
            let dd = dr.abs_diff(dq);
            if dd > bw {
                continue;
            }

            n_valid += 1;
            let min_d = dr.min(dq);
            let alpha = min_d.min(k) as i32;
            let mut beta = if dd == 0 {
                0
            } else {
                (gap_scale * (dd as f32) + 0.5 * (dd as f32).log2()) as i32
            };
            if skip_scale > 0.0 && min_d > k {
                beta += (skip_scale * ((min_d - k) as f32)) as i32;
            }

            let sc = f[j] + alpha - beta;
            if sc > max_f {
                max_f = sc;
                max_j = j as i32;
                n_skip = 0;
            } else {
                n_skip += 1;
                if max_j >= 0 && n_skip >= max_skip {
                    break;
                }
            }
            if n_valid >= lookback_h {
                break;
            }
        }

        f[i] = max_f;
        p[i] = max_j;
    }

    // Collect candidate chain endpoints meeting `min_score` and sort descending by score.
    scratch.endpoints.clear();
    for (i, &sc) in f.iter().enumerate() {
        if sc >= params.min_score {
            scratch.endpoints.push((sc, i));
        }
    }
    if scratch.endpoints.is_empty() {
        return Vec::new();
    }
    scratch
        .endpoints
        .sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)));

    scratch.used.clear();
    scratch.used.resize(n, false);
    let used = &mut scratch.used;

    let mut raw_chains: Vec<Chain> = Vec::new();
    let mut trace: Vec<usize> = Vec::new();

    for &(_, end_idx) in &scratch.endpoints {
        if used[end_idx] {
            continue;
        }
        trace.clear();
        let mut cur = end_idx as i32;
        while cur >= 0 {
            let cu = cur as usize;
            if used[cu] {
                break;
            }
            used[cu] = true;
            trace.push(cu);
            cur = p[cu];
        }
        if trace.len() < params.min_cnt {
            continue;
        }
        let adj_score = if cur >= 0 {
            f[end_idx] - f[cur as usize]
        } else {
            f[end_idx]
        };
        if adj_score < params.min_score {
            continue;
        }

        trace.reverse();
        let first = anchors[trace[0]];
        let last = anchors[*trace.last().unwrap()];
        let ref_id = first.ref_id();
        let strand = first.strand();
        let rlen = index.refs[ref_id as usize].len;

        let rs = (first.r_pos() + 1).saturating_sub(k);
        let re = (last.r_pos() + 1).min(rlen);
        let qs_oriented = (first.y + 1).saturating_sub(k);
        let qe_oriented = (last.y + 1).min(qlen);
        let (qs, qe) = if strand == 0 {
            (qs_oriented, qe_oriented)
        } else {
            (qlen.saturating_sub(qe_oriented), qlen.saturating_sub(qs_oriented))
        };

        let mut chain_anchors = Vec::with_capacity(trace.len());
        let mut seed_mlen: u32 = k;
        let mut prev_r = first.r_pos();
        let mut prev_q = first.y;
        chain_anchors.push((prev_r, prev_q));
        for &idx in &trace[1..] {
            let a = anchors[idx];
            let r_pos = a.r_pos();
            let q_pos = a.y;
            let dr = r_pos.saturating_sub(prev_r);
            let dq = q_pos.saturating_sub(prev_q);
            seed_mlen += dr.min(dq).min(k);
            prev_r = r_pos;
            prev_q = q_pos;
            chain_anchors.push((r_pos, q_pos));
        }

        let r_span = re.saturating_sub(rs);
        let q_span = qe.saturating_sub(qs);
        let seed_blen = r_span.max(q_span).max(seed_mlen);
        let dv = estimate_chain_dv(q_mins, qs, qe, chain_anchors.len() as u32, params.k);

        raw_chains.push(Chain {
            ref_id,
            strand,
            qs,
            qe,
            qs_oriented,
            qe_oriented,
            rs,
            re,
            score: adj_score,
            sub_score: 0,
            n_sub: 0,
            n_anchors: chain_anchors.len() as u32,
            seed_mlen,
            seed_blen,
            mapq: 0,
            dv,
            is_primary: false,
            is_supplementary: false,
            anchors: chain_anchors,
        });
    }

    if raw_chains.is_empty() {
        return Vec::new();
    }

    // Sort chains descending by `(score, seed_mlen)` to classify primary/supplementary/secondary.
    raw_chains.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| b.seed_mlen.cmp(&a.seed_mlen))
            .then_with(|| a.ref_id.cmp(&b.ref_id))
            .then_with(|| a.rs.cmp(&b.rs))
    });

    let mut primary_indices: Vec<usize> = Vec::new();
    let mut kept_sec_counts: Vec<usize> = Vec::new();
    let mut parent_of: Vec<Option<usize>> = vec![None; raw_chains.len()];

    for i in 0..raw_chains.len() {
        let qs = raw_chains[i].qs;
        let qe = raw_chains[i].qe;
        let q_span = qe.saturating_sub(qs);
        let mut matched_parent: Option<usize> = None;

        for (p_slot, &p_idx) in primary_indices.iter().enumerate() {
            let p = &raw_chains[p_idx];
            let ovlp = qe.min(p.qe).saturating_sub(qs.max(p.qs));
            let min_len = q_span.min(p.qe.saturating_sub(p.qs));
            if min_len > 0 && (ovlp as f64) >= (min_len as f64) * params.mask_level {
                matched_parent = Some(p_slot);
                break;
            }
        }

        if let Some(p_slot) = matched_parent {
            let p_idx = primary_indices[p_slot];
            let sc = raw_chains[i].score;
            let p_score = raw_chains[p_idx].score;
            if sc > raw_chains[p_idx].sub_score {
                raw_chains[p_idx].sub_score = sc;
            }
            if (sc as f64) >= (p_score as f64) * 0.5 {
                raw_chains[p_idx].n_sub += 1;
            }
            parent_of[i] = Some(p_slot);
        } else {
            let is_supp = !primary_indices.is_empty();
            raw_chains[i].is_primary = true;
            raw_chains[i].is_supplementary = is_supp;
            primary_indices.push(i);
            kept_sec_counts.push(0);
        }
    }

    let primary_scores: Vec<i32> = primary_indices
        .iter()
        .map(|&idx| raw_chains[idx].score)
        .collect();

    // Compute chaining MAPQ on primaries and filter secondaries.
    let mut selected: Vec<Chain> = Vec::new();
    for (i, mut c) in raw_chains.into_iter().enumerate() {
        if c.is_primary {
            c.mapq = compute_chain_mapq(c.score, c.sub_score, c.n_anchors, c.n_sub);
            selected.push(c);
        } else if params.emit_secondary {
            if let Some(p_slot) = parent_of[i] {
                if kept_sec_counts[p_slot] < params.best_n {
                    let p_score = primary_scores[p_slot];
                    if (c.score as f64) >= (p_score as f64) * params.pri_ratio {
                        c.mapq = 0;
                        kept_sec_counts[p_slot] += 1;
                        selected.push(c);
                    }
                }
            }
        }
    }

    selected
}

/// Computes chaining MAPQ on a 0..=60 scale:
/// `60 * (1 - second_score / best_score) * min(1, n_anchors / 4)`
/// with a multi-copy repeat penalty when `n_sub > 1`.
pub fn compute_chain_mapq(best_score: i32, second_score: i32, n_anchors: u32, n_sub: u32) -> u8 {
    if best_score <= 0 {
        return 0;
    }
    let ratio = (second_score.max(0) as f64) / (best_score as f64);
    let anchor_factor = ((n_anchors as f64) / 4.0).min(1.0);
    let mut q = 60.0 * (1.0 - ratio).max(0.0) * anchor_factor;
    if second_score > 0 && n_sub > 1 {
        q -= 4.343 * (n_sub as f64).ln();
    }
    q.round().clamp(0.0, 60.0) as u8
}

/// Estimates per-base sequence divergence `dv` from the fraction of query minimizers
/// in `[qs, qe)` that participated in the collinear chain.
fn estimate_chain_dv(q_mins: &[Minimizer], qs: u32, qe: u32, n_anchors: u32, k: usize) -> f32 {
    if n_anchors == 0 || k == 0 {
        return 1.0;
    }
    let lo = q_mins.partition_point(|m| m.pos < qs);
    let hi = q_mins.partition_point(|m| m.pos < qe);
    let n_q_min = hi.saturating_sub(lo).max(n_anchors as usize) as f64;
    let frac = ((n_anchors as f64) / n_q_min).clamp(1e-6, 1.0);
    let dv = 1.0 - frac.powf(1.0 / (k as f64));
    (dv as f32).clamp(0.0, 1.0)
}
