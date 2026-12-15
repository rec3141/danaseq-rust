//! Seed chaining, fast-path ungapped extension, banded Gotoh affine-gap alignment,
//! paired-end mate rescue, and ambiguity resolution (`ambig=best|random|toss|all`).

use crate::minimizer::{extract_minimizers_ascii, unpack_loc, Minimizer, MinimizerIndex};
use crate::seq::{quality_trim_bounds, revcomp_into, FastqRecord, QTrimMode};

const MATCH_SCORE: i32 = 4;
const MISMATCH_PENALTY: i32 = 4;
const AMBIG_PENALTY: i32 = 1;
const GAP_OPEN: i32 = 18;
const GAP_EXT: i32 = 2;
const NEG_INF: i32 = -1_000_000;

/// Ambiguous-mapping policy matching BBMap `ambig=`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AmbigMode {
    Best,
    Random,
    Toss,
    All,
}

/// Alignment parameters.
#[derive(Clone, Debug)]
pub struct AlignConfig {
    pub minid: f64,
    pub maxindel: usize,
    pub qtrim_mode: QTrimMode,
    pub trimq: f64,
    pub untrim: bool,
    pub ambig: AmbigMode,
    pub max_insert: usize,
    pub min_insert: usize,
    pub max_chains: usize,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            minid: 0.76,
            maxindel: 200,
            qtrim_mode: QTrimMode::None,
            trimq: 10.0,
            untrim: false,
            ambig: AmbigMode::Best,
            max_insert: 1500,
            min_insert: 0,
            max_chains: 24,
        }
    }
}

/// CIGAR operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CigarOp {
    pub len: u32,
    pub op: u8, // b'M', b'I', b'D', b'S'
}

/// A single read alignment to a reference contig.
#[derive(Clone, Debug)]
pub struct Alignment {
    pub contig_id: u32,
    /// 0-based leftmost aligned reference position.
    pub pos: u32,
    /// 0-based exclusive rightmost aligned reference position.
    pub ref_end: u32,
    pub is_rev: bool,
    pub score: i32,
    pub nm: u32,
    pub matches: u32,
    pub aligned_cols: u32,
    pub identity: f64,
    pub mapq: u8,
    pub is_secondary: bool,
    pub cigar: Vec<CigarOp>,
    /// Trimmed slice bounds `(trim_left, trim_right)` in original forward read coordinates
    /// when `untrim == false`, or `(0, 0)` when untrimmed full read is emitted.
    pub emit_trim_left: usize,
    pub emit_trim_right: usize,
}

/// Reusable per-thread scratch buffers to eliminate per-read heap churn.
pub struct AlignScratch {
    mins: Vec<Minimizer>,
    hits: Vec<(u32, bool, i64, u32)>, // (contig_id, is_rev, diag, rpos)
    chains: Vec<SeedChain>,
    q_rc: Vec<u8>,
    ref_win: Vec<u8>,
    h_prev: Vec<i32>,
    h_cur: Vec<i32>,
    f_prev: Vec<i32>,
    f_cur: Vec<i32>,
    tb: Vec<u8>,
    raw_ops: Vec<u8>,
    rescue_seeds: Vec<(u32, u32)>, // (11-mer code, ref_offset)
}

impl AlignScratch {
    pub fn new() -> Self {
        Self {
            mins: Vec::with_capacity(128),
            hits: Vec::with_capacity(512),
            chains: Vec::with_capacity(64),
            q_rc: Vec::with_capacity(512),
            ref_win: Vec::with_capacity(1024),
            h_prev: Vec::with_capacity(512),
            h_cur: Vec::with_capacity(512),
            f_prev: Vec::with_capacity(512),
            f_cur: Vec::with_capacity(512),
            tb: Vec::with_capacity(64 * 1024),
            raw_ops: Vec::with_capacity(512),
            rescue_seeds: Vec::with_capacity(2048),
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct SeedChain {
    contig_id: u32,
    is_rev: bool,
    diag_min: i64,
    diag_max: i64,
    diag_median: i64,
    count: u32,
}

/// Formats CIGAR ops into a SAM CIGAR string.
pub fn format_cigar(ops: &[CigarOp]) -> String {
    let mut s = String::with_capacity(ops.len() * 4);
    for op in ops {
        if op.len > 0 {
            use std::fmt::Write;
            let _ = write!(&mut s, "{}{}", op.len, op.op as char);
        }
    }
    if s.is_empty() {
        "*".to_string()
    } else {
        s
    }
}

/// Applies untrim soft-clips to an alignment's CIGAR so the full original read is represented.
fn apply_untrim(aln: &mut Alignment, trim_left: usize, trim_right: usize) {
    let (left_clip, right_clip) = if aln.is_rev {
        (trim_right as u32, trim_left as u32)
    } else {
        (trim_left as u32, trim_right as u32)
    };
    if left_clip > 0 {
        if let Some(first) = aln.cigar.first_mut() {
            if first.op == b'S' {
                first.len += left_clip;
            } else {
                aln.cigar.insert(0, CigarOp { len: left_clip, op: b'S' });
            }
        }
    }
    if right_clip > 0 {
        if let Some(last) = aln.cigar.last_mut() {
            if last.op == b'S' {
                last.len += right_clip;
            } else {
                aln.cigar.push(CigarOp { len: right_clip, op: b'S' });
            }
        }
    }
    aln.emit_trim_left = 0;
    aln.emit_trim_right = 0;
}

/// Computes MAPQ from primary and runner-up alignment scores.
fn compute_mapq(best_score: i32, second_score: Option<i32>, rescued_by_mate: bool) -> u8 {
    match second_score {
        None => 60,
        Some(sec) => {
            let diff = best_score - sec;
            if diff <= 0 {
                if rescued_by_mate { 3 } else { 0 }
            } else {
                (((diff * 3) / 2 + 12).min(60)) as u8
            }
        }
    }
}

/// Deterministic uniform tie-breaker derived from the read name so `ambig=random`
/// spreads equal-scoring alignments across sites identically regardless of thread count.
fn deterministic_tie_pick(qname: &[u8], n_ties: usize) -> usize {
    if n_ties <= 1 {
        return 0;
    }
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in qname {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    // SplitMix64 finalizer
    h = h.wrapping_add(0x9e37_79b9_7f4a_7c15);
    h = (h ^ (h >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h = (h ^ (h >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    h ^= h >> 31;
    (h as usize) % n_ties
}

/// Aligns a single read against `index`, returning candidate alignments sorted by descending score.
pub fn align_single_candidates(
    rec: &FastqRecord,
    index: &MinimizerIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Vec<Alignment> {
    if index.contigs.is_empty() || rec.seq.is_empty() {
        return Vec::new();
    }

    let (t_start, t_end) = quality_trim_bounds(&rec.qual, cfg.qtrim_mode, cfg.trimq);
    let q_fwd = &rec.seq[t_start..t_end];
    let qlen = q_fwd.len();
    let trim_left = t_start;
    let trim_right = rec.seq.len() - t_end;

    if qlen < index.k.min(20) {
        return Vec::new();
    }

    // Extract canonical minimizers from trimmed forward read.
    extract_minimizers_ascii(q_fwd, index.k, index.w, &mut scratch.mins);
    if scratch.mins.is_empty() {
        return Vec::new();
    }

    // Collect seed hits across the index.
    scratch.hits.clear();
    let k = index.k as i64;
    let qlen_i = qlen as i64;
    for m in &scratch.mins {
        let locs = index.lookup(m.hash);
        if locs.is_empty() {
            continue;
        }
        let rpos = m.pos;
        for &loc in locs {
            let (cid, ref_pos, ref_strand) = unpack_loc(loc);
            let is_rev = m.strand != ref_strand;
            let diag = if !is_rev {
                ref_pos as i64 - rpos as i64
            } else {
                ref_pos as i64 - (qlen_i - rpos as i64 - k)
            };
            scratch.hits.push((cid, is_rev, diag, rpos));
        }
    }

    if scratch.hits.is_empty() {
        return Vec::new();
    }

    // Cluster hits by (contig_id, is_rev, diag) within maxindel.
    scratch
        .hits
        .sort_unstable_by_key(|&(cid, rev, diag, _)| (cid, rev, diag));

    scratch.chains.clear();
    let cluster_gap = (cfg.maxindel as i64).min(256).max(32);
    let mut i = 0;
    while i < scratch.hits.len() {
        let (cid, rev, first_diag, _) = scratch.hits[i];
        let mut j = i + 1;
        let mut last_diag = first_diag;
        while j < scratch.hits.len()
            && scratch.hits[j].0 == cid
            && scratch.hits[j].1 == rev
            && scratch.hits[j].2 - last_diag <= cluster_gap
        {
            last_diag = scratch.hits[j].2;
            j += 1;
        }
        let cnt = (j - i) as u32;
        let med_diag = scratch.hits[i + (j - i) / 2].2;
        scratch.chains.push(SeedChain {
            contig_id: cid,
            is_rev: rev,
            diag_min: first_diag,
            diag_max: last_diag,
            diag_median: med_diag,
            count: cnt,
        });
        i = j;
    }

    // Sort chains by descending seed hit count.
    scratch.chains.sort_unstable_by(|a, b| b.count.cmp(&a.count));

    let best_seed_cnt = scratch.chains[0].count;
    let max_chains = if best_seed_cnt == 1 {
        6
    } else {
        match cfg.ambig {
            AmbigMode::All | AmbigMode::Random | AmbigMode::Toss => cfg.max_chains.min(20),
            AmbigMode::Best => cfg.max_chains.min(10),
        }
    };
    let min_seed_keep = if best_seed_cnt >= 4 {
        (best_seed_cnt / 2).max(2)
    } else if best_seed_cnt >= 2 {
        2
    } else {
        1
    };
    let n_eval = scratch
        .chains
        .iter()
        .take(max_chains)
        .take_while(|c| c.count >= min_seed_keep)
        .count();

    let mut q_rc_ready = false;
    let mut alns: Vec<Alignment> = Vec::with_capacity(n_eval.min(8));

    for idx in 0..n_eval {
        let chain = scratch.chains[idx];
        if chain.is_rev && !q_rc_ready {
            revcomp_into(q_fwd, &mut scratch.q_rc);
            q_rc_ready = true;
        }
        let q = if chain.is_rev { &scratch.q_rc[..] } else { q_fwd };

        let diag_spread = (chain.diag_max - chain.diag_min).max(0) as usize;
        if let Some(mut aln) = align_at_location(
            q,
            chain.contig_id,
            chain.is_rev,
            chain.diag_median,
            diag_spread,
            index,
            cfg,
            &mut scratch.ref_win,
            &mut scratch.h_prev,
            &mut scratch.h_cur,
            &mut scratch.f_prev,
            &mut scratch.f_cur,
            &mut scratch.tb,
            &mut scratch.raw_ops,
        ) {
            if cfg.untrim {
                apply_untrim(&mut aln, trim_left, trim_right);
            } else {
                aln.emit_trim_left = trim_left;
                aln.emit_trim_right = trim_right;
            }
            // Deduplicate overlapping alignments on the same contig, strand, and near-identical pos.
            let dup = alns.iter().any(|prev| {
                prev.contig_id == aln.contig_id
                    && prev.is_rev == aln.is_rev
                    && prev.pos.abs_diff(aln.pos) <= 16
            });
            if !dup {
                alns.push(aln);
            }
        }
    }

    alns.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| a.nm.cmp(&b.nm))
            .then_with(|| a.contig_id.cmp(&b.contig_id))
            .then_with(|| a.pos.cmp(&b.pos))
    });
    alns
}

/// Aligns `q` against `index.contigs[contig_id]` around `est_pos`, trying fast-path ungapped
/// alignment first and falling back to banded Gotoh affine-gap alignment.
#[allow(clippy::too_many_arguments)]
fn align_at_location(
    q: &[u8],
    contig_id: u32,
    is_rev: bool,
    est_pos: i64,
    diag_spread: usize,
    index: &MinimizerIndex,
    cfg: &AlignConfig,
    ref_win: &mut Vec<u8>,
    h_prev: &mut Vec<i32>,
    h_cur: &mut Vec<i32>,
    f_prev: &mut Vec<i32>,
    f_cur: &mut Vec<i32>,
    tb: &mut Vec<u8>,
    raw_ops: &mut Vec<u8>,
) -> Option<Alignment> {
    let contig = &index.contigs[contig_id as usize];
    let clen = contig.seq.len;
    let qlen = q.len();
    if clen == 0 || qlen == 0 {
        return None;
    }

    // Fast path: ungapped extension when diagonal spread is small (no obvious indel).
    if diag_spread <= 2 {
        let q_start = (-est_pos).max(0) as usize;
        let r_start = est_pos.max(0) as usize;
        let r_end_i = (est_pos + qlen as i64).min(clen as i64);
        if r_end_i > r_start as i64 {
            let ov = (r_end_i as usize) - r_start;
            let min_ov = if q_start > 0 || (r_end_i as usize) == clen {
                (qlen / 3).max(25).min(qlen)
            } else {
                qlen
            };
            if ov >= min_ov {
                contig.seq.unpack_slice(r_start, r_start + ov, ref_win);
                let mut matches = 0u32;
                let mut acgt_mismatches = 0u32;
                let mut n_bases = 0u32;
                let half = ov / 2;
                let mut left_matches = 0u32;
                let mut right_matches = 0u32;
                for k in 0..ov {
                    let qb = q[q_start + k];
                    let rb = ref_win[k];
                    if qb == b'N' || rb == b'N' {
                        n_bases += 1;
                    } else if qb == rb {
                        matches += 1;
                        if k < half {
                            left_matches += 1;
                        } else {
                            right_matches += 1;
                        }
                    } else {
                        acgt_mismatches += 1;
                    }
                }
                let mismatches = acgt_mismatches + n_bases;
                let good_eff = matches as f64 + 0.25 * (n_bases as f64);
                let bad_eff = acgt_mismatches as f64 + 0.75 * (n_bases as f64);
                let id = good_eff / (good_eff + bad_eff).max(1.0);
                // Accept ungapped fast path when few mismatches and identity meets minid.
                let max_fast_mm = ((qlen as f64) * (1.0 - cfg.minid)).floor() as u32;
                if id >= cfg.minid && acgt_mismatches <= max_fast_mm.min(4) {
                    let mut cigar = Vec::with_capacity(3);
                    if q_start > 0 {
                        cigar.push(CigarOp {
                            len: q_start as u32,
                            op: b'S',
                        });
                    }
                    cigar.push(CigarOp {
                        len: ov as u32,
                        op: b'M',
                    });
                    let trail = qlen - q_start - ov;
                    if trail > 0 {
                        cigar.push(CigarOp {
                            len: trail as u32,
                            op: b'S',
                        });
                    }
                    let score = (matches as i32) * MATCH_SCORE
                        - (acgt_mismatches as i32) * MISMATCH_PENALTY
                        - (n_bases as i32) * AMBIG_PENALTY;
                    return Some(Alignment {
                        contig_id,
                        pos: r_start as u32,
                        ref_end: (r_start + ov) as u32,
                        is_rev,
                        score,
                        nm: mismatches,
                        matches,
                        aligned_cols: ov as u32,
                        identity: id,
                        mapq: 60,
                        is_secondary: false,
                        cigar,
                        emit_trim_left: 0,
                        emit_trim_right: 0,
                    });
                }
                // Reject spurious single-diagonal random hits before running Gotoh DP:
                // any genuine SNP or indel alignment matches >= 55% on at least one half or >= 45% overall.
                if diag_spread == 0 && ov >= 40 {
                    let left_len = half.max(1) as f64;
                    let right_len = (ov - half).max(1) as f64;
                    let l_frac = left_matches as f64 / left_len;
                    let r_frac = right_matches as f64 / right_len;
                    if id < 0.45 && l_frac < 0.55 && r_frac < 0.55 {
                        return None;
                    }
                }
            }
        }
    }

    // Banded Gotoh affine-gap local alignment.
    let band = (diag_spread + 18)
        .max(((qlen as f64 * (1.0 - cfg.minid)).ceil() as usize) + 12)
        .min(cfg.maxindel.max(16));
    let pad = band as i64;
    let win_start = (est_pos - pad).max(0) as usize;
    let win_end = (est_pos + qlen as i64 + pad).min(clen as i64).max(0) as usize;
    if win_end <= win_start {
        return None;
    }

    contig.seq.unpack_slice(win_start, win_end, ref_win);
    let rlen = ref_win.len();
    let center_offset = est_pos - win_start as i64;
    let bw = 2 * band + 1;

    h_prev.clear();
    h_prev.resize(bw, 0);
    h_cur.clear();
    h_cur.resize(bw, 0);
    f_prev.clear();
    f_prev.resize(bw, NEG_INF);
    f_cur.clear();
    f_cur.resize(bw, NEG_INF);
    tb.clear();
    tb.resize((qlen + 1) * bw, 0);

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        let qb = q[i - 1];
        let diag_j0 = i as i64 + center_offset - band as i64;
        let j_min_i = diag_j0.max(1);
        let j_max_i = (i as i64 + center_offset + band as i64).min(rlen as i64);
        let row_base = i * bw;

        // Clear current row arrays for out-of-range slots.
        h_cur.fill(0);
        f_cur.fill(NEG_INF);

        if j_min_i > j_max_i {
            std::mem::swap(h_prev, h_cur);
            std::mem::swap(f_prev, f_cur);
            continue;
        }
        let j_min = j_min_i as usize;
        let j_max = j_max_i as usize;

        let mut e_val = NEG_INF;

        for j in j_min..=j_max {
            let b_idx = (j as i64 - diag_j0) as usize;
            let rb = ref_win[j - 1];

            // Map (i-1, j-1) and (i-1, j) into previous row's band coordinates.
            // In row i-1, diag_j0_prev = diag_j0 - 1, so:
            //   (i-1, j-1) has band index b_idx
            //   (i-1, j)   has band index b_idx + 1
            let h_diag = h_prev[b_idx];
            let sub = h_diag
                + if qb == b'N' || rb == b'N' {
                    -AMBIG_PENALTY
                } else if qb == rb {
                    MATCH_SCORE
                } else {
                    -MISMATCH_PENALTY
                };

            // F(i, j): insertion in query (from i-1, j)
            let (f_val, f_ext) = if b_idx + 1 < bw {
                let f_open = h_prev[b_idx + 1] - (GAP_OPEN + GAP_EXT);
                let f_cont = f_prev[b_idx + 1] - GAP_EXT;
                if f_cont >= f_open {
                    (f_cont, true)
                } else {
                    (f_open, false)
                }
            } else {
                (NEG_INF, false)
            };
            f_cur[b_idx] = f_val;

            // E(i, j): deletion in query (from i, j-1)
            let (new_e, e_ext) = if j > j_min {
                let e_open = h_cur[b_idx - 1] - (GAP_OPEN + GAP_EXT);
                let e_cont = e_val - GAP_EXT;
                if e_cont >= e_open {
                    (e_cont, true)
                } else {
                    (e_open, false)
                }
            } else {
                (NEG_INF, false)
            };
            e_val = new_e;

            let mut h = 0i32;
            let mut h_src: u8 = 0; // 0=stop, 1=diag, 2=F(I), 3=E(D)
            if sub > h {
                h = sub;
                h_src = 1;
            }
            if f_val > h {
                h = f_val;
                h_src = 2;
            }
            if e_val > h {
                h = e_val;
                h_src = 3;
            }
            h_cur[b_idx] = h;

            let mut code = h_src;
            if f_ext {
                code |= 1 << 2;
            }
            if e_ext {
                code |= 1 << 3;
            }
            tb[row_base + b_idx] = code;

            if h > best_score {
                best_score = h;
                best_i = i;
                best_j = j;
            }
        }

        std::mem::swap(h_prev, h_cur);
        std::mem::swap(f_prev, f_cur);
    }

    if best_score <= 0 || best_i == 0 || best_j == 0 {
        return None;
    }

    // Traceback from (best_i, best_j) in state H (0=H, 1=F/I, 2=E/D).
    raw_ops.clear();
    let mut ci = best_i;
    let mut cj = best_j;
    let mut state: u8 = 0;
    let mut matches = 0u32;
    let mut acgt_mismatches = 0u32;
    let mut n_bases = 0u32;
    let mut ins_bases = 0u32;
    let mut del_bases = 0u32;

    while ci > 0 && cj > 0 {
        let diag_j0 = ci as i64 + center_offset - band as i64;
        let rel = cj as i64 - diag_j0;
        if rel < 0 || (rel as usize) >= bw {
            break;
        }
        let code = tb[ci * bw + rel as usize];
        match state {
            0 => {
                match code & 3 {
                    0 => break,
                    1 => {
                        let qb = q[ci - 1];
                        let rb = ref_win[cj - 1];
                        if qb == b'N' || rb == b'N' {
                            n_bases += 1;
                        } else if qb == rb {
                            matches += 1;
                        } else {
                            acgt_mismatches += 1;
                        }
                        raw_ops.push(b'M');
                        ci -= 1;
                        cj -= 1;
                    }
                    2 => {
                        state = 1;
                    }
                    3 => {
                        state = 2;
                    }
                    _ => break,
                }
            }
            1 => {
                // Insertion in query (consumes query base ci-1).
                raw_ops.push(b'I');
                ins_bases += 1;
                let ext = (code & (1 << 2)) != 0;
                ci -= 1;
                if !ext {
                    state = 0;
                }
            }
            2 => {
                // Deletion in query (consumes ref base cj-1).
                raw_ops.push(b'D');
                del_bases += 1;
                let ext = (code & (1 << 3)) != 0;
                cj -= 1;
                if !ext {
                    state = 0;
                }
            }
            _ => break,
        }
    }

    let aligned_q = (best_i - ci) as usize;
    let aligned_r = (best_j - cj) as usize;
    if aligned_q == 0 || aligned_r == 0 {
        return None;
    }

    let r_pos = win_start + cj;
    let r_end = win_start + best_j;
    let mismatches = acgt_mismatches + n_bases;
    let aligned_cols = matches + mismatches + ins_bases + del_bases;
    let nm = mismatches + ins_bases + del_bases;

    // Run-length encode CIGAR in forward order and compute BBMap-style skewed gap penalty:
    // each contiguous indel event of length L contributes ceil(sqrt(L)) bad columns instead of L.
    let mut cigar: Vec<CigarOp> = Vec::with_capacity(8);
    if ci > 0 {
        cigar.push(CigarOp {
            len: ci as u32,
            op: b'S',
        });
    }
    for &op in raw_ops.iter().rev() {
        if let Some(last) = cigar.last_mut() {
            if last.op == op {
                last.len += 1;
                continue;
            }
        }
        cigar.push(CigarOp { len: 1, op });
    }
    let trail = qlen - best_i;
    if trail > 0 {
        cigar.push(CigarOp {
            len: trail as u32,
            op: b'S',
        });
    }

    let mut gap_bad_skewed = 0.0_f64;
    for op in &cigar {
        if op.op == b'D' || op.op == b'I' {
            gap_bad_skewed += (op.len as f64).sqrt().ceil().min(op.len as f64);
        }
    }
    let good_eff = matches as f64 + 0.25 * (n_bases as f64);
    let bad_eff = acgt_mismatches as f64 + 0.75 * (n_bases as f64) + gap_bad_skewed;
    let local_id = good_eff / (good_eff + bad_eff).max(1.0);

    // Prevent short spurious local matches: a contig edge only excuses clipping on that same end.
    let touches_left = r_pos <= 4;
    let touches_right = r_end + 4 >= clen;
    let interior_clip_left = if touches_left { 0 } else { ci };
    let interior_clip_right = if touches_right { 0 } else { qlen - best_i };
    let max_interior_clip = ((qlen as f64) * 0.25).ceil() as usize;
    if interior_clip_left + interior_clip_right > max_interior_clip {
        return None;
    }

    let min_q_cov = if touches_left || touches_right {
        (qlen / 3).max(30).min(qlen)
    } else {
        ((qlen as f64) * 0.75).ceil() as usize
    };
    if aligned_q < min_q_cov {
        return None;
    }

    // Evaluate identity with skewed gap length and ensure non-overhang query coverage is adequate.
    let non_overhang_q = aligned_q + interior_clip_left + interior_clip_right;
    let eff_denom = (good_eff + bad_eff).max((non_overhang_q as f64) * 0.90);
    let eff_id = good_eff / eff_denom;
    if local_id < cfg.minid || eff_id < (cfg.minid - 0.03) {
        return None;
    }

    Some(Alignment {
        contig_id,
        pos: r_pos as u32,
        ref_end: r_end as u32,
        is_rev,
        score: best_score,
        nm,
        matches,
        aligned_cols,
        identity: local_id,
        mapq: 60,
        is_secondary: false,
        cigar,
        emit_trim_left: 0,
        emit_trim_right: 0,
    })
}

/// Attempts mate rescue by searching a localized reference window on `anchor.contig_id`
/// in the expected FR mate orientation using short 11-mer exact seeds.
fn rescue_mate(
    mate_rec: &FastqRecord,
    anchor: &Alignment,
    index: &MinimizerIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Option<Alignment> {
    let (t_start, t_end) = quality_trim_bounds(&mate_rec.qual, cfg.qtrim_mode, cfg.trimq);
    let q_fwd = &mate_rec.seq[t_start..t_end];
    let qlen = q_fwd.len();
    if qlen < 20 {
        return None;
    }
    let trim_left = t_start;
    let trim_right = mate_rec.seq.len() - t_end;

    let contig = &index.contigs[anchor.contig_id as usize];
    let clen = contig.seq.len;
    let expected_rev = !anchor.is_rev;

    // FR mate window:
    // - If anchor is forward (+), mate is reverse (-) downstream: [anchor.pos, anchor.pos + max_insert]
    // - If anchor is reverse (-), mate is forward (+) upstream:   [anchor.ref_end - max_insert, anchor.ref_end]
    let (win_start, win_end) = if !anchor.is_rev {
        let s = anchor.pos as usize;
        let e = (s + cfg.max_insert + 64).min(clen);
        (s, e)
    } else {
        let e = (anchor.ref_end as usize).min(clen);
        let s = e.saturating_sub(cfg.max_insert + 64);
        (s, e)
    };
    if win_end <= win_start + 15 {
        return None;
    }

    if expected_rev {
        revcomp_into(q_fwd, &mut scratch.q_rc);
    }
    let q = if expected_rev { &scratch.q_rc[..] } else { q_fwd };

    // Index 11-mers inside the localized reference window (<= ~1.6 kb).
    contig.seq.unpack_slice(win_start, win_end, &mut scratch.ref_win);
    let rwin_len = scratch.ref_win.len();
    const SK: usize = 11;
    const SMASK: u32 = (1u32 << (2 * SK)) - 1;

    if rwin_len < SK || qlen < SK {
        return None;
    }

    scratch.rescue_seeds.clear();
    let mut code: u32 = 0;
    let mut valid: usize = 0;
    for (i, &b) in scratch.ref_win.iter().enumerate() {
        let c = crate::seq::base_to_2bit(b);
        if c >= 4 {
            code = 0;
            valid = 0;
            continue;
        }
        code = ((code << 2) | (c as u32)) & SMASK;
        valid += 1;
        if valid >= SK {
            scratch.rescue_seeds.push((code, (i + 1 - SK) as u32));
        }
    }
    if scratch.rescue_seeds.is_empty() {
        return None;
    }
    scratch.rescue_seeds.sort_unstable_by_key(|&(kmer, _)| kmer);

    // Query sampled 11-mers from the mate read (stride 4) to find candidate diagonals.
    let mut diags: Vec<i64> = Vec::with_capacity(64);
    let mut qcode: u32 = 0;
    let mut qvalid: usize = 0;
    for (i, &b) in q.iter().enumerate() {
        let c = crate::seq::base_to_2bit(b);
        if c >= 4 {
            qcode = 0;
            qvalid = 0;
            continue;
        }
        qcode = ((qcode << 2) | (c as u32)) & SMASK;
        qvalid += 1;
        if qvalid >= SK && (i + 1 - SK) % 4 == 0 {
            let qpos = (i + 1 - SK) as i64;
            let lo = scratch.rescue_seeds.partition_point(|&(kmer, _)| kmer < qcode);
            let mut idx = lo;
            while idx < scratch.rescue_seeds.len() && scratch.rescue_seeds[idx].0 == qcode {
                let rpos = win_start as i64 + scratch.rescue_seeds[idx].1 as i64;
                diags.push(rpos - qpos);
                idx += 1;
                if idx - lo > 8 {
                    break;
                }
            }
        }
    }

    if diags.is_empty() {
        return None;
    }
    diags.sort_unstable();

    // Find best diagonal cluster within +/- 16 bp.
    let mut best_cnt = 0usize;
    let mut best_diag = diags[0];
    let mut best_spread = 0usize;
    let mut i = 0;
    while i < diags.len() {
        let mut j = i + 1;
        while j < diags.len() && diags[j] - diags[i] <= 24 {
            j += 1;
        }
        let cnt = j - i;
        if cnt > best_cnt {
            best_cnt = cnt;
            best_diag = diags[i + cnt / 2];
            best_spread = (diags[j - 1] - diags[i]) as usize;
        }
        i += 1;
    }

    if best_cnt < 2 {
        return None;
    }

    let mut aln = align_at_location(
        q,
        anchor.contig_id,
        expected_rev,
        best_diag,
        best_spread,
        index,
        cfg,
        &mut scratch.ref_win,
        &mut scratch.h_prev,
        &mut scratch.h_cur,
        &mut scratch.f_prev,
        &mut scratch.f_cur,
        &mut scratch.tb,
        &mut scratch.raw_ops,
    )?;

    if cfg.untrim {
        apply_untrim(&mut aln, trim_left, trim_right);
    } else {
        aln.emit_trim_left = trim_left;
        aln.emit_trim_right = trim_right;
    }
    Some(aln)
}

/// Checks whether `(a1, a2)` forms a concordant FR pair within `[min_insert, max_insert]`.
#[inline]
pub fn is_proper_pair(a1: &Alignment, a2: &Alignment, cfg: &AlignConfig) -> bool {
    if a1.contig_id != a2.contig_id || a1.is_rev == a2.is_rev {
        return false;
    }
    let (fwd, rev) = if !a1.is_rev { (a1, a2) } else { (a2, a1) };
    if rev.ref_end < fwd.pos {
        return false;
    }
    let tlen = (rev.ref_end - fwd.pos) as usize;
    tlen >= cfg.min_insert && tlen <= cfg.max_insert
}

/// Result of aligning a single-end read or a paired-end read pair.
pub struct PairAlignResult {
    pub r1_alns: Vec<Alignment>,
    pub r2_alns: Vec<Alignment>,
    pub proper_pair: bool,
}

/// Aligns a single-end read and finalizes MAPQ and secondary flags according to `cfg.ambig`.
pub fn align_single(
    rec: &FastqRecord,
    index: &MinimizerIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> Vec<Alignment> {
    let mut cands = align_single_candidates(rec, index, cfg, scratch);
    if cands.is_empty() {
        return cands;
    }
    let best_score = cands[0].score;
    let tie_count = cands.iter().take_while(|a| a.score == best_score).count();
    let second_score = cands.get(1).map(|a| a.score);

    match cfg.ambig {
        AmbigMode::Best => {
            cands[0].mapq = compute_mapq(best_score, second_score, false);
            cands[0].is_secondary = false;
            cands.truncate(1);
        }
        AmbigMode::Toss => {
            if tie_count > 1 {
                cands.clear();
            } else {
                cands[0].mapq = compute_mapq(best_score, second_score, false);
                cands[0].is_secondary = false;
                cands.truncate(1);
            }
        }
        AmbigMode::Random => {
            let pick = deterministic_tie_pick(rec.qname(), tie_count);
            if pick > 0 {
                cands.swap(0, pick);
            }
            cands[0].mapq = if tie_count > 1 {
                3
            } else {
                compute_mapq(best_score, second_score, false)
            };
            cands[0].is_secondary = false;
            cands.truncate(1);
        }
        AmbigMode::All => {
            cands[0].mapq = compute_mapq(best_score, second_score, false);
            cands[0].is_secondary = false;
            let tie_cutoff = best_score - MATCH_SCORE;
            cands.retain(|a| a.score >= tie_cutoff);
            for a in cands.iter_mut().skip(1) {
                a.is_secondary = true;
                a.mapq = 0;
            }
        }
    }
    cands
}

/// Aligns a paired-end read pair `(r1, r2)` with mate rescue and FR pairing.
pub fn align_pair(
    r1: &FastqRecord,
    r2: &FastqRecord,
    index: &MinimizerIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> PairAlignResult {
    let mut c1 = align_single_candidates(r1, index, cfg, scratch);
    let mut c2 = align_single_candidates(r2, index, cfg, scratch);

    let mut rescued1 = false;
    let mut rescued2 = false;

    // Check if any concordant FR pair already exists among candidates.
    let has_concordant = |a1s: &[Alignment], a2s: &[Alignment]| -> bool {
        for x in a1s {
            for y in a2s {
                if is_proper_pair(x, y, cfg) {
                    return true;
                }
            }
        }
        false
    };

    if !has_concordant(&c1, &c2) {
        // Attempt rescuing R2 near top R1 alignments.
        for anchor in c1.iter().take(2) {
            if let Some(m2) = rescue_mate(r2, anchor, index, cfg, scratch) {
                if is_proper_pair(anchor, &m2, cfg) {
                    c2.push(m2);
                    rescued2 = true;
                    break;
                }
            }
        }
    }
    if !has_concordant(&c1, &c2) {
        // Attempt rescuing R1 near top R2 alignments.
        for anchor in c2.iter().take(2) {
            if let Some(m1) = rescue_mate(r1, anchor, index, cfg, scratch) {
                if is_proper_pair(&m1, anchor, cfg) {
                    c1.push(m1);
                    rescued1 = true;
                    break;
                }
            }
        }
    }

    // Score all concordant pairs to pick primary pair + runner-up.
    let mut pairs: Vec<(i32, usize, usize)> = Vec::new();
    for (i, a1) in c1.iter().enumerate() {
        for (j, a2) in c2.iter().enumerate() {
            if is_proper_pair(a1, a2, cfg) {
                pairs.push((a1.score + a2.score, i, j));
            }
        }
    }

    if !pairs.is_empty() {
        pairs.sort_unstable_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| c1[a.1].contig_id.cmp(&c1[b.1].contig_id))
                .then_with(|| c1[a.1].pos.cmp(&c1[b.1].pos))
                .then_with(|| c2[a.2].contig_id.cmp(&c2[b.2].contig_id))
                .then_with(|| c2[a.2].pos.cmp(&c2[b.2].pos))
        });
        let best_pscore = pairs[0].0;
        let tie_count = pairs.iter().take_while(|p| p.0 == best_pscore).count();

        if cfg.ambig == AmbigMode::Toss && tie_count > 1 {
            return PairAlignResult {
                r1_alns: Vec::new(),
                r2_alns: Vec::new(),
                proper_pair: false,
            };
        }

        let pick = if cfg.ambig == AmbigMode::Random && tie_count > 1 {
            deterministic_tie_pick(r1.qname(), tie_count)
        } else {
            0
        };
        let (_, bi1, bi2) = pairs[pick];
        let second_pscore = pairs.get(1).map(|p| p.0);
        let pair_mapq = if cfg.ambig == AmbigMode::Random && tie_count > 1 {
            3
        } else {
            compute_mapq(best_pscore, second_pscore, rescued1 || rescued2)
        };

        let mut p1 = c1[bi1].clone();
        let mut p2 = c2[bi2].clone();
        p1.mapq = pair_mapq;
        p2.mapq = pair_mapq;
        p1.is_secondary = false;
        p2.is_secondary = false;

        let mut out1 = vec![p1];
        let mut out2 = vec![p2];

        if cfg.ambig == AmbigMode::All {
            let cutoff = best_pscore - MATCH_SCORE;
            for &(pscore, i1, i2) in pairs.iter().skip(1) {
                if pscore < cutoff {
                    break;
                }
                let mut s1 = c1[i1].clone();
                let mut s2 = c2[i2].clone();
                s1.is_secondary = true;
                s2.is_secondary = true;
                s1.mapq = 0;
                s2.mapq = 0;
                if !out1.iter().any(|x| x.contig_id == s1.contig_id && x.pos == s1.pos && x.is_rev == s1.is_rev) {
                    out1.push(s1);
                }
                if !out2.iter().any(|x| x.contig_id == s2.contig_id && x.pos == s2.pos && x.is_rev == s2.is_rev) {
                    out2.push(s2);
                }
            }
        }

        return PairAlignResult {
            r1_alns: out1,
            r2_alns: out2,
            proper_pair: true,
        };
    }

    // No concordant pair: finalize R1 and R2 independently.
    let finalize = |mut cs: Vec<Alignment>, qname: &[u8]| -> Vec<Alignment> {
        if cs.is_empty() {
            return cs;
        }
        cs.sort_unstable_by(|a, b| {
            b.score
                .cmp(&a.score)
                .then_with(|| a.nm.cmp(&b.nm))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
                .then_with(|| a.pos.cmp(&b.pos))
        });
        let best = cs[0].score;
        let tie_count = cs.iter().take_while(|a| a.score == best).count();
        let sec = cs.get(1).map(|a| a.score);
        match cfg.ambig {
            AmbigMode::Best => {
                cs[0].mapq = compute_mapq(best, sec, false);
                cs[0].is_secondary = false;
                cs.truncate(1);
            }
            AmbigMode::Toss => {
                if tie_count > 1 {
                    cs.clear();
                } else {
                    cs[0].mapq = compute_mapq(best, sec, false);
                    cs[0].is_secondary = false;
                    cs.truncate(1);
                }
            }
            AmbigMode::Random => {
                let pick = deterministic_tie_pick(qname, tie_count);
                if pick > 0 {
                    cs.swap(0, pick);
                }
                cs[0].mapq = if tie_count > 1 {
                    3
                } else {
                    compute_mapq(best, sec, false)
                };
                cs[0].is_secondary = false;
                cs.truncate(1);
            }
            AmbigMode::All => {
                cs[0].mapq = compute_mapq(best, sec, false);
                cs[0].is_secondary = false;
                cs.retain(|a| a.score >= best - MATCH_SCORE);
                for a in cs.iter_mut().skip(1) {
                    a.is_secondary = true;
                    a.mapq = 0;
                }
            }
        }
        cs
    };

    PairAlignResult {
        r1_alns: finalize(c1, r1.qname()),
        r2_alns: finalize(c2, r2.qname()),
        proper_pair: false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::{Contig, PackedSeq};

    fn pseudo_seq(len: usize, mut seed: u64) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                BASES[(seed & 3) as usize]
            })
            .collect()
    }

    fn mk_read(name: &str, seq: &[u8]) -> FastqRecord {
        FastqRecord {
            header: name.as_bytes().to_vec(),
            seq: seq.to_vec(),
            qual: vec![b'I'; seq.len()],
        }
    }

    #[test]
    fn unit_default_minid_maps_large_indels() {
        let ref_seq = pseudo_seq(4000, 0x1111_2222_3333_4444);
        let idx = MinimizerIndex::build(
            vec![Contig {
                name: "c1".into(),
                seq: PackedSeq::from_ascii(&ref_seq),
            }],
            17,
            7,
            500,
            1,
        );
        let cfg = AlignConfig::default();
        assert!((cfg.minid - 0.76).abs() < 1e-9);
        let mut scratch = AlignScratch::new();

        for del_len in [16usize, 20, 40, 80] {
            let mut read = Vec::with_capacity(150);
            read.extend_from_slice(&ref_seq[1000..1075]);
            read.extend_from_slice(&ref_seq[1075 + del_len..1150 + del_len]);
            let alns = align_single(&mk_read("del", &read), &idx, &cfg, &mut scratch);
            assert_eq!(alns.len(), 1, "del{del_len} failed to map");
            assert_eq!(alns[0].pos, 1000);
            let cig = format_cigar(&alns[0].cigar);
            assert!(
                cig.contains(&format!("{del_len}D")),
                "del{del_len} expected {del_len}D, got {cig}"
            );
        }

        for ins_len in [16usize, 24, 40] {
            let flank = (150 - ins_len) / 2;
            let ins_seq = pseudo_seq(ins_len, 0x9999_0000 + ins_len as u64);
            let mut read = Vec::with_capacity(150);
            read.extend_from_slice(&ref_seq[2000..2000 + flank]);
            read.extend_from_slice(&ins_seq);
            read.extend_from_slice(&ref_seq[2000 + flank..2000 + 150 - ins_len]);
            let alns = align_single(&mk_read("ins", &read), &idx, &cfg, &mut scratch);
            assert_eq!(alns.len(), 1, "ins{ins_len} failed to map");
            assert_eq!(alns[0].pos, 2000);
            let cig = format_cigar(&alns[0].cigar);
            assert!(
                cig.contains(&format!("{ins_len}I")),
                "ins{ins_len} expected {ins_len}I, got {cig}"
            );
        }
    }

    #[test]
    fn unit_mnp_and_n_runs_produce_ungapped_cigar() {
        let ref_seq = pseudo_seq(3000, 0xaaaa_bbbb_cccc_dddd);
        let idx = MinimizerIndex::build(
            vec![Contig {
                name: "c1".into(),
                seq: PackedSeq::from_ascii(&ref_seq),
            }],
            17,
            7,
            500,
            1,
        );
        let cfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        // 5..9 consecutive substitutions must stay 150M with NM == n, no fake D+I.
        for n in [5usize, 6, 8, 9] {
            let mut read = ref_seq[500..650].to_vec();
            for p in 70..(70 + n) {
                read[p] = match read[p] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
            let alns = align_single(&mk_read("mnp", &read), &idx, &cfg, &mut scratch);
            assert_eq!(alns.len(), 1, "mnp{n} failed to map");
            assert_eq!(format_cigar(&alns[0].cigar), "150M", "mnp{n} produced gapped CIGAR");
            assert_eq!(alns[0].nm, n as u32);
        }

        // Consecutive N runs of 6, 8, 10, 15 must map as 150M with NM == n.
        for n in [6usize, 8, 10, 15] {
            let mut read = ref_seq[1200..1350].to_vec();
            for p in 60..(60 + n) {
                read[p] = b'N';
            }
            let alns = align_single(&mk_read("nrun", &read), &idx, &cfg, &mut scratch);
            assert_eq!(alns.len(), 1, "nrun{n} failed to map");
            assert_eq!(format_cigar(&alns[0].cigar), "150M", "nrun{n} produced gapped CIGAR");
            assert_eq!(alns[0].nm, n as u32);
        }
    }

    #[test]
    fn unit_ambig_toss_and_random_behavior() {
        let rep = pseudo_seq(2000, 0x7777_8888_9999_aaaa);
        let idx = MinimizerIndex::build(
            vec![
                Contig {
                    name: "A".into(),
                    seq: PackedSeq::from_ascii(&rep),
                },
                Contig {
                    name: "B".into(),
                    seq: PackedSeq::from_ascii(&rep),
                },
            ],
            17,
            7,
            500,
            1,
        );
        let mut scratch = AlignScratch::new();

        // ambig=toss leaves every multi-mapping read unmapped.
        let mut cfg_toss = AlignConfig::default();
        cfg_toss.ambig = AmbigMode::Toss;
        for i in 0..20 {
            let r = mk_read(&format!("read_{i}"), &rep[200 + i * 10..350 + i * 10]);
            assert!(align_single(&r, &idx, &cfg_toss, &mut scratch).is_empty());
        }

        // ambig=random distributes reads across both contigs with MAPQ=3.
        let mut cfg_rand = AlignConfig::default();
        cfg_rand.ambig = AmbigMode::Random;
        let mut on_a = 0usize;
        let mut on_b = 0usize;
        for i in 0..50 {
            let r = mk_read(&format!("rep_read_{i}"), &rep[100 + i * 5..250 + i * 5]);
            let alns = align_single(&r, &idx, &cfg_rand, &mut scratch);
            assert_eq!(alns.len(), 1);
            assert_eq!(alns[0].mapq, 3);
            if alns[0].contig_id == 0 {
                on_a += 1;
            } else {
                on_b += 1;
            }
        }
        assert!(on_a > 10 && on_b > 10, "expected spread across A and B, got A={on_a}, B={on_b}");
    }
}
