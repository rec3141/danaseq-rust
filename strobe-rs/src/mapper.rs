//! Multi-threaded streaming short-read mapper (SE, PE, interleaved) with online insert-size
//! estimation, discordant mate rescue, and `--aemb` alignment-free abundance estimation.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc, Mutex};

use crate::align::{
    align_candidate, find_nams, rescue_mate_in_window, AlignConfig, AlignScratch, Alignment, Nam,
};
use crate::index::StrobeIndex;
use crate::sam::{compute_mapq, format_pe_sam, format_se_sam, write_sam_header, ReadGroup};
use crate::seq::{estimate_read_len, revcomp_into, FastqReader, FastqRecord};
use crate::strobe::mix64;

#[inline]
fn hash_qname(name: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in name {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    mix64(h)
}

const PE_CHUNK_SIZE: usize = 2048;
const SE_CHUNK_SIZE: usize = 4096;
const INSERT_BOOTSTRAP_TARGET: usize = 1000;
const INSERT_BOOTSTRAP_MAX_PAIRS: usize = 16384;
const PAIR_BONUS: i32 = 34;

/// Input read mode for mapping.
#[derive(Clone, Debug)]
pub enum ReadInput {
    SingleEnd(String),
    PairedEnd(String, String),
    Interleaved(String),
}

/// Configuration for `run_mapping`.
#[derive(Clone, Debug)]
pub struct MapConfig {
    pub threads: usize,
    pub align: AlignConfig,
    pub aemb: bool,
    pub omit_unmapped: bool,
    pub rg: ReadGroup,
    pub cmdline: String,
}

impl Default for MapConfig {
    fn default() -> Self {
        Self {
            threads: 2,
            align: AlignConfig::default(),
            aemb: false,
            omit_unmapped: false,
            rg: ReadGroup::default(),
            cmdline: String::new(),
        }
    }
}

/// Online insert-size distribution estimated from concordant paired-end alignments.
#[derive(Clone, Copy, Debug)]
pub struct InsertSizeDist {
    pub mu: f64,
    pub sigma: f64,
    pub min_proper: i64,
    pub max_proper: i64,
    pub estimated: bool,
    pub n_samples: usize,
}

impl Default for InsertSizeDist {
    fn default() -> Self {
        Self {
            mu: 350.0,
            sigma: 150.0,
            min_proper: 0,
            max_proper: 1200,
            estimated: false,
            n_samples: 0,
        }
    }
}

impl InsertSizeDist {
    /// Estimates a robust trimmed mean and standard deviation from concordant fragment lengths.
    pub fn from_samples(samples: &mut [i64]) -> Self {
        if samples.len() < 20 {
            return Self::default();
        }
        samples.sort_unstable();
        let trim = (samples.len() / 50).min(samples.len() / 4);
        let core = &samples[trim..samples.len() - trim];
        let n = core.len() as f64;
        let mu = core.iter().map(|&x| x as f64).sum::<f64>() / n;
        let var = core
            .iter()
            .map(|&x| {
                let d = x as f64 - mu;
                d * d
            })
            .sum::<f64>()
            / n;
        let sigma = var.sqrt().max(20.0);
        let mu = mu.max(80.0);
        let min_proper = (mu - 5.0 * sigma).max(0.0) as i64;
        let max_proper = (mu + 5.0 * sigma).max(mu + 150.0) as i64;
        Self {
            mu,
            sigma,
            min_proper,
            max_proper,
            estimated: true,
            n_samples: samples.len(),
        }
    }

    #[inline]
    pub fn is_proper_tlen(&self, tlen: i64) -> bool {
        tlen >= self.min_proper && tlen <= self.max_proper
    }

    #[inline]
    pub fn insert_penalty(&self, tlen: i64) -> i32 {
        if !self.estimated {
            return 0;
        }
        let z = (tlen as f64 - self.mu) / self.sigma;
        (z * z * 1.5).min(12.0) as i32
    }
}

/// Summary statistics returned by a mapping run.
#[derive(Clone, Debug, Default)]
pub struct MapStats {
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub proper_pairs: u64,
    pub rescued_mates: u64,
    pub insert_dist: InsertSizeDist,
}

impl MapStats {
    fn merge(&mut self, other: &MapStats) {
        self.total_reads += other.total_reads;
        self.mapped_reads += other.mapped_reads;
        self.proper_pairs += other.proper_pairs;
        self.rescued_mates += other.rescued_mates;
    }
}

/// Output of mapping a single read.
pub struct SingleResult {
    pub aln: Option<Alignment>,
    pub mapq: u8,
}

/// Output of mapping a read pair.
pub struct PairResult {
    pub aln1: Option<Alignment>,
    pub aln2: Option<Alignment>,
    pub mapq1: u8,
    pub mapq2: u8,
    pub proper_pair: bool,
    pub rescued: bool,
}

/// Reusable paired-end per-thread scratch space.
pub struct PairScratch {
    pub s1: AlignScratch,
    pub s2: AlignScratch,
    pub nams1: Vec<Nam>,
    pub nams2: Vec<Nam>,
    pub rc1: Vec<u8>,
    pub rc2: Vec<u8>,
}

impl PairScratch {
    pub fn new() -> Self {
        Self {
            s1: AlignScratch::new(),
            s2: AlignScratch::new(),
            nams1: Vec::with_capacity(32),
            nams2: Vec::with_capacity(32),
            rc1: Vec::with_capacity(512),
            rc2: Vec::with_capacity(512),
        }
    }
}

impl Default for PairScratch {
    fn default() -> Self {
        Self::new()
    }
}

/// Maps a single read against `index`.
pub fn map_single_read(
    rec: &FastqRecord,
    index: &StrobeIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
) -> SingleResult {
    let tie_seed = hash_qname(&rec.name);
    let mut nams = std::mem::take(&mut scratch.nams);
    find_nams(&rec.seq, tie_seed, index, cfg, scratch, &mut nams);
    if nams.is_empty() {
        scratch.nams = nams;
        return SingleResult { aln: None, mapq: 0 };
    }

    let rc_seq = std::mem::take(&mut scratch.rc_seq);
    // `find_nams` already populated `rc_seq` with revcomp(rec.seq).

    let max_check = nams.len().min(12);
    let top_nam_score = nams[0].score;
    let mut best: Option<Alignment> = None;
    let mut second_score = 0i32;
    let mut n_sub = 0usize;

    for (idx, nam) in nams[..max_check].iter().enumerate() {
        if idx >= 3 {
            if let Some(ref b) = best {
                if b.nm == 0 && nam.score * 2 < top_nam_score {
                    break;
                }
            }
        }
        let is_rev = nam.strand == 1;
        let query = if is_rev {
            rc_seq.as_slice()
        } else {
            rec.seq.as_slice()
        };
        let ref_seq = index.ref_seq(nam.ref_id);
        if let Some(aln) = align_candidate(
            query,
            is_rev,
            nam.ref_id,
            ref_seq,
            nam.est_r0(),
            nam.diag_spread(),
            cfg,
            scratch,
        ) {
            if let Some(ref cur_best) = best {
                let same_locus = cur_best.ref_id == aln.ref_id
                    && cur_best.is_rev == aln.is_rev
                    && (cur_best.pos as i64 - aln.pos as i64).abs() <= 30;
                if same_locus {
                    if aln.score > cur_best.score {
                        best = Some(aln);
                    }
                } else if aln.score > cur_best.score {
                    let prev_score = cur_best.score;
                    if prev_score > second_score {
                        second_score = prev_score;
                        n_sub = 1;
                    } else if prev_score == second_score {
                        n_sub += 1;
                    }
                    best = Some(aln);
                } else if aln.score > second_score {
                    second_score = aln.score;
                    n_sub = 1;
                } else if aln.score == second_score {
                    n_sub += 1;
                }
            } else {
                best = Some(aln);
            }
        }
    }

    scratch.rc_seq = rc_seq;
    scratch.nams = nams;

    let max_possible = (rec.seq.len() as i32) * cfg.match_score;
    let mapq = match &best {
        Some(a) => compute_mapq(a.score, second_score, n_sub, max_possible),
        None => 0,
    };
    SingleResult { aln: best, mapq }
}

/// Maps a paired-end read pair `(r1, r2)` with concordant scoring and discordant mate rescue.
pub fn map_read_pair(
    r1: &FastqRecord,
    r2: &FastqRecord,
    index: &StrobeIndex,
    cfg: &AlignConfig,
    dist: &InsertSizeDist,
    ps: &mut PairScratch,
    allow_rescue: bool,
) -> PairResult {
    let tie_seed = hash_qname(&r1.name);
    find_nams(&r1.seq, tie_seed, index, cfg, &mut ps.s1, &mut ps.nams1);
    ps.rc1.clear();
    ps.rc1.extend_from_slice(&ps.s1.rc_seq);

    find_nams(&r2.seq, tie_seed, index, cfg, &mut ps.s2, &mut ps.nams2);
    ps.rc2.clear();
    ps.rc2.extend_from_slice(&ps.s2.rc_seq);

    if ps.nams1.is_empty() && ps.nams2.is_empty() {
        return PairResult {
            aln1: None,
            aln2: None,
            mapq1: 0,
            mapq2: 0,
            proper_pair: false,
            rescued: false,
        };
    }

    // Lazily cached alignments for nams1 and nams2.
    let n1_len = ps.nams1.len();
    let n2_len = ps.nams2.len();
    let mut cache1: Vec<Option<Option<Alignment>>> = vec![None; n1_len];
    let mut cache2: Vec<Option<Option<Alignment>>> = vec![None; n2_len];

    // Collect concordant FR candidate NAM pairs.
    let max_cand_insert = if dist.estimated {
        (dist.max_proper + 150).max(1200)
    } else {
        2000
    };
    let mut cand_pairs: Vec<(u32, usize, usize)> = Vec::with_capacity(8);
    let r1_len = r1.seq.len() as i64;
    let r2_len = r2.seq.len() as i64;

    for (i, nam1) in ps.nams1.iter().enumerate() {
        for (j, nam2) in ps.nams2.iter().enumerate() {
            if nam1.ref_id != nam2.ref_id || nam1.strand == nam2.strand {
                continue;
            }
            let frag = if nam1.strand == 0 {
                (nam2.est_r0() + r2_len) - nam1.est_r0()
            } else {
                (nam1.est_r0() + r1_len) - nam2.est_r0()
            };
            if frag >= -40 && frag <= max_cand_insert {
                cand_pairs.push((nam1.score + nam2.score, i, j));
            }
        }
    }
    cand_pairs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
    if cand_pairs.len() > 10 {
        cand_pairs.truncate(10);
    }

    let mut best_pair: Option<(i32, Alignment, Alignment, bool)> = None;
    let mut second_pair_score = 0i32;
    let mut n_sub_pairs = 0usize;

    let top_pair_nam_score = cand_pairs.first().map_or(0, |x| x.0);
    for (pidx, &(p_nam_score, i, j)) in cand_pairs.iter().enumerate() {
        if pidx >= 2 {
            if let Some((_, ref ba1, ref ba2, true)) = best_pair {
                if ba1.nm <= 1 && ba2.nm <= 1 && p_nam_score * 2 < top_pair_nam_score {
                    break;
                }
            }
        }

        let a1_opt = get_or_align_nam(
            i,
            &ps.nams1,
            &r1.seq,
            &ps.rc1,
            index,
            cfg,
            &mut ps.s1,
            &mut cache1,
        );
        let a2_opt = get_or_align_nam(
            j,
            &ps.nams2,
            &r2.seq,
            &ps.rc2,
            index,
            cfg,
            &mut ps.s2,
            &mut cache2,
        );

        if let (Some(a1), Some(a2)) = (a1_opt, a2_opt) {
            if let Some((tlen, proper)) = eval_fr_pair(&a1, &a2, dist) {
                let joint = a1.score + a2.score - dist.insert_penalty(tlen);
                if let Some((cur_s, ref cur1, ref cur2, _)) = best_pair {
                    let same_locus = cur1.ref_id == a1.ref_id
                        && (cur1.pos as i64 - a1.pos as i64).abs() <= 30
                        && (cur2.pos as i64 - a2.pos as i64).abs() <= 30;
                    if same_locus {
                        if joint > cur_s {
                            best_pair = Some((joint, a1, a2, proper));
                        }
                    } else if joint > cur_s {
                        if cur_s > second_pair_score {
                            second_pair_score = cur_s;
                            n_sub_pairs = 1;
                        } else if cur_s == second_pair_score {
                            n_sub_pairs += 1;
                        }
                        best_pair = Some((joint, a1, a2, proper));
                    } else if joint > second_pair_score {
                        second_pair_score = joint;
                        n_sub_pairs = 1;
                    } else if joint == second_pair_score {
                        n_sub_pairs += 1;
                    }
                } else {
                    best_pair = Some((joint, a1, a2, proper));
                }
            }
        }
    }

    // Fast accept when a strong proper concordant pair already explains both mates well.
    let need_unpaired_check = match &best_pair {
        Some((_, ref a1, ref a2, true))
            if a1.score >= ((r1.seq.len() as i32) * 3) / 2
                && a2.score >= ((r2.seq.len() as i32) * 3) / 2 =>
        {
            false
        }
        Some(_) => true,
        None => true,
    };

    let mut best1: Option<Alignment> = None;
    let mut second1 = 0i32;
    let mut n_sub1 = 0usize;
    let mut best2: Option<Alignment> = None;
    let mut second2 = 0i32;
    let mut n_sub2 = 0usize;

    if need_unpaired_check {
        let top1_nam = ps.nams1.first().map_or(0, |x| x.score);
        let check1 = n1_len.min(6);
        for i in 0..check1 {
            if i >= 2 {
                if let Some(ref b) = best1 {
                    if b.nm <= 1 && ps.nams1[i].score * 2 < top1_nam {
                        break;
                    }
                }
            }
            if let Some(a1) = get_or_align_nam(
                i,
                &ps.nams1,
                &r1.seq,
                &ps.rc1,
                index,
                cfg,
                &mut ps.s1,
                &mut cache1,
            ) {
                update_single_best(&mut best1, &mut second1, &mut n_sub1, a1);
            }
        }
        let top2_nam = ps.nams2.first().map_or(0, |x| x.score);
        let check2 = n2_len.min(6);
        for j in 0..check2 {
            if j >= 2 {
                if let Some(ref b) = best2 {
                    if b.nm <= 1 && ps.nams2[j].score * 2 < top2_nam {
                        break;
                    }
                }
            }
            if let Some(a2) = get_or_align_nam(
                j,
                &ps.nams2,
                &r2.seq,
                &ps.rc2,
                index,
                cfg,
                &mut ps.s2,
                &mut cache2,
            ) {
                update_single_best(&mut best2, &mut second2, &mut n_sub2, a2);
            }
        }
    }

    // Discordant / unmapped mate rescue using online insert-size distribution.
    // Require a solid anchor mate (>= 25% of max score) and a real rescued alignment (>= 30% aligned length).
    let mut rescued = false;
    if allow_rescue && best_pair.is_none() {
        let rescue_span = if dist.estimated {
            (dist.mu + 4.5 * dist.sigma).max(600.0) as usize
        } else {
            1000usize
        };
        let min_anchor1 = ((r1.seq.len() as i32) * cfg.match_score * 25) / 100;
        let min_anchor2 = ((r2.seq.len() as i32) * cfg.match_score * 25) / 100;
        let min_rescue_q1 = ((r1.seq.len() as u32) * 30) / 100;
        let min_rescue_q2 = ((r2.seq.len() as u32) * 30) / 100;

        if let Some(ref a1) = best1 {
            if a1.score >= min_anchor1 {
                let ref_seq = index.ref_seq(a1.ref_id);
                let rev2 = !a1.is_rev;
                let (win_s, win_e) = if !a1.is_rev {
                    (
                        (a1.pos as usize).saturating_sub(60),
                        a1.pos as usize + rescue_span + r2.seq.len(),
                    )
                } else {
                    let we = a1.ref_end as usize + 60;
                    (we.saturating_sub(rescue_span + r2.seq.len() + 60), we)
                };
                let q2 = if rev2 {
                    if ps.rc2.len() != r2.seq.len() {
                        revcomp_into(&r2.seq, &mut ps.rc2);
                    }
                    ps.rc2.as_slice()
                } else {
                    r2.seq.as_slice()
                };
                if let Some(a2_res) =
                    rescue_mate_in_window(q2, rev2, a1.ref_id, ref_seq, win_s, win_e, cfg, &mut ps.s2)
                {
                    if a2_res.aligned_qlen >= min_rescue_q2 {
                        if let Some((tlen, proper)) = eval_fr_pair(a1, &a2_res, dist) {
                            let joint = a1.score + a2_res.score - dist.insert_penalty(tlen);
                            best_pair = Some((joint, a1.clone(), a2_res, proper));
                            rescued = true;
                        }
                    }
                }
            }
        }

        if best_pair.is_none() {
            if let Some(ref a2) = best2 {
                if a2.score >= min_anchor2 {
                    let ref_seq = index.ref_seq(a2.ref_id);
                    let rev1 = !a2.is_rev;
                    let (win_s, win_e) = if !a2.is_rev {
                        (
                            (a2.pos as usize).saturating_sub(60),
                            a2.pos as usize + rescue_span + r1.seq.len(),
                        )
                    } else {
                        let we = a2.ref_end as usize + 60;
                        (we.saturating_sub(rescue_span + r1.seq.len() + 60), we)
                    };
                    let q1 = if rev1 {
                        if ps.rc1.len() != r1.seq.len() {
                            revcomp_into(&r1.seq, &mut ps.rc1);
                        }
                        ps.rc1.as_slice()
                    } else {
                        r1.seq.as_slice()
                    };
                    if let Some(a1_res) = rescue_mate_in_window(
                        q1,
                        rev1,
                        a2.ref_id,
                        ref_seq,
                        win_s,
                        win_e,
                        cfg,
                        &mut ps.s1,
                    ) {
                        if a1_res.aligned_qlen >= min_rescue_q1 {
                            if let Some((tlen, proper)) = eval_fr_pair(&a1_res, a2, dist) {
                                let joint = a1_res.score + a2.score - dist.insert_penalty(tlen);
                                best_pair = Some((joint, a1_res, a2.clone(), proper));
                                rescued = true;
                            }
                        }
                    }
                }
            }
        }
    }

    let unpaired_total =
        best1.as_ref().map_or(0, |a| a.score) + best2.as_ref().map_or(0, |a| a.score);

    if let Some((p_score, pa1, pa2, proper)) = best_pair {
        if !need_unpaired_check || p_score + PAIR_BONUS >= unpaired_total {
            let max_pair_score = ((r1.seq.len() + r2.seq.len()) as i32) * cfg.match_score;
            let alt_score = second_pair_score;
            let pair_mq = compute_mapq(p_score, alt_score, n_sub_pairs, max_pair_score);
            return PairResult {
                aln1: Some(pa1),
                aln2: Some(pa2),
                mapq1: pair_mq,
                mapq2: pair_mq,
                proper_pair: proper,
                rescued,
            };
        }
    }

    let max1 = (r1.seq.len() as i32) * cfg.match_score;
    let max2 = (r2.seq.len() as i32) * cfg.match_score;
    let mq1 = best1
        .as_ref()
        .map_or(0, |a| compute_mapq(a.score, second1, n_sub1, max1));
    let mq2 = best2
        .as_ref()
        .map_or(0, |a| compute_mapq(a.score, second2, n_sub2, max2));

    PairResult {
        aln1: best1,
        aln2: best2,
        mapq1: mq1,
        mapq2: mq2,
        proper_pair: false,
        rescued: false,
    }
}

#[allow(clippy::too_many_arguments)]
fn get_or_align_nam(
    idx: usize,
    nams: &[Nam],
    seq_fwd: &[u8],
    seq_rc: &[u8],
    index: &StrobeIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
    cache: &mut [Option<Option<Alignment>>],
) -> Option<Alignment> {
    if let Some(ref cached) = cache[idx] {
        return cached.clone();
    }
    let nam = &nams[idx];
    let is_rev = nam.strand == 1;
    let q = if is_rev { seq_rc } else { seq_fwd };
    let ref_seq = index.ref_seq(nam.ref_id);
    let res = align_candidate(
        q,
        is_rev,
        nam.ref_id,
        ref_seq,
        nam.est_r0(),
        nam.diag_spread(),
        cfg,
        scratch,
    );
    cache[idx] = Some(res.clone());
    res
}

fn update_single_best(
    best: &mut Option<Alignment>,
    second: &mut i32,
    n_sub: &mut usize,
    aln: Alignment,
) {
    if let Some(ref cur) = best {
        let same_locus = cur.ref_id == aln.ref_id
            && cur.is_rev == aln.is_rev
            && (cur.pos as i64 - aln.pos as i64).abs() <= 30;
        if same_locus {
            if aln.score > cur.score {
                *best = Some(aln);
            }
        } else if aln.score > cur.score {
            let prev = cur.score;
            if prev > *second {
                *second = prev;
                *n_sub = 1;
            } else if prev == *second {
                *n_sub += 1;
            }
            *best = Some(aln);
        } else if aln.score > *second {
            *second = aln.score;
            *n_sub = 1;
        } else if aln.score == *second {
            *n_sub += 1;
        }
    } else {
        *best = Some(aln);
    }
}

/// Checks whether `(a1, a2)` form a valid FR pair on the same contig and returns `(tlen, proper)`.
#[inline]
fn eval_fr_pair(a1: &Alignment, a2: &Alignment, dist: &InsertSizeDist) -> Option<(i64, bool)> {
    if a1.ref_id != a2.ref_id || a1.is_rev == a2.is_rev {
        return None;
    }
    let (fwd, rev) = if !a1.is_rev { (a1, a2) } else { (a2, a1) };
    if (rev.ref_end as i64) + 10 < (fwd.pos as i64) {
        return None;
    }
    let left = fwd.pos.min(rev.pos) as i64;
    let right = fwd.ref_end.max(rev.ref_end) as i64;
    let tlen = right - left;
    let max_allowed = if dist.estimated {
        (dist.max_proper + 200).max(1500)
    } else {
        2500
    };
    if tlen < 0 || tlen > max_allowed {
        return None;
    }
    let proper = dist.is_proper_tlen(tlen);
    Some((tlen, proper))
}

/// Accumulates alignment-free `--aemb` abundance (mapped bases per contig) for a read pair.
pub fn aemb_pair(
    r1: &FastqRecord,
    r2: &FastqRecord,
    index: &StrobeIndex,
    cfg: &AlignConfig,
    ps: &mut PairScratch,
    counts: &mut [f64],
) -> (u64, u64) {
    let tie_seed = hash_qname(&r1.name);
    find_nams(&r1.seq, tie_seed, index, cfg, &mut ps.s1, &mut ps.nams1);
    find_nams(&r2.seq, tie_seed, index, cfg, &mut ps.s2, &mut ps.nams2);

    let r1_len = r1.seq.len() as i64;
    let r2_len = r2.seq.len() as i64;

    // Look for highest-scoring concordant FR NAM pair(s).
    let mut best_pair_score = 0u32;
    let mut tied_refs: [u32; 8] = [0; 8];
    let mut n_tied = 0usize;

    for n1 in &ps.nams1 {
        for n2 in &ps.nams2 {
            if n1.ref_id != n2.ref_id || n1.strand == n2.strand {
                continue;
            }
            let frag = if n1.strand == 0 {
                (n2.est_r0() + r2_len) - n1.est_r0()
            } else {
                (n1.est_r0() + r1_len) - n2.est_r0()
            };
            if frag < -50 || frag > 2000 {
                continue;
            }
            let sc = n1.score + n2.score;
            if sc > best_pair_score {
                best_pair_score = sc;
                tied_refs[0] = n1.ref_id;
                n_tied = 1;
            } else if sc == best_pair_score && best_pair_score > 0 {
                if !tied_refs[..n_tied].contains(&n1.ref_id) && n_tied < tied_refs.len() {
                    tied_refs[n_tied] = n1.ref_id;
                    n_tied += 1;
                }
            }
        }
    }

    if best_pair_score > 0 && n_tied > 0 {
        let share = (r1.seq.len() + r2.seq.len()) as f64 / (n_tied as f64);
        for &rid in &tied_refs[..n_tied] {
            counts[rid as usize] += share;
        }
        return (2, 1);
    }

    let mut mapped = 0u64;
    if add_aemb_single_nams(&ps.nams1, r1.seq.len(), counts) {
        mapped += 1;
    }
    if add_aemb_single_nams(&ps.nams2, r2.seq.len(), counts) {
        mapped += 1;
    }
    (mapped, 0)
}

/// Accumulates alignment-free `--aemb` abundance for a single-end read.
pub fn aemb_single(
    rec: &FastqRecord,
    index: &StrobeIndex,
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
    counts: &mut [f64],
) -> u64 {
    let tie_seed = hash_qname(&rec.name);
    let mut nams = std::mem::take(&mut scratch.nams);
    find_nams(&rec.seq, tie_seed, index, cfg, scratch, &mut nams);
    let ok = add_aemb_single_nams(&nams, rec.seq.len(), counts);
    scratch.nams = nams;
    if ok { 1 } else { 0 }
}

fn add_aemb_single_nams(nams: &[Nam], read_len: usize, counts: &mut [f64]) -> bool {
    let Some(top) = nams.first() else {
        return false;
    };
    let top_score = top.score;
    let mut tied_refs = [0u32; 8];
    let mut n_tied = 0usize;
    for nam in nams {
        if nam.score < top_score {
            break;
        }
        if !tied_refs[..n_tied].contains(&nam.ref_id) && n_tied < tied_refs.len() {
            tied_refs[n_tied] = nam.ref_id;
            n_tied += 1;
        }
    }
    if n_tied == 0 {
        return false;
    }
    let share = (read_len as f64) / (n_tied as f64);
    for &rid in &tied_refs[..n_tied] {
        counts[rid as usize] += share;
    }
    true
}

/// Runs the full streaming multi-threaded mapping or `--aemb` pipeline.
pub fn run_mapping<W: Write + Send>(
    index: &StrobeIndex,
    input: &ReadInput,
    cfg: &MapConfig,
    out: &mut W,
) -> io::Result<MapStats> {
    if cfg.aemb {
        match input {
            ReadInput::SingleEnd(p1) => run_aemb_se(index, p1, cfg, out),
            ReadInput::PairedEnd(p1, p2) => run_aemb_pe(index, p1, Some(p2), cfg, out),
            ReadInput::Interleaved(p1) => run_aemb_pe(index, p1, None, cfg, out),
        }
    } else {
        write_sam_header(out, index, &cfg.rg, &cfg.cmdline)?;
        match input {
            ReadInput::SingleEnd(p1) => run_sam_se(index, p1, cfg, out),
            ReadInput::PairedEnd(p1, p2) => run_sam_pe(index, p1, Some(p2), cfg, out),
            ReadInput::Interleaved(p1) => run_sam_pe(index, p1, None, cfg, out),
        }
    }
}

fn run_sam_se<W: Write + Send>(
    index: &StrobeIndex,
    path: &str,
    cfg: &MapConfig,
    out: &mut W,
) -> io::Result<MapStats> {
    let threads = cfg.threads.max(1);
    let mut reader = FastqReader::open(path)?;

    if threads == 1 {
        let mut scratch = AlignScratch::new();
        let mut buf = Vec::with_capacity(256 * 1024);
        let mut stats = MapStats::default();
        let rg_id = cfg.rg.id.as_deref();
        while let Some(rec) = reader.next_record(false)? {
            let res = map_single_read(&rec, index, &cfg.align, &mut scratch);
            stats.total_reads += 1;
            if res.aln.is_some() {
                stats.mapped_reads += 1;
            }
            format_se_sam(
                &mut buf,
                &rec,
                res.aln.as_ref(),
                res.mapq,
                index,
                rg_id,
                cfg.omit_unmapped,
            );
            if buf.len() >= 192 * 1024 {
                out.write_all(&buf)?;
                buf.clear();
            }
        }
        if !buf.is_empty() {
            out.write_all(&buf)?;
        }
        return Ok(stats);
    }

    let (work_tx, work_rx) = mpsc::sync_channel::<(u64, Vec<FastqRecord>)>(threads * 2);
    let (res_tx, res_rx) = mpsc::sync_channel::<(u64, Vec<u8>, MapStats)>(threads * 2);
    let work_rx = Arc::new(Mutex::new(work_rx));
    let cancel = Arc::new(AtomicBool::new(false));
    let rg_id = cfg.rg.id.as_deref();

    let mut total_stats = MapStats::default();

    std::thread::scope(|scope| -> io::Result<()> {
        for _ in 0..threads {
            let rx = Arc::clone(&work_rx);
            let tx = res_tx.clone();
            let worker_cancel = Arc::clone(&cancel);
            scope.spawn(move || {
                let mut scratch = AlignScratch::new();
                loop {
                    if worker_cancel.load(Ordering::Relaxed) {
                        break;
                    }
                    let item = {
                        let guard = rx.lock().unwrap();
                        guard.recv()
                    };
                    let Ok((chunk_id, recs)) = item else {
                        break;
                    };
                    if worker_cancel.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut buf = Vec::with_capacity(recs.len() * 320);
                    let mut st = MapStats::default();
                    for rec in &recs {
                        let r = map_single_read(rec, index, &cfg.align, &mut scratch);
                        st.total_reads += 1;
                        if r.aln.is_some() {
                            st.mapped_reads += 1;
                        }
                        format_se_sam(
                            &mut buf,
                            rec,
                            r.aln.as_ref(),
                            r.mapq,
                            index,
                            rg_id,
                            cfg.omit_unmapped,
                        );
                    }
                    if tx.send((chunk_id, buf, st)).is_err() {
                        break;
                    }
                }
            });
        }
        // Release the outer receiver owner so workers exiting disconnects `work_tx` immediately.
        drop(work_rx);
        drop(res_tx);

        // Reader thread streams chunks into work_tx.
        let reader_cancel = Arc::clone(&cancel);
        let reader_handle = scope.spawn(move || -> io::Result<()> {
            let mut chunk_id = 0u64;
            loop {
                if reader_cancel.load(Ordering::Relaxed) {
                    break;
                }
                let mut chunk = Vec::with_capacity(SE_CHUNK_SIZE);
                for _ in 0..SE_CHUNK_SIZE {
                    match reader.next_record(false)? {
                        Some(rec) => chunk.push(rec),
                        None => break,
                    }
                }
                if chunk.is_empty() || reader_cancel.load(Ordering::Relaxed) {
                    break;
                }
                if work_tx.send((chunk_id, chunk)).is_err() {
                    break;
                }
                chunk_id += 1;
            }
            Ok(())
        });

        // Current thread writes chunks in deterministic chunk_id order.
        let mut pending: BTreeMap<u64, Vec<u8>> = BTreeMap::new();
        let mut next_id = 0u64;
        let mut write_err: Option<io::Error> = None;
        for (cid, buf, st) in res_rx {
            total_stats.merge(&st);
            if cid == next_id {
                if let Err(e) = out.write_all(&buf) {
                    write_err = Some(e);
                    break;
                }
                next_id += 1;
                while let Some(b) = pending.remove(&next_id) {
                    if let Err(e) = out.write_all(&b) {
                        write_err = Some(e);
                        break;
                    }
                    next_id += 1;
                }
                if write_err.is_some() {
                    break;
                }
            } else {
                pending.insert(cid, buf);
            }
        }
        if let Some(e) = write_err {
            cancel.store(true, Ordering::Relaxed);
            return Err(e);
        }
        for (_, b) in pending {
            if let Err(e) = out.write_all(&b) {
                cancel.store(true, Ordering::Relaxed);
                return Err(e);
            }
        }

        reader_handle.join().expect("reader thread panicked")?;
        Ok(())
    })?;

    Ok(total_stats)
}

/// Estimates mean read length across up to `max_reads` initial reads from `input`.
/// Returns `Ok(None)` when the input is non-seekable stdin (`"-"`) or empty.
pub fn estimate_read_len_for_input(input: &ReadInput, max_reads: usize) -> io::Result<Option<usize>> {
    match input {
        ReadInput::SingleEnd(p) | ReadInput::Interleaved(p) => estimate_read_len(p, max_reads),
        ReadInput::PairedEnd(p1, p2) => {
            if p1 == "-" || p2 == "-" || max_reads == 0 {
                return Ok(None);
            }
            let n1 = (max_reads / 2).max(1);
            let n2 = max_reads.saturating_sub(n1);
            let mut total_bp = 0usize;
            let mut count = 0usize;
            for (path, limit) in [(p1.as_str(), n1), (p2.as_str(), n2)] {
                if limit == 0 {
                    continue;
                }
                let mut reader = FastqReader::open(path)?;
                let mut taken = 0usize;
                while taken < limit {
                    match reader.next_record(false)? {
                        Some(rec) => {
                            if !rec.seq.is_empty() {
                                total_bp += rec.seq.len();
                                count += 1;
                                taken += 1;
                            }
                        }
                        None => break,
                    }
                }
            }
            if count == 0 {
                Ok(None)
            } else {
                Ok(Some((total_bp + count / 2) / count))
            }
        }
    }
}

struct PairReader {
    r1: FastqReader,
    r2: Option<FastqReader>,
}

impl PairReader {
    fn open(p1: &str, p2: Option<&str>) -> io::Result<Self> {
        let r1 = FastqReader::open(p1)?;
        let r2 = match p2 {
            Some(p) => Some(FastqReader::open(p)?),
            None => None,
        };
        Ok(Self { r1, r2 })
    }

    fn next_pair(&mut self) -> io::Result<Option<(FastqRecord, FastqRecord)>> {
        let Some(rec1) = self.r1.next_record(true)? else {
            if let Some(r2) = &mut self.r2 {
                if let Some(extra) = r2.next_record(true)? {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "R2 has extra trailing record '{}' after R1 EOF",
                            String::from_utf8_lossy(&extra.name)
                        ),
                    ));
                }
            }
            return Ok(None);
        };
        let rec2_opt = match &mut self.r2 {
            Some(r2) => r2.next_record(true)?,
            None => self.r1.next_record(true)?,
        };
        let Some(rec2) = rec2_opt else {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unpaired mate at EOF",
            ));
        };
        if rec1.name != rec2.name {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "paired-end mate QNAME mismatch: '{}' vs '{}'",
                    String::from_utf8_lossy(&rec1.name),
                    String::from_utf8_lossy(&rec2.name)
                ),
            ));
        }
        Ok(Some((rec1, rec2)))
    }

    fn read_chunk(&mut self, max_pairs: usize) -> io::Result<Vec<(FastqRecord, FastqRecord)>> {
        let mut chunk = Vec::with_capacity(max_pairs);
        for _ in 0..max_pairs {
            match self.next_pair()? {
                Some(p) => chunk.push(p),
                None => break,
            }
        }
        Ok(chunk)
    }
}

fn run_sam_pe<W: Write + Send>(
    index: &StrobeIndex,
    p1: &str,
    p2: Option<&str>,
    cfg: &MapConfig,
    out: &mut W,
) -> io::Result<MapStats> {
    let threads = cfg.threads.max(1);
    let mut preader = PairReader::open(p1, p2)?;

    // Online insert-size estimation from initial concordant pairs (target: 1,000 concordant pairs).
    let mut bootstrap_chunks: Vec<Vec<(FastqRecord, FastqRecord)>> = Vec::new();
    let mut samples: Vec<i64> = Vec::with_capacity(INSERT_BOOTSTRAP_TARGET);
    let mut bootstrap_pairs = 0usize;
    let init_dist = InsertSizeDist::default();

    while samples.len() < INSERT_BOOTSTRAP_TARGET && bootstrap_pairs < INSERT_BOOTSTRAP_MAX_PAIRS {
        let chunk = preader.read_chunk(PE_CHUNK_SIZE)?;
        if chunk.is_empty() {
            break;
        }
        bootstrap_pairs += chunk.len();
        collect_insert_samples_parallel(&chunk, index, &cfg.align, &init_dist, threads, &mut samples);
        bootstrap_chunks.push(chunk);
    }

    let dist = InsertSizeDist::from_samples(&mut samples);
    let rg_id = cfg.rg.id.as_deref();
    let mut total_stats = MapStats {
        insert_dist: dist,
        ..Default::default()
    };

    if threads == 1 {
        let mut ps = PairScratch::new();
        let mut buf = Vec::with_capacity(256 * 1024);
        for chunk in bootstrap_chunks {
            for (r1, r2) in &chunk {
                let res = map_read_pair(r1, r2, index, &cfg.align, &dist, &mut ps, true);
                record_pair_stats(&mut total_stats, &res);
                format_pe_sam(
                    &mut buf,
                    r1,
                    r2,
                    res.aln1.as_ref(),
                    res.aln2.as_ref(),
                    res.mapq1,
                    res.mapq2,
                    res.proper_pair,
                    index,
                    rg_id,
                    cfg.omit_unmapped,
                );
                if buf.len() >= 192 * 1024 {
                    out.write_all(&buf)?;
                    buf.clear();
                }
            }
        }
        while let Some((r1, r2)) = preader.next_pair()? {
            let res = map_read_pair(&r1, &r2, index, &cfg.align, &dist, &mut ps, true);
            record_pair_stats(&mut total_stats, &res);
            format_pe_sam(
                &mut buf,
                &r1,
                &r2,
                res.aln1.as_ref(),
                res.aln2.as_ref(),
                res.mapq1,
                res.mapq2,
                res.proper_pair,
                index,
                rg_id,
                cfg.omit_unmapped,
            );
            if buf.len() >= 192 * 1024 {
                out.write_all(&buf)?;
                buf.clear();
            }
        }
        if !buf.is_empty() {
            out.write_all(&buf)?;
        }
        return Ok(total_stats);
    }

    let (work_tx, work_rx) =
        mpsc::sync_channel::<(u64, Vec<(FastqRecord, FastqRecord)>)>(threads * 2);
    let (res_tx, res_rx) = mpsc::sync_channel::<(u64, Vec<u8>, MapStats)>(threads * 2);
    let work_rx = Arc::new(Mutex::new(work_rx));
    let cancel = Arc::new(AtomicBool::new(false));

    std::thread::scope(|scope| -> io::Result<()> {
        for _ in 0..threads {
            let rx = Arc::clone(&work_rx);
            let tx = res_tx.clone();
            let worker_cancel = Arc::clone(&cancel);
            scope.spawn(move || {
                let mut ps = PairScratch::new();
                loop {
                    if worker_cancel.load(Ordering::Relaxed) {
                        break;
                    }
                    let item = {
                        let guard = rx.lock().unwrap();
                        guard.recv()
                    };
                    let Ok((chunk_id, pairs)) = item else {
                        break;
                    };
                    if worker_cancel.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut buf = Vec::with_capacity(pairs.len() * 640);
                    let mut st = MapStats::default();
                    for (r1, r2) in &pairs {
                        let res = map_read_pair(r1, r2, index, &cfg.align, &dist, &mut ps, true);
                        record_pair_stats(&mut st, &res);
                        format_pe_sam(
                            &mut buf,
                            r1,
                            r2,
                            res.aln1.as_ref(),
                            res.aln2.as_ref(),
                            res.mapq1,
                            res.mapq2,
                            res.proper_pair,
                            index,
                            rg_id,
                            cfg.omit_unmapped,
                        );
                    }
                    if tx.send((chunk_id, buf, st)).is_err() {
                        break;
                    }
                }
            });
        }
        // Release the outer receiver owner so workers exiting disconnects `work_tx` immediately.
        drop(work_rx);
        drop(res_tx);

        let reader_cancel = Arc::clone(&cancel);
        let reader_handle = scope.spawn(move || -> io::Result<()> {
            let mut chunk_id = 0u64;
            for chunk in bootstrap_chunks {
                if reader_cancel.load(Ordering::Relaxed) {
                    return Ok(());
                }
                if work_tx.send((chunk_id, chunk)).is_err() {
                    return Ok(());
                }
                chunk_id += 1;
            }
            loop {
                if reader_cancel.load(Ordering::Relaxed) {
                    break;
                }
                let chunk = preader.read_chunk(PE_CHUNK_SIZE)?;
                if chunk.is_empty() || reader_cancel.load(Ordering::Relaxed) {
                    break;
                }
                if work_tx.send((chunk_id, chunk)).is_err() {
                    break;
                }
                chunk_id += 1;
            }
            Ok(())
        });

        let mut pending: BTreeMap<u64, Vec<u8>> = BTreeMap::new();
        let mut next_id = 0u64;
        let mut write_err: Option<io::Error> = None;
        for (cid, buf, st) in res_rx {
            total_stats.merge(&st);
            if cid == next_id {
                if let Err(e) = out.write_all(&buf) {
                    write_err = Some(e);
                    break;
                }
                next_id += 1;
                while let Some(b) = pending.remove(&next_id) {
                    if let Err(e) = out.write_all(&b) {
                        write_err = Some(e);
                        break;
                    }
                    next_id += 1;
                }
                if write_err.is_some() {
                    break;
                }
            } else {
                pending.insert(cid, buf);
            }
        }
        if let Some(e) = write_err {
            cancel.store(true, Ordering::Relaxed);
            return Err(e);
        }
        for (_, b) in pending {
            if let Err(e) = out.write_all(&b) {
                cancel.store(true, Ordering::Relaxed);
                return Err(e);
            }
        }

        reader_handle.join().expect("reader thread panicked")?;
        Ok(())
    })?;

    Ok(total_stats)
}

fn collect_insert_samples_parallel(
    chunk: &[(FastqRecord, FastqRecord)],
    index: &StrobeIndex,
    cfg: &AlignConfig,
    init_dist: &InsertSizeDist,
    threads: usize,
    samples: &mut Vec<i64>,
) {
    let slice_len = (chunk.len() + threads - 1) / threads;
    let per_thread: Vec<Vec<i64>> = std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for sub in chunk.chunks(slice_len.max(1)) {
            handles.push(scope.spawn(move || {
                let mut ps = PairScratch::new();
                let mut local = Vec::new();
                for (r1, r2) in sub {
                    let res = map_read_pair(r1, r2, index, cfg, init_dist, &mut ps, false);
                    if let (Some(a1), Some(a2)) = (res.aln1, res.aln2) {
                        if a1.ref_id == a2.ref_id
                            && a1.is_rev != a2.is_rev
                            && res.mapq1 >= 20
                        {
                            let left = a1.pos.min(a2.pos) as i64;
                            let right = a1.ref_end.max(a2.ref_end) as i64;
                            let tlen = right - left;
                            if tlen > 0 && tlen <= 2000 {
                                local.push(tlen);
                            }
                        }
                    }
                }
                local
            }));
        }
        handles
            .into_iter()
            .map(|h| h.join().expect("insert bootstrap worker panicked"))
            .collect()
    });
    for v in per_thread {
        samples.extend_from_slice(&v);
    }
}

#[inline]
fn record_pair_stats(stats: &mut MapStats, res: &PairResult) {
    stats.total_reads += 2;
    if res.aln1.is_some() {
        stats.mapped_reads += 1;
    }
    if res.aln2.is_some() {
        stats.mapped_reads += 1;
    }
    if res.proper_pair && res.aln1.is_some() && res.aln2.is_some() {
        stats.proper_pairs += 1;
    }
    if res.rescued {
        stats.rescued_mates += 1;
    }
}

fn run_aemb_se<W: Write + Send>(
    index: &StrobeIndex,
    path: &str,
    cfg: &MapConfig,
    out: &mut W,
) -> io::Result<MapStats> {
    let threads = cfg.threads.max(1);
    let mut reader = FastqReader::open(path)?;
    let n_refs = index.refs.len();
    let mut total_counts = vec![0.0f64; n_refs];
    let mut stats = MapStats::default();

    if threads == 1 {
        let mut scratch = AlignScratch::new();
        while let Some(rec) = reader.next_record(false)? {
            stats.total_reads += 1;
            stats.mapped_reads +=
                aemb_single(&rec, index, &cfg.align, &mut scratch, &mut total_counts);
        }
    } else {
        let (work_tx, work_rx) = mpsc::sync_channel::<Vec<FastqRecord>>(threads * 2);
        let work_rx = Arc::new(Mutex::new(work_rx));

        let per_thread: Vec<(Vec<f64>, u64, u64)> =
            std::thread::scope(|scope| -> io::Result<Vec<(Vec<f64>, u64, u64)>> {
                let mut handles = Vec::with_capacity(threads);
                for _ in 0..threads {
                    let rx = Arc::clone(&work_rx);
                    handles.push(scope.spawn(move || {
                        let mut scratch = AlignScratch::new();
                        let mut local_counts = vec![0.0f64; n_refs];
                        let mut tot = 0u64;
                        let mut mapped = 0u64;
                        loop {
                            let item = {
                                let guard = rx.lock().unwrap();
                                guard.recv()
                            };
                            let Ok(recs) = item else {
                                break;
                            };
                            for rec in &recs {
                                tot += 1;
                                mapped += aemb_single(
                                    rec,
                                    index,
                                    &cfg.align,
                                    &mut scratch,
                                    &mut local_counts,
                                );
                            }
                        }
                        (local_counts, tot, mapped)
                    }));
                }
                drop(work_rx);

                let reader_res: io::Result<()> = (|| {
                    loop {
                        let mut chunk = Vec::with_capacity(SE_CHUNK_SIZE);
                        for _ in 0..SE_CHUNK_SIZE {
                            match reader.next_record(false)? {
                                Some(rec) => chunk.push(rec),
                                None => break,
                            }
                        }
                        if chunk.is_empty() {
                            break;
                        }
                        if work_tx.send(chunk).is_err() {
                            break;
                        }
                    }
                    Ok(())
                })();
                drop(work_tx);
                let collected: Vec<_> = handles
                    .into_iter()
                    .map(|h| h.join().expect("aemb se worker panicked"))
                    .collect();
                reader_res?;
                Ok(collected)
            })?;

        for (lc, tot, mapped) in per_thread {
            stats.total_reads += tot;
            stats.mapped_reads += mapped;
            for (dst, src) in total_counts.iter_mut().zip(lc.iter()) {
                *dst += *src;
            }
        }
    }

    write_aemb_table(index, &total_counts, out)?;
    Ok(stats)
}

fn run_aemb_pe<W: Write + Send>(
    index: &StrobeIndex,
    p1: &str,
    p2: Option<&str>,
    cfg: &MapConfig,
    out: &mut W,
) -> io::Result<MapStats> {
    let threads = cfg.threads.max(1);
    let mut preader = PairReader::open(p1, p2)?;
    let n_refs = index.refs.len();
    let mut total_counts = vec![0.0f64; n_refs];
    let mut stats = MapStats::default();

    if threads == 1 {
        let mut ps = PairScratch::new();
        while let Some((r1, r2)) = preader.next_pair()? {
            stats.total_reads += 2;
            let (m, pp) = aemb_pair(&r1, &r2, index, &cfg.align, &mut ps, &mut total_counts);
            stats.mapped_reads += m;
            stats.proper_pairs += pp;
        }
    } else {
        let (work_tx, work_rx) =
            mpsc::sync_channel::<Vec<(FastqRecord, FastqRecord)>>(threads * 2);
        let work_rx = Arc::new(Mutex::new(work_rx));

        let per_thread: Vec<(Vec<f64>, u64, u64, u64)> =
            std::thread::scope(|scope| -> io::Result<Vec<(Vec<f64>, u64, u64, u64)>> {
                let mut handles = Vec::with_capacity(threads);
                for _ in 0..threads {
                    let rx = Arc::clone(&work_rx);
                    handles.push(scope.spawn(move || {
                        let mut ps = PairScratch::new();
                        let mut local_counts = vec![0.0f64; n_refs];
                        let mut tot = 0u64;
                        let mut mapped = 0u64;
                        let mut proper = 0u64;
                        loop {
                            let item = {
                                let guard = rx.lock().unwrap();
                                guard.recv()
                            };
                            let Ok(pairs) = item else {
                                break;
                            };
                            for (r1, r2) in &pairs {
                                tot += 2;
                                let (m, pp) = aemb_pair(
                                    r1,
                                    r2,
                                    index,
                                    &cfg.align,
                                    &mut ps,
                                    &mut local_counts,
                                );
                                mapped += m;
                                proper += pp;
                            }
                        }
                        (local_counts, tot, mapped, proper)
                    }));
                }
                drop(work_rx);

                let reader_res: io::Result<()> = (|| {
                    loop {
                        let chunk = preader.read_chunk(PE_CHUNK_SIZE)?;
                        if chunk.is_empty() {
                            break;
                        }
                        if work_tx.send(chunk).is_err() {
                            break;
                        }
                    }
                    Ok(())
                })();
                drop(work_tx);
                let collected: Vec<_> = handles
                    .into_iter()
                    .map(|h| h.join().expect("aemb pe worker panicked"))
                    .collect();
                reader_res?;
                Ok(collected)
            })?;

        for (lc, tot, mapped, proper) in per_thread {
            stats.total_reads += tot;
            stats.mapped_reads += mapped;
            stats.proper_pairs += proper;
            for (dst, src) in total_counts.iter_mut().zip(lc.iter()) {
                *dst += *src;
            }
        }
    }

    write_aemb_table(index, &total_counts, out)?;
    Ok(stats)
}

fn write_aemb_table<W: Write>(
    index: &StrobeIndex,
    mapped_bases: &[f64],
    out: &mut W,
) -> io::Result<()> {
    for (r, &bases) in index.refs.iter().zip(mapped_bases.iter()) {
        let depth = if r.len > 0 {
            bases / (r.len as f64)
        } else {
            0.0
        };
        writeln!(out, "{}\t{:.6}", r.name, depth)?;
    }
    Ok(())
}
