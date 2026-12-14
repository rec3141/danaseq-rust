//! Stage 1 (minimizer all-vs-all seed chaining, dovetail & containment detection)
//! and Stage 2 (strain-aware informative-SNP overlap filtering).

use std::thread;

use crate::align::{align_anchored_overlap, unpack_diff};
use crate::io::{base_to_2bit, ReadRecord};
use crate::minimizer::MinimizerIndex;

/// Classification of an overlap between read `q` and oriented read `t`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OverlapKind {
    /// Suffix of `q` overlaps prefix of oriented `t` (`q+ -> t±`).
    DovetailQtoT,
    /// Suffix of oriented `t` overlaps prefix of `q` (`t± -> q+`).
    DovetailTtoQ,
    /// `q` is fully contained inside `t`.
    QContainedInT,
    /// `t` is fully contained inside `q`.
    TContainedInQ,
    /// Internal match with large overhangs on both ends (not valid for OLC).
    Internal,
}

/// A verified read-to-read overlap.
#[derive(Clone, Debug)]
pub struct Overlap {
    pub q_id: u32,
    pub t_id: u32,
    pub q_len: u32,
    pub t_len: u32,
    pub q_s: u32,
    pub q_e: u32,
    /// Overlap coordinates in oriented `t` (`t+` if `!rev`, `rc(t)` if `rev`).
    pub t_s: u32,
    pub t_e: u32,
    pub rev: bool,
    pub ovl_len: u32,
    pub identity: f32,
    pub kind: OverlapKind,
    pub snp_conflicts: u32,
}

/// Containment link attaching a removed contained read to its container read for consensus/depth.
#[derive(Clone, Copy, Debug)]
pub struct ContainedAttachment {
    pub contained_id: u32,
    pub container_id: u32,
    /// Approximate start offset of `contained` within forward `container`.
    pub offset_in_container: i32,
    /// Relative orientation (`true` if `contained` is reverse-complemented relative to `container+`).
    pub rev: bool,
    pub identity: f32,
}

/// Parameters controlling overlap discovery, containment, and SNP filtering.
#[derive(Clone, Debug)]
pub struct OverlapParams {
    pub min_overlap: usize,
    pub min_id: f32,
    pub contain_id: f32,
    pub snp_filter: bool,
    pub min_snp_allele_depth: u32,
    pub max_snp_conflicts: u32,
    pub threads: usize,
}

impl Default for OverlapParams {
    fn default() -> Self {
        Self {
            min_overlap: 2000,
            min_id: 0.97,
            contain_id: 0.995,
            snp_filter: false,
            min_snp_allele_depth: 3,
            max_snp_conflicts: 1,
            threads: 2,
        }
    }
}

/// Summary statistics emitted by Stages 1 & 2.
#[derive(Clone, Debug, Default)]
pub struct OverlapStageStats {
    pub raw_overlaps: usize,
    pub snp_informative_sites: usize,
    pub snp_rejected_overlaps: usize,
    pub contained_reads: usize,
    pub surviving_dovetail_overlaps: usize,
}

/// Classifies an overlap geometry `(q_s..q_e)` on `q` (`q_len`) and `(t_s..t_e)` on oriented `t` (`t_len`)
/// into dovetail, containment, or internal match.
pub fn classify_overlap_geometry(
    q_s: usize,
    q_e: usize,
    q_len: usize,
    t_s: usize,
    t_e: usize,
    t_len: usize,
    min_overlap: usize,
) -> (OverlapKind, usize, usize, usize, usize, usize) {
    let ext_l = q_s.min(t_s);
    let ext_r = (q_len.saturating_sub(q_e)).min(t_len.saturating_sub(t_e));

    let q_ovl_s = q_s - ext_l;
    let q_ovl_e = q_e + ext_r;
    let t_ovl_s = t_s - ext_l;
    let t_ovl_e = t_e + ext_r;

    let q_span = q_ovl_e.saturating_sub(q_ovl_s);
    let t_span = t_ovl_e.saturating_sub(t_ovl_s);
    let ovl_len = (q_span + t_span) / 2;

    if ovl_len < min_overlap {
        return (OverlapKind::Internal, q_ovl_s, q_ovl_e, t_ovl_s, t_ovl_e, ovl_len);
    }

    // Reject alignments with excessive indel distortion between query and target spans.
    if q_span.abs_diff(t_span) * 100 > ovl_len * 18 + 200 {
        return (OverlapKind::Internal, q_ovl_s, q_ovl_e, t_ovl_s, t_ovl_e, ovl_len);
    }

    // Both ends of the chained seed region must approach a read boundary.
    let max_oh = (ovl_len / 8).max(300).min(1200);
    if ext_l > max_oh || ext_r > max_oh {
        return (OverlapKind::Internal, q_ovl_s, q_ovl_e, t_ovl_s, t_ovl_e, ovl_len);
    }

    let q_left = q_ovl_s;
    let q_right = q_len - q_ovl_e;
    let t_left = t_ovl_s;
    let t_right = t_len - t_ovl_e;

    // Containment margin: tiny overhangs (<= 50 bp) at both ends indicate containment.
    let contain_tol = 50usize;
    let q_in_t = q_left <= contain_tol && q_right <= contain_tol;
    let t_in_q = t_left <= contain_tol && t_right <= contain_tol;

    let kind = if q_in_t && t_in_q {
        if q_len >= t_len {
            OverlapKind::TContainedInQ
        } else {
            OverlapKind::QContainedInT
        }
    } else if q_in_t {
        OverlapKind::QContainedInT
    } else if t_in_q {
        OverlapKind::TContainedInQ
    } else if q_left > t_left && t_right > q_right {
        OverlapKind::DovetailQtoT
    } else if t_left > q_left && q_right > t_right {
        OverlapKind::DovetailTtoQ
    } else {
        OverlapKind::Internal
    };

    (kind, q_ovl_s, q_ovl_e, t_ovl_s, t_ovl_e, ovl_len)
}

/// Collinear seed chaining DP (minimap2-style banded lookback) returning the best chain's anchors.
fn chain_anchors(anchors: &[(u32, u32)], min_chain_seeds: usize) -> Vec<(u32, u32)> {
    let n = anchors.len();
    if n < min_chain_seeds {
        return Vec::new();
    }

    let mut scores = vec![15i32; n];
    let mut prev = vec![u32::MAX; n];
    let mut best_score = 15i32;
    let mut best_end = 0usize;

    const MAX_LOOKBACK: usize = 28;
    const MAX_GAP: u32 = 2500;

    for i in 0..n {
        let (qi, ti) = anchors[i];
        let mut best_i = 15i32;
        let mut best_p = u32::MAX;
        let start_j = i.saturating_sub(MAX_LOOKBACK);
        for j in (start_j..i).rev() {
            let (qj, tj) = anchors[j];
            if qi <= qj || ti <= tj {
                continue;
            }
            let dq = qi - qj;
            if dq > MAX_GAP {
                break;
            }
            let dt = ti - tj;
            if dt > MAX_GAP {
                continue;
            }
            let dd = dq.abs_diff(dt);
            let max_dd = (dq.max(dt) / 5).max(160);
            if dd > max_dd {
                continue;
            }
            let gain = dq.min(dt).min(17) as i32;
            let gap_pen = (dd as i32) / 12 + ((dq.max(dt) as i32) / 250);
            let sc = scores[j] + gain - gap_pen;
            if sc > best_i {
                best_i = sc;
                best_p = j as u32;
            }
        }
        scores[i] = best_i;
        prev[i] = best_p;
        if best_i > best_score {
            best_score = best_i;
            best_end = i;
        }
    }

    let mut chain = Vec::new();
    let mut cur = best_end;
    loop {
        chain.push(anchors[cur]);
        if prev[cur] == u32::MAX {
            break;
        }
        cur = prev[cur] as usize;
    }
    chain.reverse();

    if chain.len() < min_chain_seeds {
        Vec::new()
    } else {
        chain
    }
}

/// Internal overlap record optionally carrying Stage 2 packed diffs.
struct RawOverlapWithDiffs {
    ovl: Overlap,
    q_diffs: Vec<u32>,
    t_diffs: Vec<u32>,
}

/// Runs Stage 1 (all-vs-all minimizer overlap discovery) and Stage 2 (optional SNP filtering
/// and containment removal).
///
/// Returns `(dovetail_overlaps, contained_flags, contained_attachments, stats)`.
pub fn find_and_filter_overlaps(
    reads: &[ReadRecord],
    index: &MinimizerIndex,
    params: &OverlapParams,
) -> (
    Vec<Overlap>,
    Vec<bool>,
    Vec<ContainedAttachment>,
    OverlapStageStats,
) {
    let n_reads = reads.len();
    let mut stats = OverlapStageStats::default();
    if n_reads < 2 {
        return (Vec::new(), vec![false; n_reads], Vec::new(), stats);
    }

    let n_threads = params.threads.max(1).min(n_reads);
    let min_seeds = (params.min_overlap / 400).max(5).min(12);
    let collect_diffs = params.snp_filter;

    // Stage 1: parallel all-vs-all querying (only pairs with t_id > q_id to avoid duplicate work).
    let next_q = std::sync::atomic::AtomicUsize::new(0);
    let mut thread_results: Vec<Vec<RawOverlapWithDiffs>> = (0..n_threads).map(|_| Vec::new()).collect();

    thread::scope(|s| {
        for slot in thread_results.iter_mut() {
            let next_q = &next_q;
            s.spawn(move || {
                // Reusable scratch buffers per worker thread.
                // Each hit is `(target_id_strand, q_pos, t_view_pos)`.
                let mut hits: Vec<(u32, u32, u32)> = Vec::with_capacity(8192);
                let mut anchors: Vec<(u32, u32)> = Vec::with_capacity(512);

                loop {
                    let q_id = next_q.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if q_id >= n_reads {
                        break;
                    }
                    let q_seq = &reads[q_id].seq;
                    let q_len = q_seq.len();
                    let q_mins = &index.read_mins[q_id];
                    if q_mins.len() < min_seeds {
                        continue;
                    }

                    hits.clear();
                    for m in q_mins {
                        let postings = index.lookup(m.hash);
                        if postings.is_empty() {
                            continue;
                        }
                        // Postings are sorted by read_id; binary search for first `read_id > q_id`.
                        let start_idx = postings.partition_point(|p| (p.read_id as usize) <= q_id);
                        for p in &postings[start_idx..] {
                            let t_id = p.read_id as usize;
                            let rel_strand = m.strand ^ p.strand();
                            let t_len = reads[t_id].seq.len() as u32;
                            let t_view_pos = if rel_strand == 0 {
                                p.pos()
                            } else {
                                t_len.saturating_sub(1).saturating_sub(p.pos())
                            };
                            let key = (p.read_id << 1) | (rel_strand as u32);
                            hits.push((key, m.pos, t_view_pos));
                        }
                    }

                    if hits.len() < min_seeds {
                        continue;
                    }

                    hits.sort_unstable_by_key(|&(k, qp, tp)| (k, qp, tp));

                    // Process each `(t_id, rel_strand)` group.
                    let mut i = 0usize;
                    while i < hits.len() {
                        let key = hits[i].0;
                        let mut j = i + 1;
                        while j < hits.len() && hits[j].0 == key {
                            j += 1;
                        }
                        if j - i >= min_seeds {
                            let t_id = (key >> 1) as usize;
                            let rev = (key & 1) == 1;
                            let t_seq = &reads[t_id].seq;
                            let t_len = t_seq.len();

                            anchors.clear();
                            let mut prev_pair = (u32::MAX, u32::MAX);
                            for &(_, qp, tp) in &hits[i..j] {
                                if (qp, tp) != prev_pair {
                                    anchors.push((qp, tp));
                                    prev_pair = (qp, tp);
                                }
                            }

                            // Extract primary chain (and check for a secondary wrap-around chain on small circles).
                            let chain = chain_anchors(&anchors, min_seeds);
                            if !chain.is_empty() {
                                let q_s = chain[0].0 as usize;
                                let t_s = chain[0].1 as usize;
                                let q_e = chain[chain.len() - 1].0 as usize;
                                let t_e = chain[chain.len() - 1].1 as usize;

                                let (kind, q_ovl_s, q_ovl_e, t_ovl_s, t_ovl_e, ovl_len) =
                                    classify_overlap_geometry(
                                        q_s,
                                        q_e,
                                        q_len,
                                        t_s,
                                        t_e,
                                        t_len,
                                        params.min_overlap,
                                    );

                                if kind != OverlapKind::Internal {
                                    let aln = align_anchored_overlap(
                                        q_seq,
                                        t_seq,
                                        rev,
                                        &chain,
                                        q_ovl_s,
                                        q_ovl_e,
                                        t_ovl_s,
                                        t_ovl_e,
                                        collect_diffs,
                                    );
                                    if aln.identity >= params.min_id {
                                        slot.push(RawOverlapWithDiffs {
                                            ovl: Overlap {
                                                q_id: q_id as u32,
                                                t_id: t_id as u32,
                                                q_len: q_len as u32,
                                                t_len: t_len as u32,
                                                q_s: q_ovl_s as u32,
                                                q_e: q_ovl_e as u32,
                                                t_s: t_ovl_s as u32,
                                                t_e: t_ovl_e as u32,
                                                rev,
                                                ovl_len: ovl_len as u32,
                                                identity: aln.identity,
                                                kind,
                                                snp_conflicts: 0,
                                            },
                                            q_diffs: aln.q_diffs,
                                            t_diffs: aln.t_diffs,
                                        });
                                    }
                                }
                            }
                        }
                        i = j;
                    }
                }
            });
        }
    });

    let mut raw: Vec<RawOverlapWithDiffs> = thread_results.into_iter().flatten().collect();
    // Deterministic ordering across thread schedules.
    raw.sort_unstable_by_key(|r| (r.ovl.q_id, r.ovl.t_id, r.ovl.rev));
    stats.raw_overlaps = raw.len();

    // Stage 2: Informative-SNP overlap filtering when `--snp-filter` is enabled.
    let mut rejected = vec![false; raw.len()];
    let mut snp_checked = vec![0u32; raw.len()];
    if params.snp_filter && !raw.is_empty() {
        let (informative_sites, rejected_flags, conflict_counts, checked_counts) =
            run_snp_overlap_filter(reads, &raw, params);
        stats.snp_informative_sites = informative_sites;
        snp_checked = checked_counts;
        for (idx, (&rej, &conf)) in rejected_flags.iter().zip(conflict_counts.iter()).enumerate() {
            raw[idx].ovl.snp_conflicts = conf;
            if rej {
                rejected[idx] = true;
                stats.snp_rejected_overlaps += 1;
            }
        }
    }

    // Drop diff payloads immediately after Stage 2 to keep peak RSS low.
    let mut surviving_with_checked: Vec<(Overlap, u32)> = raw
        .into_iter()
        .zip(rejected.into_iter())
        .zip(snp_checked.into_iter())
        .filter_map(|((r, rej), chk)| if rej { None } else { Some((r.ovl, chk)) })
        .collect();

    // When `--snp-filter` is active, apply strict 0-conflict preference on sparse SNP regions:
    // if a read end already has >= 3 zero-conflict neighbors that matched at >= 1 informative SNP,
    // reject any 1-conflict overlap touching that end where `checked <= 4` (100%-25% conflict rate).
    if params.snp_filter && !surviving_with_checked.is_empty() {
        let mut zero_conf_support = vec![0u32; n_reads * 2];
        for (o, chk) in &surviving_with_checked {
            if o.snp_conflicts == 0 && *chk >= 1 {
                // Count support on both ends for containment, or the participating end for dovetail.
                match o.kind {
                    OverlapKind::DovetailQtoT => {
                        zero_conf_support[(2 * o.q_id) as usize] += 1; // q suffix
                        let t_end = if !o.rev { 2 * o.t_id + 1 } else { 2 * o.t_id };
                        zero_conf_support[t_end as usize] += 1; // t prefix
                    }
                    OverlapKind::DovetailTtoQ => {
                        zero_conf_support[(2 * o.q_id + 1) as usize] += 1; // q prefix
                        let t_end = if !o.rev { 2 * o.t_id } else { 2 * o.t_id + 1 };
                        zero_conf_support[t_end as usize] += 1; // t suffix
                    }
                    OverlapKind::QContainedInT | OverlapKind::TContainedInQ => {
                        zero_conf_support[(2 * o.q_id) as usize] += 1;
                        zero_conf_support[(2 * o.q_id + 1) as usize] += 1;
                        zero_conf_support[(2 * o.t_id) as usize] += 1;
                        zero_conf_support[(2 * o.t_id + 1) as usize] += 1;
                    }
                    OverlapKind::Internal => {}
                }
            }
        }
        let before = surviving_with_checked.len();
        surviving_with_checked.retain(|(o, chk)| {
            if o.snp_conflicts == 1 && *chk <= 4 {
                let (q_end, t_end) = match o.kind {
                    OverlapKind::DovetailQtoT => (
                        (2 * o.q_id) as usize,
                        if !o.rev { (2 * o.t_id + 1) as usize } else { (2 * o.t_id) as usize },
                    ),
                    OverlapKind::DovetailTtoQ => (
                        (2 * o.q_id + 1) as usize,
                        if !o.rev { (2 * o.t_id) as usize } else { (2 * o.t_id + 1) as usize },
                    ),
                    _ => ((2 * o.q_id) as usize, (2 * o.t_id) as usize),
                };
                if zero_conf_support[q_end] >= 3 || zero_conf_support[t_end] >= 3 {
                    return false;
                }
            }
            true
        });
        stats.snp_rejected_overlaps += before - surviving_with_checked.len();
    }

    // Containment removal on surviving (SNP-consistent) overlaps.
    // Reads are sorted by descending length, so `q_id < t_id` implies `q_len >= t_len`.
    let mut best_container: Vec<Option<ContainedAttachment>> = vec![None; n_reads];
    for (ovl, chk) in &surviving_with_checked {
        // When `--snp-filter` is enabled, absorb contained reads only when they have 0 SNP
        // conflicts (or <= 1 conflict across >= 10 checked SNPs), preventing sparse-SNP
        // cross-strain absorption while cleanly absorbing same-strain contained reads.
        let snp_safe_contain = !params.snp_filter
            || ovl.snp_conflicts == 0
            || (ovl.snp_conflicts == 1 && *chk >= 10);
        let qualifies_contain = snp_safe_contain
            && (ovl.identity >= params.contain_id
                || (params.snp_filter && ovl.identity >= params.min_id));
        if !qualifies_contain {
            continue;
        }
        match ovl.kind {
            OverlapKind::TContainedInQ => {
                // `t` is contained inside `q` (`q_len >= t_len`).
                let cid = ovl.t_id as usize;
                let offset = ovl.q_s as i32 - ovl.t_s as i32;
                let better = match best_container[cid] {
                    None => true,
                    Some(prev) => {
                        ovl.q_len > reads[prev.container_id as usize].seq.len() as u32
                            || (ovl.q_len == reads[prev.container_id as usize].seq.len() as u32
                                && ovl.identity > prev.identity)
                    }
                };
                if better {
                    best_container[cid] = Some(ContainedAttachment {
                        contained_id: ovl.t_id,
                        container_id: ovl.q_id,
                        offset_in_container: offset,
                        rev: ovl.rev,
                        identity: ovl.identity,
                    });
                }
            }
            OverlapKind::QContainedInT => {
                // Rare case when `q_len == t_len` or slight indel makes `q` shorter in aligned span.
                let cid = ovl.q_id as usize;
                // Compute offset of `q` inside forward `t`.
                let offset = if !ovl.rev {
                    ovl.t_s as i32 - ovl.q_s as i32
                } else {
                    // `q` matches `rc(t)` at `[t_s, t_e)` -> on forward `t`, starts at `t_len - t_e`.
                    (ovl.t_len as i32 - ovl.t_e as i32) - (ovl.q_len as i32 - ovl.q_e as i32)
                };
                let better = match best_container[cid] {
                    None => true,
                    Some(prev) => ovl.identity > prev.identity,
                };
                if better {
                    best_container[cid] = Some(ContainedAttachment {
                        contained_id: ovl.q_id,
                        container_id: ovl.t_id,
                        offset_in_container: offset,
                        rev: ovl.rev,
                        identity: ovl.identity,
                    });
                }
            }
            _ => {}
        }
    }

    // Resolve transitive containment chains (`A` in `B` in `C` -> `A` attached to non-contained root `C`),
    // breaking any equal-length cycles deterministically by keeping the lowest read_id uncontained.
    let mut is_contained = vec![false; n_reads];
    for i in 0..n_reads {
        if best_container[i].is_some() {
            is_contained[i] = true;
        }
    }
    // Ensure no containment cycle leaves all members marked contained.
    for i in 0..n_reads {
        if !is_contained[i] {
            continue;
        }
        let mut cur = i;
        let mut steps = 0usize;
        while let Some(att) = best_container[cur] {
            let next = att.container_id as usize;
            if next == i || steps > n_reads {
                // Break cycle at lowest read ID.
                is_contained[i] = false;
                best_container[i] = None;
                break;
            }
            if !is_contained[next] {
                break;
            }
            cur = next;
            steps += 1;
        }
    }

    // Flatten containment attachments onto their root non-contained container read.
    let mut attachments = Vec::new();
    for i in 0..n_reads {
        if !is_contained[i] {
            continue;
        }
        let mut cur = i;
        let mut total_offset: i32 = 0;
        let mut total_rev = false;
        let mut base_id = 1.0f32;
        let mut depth = 0usize;
        while let Some(att) = best_container[cur] {
            if depth == 0 {
                base_id = att.identity;
            }
            let parent = att.container_id as usize;
            if !att.rev {
                total_offset += att.offset_in_container;
            } else {
                // Reflect offset into parent's coordinate frame.
                let cur_len = reads[cur].seq.len() as i32;
                let sub_end = total_offset + reads[i].seq.len() as i32;
                total_offset = att.offset_in_container + (cur_len - sub_end);
                total_rev = !total_rev;
            }
            cur = parent;
            depth += 1;
            if !is_contained[cur] || depth > 64 {
                break;
            }
        }
        if !is_contained[cur] {
            attachments.push(ContainedAttachment {
                contained_id: i as u32,
                container_id: cur as u32,
                offset_in_container: total_offset,
                rev: total_rev,
                identity: base_id,
            });
        } else {
            is_contained[i] = false;
        }
    }
    stats.contained_reads = is_contained.iter().filter(|&&c| c).count();

    // Keep dovetail overlaps whose endpoints are both non-contained reads.
    let dovetails: Vec<Overlap> = surviving_with_checked
        .into_iter()
        .map(|(o, _)| o)
        .filter(|o| {
            matches!(o.kind, OverlapKind::DovetailQtoT | OverlapKind::DovetailTtoQ)
                && !is_contained[o.q_id as usize]
                && !is_contained[o.t_id as usize]
        })
        .collect();
    stats.surviving_dovetail_overlaps = dovetails.len();

    (dovetails, is_contained, attachments, stats)
}

/// Runs Stage 2 per-read pileup SNP detection and overlap disagreement counting in parallel.
///
/// For each read `r`, piles up all overlapping neighbors onto `r`'s base coordinates to call
/// informative biallelic SNP sites (`allele1 >= min_depth && allele2 >= min_depth`, MAF >= 8%,
/// third allele <= max(1, allele2 / 3)). Any overlap disagreeing on `> max_snp_conflicts`
/// (default `>= 2`) informative sites from either endpoint read is rejected.
fn run_snp_overlap_filter(
    reads: &[ReadRecord],
    raw: &[RawOverlapWithDiffs],
    params: &OverlapParams,
) -> (usize, Vec<bool>, Vec<u32>, Vec<u32>) {
    let n_reads = reads.len();
    let n_ovls = raw.len();

    // Build adjacency list per read: `(ovl_idx, is_q_side)`.
    let mut adj: Vec<Vec<(u32, bool)>> = vec![Vec::new(); n_reads];
    for (idx, r) in raw.iter().enumerate() {
        adj[r.ovl.q_id as usize].push((idx as u32, true));
        adj[r.ovl.t_id as usize].push((idx as u32, false));
    }

    let n_threads = params.threads.max(1).min(n_reads.max(1));
    let next_r = std::sync::atomic::AtomicUsize::new(0);
    let min_allele_depth = params.min_snp_allele_depth.max(2);
    let max_conflicts = params.max_snp_conflicts;

    // Each thread collects `(ovl_idx, conflicts, checked_snps)` updates and total SNP site count.
    let mut thread_updates: Vec<(usize, Vec<(u32, u32, u32)>)> =
        (0..n_threads).map(|_| (0usize, Vec::new())).collect();

    thread::scope(|s| {
        for slot in thread_updates.iter_mut() {
            let next_r = &next_r;
            let adj = &adj;
            s.spawn(move || {
                let mut cov_diff: Vec<i32> = Vec::new();
                let mut counts: Vec<[u32; 4]> = Vec::new();
                let mut snps: Vec<(u32, u8, u8)> = Vec::new(); // (pos, allele1, allele2)

                loop {
                    let rid = next_r.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if rid >= n_reads {
                        break;
                    }
                    let neighbors = &adj[rid];
                    if neighbors.len() < (min_allele_depth as usize) * 2 - 1 {
                        continue;
                    }

                    let r_seq = &reads[rid].seq;
                    let r_len = r_seq.len();

                    // Difference array for O(L) coverage computation.
                    cov_diff.clear();
                    cov_diff.resize(r_len + 1, 0i32);

                    for &(ovl_idx, is_q) in neighbors {
                        let o = &raw[ovl_idx as usize].ovl;
                        let (s_pos, e_pos) = if is_q {
                            (o.q_s as usize, o.q_e as usize)
                        } else if !o.rev {
                            (o.t_s as usize, o.t_e as usize)
                        } else {
                            (
                                (o.t_len - o.t_e) as usize,
                                (o.t_len - o.t_s) as usize,
                            )
                        };
                        let s_pos = s_pos.min(r_len);
                        let e_pos = e_pos.min(r_len);
                        if s_pos < e_pos {
                            cov_diff[s_pos] += 1;
                            cov_diff[e_pos] -= 1;
                        }
                    }

                    counts.clear();
                    counts.resize(r_len, [0u32; 4]);
                    let mut running = 0i32;
                    for p in 0..r_len {
                        running += cov_diff[p];
                        let rb = base_to_2bit(r_seq[p]);
                        if rb < 4 {
                            // Self read (+1) plus all covering neighbors (by default matching `r_seq[p]`).
                            counts[p][rb as usize] = (running.max(0) as u32) + 1;
                        }
                    }

                    // Apply substitution and gap-mask adjustments from every overlapping neighbor.
                    for &(ovl_idx, is_q) in neighbors {
                        let entry = &raw[ovl_idx as usize];
                        let diffs = if is_q { &entry.q_diffs } else { &entry.t_diffs };
                        for &packed in diffs {
                            let (pos_u32, alt_code) = unpack_diff(packed);
                            let p = pos_u32 as usize;
                            if p >= r_len {
                                continue;
                            }
                            let rb = base_to_2bit(r_seq[p]);
                            if rb < 4 {
                                counts[p][rb as usize] = counts[p][rb as usize].saturating_sub(1);
                            }
                            if alt_code < 4 {
                                counts[p][alt_code as usize] += 1;
                            }
                        }
                    }

                    // Identify informative biallelic SNP columns on read `rid`.
                    snps.clear();
                    for p in 0..r_len {
                        let c = counts[p];
                        let total = c[0] + c[1] + c[2] + c[3];
                        if total < min_allele_depth * 2 {
                            continue;
                        }
                        // Sort the 4 alleles descending by count.
                        let mut order = [(c[0], 0u8), (c[1], 1u8), (c[2], 2u8), (c[3], 3u8)];
                        order.sort_unstable_by(|a, b| b.0.cmp(&a.0));
                        let (c1, a1) = order[0];
                        let (c2, a2) = order[1];
                        let c3 = order[2].0;

                        if c1 >= min_allele_depth
                            && c2 >= min_allele_depth
                            && (c2 as u64) * 100 >= (total as u64) * 8
                            && c3 <= (c2 / 3).max(1)
                        {
                            snps.push((p as u32, a1, a2));
                        }
                    }

                    if snps.is_empty() {
                        continue;
                    }
                    slot.0 += snps.len();

                    // Count informative SNP disagreements for every overlapping neighbor of `rid`.
                    for &(ovl_idx, is_q) in neighbors {
                        let entry = &raw[ovl_idx as usize];
                        let o = &entry.ovl;
                        let (s_pos, e_pos) = if is_q {
                            (o.q_s, o.q_e)
                        } else if !o.rev {
                            (o.t_s, o.t_e)
                        } else {
                            (o.t_len - o.t_e, o.t_len - o.t_s)
                        };
                        let diffs = if is_q { &entry.q_diffs } else { &entry.t_diffs };

                        // Binary-search SNP sites inside `[s_pos, e_pos)`.
                        let start_snp = snps.partition_point(|&(p, _, _)| p < s_pos);
                        let mut diff_idx = 0usize;
                        let mut conflicts = 0u32;
                        let mut checked = 0u32;

                        for &(p, a1, a2) in &snps[start_snp..] {
                            if p >= e_pos {
                                break;
                            }
                            let rb = base_to_2bit(r_seq[p as usize]);
                            if rb != a1 && rb != a2 {
                                continue;
                            }
                            let other_allele = if rb == a1 { a2 } else { a1 };

                            // Advance pointer in sorted `diffs` to position `p`.
                            while diff_idx < diffs.len() && (diffs[diff_idx] >> 3) < p {
                                diff_idx += 1;
                            }
                            if diff_idx < diffs.len() && (diffs[diff_idx] >> 3) == p {
                                let alt_code = (diffs[diff_idx] & 0x7) as u8;
                                if alt_code == other_allele {
                                    checked += 1;
                                    conflicts += 1;
                                } else if alt_code == rb {
                                    checked += 1;
                                }
                            } else {
                                // Neighbor agrees with focal read at this informative SNP site.
                                checked += 1;
                            }
                        }

                        if checked > 0 {
                            slot.1.push((ovl_idx, conflicts, checked));
                        }
                    }
                }
            });
        }
    });

    let mut total_sites = 0usize;
    let mut max_conf = vec![0u32; n_ovls];
    let mut max_checked = vec![0u32; n_ovls];
    let mut rejected = vec![false; n_ovls];
    for (sites, updates) in thread_updates {
        total_sites += sites;
        for (ovl_idx, conf, checked) in updates {
            let idx = ovl_idx as usize;
            if conf > max_conf[idx] {
                max_conf[idx] = conf;
            }
            if checked > max_checked[idx] {
                max_checked[idx] = checked;
            }
            // Reject when an overlap disagrees on `> max_conflicts` (default `>= 2`) informative
            // SNP sites and at least 5% of checked informative SNP sites (preventing rare random
            // sequencing-error coincidences across ~100 SNP columns from breaking same-strain edges).
            if conf > max_conflicts && (conf as u64) * 20 >= (checked as u64) {
                rejected[idx] = true;
            }
        }
    }

    (total_sites, rejected, max_conf, max_checked)
}
