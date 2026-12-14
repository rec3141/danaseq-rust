//! Assembly-graph circular chromosome and multi-copy plasmid closer.
//!
//! Resolves circular self-loops at any depth, simple multi-segment cycles, and 2-copy
//! repeat-bridged circular chromosomes (both direct and inverted repeats), guarding each
//! closure against false circles via spanning-read verification and seam-depth consistency.

use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::align::AlignmentEvidence;
use crate::gfa::{GfaGraph, Orient, OrientedSeg};

/// Configuration for circular replicon discovery and verification.
#[derive(Debug, Clone)]
pub struct CloseConfig {
    /// Minimum circular replicon length in bp.
    pub min_length: usize,
    /// Minimum spanning reads (or GFA RC in graph-only mode) required for `closed_verified`.
    pub min_spanning: u64,
    /// Maximum allowed depth ratio across a seam or between arms of a cycle.
    pub max_depth_ratio: f64,
    /// Maximum segments allowed in a simple cycle or repeat-arm walk.
    pub max_cycle_segments: usize,
    /// Emit candidate-only replicons in `closed_replicons.fa` alongside verified replicons.
    pub emit_candidates_fasta: bool,
}

impl Default for CloseConfig {
    fn default() -> Self {
        Self {
            min_length: 1000,
            min_spanning: 2,
            max_depth_ratio: 3.0,
            max_cycle_segments: 64,
            emit_candidates_fasta: true,
        }
    }
}

/// Verification status of a closed circular replicon.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClosureStatus {
    ClosedVerified,
    CandidateOnly,
}

impl ClosureStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            ClosureStatus::ClosedVerified => "closed_verified",
            ClosureStatus::CandidateOnly => "candidate_only",
        }
    }
}

/// Topological class of a closed circular replicon.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClosureKind {
    SelfLoop,
    SimpleCycle,
    RepeatBridgedDirect,
    RepeatBridgedInverted,
    SharedRepeatCircle,
}

impl ClosureKind {
    pub fn as_str(self) -> &'static str {
        match self {
            ClosureKind::SelfLoop => "self_loop",
            ClosureKind::SimpleCycle => "simple_cycle",
            ClosureKind::RepeatBridgedDirect => "repeat_bridged_direct",
            ClosureKind::RepeatBridgedInverted => "repeat_bridged_inverted",
            ClosureKind::SharedRepeatCircle => "shared_repeat_circle",
        }
    }
}

/// A resolved circular replicon candidate or verified genome/plasmid.
#[derive(Debug, Clone)]
pub struct ClosedReplicon {
    pub id: String,
    pub status: ClosureStatus,
    pub kind: ClosureKind,
    pub cycle: Vec<OrientedSeg>,
    pub path_str: String,
    pub length_bp: usize,
    pub overlap_trimmed_bp: usize,
    pub mean_depth: f64,
    pub min_link_spanning: u64,
    pub min_bridge_spanning: Option<u64>,
    pub seam_depth_ratio: f64,
    pub evidence: String,
    pub sequence: Vec<u8>,
}

/// Summary statistics for a `close` run.
#[derive(Debug, Clone, Default)]
pub struct CloseSummary {
    pub total_segments: usize,
    pub total_canonical_links: usize,
    pub n_closed_verified: usize,
    pub n_candidate_only: usize,
    pub n_self_loops: usize,
    pub n_simple_cycles: usize,
    pub n_repeat_bridged: usize,
    pub total_verified_bp: usize,
    pub total_candidate_bp: usize,
}

struct DepthOracle<'a> {
    graph: &'a GfaGraph,
    evidence: &'a AlignmentEvidence,
    ext_depths: &'a [Option<f64>],
}

impl<'a> DepthOracle<'a> {
    fn seg_depth(&self, sid: usize) -> f64 {
        if self.evidence.has_alignments && self.evidence.seg_depths[sid].aligned_reads > 0 {
            return self.evidence.seg_depths[sid].mean_depth;
        }
        if let Some(d) = self.ext_depths.get(sid).and_then(|x| *x) {
            if d.is_finite() && d > 0.0 {
                return d;
            }
        }
        self.graph.segments[sid].gfa_depth()
    }

    fn link_support(&self, u: OrientedSeg, v: OrientedSeg) -> u64 {
        if self.evidence.has_alignments {
            self.evidence.link_support(u, v)
        } else {
            self.graph
                .find_link(u, v)
                .and_then(|e| e.gfa_rc)
                .unwrap_or(0)
        }
    }

    /// Computes seam depth ratio across link `u -> v`.
    fn seam_ratio(&self, u: OrientedSeg, v: OrientedSeg) -> f64 {
        if self.evidence.has_alignments {
            let d1 = self.evidence.flank_3p_depth(u);
            let d2 = self.evidence.flank_5p_depth(v);
            if d1 <= 0.0 && d2 <= 0.0 {
                return f64::INFINITY;
            }
            if d1 <= 0.0 || d2 <= 0.0 {
                return f64::INFINITY;
            }
            return d1.max(d2) / d1.min(d2);
        }
        let d1 = self.seg_depth(u.id);
        let d2 = self.seg_depth(v.id);
        if d1 <= 0.0 && d2 <= 0.0 {
            // Unannotated graph depths remain neutral.
            return 1.0;
        }
        if d1 <= 0.0 || d2 <= 0.0 {
            return f64::INFINITY;
        }
        d1.max(d2) / d1.min(d2)
    }

    fn chain_mean_depth(&self, chain: &[OrientedSeg]) -> f64 {
        let mut wsum = 0.0;
        let mut lsum = 0.0;
        for &s in chain {
            let l = self.graph.segments[s.id].len.max(1) as f64;
            wsum += self.seg_depth(s.id) * l;
            lsum += l;
        }
        if lsum > 0.0 {
            wsum / lsum
        } else {
            0.0
        }
    }

    fn chain_gc(&self, chain: &[OrientedSeg]) -> Option<f64> {
        let mut wsum = 0.0;
        let mut lsum = 0.0;
        for &s in chain {
            if let Some(gc) = self.graph.segments[s.id].gc_frac {
                let l = self.graph.segments[s.id].len.max(1) as f64;
                wsum += gc * l;
                lsum += l;
            }
        }
        if lsum > 0.0 {
            Some(wsum / lsum)
        } else {
            None
        }
    }
}

/// Canonicalizes a cycle by choosing the lexicographically smallest rotation across both strands.
fn canonicalize_cycle(cycle: &[OrientedSeg]) -> Vec<OrientedSeg> {
    let m = cycle.len();
    if m == 0 {
        return Vec::new();
    }
    let best_rot = |seq: &[OrientedSeg]| -> Vec<OrientedSeg> {
        let mut best_start = 0usize;
        for s in 1..seq.len() {
            let mut better = false;
            for k in 0..seq.len() {
                let a = seq[(s + k) % seq.len()];
                let b = seq[(best_start + k) % seq.len()];
                if a != b {
                    better = a < b;
                    break;
                }
            }
            if better {
                best_start = s;
            }
        }
        let mut out = Vec::with_capacity(seq.len());
        for k in 0..seq.len() {
            out.push(seq[(best_start + k) % seq.len()]);
        }
        out
    };

    let fwd = best_rot(cycle);
    let rev_raw: Vec<OrientedSeg> = cycle.iter().rev().map(|s| s.rev()).collect();
    let rev = best_rot(&rev_raw);
    if fwd <= rev {
        fwd
    } else {
        rev
    }
}

/// Runs all three circular closure stages on `graph` and returns resolved replicons and summary.
pub fn close_graph(
    graph: &GfaGraph,
    evidence: &AlignmentEvidence,
    ext_depths: &[Option<f64>],
    cfg: &CloseConfig,
) -> (Vec<ClosedReplicon>, CloseSummary) {
    let oracle = DepthOracle {
        graph,
        evidence,
        ext_depths,
    };
    let n = graph.segments.len();
    let mut used = vec![false; n];
    let mut seen_cycles: HashSet<Vec<OrientedSeg>> = HashSet::new();
    let mut replicons: Vec<ClosedReplicon> = Vec::new();

    // Stage 1: Self-loop circular replicons at any depth (supports high-copy plasmids).
    for sid in 0..n {
        let u = OrientedSeg::new(sid, Orient::Plus);
        let Some(self_edge) = graph.find_link(u, u) else {
            continue;
        };

        let self_sup = oracle.link_support(u, u);
        let self_rc = self_edge.gfa_rc.unwrap_or(0);

        // Distinguish standalone circular replicons from embedded tandem repeats in larger tangles.
        let mut has_ext = false;
        let mut max_ext_sup = 0u64;
        let mut max_ext_rc = 0u64;
        for orient in [Orient::Plus, Orient::Minus] {
            let node = OrientedSeg::new(sid, orient);
            for e in graph.out_edges(node) {
                if e.to.id != sid {
                    has_ext = true;
                    max_ext_sup = max_ext_sup.max(oracle.link_support(node, e.to));
                    max_ext_rc = max_ext_rc.max(e.gfa_rc.unwrap_or(0));
                }
            }
        }

        if has_ext {
            let in_multi_seg_path = graph.seg_to_paths[sid]
                .iter()
                .any(|&pid| graph.paths[pid].steps.iter().any(|st| st.seg.id != sid));
            let dominated_by_ext = if evidence.has_alignments {
                max_ext_sup >= self_sup && max_ext_sup > 0
            } else {
                (max_ext_rc > self_rc && max_ext_rc >= 2)
                    || (in_multi_seg_path && self_rc == 0)
                    || (in_multi_seg_path && max_ext_rc * 4 > self_rc.max(1))
            };
            if dominated_by_ext {
                continue;
            }
        }

        let cycle = vec![u];
        let Ok((seq, ov_trimmed, circ_len)) = graph.assemble_circular_sequence(&cycle) else {
            continue;
        };
        if circ_len < cfg.min_length {
            continue;
        }

        let seam_ratio = oracle.seam_ratio(u, u);
        let depth = oracle.seg_depth(sid);
        let span_ok = self_sup >= cfg.min_spanning;
        let depth_ok = seam_ratio <= cfg.max_depth_ratio
            && (!evidence.has_alignments || depth > 0.0);

        let (status, ev_str) = if span_ok && depth_ok {
            if evidence.has_alignments {
                let fc = evidence.full_circle_spanning.get(&sid).copied().unwrap_or(0);
                if fc > 0 {
                    (ClosureStatus::ClosedVerified, "full_circle_read")
                } else {
                    (ClosureStatus::ClosedVerified, "spanning_read")
                }
            } else {
                (ClosureStatus::ClosedVerified, "gfa_rc")
            }
        } else if !span_ok {
            if evidence.has_alignments {
                (ClosureStatus::CandidateOnly, "insufficient_spanning_reads")
            } else {
                (ClosureStatus::CandidateOnly, "gfa_topology_only")
            }
        } else {
            (ClosureStatus::CandidateOnly, "seam_depth_mismatch")
        };

        let canon = canonicalize_cycle(&cycle);
        if seen_cycles.insert(canon) {
            replicons.push(ClosedReplicon {
                id: String::new(),
                status,
                kind: ClosureKind::SelfLoop,
                path_str: graph.format_path(&cycle),
                cycle,
                length_bp: circ_len,
                overlap_trimmed_bp: ov_trimmed,
                mean_depth: depth,
                min_link_spanning: self_sup,
                min_bridge_spanning: None,
                seam_depth_ratio: seam_ratio,
                evidence: ev_str.to_string(),
                sequence: seq,
            });
            if !has_ext || status == ClosureStatus::ClosedVerified {
                used[sid] = true;
            }
        }
    }

    // Stage 2: Simple unbranched multi-segment cycles (every node 1-in, 1-out among unused segments).
    for sid in 0..n {
        if used[sid] {
            continue;
        }
        let start = OrientedSeg::new(sid, Orient::Plus);
        if graph.out_edges(start).len() != 1 || graph.in_nodes(start).len() != 1 {
            continue;
        }
        let mut cycle = vec![start];
        let mut in_walk: HashSet<usize> = HashSet::new();
        in_walk.insert(sid);
        let mut cur = start;
        let mut closed = false;

        for _ in 0..cfg.max_cycle_segments {
            let outs = graph.out_edges(cur);
            if outs.len() != 1 {
                break;
            }
            let next = outs[0].to;
            if next == start {
                closed = true;
                break;
            }
            if used[next.id] || in_walk.contains(&next.id) {
                break;
            }
            if graph.in_nodes(next).len() != 1 || graph.out_edges(next).len() != 1 {
                break;
            }
            in_walk.insert(next.id);
            cycle.push(next);
            cur = next;
        }

        if !closed || cycle.len() < 2 {
            continue;
        }
        let canon = canonicalize_cycle(&cycle);
        if !seen_cycles.insert(canon.clone()) {
            continue;
        }

        let Ok((seq, ov_trimmed, circ_len)) = graph.assemble_circular_sequence(&canon) else {
            continue;
        };
        if circ_len < cfg.min_length {
            continue;
        }

        let mut min_span = u64::MAX;
        let mut max_ratio = 1.0f64;
        for i in 0..canon.len() {
            let a = canon[i];
            let b = canon[(i + 1) % canon.len()];
            min_span = min_span.min(oracle.link_support(a, b));
            max_ratio = max_ratio.max(oracle.seam_ratio(a, b));
        }
        let mean_depth = oracle.chain_mean_depth(&canon);
        let span_ok = min_span >= cfg.min_spanning;
        let depth_ok = max_ratio <= cfg.max_depth_ratio
            && (!evidence.has_alignments || mean_depth > 0.0);
        let (status, ev_str) = if span_ok && depth_ok {
            if evidence.has_alignments {
                (ClosureStatus::ClosedVerified, "spanning_read")
            } else {
                (ClosureStatus::ClosedVerified, "gfa_rc")
            }
        } else if !span_ok {
            if evidence.has_alignments {
                (ClosureStatus::CandidateOnly, "insufficient_spanning_reads")
            } else {
                (ClosureStatus::CandidateOnly, "gfa_topology_only")
            }
        } else {
            (ClosureStatus::CandidateOnly, "seam_depth_mismatch")
        };

        for &s in &canon {
            used[s.id] = true;
        }
        replicons.push(ClosedReplicon {
            id: String::new(),
            status,
            kind: ClosureKind::SimpleCycle,
            path_str: graph.format_path(&canon),
            cycle: canon,
            length_bp: circ_len,
            overlap_trimmed_bp: ov_trimmed,
            mean_depth,
            min_link_spanning: min_span,
            min_bridge_spanning: None,
            seam_depth_ratio: max_ratio,
            evidence: ev_str.to_string(),
            sequence: seq,
        });
    }

    // Stage 3: 2-copy repeat-bridged circular chromosomes (direct and inverted repeats).
    close_two_copy_repeats(graph, &oracle, cfg, &mut used, &mut seen_cycles, &mut replicons);

    // Sort deterministically: verified first, then descending length, then path name.
    replicons.sort_by(|a, b| {
        let sa = matches!(a.status, ClosureStatus::ClosedVerified);
        let sb = matches!(b.status, ClosureStatus::ClosedVerified);
        sb.cmp(&sa)
            .then_with(|| b.length_bp.cmp(&a.length_bp))
            .then_with(|| a.path_str.cmp(&b.path_str))
    });

    let mut summary = CloseSummary {
        total_segments: graph.segments.len(),
        total_canonical_links: graph.canonical_link_count(),
        ..CloseSummary::default()
    };

    for (idx, rep) in replicons.iter_mut().enumerate() {
        rep.id = format!("replicon_{:04}", idx + 1);
        match rep.status {
            ClosureStatus::ClosedVerified => {
                summary.n_closed_verified += 1;
                summary.total_verified_bp += rep.length_bp;
            }
            ClosureStatus::CandidateOnly => {
                summary.n_candidate_only += 1;
                summary.total_candidate_bp += rep.length_bp;
            }
        }
        match rep.kind {
            ClosureKind::SelfLoop => summary.n_self_loops += 1,
            ClosureKind::SimpleCycle => summary.n_simple_cycles += 1,
            ClosureKind::RepeatBridgedDirect
            | ClosureKind::RepeatBridgedInverted
            | ClosureKind::SharedRepeatCircle => summary.n_repeat_bridged += 1,
        }
    }

    (replicons, summary)
}

/// Traces an unbranched arm starting at `first` (coming out of `rep_id`) until reaching `rep_id`.
/// Returns `Some((arm_segments, landing_orient_on_rep))`.
fn trace_arm_to_repeat(
    graph: &GfaGraph,
    first: OrientedSeg,
    rep_id: usize,
    used: &[bool],
    max_steps: usize,
) -> Option<(Vec<OrientedSeg>, Orient)> {
    if first.id == rep_id || used[first.id] {
        return None;
    }
    let mut arm = vec![first];
    let mut seen: HashSet<usize> = HashSet::new();
    seen.insert(first.id);
    let mut cur = first;

    for _ in 0..max_steps {
        let outs = graph.out_edges(cur);
        if outs.len() != 1 {
            return None;
        }
        let next = outs[0].to;
        if next.id == rep_id {
            return Some((arm, next.orient));
        }
        if used[next.id] || seen.contains(&next.id) {
            return None;
        }
        if graph.in_nodes(next).len() != 1 {
            return None;
        }
        seen.insert(next.id);
        arm.push(next);
        cur = next;
    }
    None
}

/// Checks whether a GFA `P`/`W` path explicitly traverses `rep -> arm -> rep` (self-looping arm)
/// versus `arm1 -> rep -> arm2` (cross-arm chromosome).
fn path_evidence_for_direct_repeat(
    graph: &GfaGraph,
    rep: OrientedSeg,
    arm1: &[OrientedSeg],
    arm2: &[OrientedSeg],
) -> (bool, bool) {
    let a1_start = arm1[0];
    let a1_end = *arm1.last().unwrap();
    let a2_start = arm2[0];
    let a2_end = *arm2.last().unwrap();

    let mut self_hits = 0usize;
    let mut cross_hits = 0usize;

    for &pid in &graph.seg_to_paths[rep.id] {
        let steps = &graph.paths[pid].steps;
        for w in steps.windows(3) {
            let (s0, s1, s2) = (w[0].seg, w[1].seg, w[2].seg);
            let fwd_rep = s1 == rep;
            let rev_rep = s1 == rep.rev();
            if fwd_rep {
                if (s0 == a1_end && s2 == a2_start) || (s0 == a2_end && s2 == a1_start) {
                    cross_hits += 1;
                } else if (s0 == a1_end && s2 == a1_start) || (s0 == a2_end && s2 == a2_start) {
                    self_hits += 1;
                }
            } else if rev_rep {
                if (s0 == a2_start.rev() && s2 == a1_end.rev())
                    || (s0 == a1_start.rev() && s2 == a2_end.rev())
                {
                    cross_hits += 1;
                } else if (s0 == a1_start.rev() && s2 == a1_end.rev())
                    || (s0 == a2_start.rev() && s2 == a2_end.rev())
                {
                    self_hits += 1;
                }
            }
        }
        // Also recognize metaFlye circular-arm path encoding `[rep+, arm1..., rep+]`.
        if steps.len() >= 3 {
            let first = steps[0].seg;
            let last = steps[steps.len() - 1].seg;
            let second = steps[1].seg;
            if (first == rep && last == rep && (second == a1_start || second == a2_start))
                || (first == rep.rev()
                    && last == rep.rev()
                    && (second == a1_end.rev() || second == a2_end.rev()))
            {
                self_hits += 1;
            }
        }
    }
    (cross_hits > 0 && self_hits == 0, self_hits > 0 && cross_hits == 0)
}

fn close_two_copy_repeats(
    graph: &GfaGraph,
    oracle: &DepthOracle<'_>,
    cfg: &CloseConfig,
    used: &mut [bool],
    seen_cycles: &mut HashSet<Vec<OrientedSeg>>,
    replicons: &mut Vec<ClosedReplicon>,
) {
    let n = graph.segments.len();
    for rep_id in 0..n {
        if used[rep_id] {
            continue;
        }
        let rep = OrientedSeg::new(rep_id, Orient::Plus);
        let outs = graph.out_edges(rep);
        let ins = graph.in_nodes(rep);
        if outs.len() != 2 || ins.len() != 2 {
            continue;
        }
        if outs.iter().any(|e| e.to.id == rep_id) || ins.iter().any(|s| s.id == rep_id) {
            continue;
        }

        // Trace outgoing arms from `rep+`.
        let Some((arm_a, land_a)) =
            trace_arm_to_repeat(graph, outs[0].to, rep_id, used, cfg.max_cycle_segments)
        else {
            continue;
        };
        let Some((arm_b, land_b)) =
            trace_arm_to_repeat(graph, outs[1].to, rep_id, used, cfg.max_cycle_segments)
        else {
            continue;
        };

        // Case 1: Direct 2-copy repeat (`rep+ -> arm_a -> rep+` and `rep+ -> arm_b -> rep+`).
        if land_a == Orient::Plus && land_b == Orient::Plus {
            let set_a: HashSet<usize> = arm_a.iter().map(|s| s.id).collect();
            if arm_b.iter().any(|s| set_a.contains(&s.id)) {
                continue;
            }

            let in1 = *arm_a.last().unwrap();
            let out1 = arm_a[0];
            let in2 = *arm_b.last().unwrap();
            let out2 = arm_b[0];

            let b12 = oracle.evidence.bridge_support(in1, rep, out2);
            let b21 = oracle.evidence.bridge_support(in2, rep, out1);
            let b11 = oracle.evidence.bridge_support(in1, rep, out1);
            let b22 = oracle.evidence.bridge_support(in2, rep, out2);

            let cross_min = b12.min(b21);
            let cross_sum = b12 + b21;
            let self_min = b11.min(b22);
            let self_sum = b11 + b22;

            let d1 = oracle.chain_mean_depth(&arm_a);
            let d2 = oracle.chain_mean_depth(&arm_b);
            let d_rep = oracle.seg_depth(rep_id);
            let mean_arm = 0.5 * (d1 + d2);
            let arm_depth_ratio = if d1 > 0.0 && d2 > 0.0 {
                d1.max(d2) / d1.min(d2)
            } else {
                1.0
            };
            let rep_copy_ratio = if mean_arm > 0.0 && d_rep > 0.0 {
                d_rep / mean_arm
            } else {
                2.0
            };
            let rep_2to1_ok = (1.3..=3.2).contains(&rep_copy_ratio);

            let (path_cross, path_self) = path_evidence_for_direct_repeat(graph, rep, &arm_a, &arm_b);

            let choose_single_chromosome = if cross_min >= cfg.min_spanning && cross_sum > 2 * self_sum {
                true
            } else if self_min >= cfg.min_spanning && self_sum > 2 * cross_sum {
                false
            } else if path_self {
                false
            } else if path_cross {
                true
            } else {
                // Without bridging reads or paths, prefer single 2-copy chromosome when arms match
                // in depth and GC, else split into two shared-repeat replicons.
                let gc_close = match (oracle.chain_gc(&arm_a), oracle.chain_gc(&arm_b)) {
                    (Some(g1), Some(g2)) => (g1 - g2).abs() <= 0.03,
                    _ => true,
                };
                arm_depth_ratio <= 1.5 && gc_close && rep_2to1_ok
            };

            if choose_single_chromosome {
                let mut cycle = Vec::with_capacity(arm_a.len() + arm_b.len() + 2);
                cycle.extend_from_slice(&arm_a);
                cycle.push(rep);
                cycle.extend_from_slice(&arm_b);
                cycle.push(rep);

                let canon = canonicalize_cycle(&cycle);
                if !seen_cycles.insert(canon.clone()) {
                    continue;
                }
                let Ok((seq, ov_trimmed, circ_len)) = graph.assemble_circular_sequence(&canon)
                else {
                    continue;
                };
                if circ_len < cfg.min_length {
                    continue;
                }

                let mut min_link = u64::MAX;
                for i in 0..canon.len() {
                    min_link = min_link.min(oracle.link_support(canon[i], canon[(i + 1) % canon.len()]));
                }
                let bridged_ok = cross_min >= cfg.min_spanning && cross_sum > 2 * self_sum;
                let links_ok = min_link >= cfg.min_spanning;
                let depth_ok = arm_depth_ratio <= cfg.max_depth_ratio && rep_2to1_ok;

                let (status, ev_str) = if bridged_ok && links_ok && depth_ok {
                    (ClosureStatus::ClosedVerified, "repeat_bridge_read")
                } else if !bridged_ok && links_ok && depth_ok {
                    (ClosureStatus::CandidateOnly, "depth_2to1_unbridged")
                } else {
                    (ClosureStatus::CandidateOnly, "repeat_unverified")
                };

                used[rep_id] = true;
                for &s in &arm_a {
                    used[s.id] = true;
                }
                for &s in &arm_b {
                    used[s.id] = true;
                }
                replicons.push(ClosedReplicon {
                    id: String::new(),
                    status,
                    kind: ClosureKind::RepeatBridgedDirect,
                    path_str: graph.format_path(&canon),
                    cycle: canon,
                    length_bp: circ_len,
                    overlap_trimmed_bp: ov_trimmed,
                    mean_depth: mean_arm,
                    min_link_spanning: min_link,
                    min_bridge_spanning: Some(cross_min),
                    seam_depth_ratio: arm_depth_ratio,
                    evidence: ev_str.to_string(),
                    sequence: seq,
                });
            } else {
                // Two separate circular replicons sharing a 2-copy repeat (`arm_a+rep`, `arm_b+rep`).
                let arms = [(&arm_a, b11, d1), (&arm_b, b22, d2)];
                let mut emitted_any = false;
                for (arm, bridge_cnt, d_arm) in arms {
                    let mut cycle = Vec::with_capacity(arm.len() + 1);
                    cycle.extend_from_slice(arm);
                    cycle.push(rep);
                    let canon = canonicalize_cycle(&cycle);
                    if !seen_cycles.insert(canon.clone()) {
                        continue;
                    }
                    let Ok((seq, ov_trimmed, circ_len)) = graph.assemble_circular_sequence(&canon)
                    else {
                        continue;
                    };
                    if circ_len < cfg.min_length {
                        continue;
                    }
                    let mut min_link = u64::MAX;
                    for i in 0..canon.len() {
                        min_link =
                            min_link.min(oracle.link_support(canon[i], canon[(i + 1) % canon.len()]));
                    }
                    let bridged_ok = bridge_cnt >= cfg.min_spanning && self_sum > 2 * cross_sum;
                    let links_ok = min_link >= cfg.min_spanning;
                    let (status, ev_str) = if bridged_ok && links_ok && rep_2to1_ok {
                        (ClosureStatus::ClosedVerified, "repeat_bridge_read")
                    } else if path_self && links_ok && rep_2to1_ok {
                        (ClosureStatus::CandidateOnly, "gfa_path_shared_repeat")
                    } else {
                        (ClosureStatus::CandidateOnly, "shared_repeat_unbridged")
                    };

                    for &s in arm {
                        used[s.id] = true;
                    }
                    emitted_any = true;
                    replicons.push(ClosedReplicon {
                        id: String::new(),
                        status,
                        kind: ClosureKind::SharedRepeatCircle,
                        path_str: graph.format_path(&canon),
                        cycle: canon,
                        length_bp: circ_len,
                        overlap_trimmed_bp: ov_trimmed,
                        mean_depth: d_arm,
                        min_link_spanning: min_link,
                        min_bridge_spanning: Some(bridge_cnt),
                        seam_depth_ratio: rep_copy_ratio / 2.0,
                        evidence: ev_str.to_string(),
                        sequence: seq,
                    });
                }
                if emitted_any {
                    used[rep_id] = true;
                }
            }
            continue;
        }

        // Case 2: Inverted 2-copy repeat (`arm1+ -> rep+ -> arm2+ -> rep- -> arm1+`).
        // Here both outgoing arms from `rep+` are reverse complements of the same arm `arm2`
        // (each landing on `rep-`), and both outgoing arms from `rep-` trace `arm1` to `rep+`.
        if land_a == Orient::Minus && land_b == Orient::Minus {
            let arm_a_rev: Vec<OrientedSeg> = arm_a.iter().rev().map(|s| s.rev()).collect();
            if arm_b != arm_a_rev {
                continue;
            }
            let rep_rev = rep.rev();
            let rev_outs = graph.out_edges(rep_rev);
            if rev_outs.len() != 2 {
                continue;
            }
            let Some((arm1_a, land1_a)) =
                trace_arm_to_repeat(graph, rev_outs[0].to, rep_id, used, cfg.max_cycle_segments)
            else {
                continue;
            };
            let Some((arm1_b, land1_b)) =
                trace_arm_to_repeat(graph, rev_outs[1].to, rep_id, used, cfg.max_cycle_segments)
            else {
                continue;
            };
            if land1_a != Orient::Plus || land1_b != Orient::Plus {
                continue;
            }
            let arm1_a_rev: Vec<OrientedSeg> = arm1_a.iter().rev().map(|s| s.rev()).collect();
            if arm1_b != arm1_a_rev {
                continue;
            }
            let set1: HashSet<usize> = arm1_a.iter().map(|s| s.id).collect();
            if arm_a.iter().any(|s| set1.contains(&s.id)) {
                continue;
            }

            // Pick between the two inversion isomers of `arm2` using bridging read support.
            let in1 = *arm1_a.last().unwrap();
            let out1 = arm1_a[0];
            let iso_fwd = &arm_a;
            let iso_rev = &arm_b;

            let b_fwd = oracle
                .evidence
                .bridge_support(in1, rep, iso_fwd[0])
                .min(oracle.evidence.bridge_support(*iso_fwd.last().unwrap(), rep_rev, out1));
            let b_rev = oracle
                .evidence
                .bridge_support(in1, rep, iso_rev[0])
                .min(oracle.evidence.bridge_support(*iso_rev.last().unwrap(), rep_rev, out1));

            let (chosen_arm2, bridge_min) = if b_rev > b_fwd {
                (iso_rev, b_rev)
            } else {
                (iso_fwd, b_fwd)
            };

            let mut cycle = Vec::with_capacity(arm1_a.len() + chosen_arm2.len() + 2);
            cycle.extend_from_slice(&arm1_a);
            cycle.push(rep);
            cycle.extend_from_slice(chosen_arm2);
            cycle.push(rep_rev);

            let canon = canonicalize_cycle(&cycle);
            if !seen_cycles.insert(canon.clone()) {
                continue;
            }
            let Ok((seq, ov_trimmed, circ_len)) = graph.assemble_circular_sequence(&canon) else {
                continue;
            };
            if circ_len < cfg.min_length {
                continue;
            }

            let d1 = oracle.chain_mean_depth(&arm1_a);
            let d2 = oracle.chain_mean_depth(chosen_arm2);
            let d_rep = oracle.seg_depth(rep_id);
            let mean_arm = 0.5 * (d1 + d2);
            let arm_depth_ratio = if d1 > 0.0 && d2 > 0.0 {
                d1.max(d2) / d1.min(d2)
            } else {
                1.0
            };
            let rep_copy_ratio = if mean_arm > 0.0 && d_rep > 0.0 {
                d_rep / mean_arm
            } else {
                2.0
            };
            let rep_2to1_ok = (1.3..=3.2).contains(&rep_copy_ratio);

            let mut min_link = u64::MAX;
            for i in 0..canon.len() {
                min_link = min_link.min(oracle.link_support(canon[i], canon[(i + 1) % canon.len()]));
            }
            let links_ok = min_link >= cfg.min_spanning;
            let depth_ok = arm_depth_ratio <= cfg.max_depth_ratio && rep_2to1_ok;
            let bridged_ok = bridge_min >= cfg.min_spanning;

            let (status, ev_str) = if bridged_ok && links_ok && depth_ok {
                (ClosureStatus::ClosedVerified, "repeat_bridge_read")
            } else if links_ok && depth_ok {
                (ClosureStatus::CandidateOnly, "inverted_repeat_unbridged")
            } else {
                (ClosureStatus::CandidateOnly, "repeat_unverified")
            };

            used[rep_id] = true;
            for &s in &arm1_a {
                used[s.id] = true;
            }
            for &s in chosen_arm2 {
                used[s.id] = true;
            }
            replicons.push(ClosedReplicon {
                id: String::new(),
                status,
                kind: ClosureKind::RepeatBridgedInverted,
                path_str: graph.format_path(&canon),
                cycle: canon,
                length_bp: circ_len,
                overlap_trimmed_bp: ov_trimmed,
                mean_depth: mean_arm,
                min_link_spanning: min_link,
                min_bridge_spanning: Some(bridge_min),
                seam_depth_ratio: arm_depth_ratio,
                evidence: ev_str.to_string(),
                sequence: seq,
            });
        }
    }
}

/// Writes `closed_replicons.fa` and `closure_report.tsv` into `out_dir`.
pub fn write_close_outputs<P: AsRef<Path>>(
    out_dir: P,
    replicons: &[ClosedReplicon],
    cfg: &CloseConfig,
) -> io::Result<()> {
    fs::create_dir_all(&out_dir)?;
    let fa_path = out_dir.as_ref().join("closed_replicons.fa");
    let tsv_path = out_dir.as_ref().join("closure_report.tsv");

    let mut fa = BufWriter::with_capacity(262_144, File::create(fa_path)?);
    let mut tsv = BufWriter::with_capacity(65_536, File::create(tsv_path)?);

    writeln!(
        tsv,
        "replicon_id\tstatus\tkind\tcircular\tlength_bp\tmean_depth\tmin_link_spanning\tmin_bridge_spanning\tseam_depth_ratio\tn_segments\toverlap_trimmed_bp\tevidence\tpath"
    )?;

    for r in replicons {
        let bridge_str = match r.min_bridge_spanning {
            Some(v) => v.to_string(),
            None => "NA".to_string(),
        };
        let ratio_str = if r.seam_depth_ratio.is_finite() {
            format!("{:.3}", r.seam_depth_ratio)
        } else {
            "inf".to_string()
        };
        writeln!(
            tsv,
            "{}\t{}\t{}\tyes\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.id,
            r.status.as_str(),
            r.kind.as_str(),
            r.length_bp,
            r.mean_depth,
            r.min_link_spanning,
            bridge_str,
            ratio_str,
            r.cycle.len(),
            r.overlap_trimmed_bp,
            r.evidence,
            r.path_str
        )?;

        let emit_fa = !r.sequence.is_empty()
            && (cfg.emit_candidates_fasta || r.status == ClosureStatus::ClosedVerified);
        if emit_fa {
            writeln!(
                fa,
                ">{} circular=yes status={} kind={} len={} depth={:.2} spanning={} evidence={} path={}",
                r.id,
                r.status.as_str(),
                r.kind.as_str(),
                r.length_bp,
                r.mean_depth,
                r.min_link_spanning,
                r.evidence,
                r.path_str
            )?;
            for chunk in r.sequence.chunks(80) {
                fa.write_all(chunk)?;
                fa.write_all(b"\n")?;
            }
        }
    }
    fa.flush()?;
    tsv.flush()?;
    Ok(())
}
