//! Zero-dependency BAM, SAM, and PAF read-spanning link verifier and seam-depth estimator.

use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::gfa::{canonical_link_key, GfaGraph, Orient, OrientedSeg};
use crate::zlib::{open_bam_stream, open_maybe_gz};

/// Configuration for spanning-read verification across GFA seams and repeats.
#[derive(Debug, Clone)]
pub struct VerifyConfig {
    /// Minimum aligned flank length on each side of a seam (bp).
    pub min_flank: usize,
    /// Maximum distance from an oriented segment terminus for a split alignment (bp).
    pub max_end_dist: usize,
    /// Maximum unaligned gap or extra overlap in query coordinates across a seam (bp).
    pub max_query_gap: usize,
    /// Maximum paired-end insert span across a link or short repeat (bp).
    pub max_pe_insert: usize,
    /// Minimum MAPQ for non-repeat flanking hits (repeat interior hits may have MAPQ 0).
    pub min_mapq: u8,
    /// Number of threads for BGZF BAM decompression.
    pub threads: usize,
}

impl Default for VerifyConfig {
    fn default() -> Self {
        Self {
            min_flank: 500,
            max_end_dist: 1000,
            max_query_gap: 1000,
            max_pe_insert: 1500,
            min_mapq: 0,
            threads: 2,
        }
    }
}

/// Canonical triple key for a 2-hop repeat bridge `(entry -> rep -> exit)`.
#[inline]
pub fn canonical_bridge_key(
    entry: OrientedSeg,
    rep: OrientedSeg,
    exit: OrientedSeg,
) -> (OrientedSeg, OrientedSeg, OrientedSeg) {
    let fwd = (entry, rep, exit);
    let rev = (exit.rev(), rep.rev(), entry.rev());
    if fwd <= rev {
        fwd
    } else {
        rev
    }
}

/// Per-segment alignment depth statistics including 5' and 3' terminal windows.
#[derive(Debug, Clone, Copy, Default)]
pub struct SegmentDepthStats {
    pub mean_depth: f64,
    pub left_flank_depth: f64,
    pub right_flank_depth: f64,
    pub aligned_reads: u64,
}

/// Read-spanning evidence aggregated across all links and repeat bridges in a GFA graph.
#[derive(Debug, Clone, Default)]
pub struct AlignmentEvidence {
    pub has_alignments: bool,
    pub total_records: u64,
    pub mapped_records: u64,
    /// Number of distinct reads spanning canonical link `(u -> v)`.
    pub link_spanning: HashMap<(OrientedSeg, OrientedSeg), u64>,
    /// Number of distinct reads spanning full-circle small self-loops `(u+ -> u+)`.
    pub full_circle_spanning: HashMap<usize, u64>,
    /// Number of distinct paired-end fragments bridging canonical link `(u -> v)`.
    pub link_pe_bridges: HashMap<(OrientedSeg, OrientedSeg), u64>,
    /// Number of distinct reads or PE fragments bridging canonical triple `(entry -> rep -> exit)`.
    pub repeat_bridges: HashMap<(OrientedSeg, OrientedSeg, OrientedSeg), u64>,
    /// Per-segment depth and flank depth indexed by `seg_id`.
    pub seg_depths: Vec<SegmentDepthStats>,
}

impl AlignmentEvidence {
    pub fn empty(n_segs: usize) -> Self {
        Self {
            has_alignments: false,
            seg_depths: vec![SegmentDepthStats::default(); n_segs],
            ..Self::default()
        }
    }

    /// Total read-spanning support for link `u -> v` (long-read + paired-end bridges).
    pub fn link_support(&self, u: OrientedSeg, v: OrientedSeg) -> u64 {
        let key = canonical_link_key(u, v);
        let lr = self.link_spanning.get(&key).copied().unwrap_or(0);
        let pe = self.link_pe_bridges.get(&key).copied().unwrap_or(0);
        lr + pe
    }

    /// Repeat-bridging read/PE support for `(entry -> rep -> exit)`.
    pub fn bridge_support(&self, entry: OrientedSeg, rep: OrientedSeg, exit: OrientedSeg) -> u64 {
        let key = canonical_bridge_key(entry, rep, exit);
        self.repeat_bridges.get(&key).copied().unwrap_or(0)
    }

    /// Flank depth at the 3' outgoing end of oriented segment `u`.
    pub fn flank_3p_depth(&self, u: OrientedSeg) -> f64 {
        let st = self.seg_depths[u.id];
        match u.orient {
            Orient::Plus => st.right_flank_depth,
            Orient::Minus => st.left_flank_depth,
        }
    }

    /// Flank depth at the 5' incoming start of oriented segment `u`.
    pub fn flank_5p_depth(&self, u: OrientedSeg) -> f64 {
        let st = self.seg_depths[u.id];
        match u.orient {
            Orient::Plus => st.left_flank_depth,
            Orient::Minus => st.right_flank_depth,
        }
    }
}

/// Compact per-segment hit retained for multi-hit read/mate spanning analysis.
#[derive(Debug, Clone, Copy)]
struct SegHit {
    seg: OrientedSeg,
    q_start: u32,
    q_end: u32,
    q_len: u32,
    /// Distance from oriented 5' start of `seg` to the start of this hit.
    start_dist: u32,
    /// Distance from the end of this hit to the oriented 3' end of `seg`.
    end_dist: u32,
    mapq: u8,
    /// 0 = unpaired/long read, 1 = R1, 2 = R2.
    mate: u8,
}

impl SegHit {
    #[inline]
    fn aligned_len(self) -> usize {
        self.q_end.saturating_sub(self.q_start) as usize
    }
}

/// Target lookup resolved to either a direct GFA segment or a `P`/`W` path.
#[derive(Debug, Clone, Copy)]
enum TargetRef {
    Segment(usize),
    Path(usize),
    Unknown,
}

struct EvidenceCollector<'a> {
    graph: &'a GfaGraph,
    cfg: &'a VerifyConfig,
    /// Max link overlap attached to each segment (used to widen terminal retention window).
    seg_max_ov: Vec<usize>,
    /// Terminal flank window length `min(5000, L / 4)` per segment.
    flank_win: Vec<usize>,
    total_bases: Vec<u64>,
    left_bases: Vec<u64>,
    right_bases: Vec<u64>,
    aligned_reads: Vec<u64>,
    read_hits: HashMap<String, Vec<SegHit>>,
    total_records: u64,
    mapped_records: u64,
}

impl<'a> EvidenceCollector<'a> {
    fn new(graph: &'a GfaGraph, cfg: &'a VerifyConfig) -> Self {
        let n = graph.segments.len();
        let mut seg_max_ov = vec![0usize; n];
        for u_idx in 0..graph.out_adj.len() {
            let u = OrientedSeg::from_node_idx(u_idx);
            for e in &graph.out_adj[u_idx] {
                seg_max_ov[u.id] = seg_max_ov[u.id].max(e.ov_from);
                seg_max_ov[e.to.id] = seg_max_ov[e.to.id].max(e.ov_to);
            }
        }
        let flank_win: Vec<usize> = graph
            .segments
            .iter()
            .map(|s| {
                if s.len == 0 {
                    0
                } else {
                    (s.len / 4).min(5000).max(1)
                }
            })
            .collect();

        Self {
            graph,
            cfg,
            seg_max_ov,
            flank_win,
            total_bases: vec![0; n],
            left_bases: vec![0; n],
            right_bases: vec![0; n],
            aligned_reads: vec![0; n],
            read_hits: HashMap::new(),
            total_records: 0,
            mapped_records: 0,
        }
    }

    fn resolve_target(&self, name: &str) -> TargetRef {
        if let Some(&sid) = self.graph.seg_by_name.get(name) {
            TargetRef::Segment(sid)
        } else if let Some(&pid) = self.graph.path_by_name.get(name) {
            TargetRef::Path(pid)
        } else {
            TargetRef::Unknown
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn record_alignment(
        &mut self,
        qname: &str,
        target: TargetRef,
        is_rev: bool,
        is_primary: bool,
        mate: u8,
        q_start: usize,
        q_end: usize,
        q_len: usize,
        t_start: usize,
        t_end: usize,
        mapq: u8,
    ) {
        self.mapped_records += 1;
        if t_end <= t_start || q_end <= q_start {
            return;
        }
        match target {
            TargetRef::Unknown => {}
            TargetRef::Segment(sid) => {
                self.record_seg_hit(
                    qname,
                    sid,
                    if is_rev { Orient::Minus } else { Orient::Plus },
                    is_primary,
                    mate,
                    q_start,
                    q_end,
                    q_len,
                    t_start,
                    t_end,
                    mapq,
                );
            }
            TargetRef::Path(pid) => {
                let gpath = &self.graph.paths[pid];
                let q_span = q_end - q_start;
                let t_span = t_end - t_start;
                for st in &gpath.steps {
                    if st.path_end <= t_start || st.path_start >= t_end {
                        continue;
                    }
                    let ov_s = t_start.max(st.path_start);
                    let ov_e = t_end.min(st.path_end);
                    if ov_e <= ov_s {
                        continue;
                    }
                    let slen = self.graph.segments[st.seg.id].len;
                    let rel_s = (ov_s - st.path_start) + st.left_ov;
                    let rel_e = ((ov_e - st.path_start) + st.left_ov).min(slen);
                    let (seg_t_s, seg_t_e) = match st.seg.orient {
                        Orient::Plus => (rel_s, rel_e),
                        Orient::Minus => (slen.saturating_sub(rel_e), slen.saturating_sub(rel_s)),
                    };
                    let eff_orient = if is_rev {
                        st.seg.orient.flip()
                    } else {
                        st.seg.orient
                    };

                    // Project query coordinates linearly across the overlapping slice of the path.
                    let (sub_qs, sub_qe) = if !is_rev {
                        let f_s = (ov_s - t_start) as f64 / t_span as f64;
                        let f_e = (ov_e - t_start) as f64 / t_span as f64;
                        (
                            q_start + (f_s * q_span as f64).round() as usize,
                            q_start + (f_e * q_span as f64).round() as usize,
                        )
                    } else {
                        let f_s = (t_end - ov_e) as f64 / t_span as f64;
                        let f_e = (t_end - ov_s) as f64 / t_span as f64;
                        (
                            q_start + (f_s * q_span as f64).round() as usize,
                            q_start + (f_e * q_span as f64).round() as usize,
                        )
                    };

                    self.record_seg_hit(
                        qname,
                        st.seg.id,
                        eff_orient,
                        is_primary,
                        mate,
                        sub_qs,
                        sub_qe.max(sub_qs + 1),
                        q_len,
                        seg_t_s,
                        seg_t_e,
                        mapq,
                    );
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn record_seg_hit(
        &mut self,
        qname: &str,
        sid: usize,
        orient: Orient,
        is_primary: bool,
        mate: u8,
        q_start: usize,
        q_end: usize,
        q_len: usize,
        t_start: usize,
        t_end: usize,
        mapq: u8,
    ) {
        let slen = self.graph.segments[sid].len;
        if slen == 0 || t_end <= t_start {
            return;
        }
        let ts = t_start.min(slen);
        let te = t_end.min(slen);
        if te <= ts {
            return;
        }

        // Accumulate depth on all non-secondary alignments (primary + disjoint supplementary split pieces).
        let _ = is_primary;
        let bases = (te - ts) as u64;
        self.total_bases[sid] += bases;
        self.aligned_reads[sid] += 1;
        let w = self.flank_win[sid];
        if w > 0 {
            let left_ov = te.min(w).saturating_sub(ts);
            self.left_bases[sid] += left_ov as u64;
            let right_start = slen.saturating_sub(w);
            let right_ov = te.saturating_sub(ts.max(right_start));
            self.right_bases[sid] += right_ov as u64;
        }

        let (start_dist, end_dist) = match orient {
            Orient::Plus => (ts, slen.saturating_sub(te)),
            Orient::Minus => (slen.saturating_sub(te), ts),
        };

        // Keep only hits that can participate in link spanning, small-circle wrapping, or repeat bridging.
        let end_margin = self.cfg.max_end_dist + self.cfg.max_pe_insert + self.seg_max_ov[sid];
        let keep = slen <= 60_000 || start_dist <= end_margin || end_dist <= end_margin;
        if !keep {
            return;
        }

        let hit = SegHit {
            seg: OrientedSeg::new(sid, orient),
            q_start: q_start.min(u32::MAX as usize) as u32,
            q_end: q_end.min(u32::MAX as usize) as u32,
            q_len: q_len.min(u32::MAX as usize) as u32,
            start_dist: start_dist.min(u32::MAX as usize) as u32,
            end_dist: end_dist.min(u32::MAX as usize) as u32,
            mapq,
            mate,
        };
        self.read_hits
            .entry(qname.to_string())
            .or_default()
            .push(hit);
    }

    fn finalize(mut self) -> AlignmentEvidence {
        let n = self.graph.segments.len();
        let mut seg_depths = Vec::with_capacity(n);
        for sid in 0..n {
            let slen = self.graph.segments[sid].len;
            let w = self.flank_win[sid];
            let mean_depth = if slen > 0 {
                self.total_bases[sid] as f64 / slen as f64
            } else {
                0.0
            };
            let left_flank_depth = if w > 0 {
                self.left_bases[sid] as f64 / w as f64
            } else {
                mean_depth
            };
            let right_flank_depth = if w > 0 {
                self.right_bases[sid] as f64 / w as f64
            } else {
                mean_depth
            };
            seg_depths.push(SegmentDepthStats {
                mean_depth,
                left_flank_depth,
                right_flank_depth,
                aligned_reads: self.aligned_reads[sid],
            });
        }

        let mut link_spanning: HashMap<(OrientedSeg, OrientedSeg), u64> = HashMap::new();
        let mut full_circle_spanning: HashMap<usize, u64> = HashMap::new();
        let mut link_pe_bridges: HashMap<(OrientedSeg, OrientedSeg), u64> = HashMap::new();
        let mut repeat_bridges: HashMap<(OrientedSeg, OrientedSeg, OrientedSeg), u64> =
            HashMap::new();

        let mut seen_links: HashSet<(OrientedSeg, OrientedSeg)> = HashSet::new();
        let mut seen_full_circles: HashSet<usize> = HashSet::new();
        let mut seen_pe_links: HashSet<(OrientedSeg, OrientedSeg)> = HashSet::new();
        let mut seen_bridges: HashSet<(OrientedSeg, OrientedSeg, OrientedSeg)> = HashSet::new();

        let read_hits = std::mem::take(&mut self.read_hits);
        for (_, hits) in read_hits {
            if hits.len() < 2 {
                continue;
            }
            seen_links.clear();
            seen_full_circles.clear();
            seen_pe_links.clear();
            seen_bridges.clear();

            // Separate long/single-end hits (mate==0) and paired-end R1/R2 hits.
            let has_pe = hits.iter().any(|h| h.mate != 0);
            if has_pe {
                let mut r1: Vec<SegHit> = hits.iter().copied().filter(|h| h.mate == 1).collect();
                let mut r2: Vec<SegHit> = hits.iter().copied().filter(|h| h.mate == 2).collect();
                // Evaluate intra-mate split hits if any.
                if r1.len() >= 2 {
                    self.eval_long_read_hits(
                        &mut r1,
                        &mut seen_links,
                        &mut seen_full_circles,
                        &mut seen_bridges,
                    );
                }
                if r2.len() >= 2 {
                    self.eval_long_read_hits(
                        &mut r2,
                        &mut seen_links,
                        &mut seen_full_circles,
                        &mut seen_bridges,
                    );
                }
                // Evaluate paired-end FR bridges between R1 and R2.
                self.eval_paired_hits(&r1, &r2, &mut seen_pe_links, &mut seen_bridges);
            } else {
                let mut lr = hits;
                self.eval_long_read_hits(
                    &mut lr,
                    &mut seen_links,
                    &mut seen_full_circles,
                    &mut seen_bridges,
                );
            }

            for k in &seen_links {
                *link_spanning.entry(*k).or_insert(0) += 1;
            }
            for &sid in &seen_full_circles {
                *full_circle_spanning.entry(sid).or_insert(0) += 1;
            }
            for k in &seen_pe_links {
                *link_pe_bridges.entry(*k).or_insert(0) += 1;
            }
            for k in &seen_bridges {
                *repeat_bridges.entry(*k).or_insert(0) += 1;
            }
        }

        AlignmentEvidence {
            has_alignments: true,
            total_records: self.total_records,
            mapped_records: self.mapped_records,
            link_spanning,
            full_circle_spanning,
            link_pe_bridges,
            repeat_bridges,
            seg_depths,
        }
    }

    fn effective_min_flank(&self, seg_id: usize) -> usize {
        let slen = self.graph.segments[seg_id].len;
        if slen < self.cfg.min_flank {
            ((slen * 3) / 4).max(100).min(slen)
        } else {
            self.cfg.min_flank
        }
    }

    fn eval_long_read_hits(
        &self,
        hits: &mut [SegHit],
        seen_links: &mut HashSet<(OrientedSeg, OrientedSeg)>,
        seen_full_circles: &mut HashSet<usize>,
        seen_bridges: &mut HashSet<(OrientedSeg, OrientedSeg, OrientedSeg)>,
    ) {
        hits.sort_by_key(|h| (h.q_start, h.q_end));
        let m = hits.len();

        for i in 0..m {
            let h1 = hits[i];
            let f1 = h1.aligned_len();
            let req1 = self.effective_min_flank(h1.seg.id);

            // Check direct 1-hop links with subsequent hits in query order.
            for j in (i + 1)..m {
                let h2 = hits[j];
                let f2 = h2.aligned_len();
                let req2 = self.effective_min_flank(h2.seg.id);

                if let Some(edge) = self.graph.find_link(h1.seg, h2.seg) {
                    let ov = edge.ov_from.max(edge.ov_to);
                    let q_gap = h2.q_start as isize - h1.q_end as isize;
                    let q_ok = q_gap >= -(ov as isize + self.cfg.max_query_gap as isize)
                        && q_gap <= self.cfg.max_query_gap as isize;
                    let end_ok = (h1.end_dist as usize) <= self.cfg.max_end_dist + ov
                        && (h2.start_dist as usize) <= self.cfg.max_end_dist + ov;

                    if q_ok && end_ok {
                        let standard_ok = f1 >= req1
                            && f2 >= req2
                            && h1.mapq >= self.cfg.min_mapq
                            && h2.mapq >= self.cfg.min_mapq;

                        // Small-circle C4 rule: reads wrapping a short self-loop plasmid.
                        let is_self_loop = h1.seg == h2.seg;
                        let mut small_circle_ok = false;
                        if is_self_loop {
                            let circ_len = self.graph.segments[h1.seg.id].len.saturating_sub(ov);
                            let total_aligned = f1 + f2;
                            let min_side = self.cfg.min_flank.min(circ_len / 4).max(100);
                            if (circ_len <= h1.q_len as usize
                                || total_aligned * 100 >= circ_len * 85)
                                && f1 >= min_side
                                && f2 >= min_side
                                && total_aligned >= circ_len.min(2 * self.cfg.min_flank)
                            {
                                small_circle_ok = true;
                            }
                        }

                        if standard_ok || small_circle_ok {
                            seen_links.insert(canonical_link_key(h1.seg, h2.seg));
                            if small_circle_ok {
                                seen_full_circles.insert(h1.seg.id);
                            }
                        }
                    }
                }

                // Check 2-hop repeat bridges (h1 -> rep -> h2), including self-bridges on a
                // shared-repeat circle (`arm -> rep -> arm`). When both hits lie on the same
                // oriented segment, require `h1` to wrap from the 3' end back to `h2` at the 5'
                // start so linear interior splits on short arms are excluded.
                let wrap_geom_ok = h1.seg != h2.seg
                    || (h1.start_dist >= h2.start_dist && h1.end_dist <= h2.end_dist);
                if wrap_geom_ok && f1 >= req1 && f2 >= req2 {
                    let q_gap = h2.q_start as isize - h1.q_end as isize;
                    if q_gap >= -500 {
                        for e1 in self.graph.out_edges(h1.seg) {
                            let rep = e1.to;
                            if rep.id == h1.seg.id || rep.id == h2.seg.id {
                                continue;
                            }
                            if let Some(e2) = self.graph.find_link(rep, h2.seg) {
                                let ov1 = e1.ov_from.max(e1.ov_to);
                                let ov2 = e2.ov_from.max(e2.ov_to);
                                if (h1.end_dist as usize) > self.cfg.max_end_dist + ov1
                                    || (h2.start_dist as usize) > self.cfg.max_end_dist + ov2
                                {
                                    continue;
                                }
                                let rep_len = self.graph.segments[rep.id].len;
                                let expected_gap = rep_len
                                    .saturating_sub(e1.ov_to)
                                    .saturating_sub(e2.ov_from)
                                    as isize;
                                let tol = (rep_len / 4).max(self.cfg.max_query_gap) as isize;
                                // Verify either an explicit intervening hit on `rep` OR exact query gap match.
                                let has_rep_hit = hits[(i + 1)..j].iter().any(|hr| {
                                    hr.seg == rep && hr.aligned_len() * 10 >= rep_len * 5
                                });
                                if has_rep_hit || (q_gap - expected_gap).abs() <= tol {
                                    seen_bridges.insert(canonical_bridge_key(h1.seg, rep, h2.seg));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    fn eval_paired_hits(
        &self,
        r1: &[SegHit],
        r2: &[SegHit],
        seen_pe_links: &mut HashSet<(OrientedSeg, OrientedSeg)>,
        seen_bridges: &mut HashSet<(OrientedSeg, OrientedSeg, OrientedSeg)>,
    ) {
        for &a in r1 {
            for &b in r2 {
                // Standard FR mate orientation: `a` points into 3' of `u`, `b.rev()` points out of 5' of `v`
                // (or symmetrically `b` points into 3' of `u` and `a.rev()` into `v`).
                let pairs = [(a, b), (b, a)];
                for (lead, follow) in pairs {
                    let u = lead.seg;
                    let v = follow.seg.rev();
                    let d_u = lead.end_dist as usize;
                    let d_v = follow.end_dist as usize;
                    let lead_len = lead.aligned_len();
                    let follow_len = follow.aligned_len();
                    if lead_len < 50 || follow_len < 50 {
                        continue;
                    }
                    if let Some(edge) = self.graph.find_link(u, v) {
                        let span = d_u + d_v + lead_len + follow_len;
                        if span <= self.cfg.max_pe_insert + edge.ov_from {
                            seen_pe_links.insert(canonical_link_key(u, v));
                        }
                    }
                    // Check PE repeat bridge across a short repeat segment, including self-bridges
                    // (`u -> rep -> u`) when the mate pair is outward-facing along `u`.
                    if u != v || lead.start_dist > follow.end_dist {
                        for e1 in self.graph.out_edges(u) {
                            let rep = e1.to;
                            if rep.id == u.id || rep.id == v.id {
                                continue;
                            }
                            if let Some(e2) = self.graph.find_link(rep, v) {
                                let rep_net = self.graph.segments[rep.id]
                                    .len
                                    .saturating_sub(e1.ov_to)
                                    .saturating_sub(e2.ov_from);
                                let span = d_u + rep_net + d_v + lead_len + follow_len;
                                if span <= self.cfg.max_pe_insert {
                                    seen_bridges.insert(canonical_bridge_key(u, rep, v));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Parses a PAF (or `.paf.gz`) file and extracts link-spanning evidence and segment depths.
pub fn collect_paf_evidence<P: AsRef<Path>>(
    path: P,
    graph: &GfaGraph,
    cfg: &VerifyConfig,
) -> io::Result<AlignmentEvidence> {
    let reader = BufReader::with_capacity(262_144, open_maybe_gz(path)?);
    let mut collector = EvidenceCollector::new(graph, cfg);
    let mut target_cache: HashMap<String, TargetRef> = HashMap::new();

    for line_res in reader.lines() {
        let line = line_res?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 12 {
            continue;
        }
        collector.total_records += 1;
        let qname = cols[0];
        let q_len: usize = match cols[1].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let q_start: usize = match cols[2].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let q_end: usize = match cols[3].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let is_rev = cols[4] == "-";
        let tname = cols[5];
        let t_start: usize = match cols[7].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let t_end: usize = match cols[8].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let mapq: u8 = cols[11].parse::<u32>().unwrap_or(0).min(255) as u8;

        // Secondary PAF alignments carry `tp:A:S`; treat primary (`tp:A:P` or absent) as primary.
        let mut is_primary = true;
        for tag in &cols[12..] {
            if *tag == "tp:A:S" || *tag == "tp:A:I" {
                is_primary = false;
                break;
            }
        }
        if !is_primary {
            continue;
        }

        let target = if let Some(&tr) = target_cache.get(tname) {
            tr
        } else {
            let tr = collector.resolve_target(tname);
            target_cache.insert(tname.to_string(), tr);
            tr
        };
        collector.record_alignment(
            qname, target, is_rev, true, 0, q_start, q_end, q_len, t_start, t_end, mapq,
        );
    }

    Ok(collector.finalize())
}

/// Parses a SAM text CIGAR string into `(lead_clip, trail_clip, query_aligned, ref_consumed)`.
fn parse_sam_cigar(cigar: &str) -> (usize, usize, usize, usize) {
    let mut lead_clip = 0usize;
    let mut trail_clip = 0usize;
    let mut q_aligned = 0usize;
    let mut r_consumed = 0usize;
    let mut seen_aligned = false;
    let mut num = 0usize;

    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            match b {
                b'S' | b'H' => {
                    if !seen_aligned {
                        lead_clip += num;
                    } else {
                        trail_clip += num;
                    }
                }
                b'M' | b'=' | b'X' => {
                    seen_aligned = true;
                    q_aligned += num;
                    r_consumed += num;
                }
                b'I' => {
                    seen_aligned = true;
                    q_aligned += num;
                }
                b'D' | b'N' => {
                    seen_aligned = true;
                    r_consumed += num;
                }
                _ => {}
            }
            num = 0;
        }
    }
    (lead_clip, trail_clip, q_aligned, r_consumed)
}

/// Parses a SAM (or `.sam.gz`) file and extracts link-spanning evidence and segment depths.
pub fn collect_sam_evidence<P: AsRef<Path>>(
    path: P,
    graph: &GfaGraph,
    cfg: &VerifyConfig,
) -> io::Result<AlignmentEvidence> {
    let reader = BufReader::with_capacity(262_144, open_maybe_gz(path)?);
    let mut collector = EvidenceCollector::new(graph, cfg);
    let mut target_cache: HashMap<String, TargetRef> = HashMap::new();

    for line_res in reader.lines() {
        let line = line_res?;
        if line.is_empty() || line.starts_with('@') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 10 {
            continue;
        }
        collector.total_records += 1;
        let flag: u16 = match cols[1].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        // Skip unmapped, secondary, QC-fail, or PCR duplicate records; keep supplementary (0x800).
        if (flag & (0x4 | 0x100 | 0x200 | 0x400)) != 0 {
            continue;
        }
        let qname = cols[0];
        let tname = cols[2];
        let pos_1based: usize = match cols[3].parse() {
            Ok(v) if v >= 1 => v,
            _ => continue,
        };
        let mapq: u8 = cols[4].parse::<u32>().unwrap_or(0).min(255) as u8;
        let cigar = cols[5];
        if cigar == "*" {
            continue;
        }

        let (lead_clip, trail_clip, q_aligned, r_consumed) = parse_sam_cigar(cigar);
        if r_consumed == 0 || q_aligned == 0 {
            continue;
        }
        let q_len = lead_clip + q_aligned + trail_clip;
        let is_rev = (flag & 0x10) != 0;
        let (q_start, q_end) = if !is_rev {
            (lead_clip, lead_clip + q_aligned)
        } else {
            (trail_clip, trail_clip + q_aligned)
        };
        let t_start = pos_1based - 1;
        let t_end = t_start + r_consumed;
        let is_primary = (flag & 0x800) == 0;
        let mate = if (flag & 0x1) != 0 {
            if (flag & 0x40) != 0 {
                1
            } else if (flag & 0x80) != 0 {
                2
            } else {
                0
            }
        } else {
            0
        };

        let target = if let Some(&tr) = target_cache.get(tname) {
            tr
        } else {
            let tr = collector.resolve_target(tname);
            target_cache.insert(tname.to_string(), tr);
            tr
        };
        collector.record_alignment(
            qname, target, is_rev, is_primary, mate, q_start, q_end, q_len, t_start, t_end, mapq,
        );
    }

    Ok(collector.finalize())
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u32_le_or_eof<R: Read>(r: &mut R) -> io::Result<Option<u32>> {
    let mut b = [0u8; 4];
    let mut filled = 0usize;
    while filled < 4 {
        let n = r.read(&mut b[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record length",
            ));
        }
        filled += n;
    }
    Ok(Some(u32::from_le_bytes(b)))
}

/// Scans BAM auxiliary tags for the `CG:B:I` long-CIGAR array when `n_cigar_op` overflows 16 bits.
fn find_cg_aux(aux: &[u8]) -> Option<&[u8]> {
    let mut p = 0usize;
    let len = aux.len();
    while p + 3 <= len {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let vt = aux[p + 2];
        p += 3;
        let is_cg = t0 == b'C' && t1 == b'G';
        match vt {
            b'A' | b'c' | b'C' => p += 1,
            b's' | b'S' => p += 2,
            b'i' | b'I' | b'f' => p += 4,
            b'Z' | b'H' => {
                while p < len && aux[p] != 0 {
                    p += 1;
                }
                p += 1;
            }
            b'B' => {
                if p + 5 > len {
                    break;
                }
                let sub = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                p += 5;
                let elem_sz = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_sz);
                if p + byte_len > len {
                    break;
                }
                if is_cg && (sub == b'I' || sub == b'i') {
                    return Some(&aux[p..p + byte_len]);
                }
                p += byte_len;
            }
            _ => break,
        }
    }
    None
}

fn decode_bam_cigar(cigar_bytes: &[u8]) -> (usize, usize, usize, usize) {
    let mut lead_clip = 0usize;
    let mut trail_clip = 0usize;
    let mut q_aligned = 0usize;
    let mut r_consumed = 0usize;
    let mut seen_aligned = false;

    for chunk in cigar_bytes.chunks_exact(4) {
        let word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
        let op = word & 0xF;
        let oplen = (word >> 4) as usize;
        match op {
            0 | 7 | 8 => {
                // M, =, X
                seen_aligned = true;
                q_aligned += oplen;
                r_consumed += oplen;
            }
            1 => {
                // I
                seen_aligned = true;
                q_aligned += oplen;
            }
            2 | 3 => {
                // D, N
                seen_aligned = true;
                r_consumed += oplen;
            }
            4 | 5 => {
                // S, H
                if !seen_aligned {
                    lead_clip += oplen;
                } else {
                    trail_clip += oplen;
                }
            }
            _ => {}
        }
    }
    (lead_clip, trail_clip, q_aligned, r_consumed)
}

/// Parses a BGZF-compressed or uncompressed BAM file and extracts link-spanning evidence.
pub fn collect_bam_evidence<P: AsRef<Path>>(
    path: P,
    graph: &GfaGraph,
    cfg: &VerifyConfig,
) -> io::Result<AlignmentEvidence> {
    let mut stream = open_bam_stream(path, cfg.threads)?;
    let mut magic = [0u8; 4];
    stream.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM magic header",
        ));
    }

    let l_text = read_u32_le(&mut stream)? as usize;
    if l_text > 0 {
        let mut skip = vec![0u8; l_text];
        stream.read_exact(&mut skip)?;
    }

    let n_ref = read_u32_le(&mut stream)? as usize;
    let mut collector = EvidenceCollector::new(graph, cfg);
    let mut ref_targets: Vec<TargetRef> = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::with_capacity(128);

    for _ in 0..n_ref {
        let l_name = read_u32_le(&mut stream)? as usize;
        name_buf.resize(l_name, 0);
        stream.read_exact(&mut name_buf)?;
        let clean = name_buf
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(name_buf.len());
        let name = String::from_utf8_lossy(&name_buf[..clean]);
        let _l_ref = read_u32_le(&mut stream)?;
        ref_targets.push(collector.resolve_target(&name));
    }

    let mut rec_buf: Vec<u8> = Vec::with_capacity(4096);
    while let Some(block_size) = read_u32_le_or_eof(&mut stream)? {
        let bsz = block_size as usize;
        if bsz < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32-byte fixed header",
            ));
        }
        rec_buf.resize(bsz, 0);
        stream.read_exact(&mut rec_buf)?;
        collector.total_records += 1;

        let ref_id = i32::from_le_bytes([rec_buf[0], rec_buf[1], rec_buf[2], rec_buf[3]]);
        let pos = i32::from_le_bytes([rec_buf[4], rec_buf[5], rec_buf[6], rec_buf[7]]);
        if ref_id < 0 || (ref_id as usize) >= ref_targets.len() || pos < 0 {
            continue;
        }
        let target = ref_targets[ref_id as usize];
        if matches!(target, TargetRef::Unknown) {
            continue;
        }

        let l_read_name = rec_buf[8] as usize;
        let mapq = rec_buf[9];
        let n_cigar_op = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
        let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
        if (flag & (0x4 | 0x100 | 0x200 | 0x400)) != 0 {
            continue;
        }
        let l_seq = u32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]) as usize;

        let qname_start = 32usize;
        let cigar_start = qname_start + l_read_name;
        let seq_start = cigar_start + n_cigar_op * 4;
        let qual_start = seq_start + l_seq.div_ceil(2);
        let aux_start = qual_start + l_seq;
        if aux_start > bsz {
            continue;
        }

        let qname_raw = &rec_buf[qname_start..cigar_start];
        let qname_clean = qname_raw
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(qname_raw.len());
        let qname = std::str::from_utf8(&qname_raw[..qname_clean]).unwrap_or("");

        // Handle BAM long-CIGAR CG:B:I convention when CIGAR overflows 16-bit n_cigar_op.
        let mut cigar_slice = &rec_buf[cigar_start..seq_start];
        if n_cigar_op == 2 && aux_start < bsz {
            let op0 = u32::from_le_bytes([
                cigar_slice[0],
                cigar_slice[1],
                cigar_slice[2],
                cigar_slice[3],
            ]);
            if (op0 & 0xF) == 4 && ((op0 >> 4) as usize) == l_seq {
                if let Some(cg) = find_cg_aux(&rec_buf[aux_start..bsz]) {
                    cigar_slice = cg;
                }
            }
        }

        let (lead_clip, trail_clip, q_aligned, r_consumed) = decode_bam_cigar(cigar_slice);
        if r_consumed == 0 || q_aligned == 0 {
            continue;
        }
        let q_len = lead_clip + q_aligned + trail_clip;
        let is_rev = (flag & 0x10) != 0;
        let (q_start, q_end) = if !is_rev {
            (lead_clip, lead_clip + q_aligned)
        } else {
            (trail_clip, trail_clip + q_aligned)
        };
        let t_start = pos as usize;
        let t_end = t_start + r_consumed;
        let is_primary = (flag & 0x800) == 0;
        let mate = if (flag & 0x1) != 0 {
            if (flag & 0x40) != 0 {
                1
            } else if (flag & 0x80) != 0 {
                2
            } else {
                0
            }
        } else {
            0
        };

        collector.record_alignment(
            qname, target, is_rev, is_primary, mate, q_start, q_end, q_len, t_start, t_end, mapq,
        );
    }

    Ok(collector.finalize())
}
