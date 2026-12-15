//! Bidirected OLC string graph, exact Myers (2005) transitive edge reduction,
//! tip clipping, strain-aware bubble popping, and maximal unitig extraction.

use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};

use crate::overlap::{ContainedAttachment, Overlap, OverlapKind};

/// Directed edge in the bidirected string graph (`from -> to`).
#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub to: u32,
    /// Number of new bases added when extending from `from` to `to` (`L(to) - ovl(to)`).
    pub overhang: u32,
    /// Estimated overlap length in bp.
    pub ovl_len: u32,
    /// Base-level overlap identity.
    pub identity: f32,
}

/// Returns the reverse-complement twin vertex (`v ^ 1`).
#[inline(always)]
pub fn rc_vertex(v: u32) -> u32 {
    v ^ 1
}

/// Returns the underlying read ID of oriented vertex `v`.
#[inline(always)]
pub fn vertex_read(v: u32) -> u32 {
    v >> 1
}

/// Returns `true` if oriented vertex `v` is reverse-complemented.
#[inline(always)]
pub fn vertex_is_rev(v: u32) -> bool {
    (v & 1) == 1
}

/// Summary statistics from Stage 3 graph construction and simplification.
#[derive(Clone, Debug, Default)]
pub struct GraphStats {
    pub vertices_active: usize,
    pub directed_edges_initial: usize,
    pub transitive_edges_removed: usize,
    pub suboptimal_bridges_removed: usize,
    pub tips_clipped: usize,
    pub bubbles_popped: usize,
    pub raw_unitigs: usize,
    pub circular_unitigs: usize,
}

/// A maximal non-branching unitig extracted from the simplified string graph.
#[derive(Clone, Debug)]
pub struct Unitig {
    /// Oriented vertices `v_0, v_1, ..., v_{m-1}` along the unitig path.
    pub vertices: Vec<u32>,
    /// Edge overhangs along the unitig:
    /// - For linear unitigs: `edges.len() == vertices.len() - 1` (`v_i -> v_{i+1}`).
    /// - For circular unitigs: `edges.len() == vertices.len()` (last edge wraps `v_{m-1} -> v_0`).
    pub edges: Vec<Edge>,
    pub circular: bool,
    /// Approximate unpolished sequence length in bp.
    pub approx_len: usize,
}

/// Raw inter-unitig link between canonical unitig indices before final filtering/naming.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct RawUnitigLink {
    pub from_utg: usize,
    pub from_rev: bool,
    pub to_utg: usize,
    pub to_rev: bool,
    pub overlap_bp: u32,
}

/// Skew-symmetric bidirected string graph over `2 * n_reads` oriented vertices.
pub struct StringGraph {
    pub n_reads: usize,
    pub read_lens: Vec<u32>,
    /// Outgoing edges for each oriented vertex `0..2*n_reads`.
    pub out_edges: Vec<Vec<Edge>>,
    /// Number of contained/absorbed reads supporting each read ID (including self = 1).
    pub read_support: Vec<u32>,
    /// Contained / popped-bubble reads attached to each container read.
    pub attachments: Vec<Vec<ContainedAttachment>>,
}

impl StringGraph {
    /// Builds a skew-symmetric bidirected string graph from dovetail overlaps and containment data.
    pub fn build(
        read_lens: Vec<u32>,
        dovetails: &[Overlap],
        contained_attachments: &[ContainedAttachment],
    ) -> Self {
        let n_reads = read_lens.len();
        let n_verts = n_reads * 2;
        let mut out_edges: Vec<Vec<Edge>> = vec![Vec::new(); n_verts];

        for o in dovetails {
            let u_q = 2 * o.q_id;
            let u_t = 2 * o.t_id + if o.rev { 1 } else { 0 };
            let (from, to, oh_fwd, oh_rev) = match o.kind {
                OverlapKind::DovetailQtoT => {
                    let oh_f = o.t_len.saturating_sub(o.t_e);
                    let oh_r = o.q_s;
                    (u_q, u_t, oh_f, oh_r)
                }
                OverlapKind::DovetailTtoQ => {
                    let oh_f = o.q_len.saturating_sub(o.q_e);
                    let oh_r = o.t_s;
                    (u_t, u_q, oh_f, oh_r)
                }
                _ => continue,
            };
            if oh_fwd == 0 || oh_rev == 0 {
                continue;
            }
            Self::insert_edge(
                &mut out_edges[from as usize],
                Edge {
                    to,
                    overhang: oh_fwd,
                    ovl_len: o.ovl_len,
                    identity: o.identity,
                },
            );
            Self::insert_edge(
                &mut out_edges[rc_vertex(to) as usize],
                Edge {
                    to: rc_vertex(from),
                    overhang: oh_rev,
                    ovl_len: o.ovl_len,
                    identity: o.identity,
                },
            );
        }

        // Sort outgoing edges ascending by overhang length for Myers transitive reduction.
        for edges in &mut out_edges {
            edges.sort_unstable_by(|a, b| {
                a.overhang
                    .cmp(&b.overhang)
                    .then_with(|| b.ovl_len.cmp(&a.ovl_len))
                    .then_with(|| a.to.cmp(&b.to))
            });
        }

        let mut read_support = vec![1u32; n_reads];
        let mut attachments: Vec<Vec<ContainedAttachment>> = vec![Vec::new(); n_reads];
        for &att in contained_attachments {
            let cid = att.container_id as usize;
            if cid < n_reads {
                read_support[cid] += 1;
                attachments[cid].push(att);
            }
        }

        Self {
            n_reads,
            read_lens,
            out_edges,
            read_support,
            attachments,
        }
    }

    fn insert_edge(list: &mut Vec<Edge>, edge: Edge) {
        for existing in list.iter_mut() {
            if existing.to == edge.to {
                if edge.ovl_len > existing.ovl_len
                    || (edge.ovl_len == existing.ovl_len && edge.identity > existing.identity)
                {
                    *existing = edge;
                }
                return;
            }
        }
        list.push(edge);
    }

    /// Returns out-degree of oriented vertex `v`.
    #[inline(always)]
    pub fn out_deg(&self, v: u32) -> usize {
        self.out_edges[v as usize].len()
    }

    /// Returns in-degree of oriented vertex `v` (equal to `out_deg(rc(v))` by skew-symmetry).
    #[inline(always)]
    pub fn in_deg(&self, v: u32) -> usize {
        self.out_edges[rc_vertex(v) as usize].len()
    }

    /// Counts total directed edges in the graph.
    pub fn edge_count(&self) -> usize {
        self.out_edges.iter().map(|v| v.len()).sum()
    }

    /// Removes directed edge `u -> w` AND its reverse-complement twin `rc(w) -> rc(u)`.
    pub fn remove_edge_pair(&mut self, u: u32, w: u32) -> bool {
        let mut removed = false;
        let list_u = &mut self.out_edges[u as usize];
        if let Some(pos) = list_u.iter().position(|e| e.to == w) {
            list_u.remove(pos);
            removed = true;
        }
        let rc_w = rc_vertex(w);
        let rc_u = rc_vertex(u);
        let list_rc = &mut self.out_edges[rc_w as usize];
        if let Some(pos) = list_rc.iter().position(|e| e.to == rc_u) {
            list_rc.remove(pos);
        }
        removed
    }

    /// Exact Myers (2005) Algorithm 1 transitive edge reduction with indel fuzz tolerance.
    ///
    /// Returns the number of directed edges removed.
    pub fn transitive_reduce(&mut self) -> usize {
        let n_verts = self.out_edges.len();
        const VACANT: u8 = 0;
        const INPLAY: u8 = 1;
        const ELIMINATED: u8 = 2;

        #[inline(always)]
        fn fuzz_for(len: u32) -> u32 {
            (len / 20).max(120).min(1000)
        }

        // Ensure outgoing lists are sorted ascending by overhang.
        for edges in &mut self.out_edges {
            edges.sort_unstable_by(|a, b| {
                a.overhang
                    .cmp(&b.overhang)
                    .then_with(|| b.ovl_len.cmp(&a.ovl_len))
                    .then_with(|| a.to.cmp(&b.to))
            });
        }

        let mut mark = vec![VACANT; n_verts];
        let mut direct_len = vec![0u32; n_verts];
        let mut reduced: Vec<Vec<bool>> = self
            .out_edges
            .iter()
            .map(|e| vec![false; e.len()])
            .collect();

        for v in 0..n_verts {
            let deg = self.out_edges[v].len();
            if deg < 2 {
                continue;
            }
            let max_oh = self.out_edges[v][deg - 1].overhang;
            let longest = max_oh.saturating_add(fuzz_for(max_oh));

            for e in &self.out_edges[v] {
                mark[e.to as usize] = INPLAY;
                direct_len[e.to as usize] = e.overhang;
            }

            // Pass 1: eliminate `v -> x` whenever `v -> w -> x` matches within fuzz.
            for idx1 in 0..deg {
                let e1 = self.out_edges[v][idx1];
                let w = e1.to as usize;
                if mark[w] != INPLAY {
                    continue;
                }
                for e2 in &self.out_edges[w] {
                    let path_len = e1.overhang.saturating_add(e2.overhang);
                    if path_len > longest {
                        break;
                    }
                    let x = e2.to as usize;
                    if mark[x] == INPLAY {
                        let d_len = direct_len[x];
                        if path_len.abs_diff(d_len) <= fuzz_for(d_len) {
                            mark[x] = ELIMINATED;
                        }
                    }
                }
            }

            // Pass 2: Myers fuzz step for short secondary overhangs.
            for idx1 in 0..deg {
                let e1 = self.out_edges[v][idx1];
                let w = e1.to as usize;
                if mark[w] != INPLAY {
                    continue;
                }
                for (k, e2) in self.out_edges[w].iter().enumerate() {
                    if k > 0 && e2.overhang >= 120 {
                        break;
                    }
                    let x = e2.to as usize;
                    if mark[x] == INPLAY {
                        let path_len = e1.overhang.saturating_add(e2.overhang);
                        let d_len = direct_len[x];
                        if path_len.abs_diff(d_len) <= fuzz_for(d_len) {
                            mark[x] = ELIMINATED;
                        }
                    }
                }
            }

            for (idx, e) in self.out_edges[v].iter().enumerate() {
                if mark[e.to as usize] == ELIMINATED {
                    reduced[v][idx] = true;
                }
                mark[e.to as usize] = VACANT;
            }
        }

        // Symmetrize reductions: remove `(v -> w)` if either `(v -> w)` or `(rc(w) -> rc(v))` is transitive.
        let mut to_remove: Vec<(u32, u32)> = Vec::new();
        for v in 0..n_verts {
            for (idx, e) in self.out_edges[v].iter().enumerate() {
                if reduced[v][idx] {
                    to_remove.push((v as u32, e.to));
                }
            }
        }

        let before = self.edge_count();
        for (u, w) in to_remove {
            self.remove_edge_pair(u, w);
        }
        before - self.edge_count()
    }

    /// Removes doubly suboptimal overlap bridges left after Myers transitive reduction.
    ///
    /// When `--snp-filter` rejects intermediate cross-strain overlaps, a short residual overlap
    /// through a conserved 0-SNP window can survive transitive reduction as an irreducible edge
    /// `u -> w` whose overlap length is much shorter than both `u`'s best outgoing overlap and
    /// `w`'s best incoming overlap. Removing edges strictly dominated (`ovl < ratio * best`) at
    /// both endpoints preserves connectivity and true repeat junctions while untangling strains.
    pub fn prune_suboptimal_bridges(&mut self, max_ovl_ratio: f64) -> usize {
        let n_verts = self.out_edges.len();
        let mut best_out = vec![0u32; n_verts];
        for v in 0..n_verts {
            best_out[v] = self.out_edges[v]
                .iter()
                .map(|e| e.ovl_len)
                .max()
                .unwrap_or(0);
        }

        let mut to_remove: Vec<(u32, u32)> = Vec::new();
        for u in 0..n_verts {
            if self.out_edges[u].len() < 2 {
                continue;
            }
            let bu = best_out[u] as f64;
            for e in &self.out_edges[u] {
                let w = e.to;
                if self.in_deg(w) < 2 {
                    continue;
                }
                // By skew-symmetry, incoming edges to `w` are outgoing edges of `rc(w)`.
                let bw = best_out[rc_vertex(w) as usize] as f64;
                let ovl = e.ovl_len as f64;
                if ovl < bu * max_ovl_ratio && ovl < bw * max_ovl_ratio {
                    to_remove.push((u as u32, w));
                }
            }
        }

        let before = self.edge_count();
        for (u, w) in to_remove {
            // Re-verify neither endpoint becomes disconnected by simultaneous deletions.
            if self.out_deg(u) >= 2 && self.in_deg(w) >= 2 {
                self.remove_edge_pair(u, w);
            }
        }
        before - self.edge_count()
    }

    /// Clips short dead-end tips iteratively while preserving the longest branch at junctions.
    pub fn clip_tips(&mut self, max_tip_reads: usize, max_tip_bp: usize) -> usize {
        let mut total_clipped = 0usize;
        let n_verts = self.out_edges.len();

        loop {
            let mut clipped_this_round = 0usize;
            for u in 0..n_verts {
                let u32_id = u as u32;
                if self.out_deg(u32_id) < 2 {
                    continue;
                }

                // Measure every outgoing branch from `u`: `(edge_to, is_dead_end, tip_nodes, tip_bp)`.
                let outs: Vec<Edge> = self.out_edges[u].clone();
                let mut branch_info: Vec<(u32, bool, Vec<(u32, u32)>, usize)> = Vec::new();

                for e in &outs {
                    let mut path_edges = vec![(u32_id, e.to)];
                    let mut cur = e.to;
                    let mut bp = e.overhang as usize;
                    let mut is_tip = false;

                    for _ in 0..max_tip_reads {
                        let ind = self.in_deg(cur);
                        let outd = self.out_deg(cur);
                        if ind != 1 {
                            break;
                        }
                        if outd == 0 {
                            if bp <= max_tip_bp {
                                is_tip = true;
                            }
                            break;
                        }
                        if outd > 1 {
                            break;
                        }
                        let next_e = self.out_edges[cur as usize][0];
                        if next_e.to == u32_id || next_e.to == cur {
                            break;
                        }
                        path_edges.push((cur, next_e.to));
                        bp += next_e.overhang as usize;
                        cur = next_e.to;
                        if bp > max_tip_bp {
                            break;
                        }
                    }

                    branch_info.push((e.to, is_tip, path_edges, bp));
                }

                let n_tips = branch_info.iter().filter(|b| b.1).count();
                if n_tips == 0 {
                    continue;
                }

                // Keep at least one branch if all outgoing branches are dead-end tips.
                let keep_idx = if n_tips == branch_info.len() {
                    branch_info
                        .iter()
                        .enumerate()
                        .max_by_key(|(_, b)| b.3)
                        .map(|(idx, _)| idx)
                } else {
                    None
                };

                for (idx, (_, is_tip, path_edges, _)) in branch_info.into_iter().enumerate() {
                    if !is_tip || Some(idx) == keep_idx {
                        continue;
                    }
                    let mut removed_any = false;
                    for (a, b) in path_edges {
                        if self.remove_edge_pair(a, b) {
                            removed_any = true;
                        }
                    }
                    if removed_any {
                        clipped_this_round += 1;
                        total_clipped += 1;
                    }
                }
            }

            if clipped_this_round == 0 {
                break;
            }
        }

        total_clipped
    }

    /// Pops residual sequencing-error and containment bubbles while preserving true strain bubbles
    /// when `snp_filter` is enabled.
    pub fn pop_bubbles(
        &mut self,
        max_bubble_nodes: usize,
        max_bubble_bp: usize,
        snp_filter: bool,
    ) -> usize {
        let mut total_popped = 0usize;
        let n_verts = self.out_edges.len();

        loop {
            let mut popped_this_round = 0usize;
            for s in 0..n_verts {
                let s_id = s as u32;
                if self.out_deg(s_id) < 2 {
                    continue;
                }

                // Trace simple linear branches starting from each outgoing edge of `s_id`
                // until they converge at a common vertex `t_id`.
                let outs: Vec<Edge> = self.out_edges[s].clone();
                let mut paths_by_sink: BTreeMap<u32, Vec<BubbleBranch>> = BTreeMap::new();

                for e in &outs {
                    let mut nodes = Vec::new();
                    let mut edges = vec![(s_id, e.to)];
                    let mut cur = e.to;
                    let mut dist = e.overhang as usize;
                    let mut support = 0u64;
                    let mut id_sum = e.identity as f64;
                    let mut valid = true;

                    // Case 1: direct edge `s -> t` (0 internal nodes).
                    if self.in_deg(cur) >= 2 {
                        paths_by_sink.entry(cur).or_default().push(BubbleBranch {
                            internal_nodes: Vec::new(),
                            edges,
                            dist,
                            support: 0,
                            avg_id: id_sum,
                        });
                        continue;
                    }

                    // Case 2: walk internal chain until convergence (`in_deg >= 2`) or dead-end/branch.
                    while nodes.len() < max_bubble_nodes && dist <= max_bubble_bp {
                        if cur == s_id || cur == rc_vertex(s_id) {
                            valid = false;
                            break;
                        }
                        if self.out_deg(cur) != 1 {
                            valid = false;
                            break;
                        }
                        nodes.push(cur);
                        support += self.read_support[vertex_read(cur) as usize] as u64;
                        let ne = self.out_edges[cur as usize][0];
                        edges.push((cur, ne.to));
                        dist += ne.overhang as usize;
                        id_sum += ne.identity as f64;
                        cur = ne.to;
                        if self.in_deg(cur) >= 2 {
                            break;
                        }
                    }

                    if valid && self.in_deg(cur) >= 2 && cur != s_id && dist <= max_bubble_bp {
                        let avg_id = id_sum / (edges.len() as f64);
                        paths_by_sink.entry(cur).or_default().push(BubbleBranch {
                            internal_nodes: nodes,
                            edges,
                            dist,
                            support,
                            avg_id,
                        });
                    }
                }

                // Also try bounded Dijkstra superbubble detection if direct simple-chain check found none.
                if !paths_by_sink.values().any(|v| v.len() >= 2) {
                    if let Some(popped) =
                        self.try_pop_superbubble(s_id, max_bubble_nodes, max_bubble_bp, snp_filter)
                    {
                        if popped {
                            popped_this_round += 1;
                            total_popped += 1;
                            continue;
                        }
                    }
                }

                // Pop any convergent bubble group at sink `t`.
                for (t_id, mut branches) in paths_by_sink {
                    if branches.len() < 2 || t_id == s_id {
                        continue;
                    }
                    // Verify path lengths are compatible (within 20% or 1500 bp).
                    let min_d = branches.iter().map(|b| b.dist).min().unwrap_or(0);
                    let max_d = branches.iter().map(|b| b.dist).max().unwrap_or(0);
                    if max_d.saturating_sub(min_d) > (max_d / 5).max(1500) {
                        continue;
                    }

                    // Rank branches: prefer higher read support, then higher avg identity, then longer path.
                    branches.sort_by(|a, b| {
                        b.support
                            .cmp(&a.support)
                            .then_with(|| {
                                b.avg_id
                                    .partial_cmp(&a.avg_id)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                            })
                            .then_with(|| b.dist.cmp(&a.dist))
                            .then_with(|| a.edges.cmp(&b.edges))
                    });

                    let best = &branches[0];
                    for alt in &branches[1..] {
                        // Strain-preservation guard when `--snp-filter` is active:
                        // do not pop a well-supported multi-read alternative branch.
                        if snp_filter
                            && alt.internal_nodes.len() >= 3
                            && alt.support >= 4
                            && best.support < alt.support * 3
                        {
                            continue;
                        }
                        let mut removed_any = false;
                        for &(a, b) in &alt.edges {
                            if self.remove_edge_pair(a, b) {
                                removed_any = true;
                            }
                        }
                        if removed_any {
                            // Transfer read support from popped branch to winning branch anchor.
                            if let Some(&win_node) = best.internal_nodes.first() {
                                let win_rid = vertex_read(win_node) as usize;
                                for &lost_node in &alt.internal_nodes {
                                    let lost_rid = vertex_read(lost_node) as usize;
                                    self.read_support[win_rid] += self.read_support[lost_rid];
                                }
                            }
                            popped_this_round += 1;
                            total_popped += 1;
                        }
                    }
                }
            }

            if popped_this_round == 0 {
                break;
            }
        }

        total_popped
    }

    /// Detects and pops a small multi-step superbubble starting at `s` via bounded Dijkstra search.
    fn try_pop_superbubble(
        &mut self,
        s: u32,
        max_nodes: usize,
        max_dist: usize,
        snp_filter: bool,
    ) -> Option<bool> {
        // Bounded Dijkstra tracking `(Reverse(dist), vertex)` and predecessor with highest support.
        let mut dist: HashMap<u32, usize> = HashMap::new();
        let mut pred: HashMap<u32, u32> = HashMap::new();
        let mut visited: HashSet<u32> = HashSet::new();
        let mut heap: BinaryHeap<(std::cmp::Reverse<usize>, u32)> = BinaryHeap::new();

        dist.insert(s, 0);
        heap.push((std::cmp::Reverse(0), s));
        let mut sink: Option<u32> = None;

        while let Some((std::cmp::Reverse(d), u)) = heap.pop() {
            if !visited.insert(u) {
                continue;
            }
            if visited.len() > max_nodes || d > max_dist {
                return None;
            }
            if u != s && visited.len() >= 3 && heap.is_empty() {
                // Verify all incoming edges to `u` originate inside `visited`.
                let all_in = self.out_edges[rc_vertex(u) as usize]
                    .iter()
                    .all(|e| visited.contains(&rc_vertex(e.to)));
                if all_in {
                    sink = Some(u);
                    break;
                }
            }
            for e in &self.out_edges[u as usize] {
                if e.to == s || e.to == rc_vertex(s) {
                    return None;
                }
                let nd = d + e.overhang as usize;
                if nd > max_dist {
                    return None;
                }
                if nd < *dist.get(&e.to).unwrap_or(&usize::MAX) {
                    dist.insert(e.to, nd);
                    pred.insert(e.to, u);
                    heap.push((std::cmp::Reverse(nd), e.to));
                }
            }
        }

        let t = sink?;
        if snp_filter && visited.len() > 6 {
            return None;
        }

        // Reconstruct winning shortest/highest-support path from `s` to `t`.
        let mut keep_edges: HashSet<(u32, u32)> = HashSet::new();
        let mut cur = t;
        while cur != s {
            let p = *pred.get(&cur)?;
            keep_edges.insert((p, cur));
            cur = p;
        }

        // Remove all other internal edges inside `visited` except those on `keep_edges`.
        let mut drop_edges = Vec::new();
        for &u in &visited {
            if u == t {
                continue;
            }
            for e in &self.out_edges[u as usize] {
                if visited.contains(&e.to) && !keep_edges.contains(&(u, e.to)) {
                    drop_edges.push((u, e.to));
                }
            }
        }
        if drop_edges.is_empty() {
            return None;
        }
        drop_edges.sort_unstable();
        let mut removed_any = false;
        for (a, b) in drop_edges {
            if self.remove_edge_pair(a, b) {
                removed_any = true;
            }
        }
        Some(removed_any)
    }

    /// Extracts canonical maximal vertex-disjoint unitigs and inter-unitig GFA links.
    ///
    /// An edge `u -> w` is interior to a unitig iff `out_deg(u) == 1 && in_deg(w) == 1`.
    /// This condition is strictly skew-symmetric, ensuring every unitig `U` has an exact
    /// reverse-complement twin `rc(U)`.
    pub fn extract_unitigs(&self) -> (Vec<Unitig>, Vec<RawUnitigLink>) {
        let n_verts = self.out_edges.len();
        let mut visited = vec![false; n_verts];
        let mut all_unitigs: Vec<Unitig> = Vec::new();

        // Helper: checks whether `u` has a unique interior predecessor `p -> u`.
        let has_interior_pred = |u: u32| -> bool {
            if self.in_deg(u) != 1 {
                return false;
            }
            let p = rc_vertex(self.out_edges[rc_vertex(u) as usize][0].to);
            self.out_deg(p) == 1
        };

        // Helper: returns unique interior successor edge `(w, edge)` if `u -> w` is interior.
        let interior_succ = |u: u32| -> Option<Edge> {
            if self.out_deg(u) != 1 {
                return None;
            }
            let e = self.out_edges[u as usize][0];
            if self.in_deg(e.to) == 1 {
                Some(e)
            } else {
                None
            }
        };

        // Pass 1: linear unitigs starting from vertices without an interior predecessor.
        for v_idx in 0..n_verts {
            let v = v_idx as u32;
            if visited[v_idx] {
                continue;
            }
            let active = self.out_deg(v) > 0 || self.in_deg(v) > 0;
            if !active {
                continue;
            }
            if has_interior_pred(v) {
                continue;
            }

            let mut verts = vec![v];
            let mut edges = Vec::new();
            visited[v_idx] = true;
            let mut cur = v;
            let mut circular = false;

            while let Some(e) = interior_succ(cur) {
                if e.to == v {
                    edges.push(e);
                    circular = true;
                    break;
                }
                if visited[e.to as usize] {
                    break;
                }
                edges.push(e);
                verts.push(e.to);
                visited[e.to as usize] = true;
                cur = e.to;
            }

            // Detect self-looping linear unitig whose last vertex points exclusively back to `v`.
            if !circular && self.out_deg(cur) == 1 && self.out_edges[cur as usize][0].to == v {
                edges.push(self.out_edges[cur as usize][0]);
                circular = true;
            }

            let approx_len = compute_unitig_approx_len(&verts, &edges, circular, &self.read_lens);
            all_unitigs.push(Unitig {
                vertices: verts,
                edges,
                circular,
                approx_len,
            });
        }

        // Pass 2: pure circular unitigs where every vertex has `in_deg == 1 && out_deg == 1`.
        for v_idx in 0..n_verts {
            let v = v_idx as u32;
            if visited[v_idx] {
                continue;
            }
            if self.out_deg(v) != 1 || self.in_deg(v) != 1 {
                continue;
            }

            let mut verts = vec![v];
            let mut edges = Vec::new();
            visited[v_idx] = true;
            let mut cur = v;
            let mut circular = false;

            loop {
                let e = self.out_edges[cur as usize][0];
                if e.to == v {
                    edges.push(e);
                    circular = true;
                    break;
                }
                if visited[e.to as usize] {
                    break;
                }
                edges.push(e);
                verts.push(e.to);
                visited[e.to as usize] = true;
                cur = e.to;
            }

            let approx_len = compute_unitig_approx_len(&verts, &edges, circular, &self.read_lens);
            all_unitigs.push(Unitig {
                vertices: verts,
                edges,
                circular,
                approx_len,
            });
        }

        // Map each vertex to `(raw_utg_idx)` so we can deduplicate reverse-complement twin unitigs.
        let mut vert_to_raw: Vec<usize> = vec![usize::MAX; n_verts];
        for (uid, utg) in all_unitigs.iter().enumerate() {
            for &v in &utg.vertices {
                vert_to_raw[v as usize] = uid;
            }
        }

        let mut canonical_unitigs: Vec<Unitig> = Vec::new();
        // Maps `raw_utg_idx -> (canon_idx, is_rev)`.
        let mut raw_to_canon: Vec<Option<(usize, bool)>> = vec![None; all_unitigs.len()];

        for uid in 0..all_unitigs.len() {
            if raw_to_canon[uid].is_some() {
                continue;
            }
            let first_v = all_unitigs[uid].vertices[0];
            let twin_uid = vert_to_raw[rc_vertex(first_v) as usize];
            let canon_idx = canonical_unitigs.len();

            if twin_uid != usize::MAX && twin_uid != uid && raw_to_canon[twin_uid].is_none() {
                // Pick canonical orientation deterministically by smallest min vertex ID.
                let min_a = *all_unitigs[uid].vertices.iter().min().unwrap();
                let min_b = *all_unitigs[twin_uid].vertices.iter().min().unwrap();
                if min_a <= min_b {
                    canonical_unitigs.push(all_unitigs[uid].clone());
                    raw_to_canon[uid] = Some((canon_idx, false));
                    raw_to_canon[twin_uid] = Some((canon_idx, true));
                } else {
                    canonical_unitigs.push(all_unitigs[twin_uid].clone());
                    raw_to_canon[twin_uid] = Some((canon_idx, false));
                    raw_to_canon[uid] = Some((canon_idx, true));
                }
            } else {
                canonical_unitigs.push(all_unitigs[uid].clone());
                raw_to_canon[uid] = Some((canon_idx, false));
            }
        }

        // Build inter-unitig GFA links (and circular self-links with `0M`).
        let mut link_set: HashSet<RawUnitigLink> = HashSet::new();
        let mut links: Vec<RawUnitigLink> = Vec::new();

        for (cid, utg) in canonical_unitigs.iter().enumerate() {
            if utg.circular {
                let link = RawUnitigLink {
                    from_utg: cid,
                    from_rev: false,
                    to_utg: cid,
                    to_rev: false,
                    overlap_bp: 0,
                };
                if link_set.insert(link) {
                    links.push(link);
                }
            }
        }

        // Scan non-interior edges leaving the end of every raw unitig.
        for (raw_u, utg) in all_unitigs.iter().enumerate() {
            if utg.circular {
                continue;
            }
            let Some((from_c, from_rev)) = raw_to_canon[raw_u] else {
                continue;
            };
            let last_v = *utg.vertices.last().unwrap();
            for e in &self.out_edges[last_v as usize] {
                let raw_w = vert_to_raw[e.to as usize];
                if raw_w == usize::MAX {
                    continue;
                }
                let Some((to_c, to_rev)) = raw_to_canon[raw_w] else {
                    continue;
                };
                // Canonicalize link orientation so each undirected GFA link is emitted once.
                let fwd = RawUnitigLink {
                    from_utg: from_c,
                    from_rev,
                    to_utg: to_c,
                    to_rev,
                    overlap_bp: e.ovl_len,
                };
                let rev = RawUnitigLink {
                    from_utg: to_c,
                    from_rev: !to_rev,
                    to_utg: from_c,
                    to_rev: !from_rev,
                    overlap_bp: e.ovl_len,
                };
                let chosen = if (fwd.from_utg, fwd.from_rev, fwd.to_utg, fwd.to_rev)
                    <= (rev.from_utg, rev.from_rev, rev.to_utg, rev.to_rev)
                {
                    fwd
                } else {
                    rev
                };
                if link_set.insert(chosen) {
                    links.push(chosen);
                }
            }
        }

        (canonical_unitigs, links)
    }

    /// Runs the complete Stage 3 simplification pipeline (Myers transitive reduction,
    /// tip clipping, bubble popping, post-bubble tip clipping, and unitig extraction).
    pub fn simplify_and_extract(
        &mut self,
        snp_filter: bool,
    ) -> (Vec<Unitig>, Vec<RawUnitigLink>, GraphStats) {
        let mut stats = GraphStats::default();
        stats.vertices_active = (0..self.out_edges.len())
            .filter(|&v| self.out_deg(v as u32) > 0 || self.in_deg(v as u32) > 0)
            .count();
        stats.directed_edges_initial = self.edge_count();

        stats.transitive_edges_removed = self.transitive_reduce();
        if snp_filter {
            stats.suboptimal_bridges_removed = self.prune_suboptimal_bridges(0.85);
        }
        stats.tips_clipped = self.clip_tips(4, 25_000);
        stats.bubbles_popped = self.pop_bubbles(16, 45_000, snp_filter);
        if snp_filter {
            stats.suboptimal_bridges_removed += self.prune_suboptimal_bridges(0.85);
        }
        stats.tips_clipped += self.clip_tips(4, 25_000);

        let (unitigs, links) = self.extract_unitigs();
        stats.raw_unitigs = unitigs.len();
        stats.circular_unitigs = unitigs.iter().filter(|u| u.circular).count();
        (unitigs, links, stats)
    }
}

struct BubbleBranch {
    internal_nodes: Vec<u32>,
    edges: Vec<(u32, u32)>,
    dist: usize,
    support: u64,
    avg_id: f64,
}

fn compute_unitig_approx_len(
    verts: &[u32],
    edges: &[Edge],
    circular: bool,
    read_lens: &[u32],
) -> usize {
    if verts.is_empty() {
        return 0;
    }
    if circular {
        edges.iter().map(|e| e.overhang as usize).sum()
    } else {
        let first_len = read_lens[vertex_read(verts[0]) as usize] as usize;
        let ext: usize = edges.iter().map(|e| e.overhang as usize).sum();
        first_len + ext
    }
}
