use crate::pileup::{base_to_idx, idx_to_base, WindowEditStats, DEFAULT_QUAL, MAX_QUAL_WEIGHT};

const SCORE_MATCH: i32 = 5;
const SCORE_MISMATCH: i32 = -4;
const SCORE_GAP: i32 = -6;
const NEG_INF: i32 = i32::MIN / 4;

/// Backtrace move encoding packed into a `u32` (`(pred_node << 2) | move_code`).
const BT_START: u32 = 0;
const BT_DIAG: u32 = 1;
const BT_DEL: u32 = 2;
const BT_INS: u32 = 3;

/// A read slice extracted over a window's extended interval `[ext_start, ext_end)`.
#[derive(Clone, Debug)]
pub struct ReadSlice {
    pub seq: Vec<u8>,
    pub mean_q: u32,
    pub mapq: u8,
    /// Offset relative to `ext_start` where this read slice begins.
    pub local_start: usize,
    /// Offset relative to `ext_start` where this read slice ends.
    pub local_end: usize,
    pub spans_left: bool,
    pub spans_right: bool,
}

impl ReadSlice {
    /// Ranking key prioritizing full-spanning reads, then MAPQ, then mean base quality.
    #[inline]
    pub fn rank_key(&self) -> (u8, usize, u8, u32) {
        let span_flag = (self.spans_left as u8) + (self.spans_right as u8);
        let ref_span = self.local_end.saturating_sub(self.local_start);
        (span_flag, ref_span, self.mapq, self.mean_q)
    }
}

struct PoaNode {
    base: u8,
    col_id: u32,
    weight: u32,
    anchor_pos: usize,
    in_edges: Vec<u32>,
    out_edges: Vec<(u32, u32)>,
}

/// Exact SPOA-style Partial Order Alignment DAG with column-level topological invariant.
pub struct PoaGraph {
    nodes: Vec<PoaNode>,
    /// Per alignment column: `[node_A, node_C, node_G, node_T]` (`u32::MAX` if absent).
    col_members: Vec<[u32; 4]>,
    /// Start/end nodes and weights of all aligned sequences (including draft backbone).
    seq_paths: Vec<(u32, u32, u32)>,
    ext_start: usize,
    ext_len: usize,
}

impl PoaGraph {
    /// Initializes the POA DAG with the draft window backbone (weight 1 so reads dominate).
    pub fn from_backbone(backbone: &[u8], ext_start: usize) -> Self {
        let n = backbone.len();
        let mut nodes = Vec::with_capacity(n + n / 2);
        let mut col_members = Vec::with_capacity(n + n / 2);

        let mut prev_node: Option<u32> = None;
        let mut first_node: Option<u32> = None;
        let mut last_node: Option<u32> = None;

        for (i, &b) in backbone.iter().enumerate() {
            let b_idx = base_to_idx(b).unwrap_or(0) as u8;
            let nid = nodes.len() as u32;
            let cid = col_members.len() as u32;
            let mut slot = [u32::MAX; 4];
            slot[b_idx as usize] = nid;
            col_members.push(slot);

            nodes.push(PoaNode {
                base: b_idx,
                col_id: cid,
                weight: 1,
                anchor_pos: ext_start + i,
                in_edges: Vec::new(),
                out_edges: Vec::new(),
            });

            if let Some(p) = prev_node {
                add_edge_raw(&mut nodes, p, nid, 1);
            } else {
                first_node = Some(nid);
            }
            prev_node = Some(nid);
            last_node = Some(nid);
        }

        let mut seq_paths = Vec::with_capacity(48);
        if let (Some(f), Some(l)) = (first_node, last_node) {
            seq_paths.push((f, l, 1));
        }

        Self {
            nodes,
            col_members,
            seq_paths,
            ext_start,
            ext_len: n,
        }
    }

    /// Computes a column-level Kahn topological order so all nodes in a column share one rank.
    fn topo_sort_columns(&self) -> (Vec<u32>, Vec<usize>, Vec<u32>) {
        let n_cols = self.col_members.len();
        let mut col_out: Vec<Vec<u32>> = vec![Vec::new(); n_cols];
        let mut indeg = vec![0u32; n_cols];

        for u in &self.nodes {
            let cu = u.col_id as usize;
            for &(v_id, _) in &u.out_edges {
                let cv = self.nodes[v_id as usize].col_id;
                if cv != u.col_id && !col_out[cu].contains(&cv) {
                    col_out[cu].push(cv);
                    indeg[cv as usize] += 1;
                }
            }
        }

        let mut queue = Vec::with_capacity(n_cols);
        for (c, &d) in indeg.iter().enumerate() {
            if d == 0 {
                queue.push(c as u32);
            }
        }

        let mut col_order = Vec::with_capacity(n_cols);
        let mut head = 0usize;
        while head < queue.len() {
            let c = queue[head];
            head += 1;
            col_order.push(c);
            for &nxt in &col_out[c as usize] {
                let slot = &mut indeg[nxt as usize];
                *slot -= 1;
                if *slot == 0 {
                    queue.push(nxt);
                }
            }
        }

        let mut col_rank = vec![0usize; n_cols];
        let mut node_order = Vec::with_capacity(self.nodes.len());
        for (rank, &cid) in col_order.iter().enumerate() {
            col_rank[cid as usize] = rank;
            for &nid in &self.col_members[cid as usize] {
                if nid != u32::MAX {
                    node_order.push(nid);
                }
            }
        }

        (col_order, col_rank, node_order)
    }

    /// Aligns one read slice onto the DAG via banded semi-global DP and merges its path.
    pub fn align_and_add(&mut self, slice: &ReadSlice) {
        let qlen = slice.seq.len();
        if qlen == 0 || self.nodes.is_empty() {
            return;
        }
        let weight = slice.mean_q.clamp(1, MAX_QUAL_WEIGHT);

        let q_bases: Vec<u8> = slice
            .seq
            .iter()
            .map(|&b| base_to_idx(b).unwrap_or(0) as u8)
            .collect();

        let (_col_order, _col_rank, node_order) = self.topo_sort_columns();
        let n_nodes = self.nodes.len();

        let expected_span = slice.local_end.saturating_sub(slice.local_start);
        let len_diff = (qlen as isize - expected_span as isize).unsigned_abs();
        let band = 64usize.max(len_diff + 48).min(qlen);

        // Compute per-node active query ranges `[j_lo, j_hi]` (inclusive in `0..=qlen`).
        let mut j_lo = vec![0usize; n_nodes];
        let mut j_hi = vec![0usize; n_nodes];
        let mut row_off = vec![0usize; n_nodes];
        let mut total_cells = 0usize;

        for &nid in &node_order {
            let u = nid as usize;
            let u_local = self.nodes[u].anchor_pos.saturating_sub(self.ext_start);
            let center = u_local as isize - slice.local_start as isize;
            let lo = (center - band as isize).max(0) as usize;
            let hi = (center + band as isize + 1).min(qlen as isize).max(0) as usize;
            let (lo, hi) = if lo <= hi {
                (lo, hi)
            } else if center < 0 {
                (0, 0)
            } else {
                (qlen, qlen)
            };
            j_lo[u] = lo;
            j_hi[u] = hi;
            row_off[u] = total_cells;
            total_cells += hi - lo + 1;
        }

        let mut dp = vec![NEG_INF; total_cells];
        let mut bt = vec![0u32; total_cells];

        let mut best_end_score = NEG_INF;
        let mut best_end_node = node_order[node_order.len() - 1];

        for &nid in &node_order {
            let u = nid as usize;
            let lo = j_lo[u];
            let hi = j_hi[u];
            let roff = row_off[u];
            let u_base = self.nodes[u].base;
            let in_edges = &self.nodes[u].in_edges;

            // Column j = 0 (deletion of DAG node u before consuming any query base).
            if lo == 0 {
                let mut sc = if in_edges.is_empty() {
                    if slice.spans_left {
                        SCORE_GAP
                    } else {
                        0
                    }
                } else {
                    NEG_INF
                };
                let mut best_bt = BT_START;
                for &pid in in_edges {
                    let p = pid as usize;
                    if j_lo[p] == 0 {
                        let psc = dp[row_off[p]];
                        if psc > NEG_INF / 2 {
                            let cand = psc + if slice.spans_left { SCORE_GAP } else { 0 };
                            if cand > sc {
                                sc = cand;
                                best_bt = (pid << 2) | BT_DEL;
                            }
                        }
                    }
                }
                dp[roff] = sc;
                bt[roff] = best_bt;
            }

            let j_start = lo.max(1);
            for j in j_start..=hi {
                let qb = q_bases[j - 1];
                let sub = if qb == u_base {
                    SCORE_MATCH
                } else {
                    SCORE_MISMATCH
                };

                let mut best_sc = NEG_INF;
                let mut best_b = BT_START;

                // Option 1: Start query alignment directly at node u.
                if in_edges.is_empty() {
                    let cand = (j as i32 - 1) * SCORE_GAP + sub;
                    if cand > best_sc {
                        best_sc = cand;
                        best_b = BT_START;
                    }
                } else if !slice.spans_left && j == 1 {
                    let u_local = self.nodes[u].anchor_pos.saturating_sub(self.ext_start);
                    let shift_pen = (u_local.abs_diff(slice.local_start) as i32) * 2;
                    let cand = sub - shift_pen;
                    if cand > best_sc {
                        best_sc = cand;
                        best_b = BT_START;
                    }
                }

                // Option 2: Diagonal (match/mismatch) or Deletion from predecessor nodes.
                for &pid in in_edges {
                    let p = pid as usize;
                    let plo = j_lo[p];
                    let phi = j_hi[p];
                    let proff = row_off[p];

                    if j - 1 >= plo && j - 1 <= phi {
                        let psc = dp[proff + (j - 1 - plo)];
                        if psc > NEG_INF / 2 {
                            let cand = psc + sub;
                            if cand > best_sc {
                                best_sc = cand;
                                best_b = (pid << 2) | BT_DIAG;
                            }
                        }
                    }
                    if j >= plo && j <= phi {
                        let psc = dp[proff + (j - plo)];
                        if psc > NEG_INF / 2 {
                            let cand = psc + SCORE_GAP;
                            if cand > best_sc {
                                best_sc = cand;
                                best_b = (pid << 2) | BT_DEL;
                            }
                        }
                    }
                }

                // Option 3: Insertion in query (consume Q[j-1] staying at node u).
                if j > lo {
                    let isc = dp[roff + (j - 1 - lo)];
                    if isc > NEG_INF / 2 {
                        let cand = isc + SCORE_GAP;
                        if cand > best_sc {
                            best_sc = cand;
                            best_b = (nid << 2) | BT_INS;
                        }
                    }
                }

                dp[roff + (j - lo)] = best_sc;
                bt[roff + (j - lo)] = best_b;
            }

            // Track best ending node at j = qlen.
            if hi == qlen {
                let raw_end = dp[roff + (qlen - lo)];
                if raw_end > NEG_INF / 2 {
                    let adj_end = if slice.spans_right {
                        let u_local = self.nodes[u].anchor_pos.saturating_sub(self.ext_start);
                        let rem = self.ext_len.saturating_sub(1 + u_local) as i32;
                        raw_end + rem * SCORE_GAP
                    } else {
                        raw_end
                    };
                    if adj_end > best_end_score {
                        best_end_score = adj_end;
                        best_end_node = nid;
                    }
                }
            }
        }

        if best_end_score <= NEG_INF / 2 {
            return;
        }

        // Trace back alignment into `(Option<dag_node>, Option<q_idx>)` steps in reverse order.
        let mut steps: Vec<(Option<u32>, Option<usize>)> = Vec::with_capacity(qlen + 32);
        let mut cur_u = best_end_node;
        let mut cur_j = qlen;

        loop {
            let u = cur_u as usize;
            let lo = j_lo[u];
            if cur_j < lo || cur_j > j_hi[u] {
                break;
            }
            let code = bt[row_off[u] + (cur_j - lo)];
            let mv = code & 3;
            let pred = code >> 2;

            match mv {
                BT_START => {
                    if cur_j >= 1 {
                        steps.push((Some(cur_u), Some(cur_j - 1)));
                        for rem in (0..cur_j - 1).rev() {
                            steps.push((None, Some(rem)));
                        }
                    }
                    break;
                }
                BT_DIAG => {
                    steps.push((Some(cur_u), Some(cur_j - 1)));
                    cur_u = pred;
                    cur_j -= 1;
                }
                BT_DEL => {
                    // DAG node skipped by query.
                    cur_u = pred;
                }
                BT_INS => {
                    steps.push((None, Some(cur_j - 1)));
                    cur_j -= 1;
                }
                _ => break,
            }
        }

        steps.reverse();

        // Merge aligned query path into the DAG.
        let mut prev_node: Option<u32> = None;
        let mut first_node: Option<u32> = None;
        let mut last_node: Option<u32> = None;
        let mut last_anchor = self.ext_start + slice.local_start;

        for (dag_opt, q_opt) in steps {
            let Some(qi) = q_opt else {
                continue;
            };
            let qb = q_bases[qi];
            let chosen_node = match dag_opt {
                Some(u_id) => {
                    let cid = self.nodes[u_id as usize].col_id;
                    let anchor = self.nodes[u_id as usize].anchor_pos;
                    last_anchor = anchor;
                    let existing = self.col_members[cid as usize][qb as usize];
                    if existing != u32::MAX {
                        self.nodes[existing as usize].weight =
                            self.nodes[existing as usize].weight.saturating_add(weight);
                        existing
                    } else {
                        let new_id = self.nodes.len() as u32;
                        self.col_members[cid as usize][qb as usize] = new_id;
                        self.nodes.push(PoaNode {
                            base: qb,
                            col_id: cid,
                            weight,
                            anchor_pos: anchor,
                            in_edges: Vec::new(),
                            out_edges: Vec::new(),
                        });
                        new_id
                    }
                }
                None => {
                    // Insertion node gets a fresh column anchored at the preceding aligned position.
                    let new_id = self.nodes.len() as u32;
                    let cid = self.col_members.len() as u32;
                    let mut slot = [u32::MAX; 4];
                    slot[qb as usize] = new_id;
                    self.col_members.push(slot);
                    self.nodes.push(PoaNode {
                        base: qb,
                        col_id: cid,
                        weight,
                        anchor_pos: last_anchor,
                        in_edges: Vec::new(),
                        out_edges: Vec::new(),
                    });
                    new_id
                }
            };

            if let Some(p) = prev_node {
                add_edge_raw(&mut self.nodes, p, chosen_node, weight);
            } else {
                first_node = Some(chosen_node);
            }
            prev_node = Some(chosen_node);
            last_node = Some(chosen_node);
        }

        if let (Some(f), Some(l)) = (first_node, last_node) {
            self.seq_paths.push((f, l, weight));
        }
    }

    /// Computes heaviest-bundle consensus path using column-skip-penalized DAG DP.
    pub fn consensus_nodes(&self) -> Vec<u32> {
        if self.nodes.is_empty() {
            return Vec::new();
        }
        let (col_order, col_rank, node_order) = self.topo_sort_columns();
        let n_cols = col_order.len();
        let n_nodes = self.nodes.len();

        // Prefix-sum sweep over column ranks to compute exact local spanning weight per column.
        let mut cov_diff = vec![0i64; n_cols + 1];
        let mut start_weights = vec![0u32; n_nodes];
        let mut end_weights = vec![0u32; n_nodes];

        for &(first, last, w) in &self.seq_paths {
            let r_first = col_rank[self.nodes[first as usize].col_id as usize];
            let r_last = col_rank[self.nodes[last as usize].col_id as usize];
            let (lo, hi) = if r_first <= r_last {
                (r_first, r_last)
            } else {
                (r_last, r_first)
            };
            cov_diff[lo] += w as i64;
            cov_diff[hi + 1] -= w as i64;
            start_weights[first as usize] = start_weights[first as usize].saturating_add(w);
            end_weights[last as usize] = end_weights[last as usize].saturating_add(w);
        }

        let mut local_cov = vec![0u64; n_cols];
        let mut running = 0i64;
        for r in 0..n_cols {
            running += cov_diff[r];
            local_cov[r] = running.max(0) as u64;
        }

        // Aggregate weight per alignment column.
        let mut col_weight = vec![0u64; n_cols];
        for u in &self.nodes {
            col_weight[u.col_id as usize] += u.weight as u64;
        }

        // Compute per-node consensus gain: column occupancy vs skip dominates, exact base weight breaks ties.
        let mut node_gain = vec![0i64; n_nodes];
        for (i, u) in self.nodes.iter().enumerate() {
            let cid = u.col_id as usize;
            let r = col_rank[cid];
            let w_v = u.weight as u64;
            let w_col = col_weight[cid];
            let w_skip = local_cov[r].saturating_sub(w_col);
            node_gain[i] = 100_000 * (w_col as i64 - w_skip as i64) + (w_v as i64);
        }

        // Forward DP from virtual SOURCE to virtual SINK.
        let mut dp = vec![i64::MIN / 4; n_nodes];
        let mut prev = vec![u32::MAX; n_nodes];

        for &nid in &node_order {
            let u = nid as usize;
            let mut best = i64::MIN / 4;
            let mut best_p = u32::MAX;

            if start_weights[u] > 0 {
                let cand = start_weights[u] as i64 + node_gain[u];
                if cand > best {
                    best = cand;
                    best_p = u32::MAX;
                }
            }
            for &pid in &self.nodes[u].in_edges {
                let p = pid as usize;
                if dp[p] <= i64::MIN / 8 {
                    continue;
                }
                let ew = self.nodes[p]
                    .out_edges
                    .iter()
                    .find(|&&(t, _)| t == nid)
                    .map(|&(_, w)| w as i64)
                    .unwrap_or(0);
                let cand = dp[p] + ew + node_gain[u];
                if cand > best {
                    best = cand;
                    best_p = pid;
                }
            }
            dp[u] = best;
            prev[u] = best_p;
        }

        // Pick best terminal node into virtual SINK.
        let mut best_sink_score = i64::MIN / 4;
        let mut cur = u32::MAX;
        for &nid in &node_order {
            let u = nid as usize;
            if end_weights[u] > 0 && dp[u] > i64::MIN / 8 {
                let cand = dp[u] + end_weights[u] as i64;
                if cand > best_sink_score {
                    best_sink_score = cand;
                    cur = nid;
                }
            }
        }
        if cur == u32::MAX {
            // Fallback to highest-scoring node overall.
            for &nid in &node_order {
                let u = nid as usize;
                if dp[u] > best_sink_score {
                    best_sink_score = dp[u];
                    cur = nid;
                }
            }
        }

        let mut path = Vec::with_capacity(self.ext_len + 32);
        while cur != u32::MAX {
            path.push(cur);
            cur = prev[cur as usize];
        }
        path.reverse();
        path
    }
}

#[inline]
fn add_edge_raw(nodes: &mut [PoaNode], from: u32, to: u32, weight: u32) {
    if from == to {
        return;
    }
    let out = &mut nodes[from as usize].out_edges;
    for &mut (target, ref mut w) in out.iter_mut() {
        if target == to {
            *w = w.saturating_add(weight);
            return;
        }
    }
    out.push((to, weight));
    nodes[to as usize].in_edges.push(from);
}

/// Runs windowed SPOA consensus over `[ext_start, ext_end)` and extracts the core `[core_start, core_end)`.
pub fn poa_polish_window(
    full_draft: &[u8],
    ext_start: usize,
    ext_end: usize,
    core_start: usize,
    core_end: usize,
    slices: &[ReadSlice],
    raw_depth: &[u32],
    min_cov: usize,
) -> (Vec<u8>, WindowEditStats) {
    let core_len = core_end - core_start;
    let backbone = &full_draft[ext_start..ext_end];
    let mut graph = PoaGraph::from_backbone(backbone, ext_start);

    // Align full-spanning, highest-quality slices first to stabilize the DAG topology.
    let mut order: Vec<usize> = (0..slices.len()).collect();
    order.sort_by(|&a, &b| slices[b].rank_key().cmp(&slices[a].rank_key()));
    for idx in order {
        graph.align_and_add(&slices[idx]);
    }

    let path = graph.consensus_nodes();

    // Group consensus nodes by their global anchor position inside `[core_start, core_end)`.
    let mut per_pos: Vec<Vec<u8>> = vec![Vec::new(); core_len];
    for &nid in &path {
        let node = &graph.nodes[nid as usize];
        if node.anchor_pos >= core_start && node.anchor_pos < core_end {
            per_pos[node.anchor_pos - core_start].push(idx_to_base(node.base as usize));
        }
    }

    let mut out = Vec::with_capacity(core_len + core_len / 16);
    let mut stats = WindowEditStats {
        draft_bases: core_len as u64,
        used_poa: true,
        ..Default::default()
    };

    for local_pos in 0..core_len {
        let gpos = core_start + local_pos;
        let draft_base = full_draft[gpos];
        if (raw_depth[local_pos] as usize) < min_cov {
            out.push(draft_base);
            stats.low_cov_bases += 1;
            continue;
        }
        let emitted = &per_pos[local_pos];
        if emitted.is_empty() {
            stats.dels_fixed += 1;
            if is_hp(full_draft, gpos) {
                stats.homopolymer_edits += 1;
            }
        } else {
            let first = emitted[0];
            if first != draft_base {
                stats.snps_fixed += 1;
            }
            if emitted.len() > 1 {
                stats.ins_events_fixed += 1;
                stats.ins_bases_added += (emitted.len() - 1) as u64;
                if emitted[1..].iter().all(|&b| b == draft_base) {
                    stats.homopolymer_edits += 1;
                }
            }
            out.extend_from_slice(emitted);
        }
    }

    stats.polished_bases = out.len() as u64;
    (out, stats)
}

#[inline]
fn is_hp(draft: &[u8], pos: usize) -> bool {
    let b = draft[pos];
    (pos > 0 && draft[pos - 1] == b) || (pos + 1 < draft.len() && draft[pos + 1] == b)
}

/// Convenience helper for standalone POA consensus of raw sequences (used in unit tests).
pub fn poa_consensus_sequences(backbone: &[u8], reads: &[&[u8]]) -> Vec<u8> {
    let mut graph = PoaGraph::from_backbone(backbone, 0);
    for r in reads {
        let slice = ReadSlice {
            seq: r.to_vec(),
            mean_q: DEFAULT_QUAL,
            mapq: 60,
            local_start: 0,
            local_end: backbone.len(),
            spans_left: true,
            spans_right: true,
        };
        graph.align_and_add(&slice);
    }
    let path = graph.consensus_nodes();
    path.into_iter()
        .map(|nid| idx_to_base(graph.nodes[nid as usize].base as usize))
        .collect()
}
