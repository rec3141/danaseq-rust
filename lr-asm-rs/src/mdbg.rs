//! Pass 2: Iterative multi-k' minimizer-space de Bruijn graph (MDBG)
//! construction, compaction, tip clipping, bubble/superbubble popping,
//! metagenomic local abundance filtering, and circular unitig detection.

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

use crate::minimizer::ReadMin;

/// Fast non-cryptographic FxHasher for internal `HashMap`/`HashSet` lookups.
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        const K: u64 = 0x517cc1b727220a95;
        let mut h = self.hash;
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            let v = u64::from_ne_bytes(chunk.try_into().unwrap());
            h = (h.rotate_left(5) ^ v).wrapping_mul(K);
        }
        for &b in chunks.remainder() {
            h = (h.rotate_left(5) ^ (b as u64)).wrapping_mul(K);
        }
        self.hash = h;
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        const K: u64 = 0x517cc1b727220a95;
        self.hash = (self.hash.rotate_left(5) ^ (i as u64)).wrapping_mul(K);
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        const K: u64 = 0x517cc1b727220a95;
        self.hash = (self.hash.rotate_left(5) ^ i).wrapping_mul(K);
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(i as u64);
    }
}

pub type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;
pub type FxHashSet<K> = HashSet<K, BuildHasherDefault<FxHasher>>;

/// Reverse complement of a slice of oriented minimizers (`o ^ 1` flips strand).
#[inline]
pub fn revcomp_mins(seq: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(seq.len());
    for &o in seq.iter().rev() {
        out.push(o ^ 1);
    }
    out
}

/// Returns the canonical (lexicographically smaller) orientation of a minimizer k-mer.
#[inline]
fn canonical_kmer(slice: &[u32]) -> Vec<u32> {
    let n = slice.len();
    for i in 0..n {
        let f = slice[i];
        let r = slice[n - 1 - i] ^ 1;
        if f < r {
            return slice.to_vec();
        } else if f > r {
            return revcomp_mins(slice);
        }
    }
    slice.to_vec()
}

/// Per-iteration statistics recorded during multi-k' MDBG assembly.
#[derive(Clone, Debug)]
pub struct KPassStats {
    pub k: usize,
    pub solid_kmers: usize,
    pub initial_unitigs: usize,
    pub final_unitigs: usize,
    pub circular_unitigs: usize,
    pub tips_clipped: usize,
    pub bubbles_popped: usize,
    pub local_filtered: usize,
}

/// Canonical minimizer-space unitig emitted after the final k' iteration.
#[derive(Clone, Debug)]
pub struct FinalUnitig {
    pub seq: Vec<u32>,
    pub cov: f32,
    pub num_edges: usize,
    pub is_circular: bool,
    pub k_origin: usize,
}

/// Directed GFA link between two canonical final unitigs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct UnitigLink {
    pub from_id: usize,
    pub from_fwd: bool,
    pub to_id: usize,
    pub to_fwd: bool,
    pub overlap_mins: usize,
}

/// Output of Pass 2 multi-k' MDBG assembly.
#[derive(Clone, Debug)]
pub struct Pass2Result {
    pub unitigs: Vec<FinalUnitig>,
    pub links: Vec<UnitigLink>,
    pub pass_stats: Vec<KPassStats>,
}

/// Internal unitig in the doubled (symmetric forward + RC) minimizer-space graph.
#[derive(Clone, Debug)]
struct Unitig {
    start_node: usize,
    end_node: usize,
    seq: Vec<u32>,
    cov: f32,
    num_edges: usize,
    is_circular: bool,
    twin: usize,
    alive: bool,
}

#[derive(Clone, Copy, Debug, Default)]
struct KmerInfo {
    read_count: u32,
    prev_cov: f32,
    from_prev: bool,
}

struct UnitigGraph {
    k: usize,
    num_nodes: usize,
    unitigs: Vec<Unitig>,
}

impl UnitigGraph {
    fn build_from_kmers(k: usize, solid_kmers: Vec<(Vec<u32>, f32)>) -> Self {
        let mut node_to_id: FxHashMap<Vec<u32>, usize> =
            FxHashMap::with_capacity_and_hasher(solid_kmers.len() * 2, Default::default());
        let mut node_twin: Vec<usize> = Vec::with_capacity(solid_kmers.len() * 2);

        let mut get_or_insert_node_pair = |seq: &[u32]| -> (usize, usize) {
            if let Some(&id) = node_to_id.get(seq) {
                return (id, node_twin[id]);
            }
            let rc = revcomp_mins(seq);
            let id = node_twin.len();
            if rc == seq {
                node_to_id.insert(seq.to_vec(), id);
                node_twin.push(id);
                (id, id)
            } else {
                let rc_id = id + 1;
                node_to_id.insert(seq.to_vec(), id);
                node_to_id.insert(rc, rc_id);
                node_twin.push(rc_id);
                node_twin.push(id);
                (id, rc_id)
            }
        };

        let mut unitigs: Vec<Unitig> = Vec::with_capacity(solid_kmers.len() * 2);

        for (km, cov) in solid_kmers {
            let rc_km = revcomp_mins(&km);
            let (u, u_twin) = get_or_insert_node_pair(&km[..k - 1]);
            let (v, v_twin) = get_or_insert_node_pair(&km[1..]);
            let uid = unitigs.len();

            if km == rc_km {
                unitigs.push(Unitig {
                    start_node: u,
                    end_node: v,
                    seq: km,
                    cov,
                    num_edges: 1,
                    is_circular: false,
                    twin: uid,
                    alive: true,
                });
            } else {
                let rc_u = v_twin;
                let rc_v = u_twin;
                let rc_uid = uid + 1;
                unitigs.push(Unitig {
                    start_node: u,
                    end_node: v,
                    seq: km,
                    cov,
                    num_edges: 1,
                    is_circular: false,
                    twin: rc_uid,
                    alive: true,
                });
                unitigs.push(Unitig {
                    start_node: rc_u,
                    end_node: rc_v,
                    seq: rc_km,
                    cov,
                    num_edges: 1,
                    is_circular: false,
                    twin: uid,
                    alive: true,
                });
            }
        }

        Self {
            k,
            num_nodes: node_twin.len(),
            unitigs,
        }
    }

    fn build_adj(&self) -> (Vec<Vec<usize>>, Vec<Vec<usize>>) {
        let mut in_e: Vec<Vec<usize>> = vec![Vec::new(); self.num_nodes];
        let mut out_e: Vec<Vec<usize>> = vec![Vec::new(); self.num_nodes];
        for (uid, u) in self.unitigs.iter().enumerate() {
            if u.alive && !u.is_circular {
                out_e[u.start_node].push(uid);
                in_e[u.end_node].push(uid);
            }
        }
        (in_e, out_e)
    }

    #[inline]
    fn delete_pair(&mut self, uid: usize) {
        let tw = self.unitigs[uid].twin;
        self.unitigs[uid].alive = false;
        self.unitigs[tw].alive = false;
    }

    /// Compacts all maximal non-branching linear paths and detects isolated cycles
    /// while strictly maintaining exact twin pairing.
    fn compact(&mut self) {
        let (in_e, out_e) = self.build_adj();
        let is_internal = |v: usize| -> bool { in_e[v].len() == 1 && out_e[v].len() == 1 };

        let n = self.unitigs.len();
        let mut visited = vec![false; n];
        let mut new_unitigs: Vec<Unitig> = Vec::with_capacity(n);

        // 1. Carry forward already-isolated circular unitigs as twin pairs.
        for uid in 0..n {
            if visited[uid] || !self.unitigs[uid].alive || !self.unitigs[uid].is_circular {
                continue;
            }
            let tw = self.unitigs[uid].twin;
            visited[uid] = true;
            visited[tw] = true;
            let new_id = new_unitigs.len();
            if tw == uid {
                let mut u = self.unitigs[uid].clone();
                u.twin = new_id;
                new_unitigs.push(u);
            } else {
                let mut u1 = self.unitigs[uid].clone();
                let mut u2 = self.unitigs[tw].clone();
                u1.twin = new_id + 1;
                u2.twin = new_id;
                new_unitigs.push(u1);
                new_unitigs.push(u2);
            }
        }

        // 2. Compact all maximal linear chains starting at non-internal junctions.
        for uid in 0..n {
            if visited[uid] || !self.unitigs[uid].alive || self.unitigs[uid].is_circular {
                continue;
            }
            if is_internal(self.unitigs[uid].start_node) {
                continue;
            }

            let mut chain: Vec<usize> = Vec::new();
            let mut curr = uid;
            loop {
                chain.push(curr);
                let end_v = self.unitigs[curr].end_node;
                if !is_internal(end_v) {
                    break;
                }
                let next = out_e[end_v][0];
                if next == uid {
                    break;
                }
                curr = next;
            }

            let rc_chain: Vec<usize> = chain.iter().rev().map(|&id| self.unitigs[id].twin).collect();
            for &id in &chain {
                visited[id] = true;
            }
            for &id in &rc_chain {
                visited[id] = true;
            }

            let merged_fwd = self.merge_linear_chain(&chain);
            let new_id = new_unitigs.len();
            if chain == rc_chain {
                let mut u = merged_fwd;
                u.twin = new_id;
                new_unitigs.push(u);
            } else {
                let mut u1 = merged_fwd;
                let mut u2 = self.merge_linear_chain(&rc_chain);
                u1.twin = new_id + 1;
                u2.twin = new_id;
                new_unitigs.push(u1);
                new_unitigs.push(u2);
            }
        }

        // 3. Any remaining unvisited alive non-circular unitigs form pure isolated cycles.
        for uid in 0..n {
            if visited[uid] || !self.unitigs[uid].alive || self.unitigs[uid].is_circular {
                continue;
            }
            let mut cycle: Vec<usize> = Vec::new();
            let mut curr = uid;
            loop {
                cycle.push(curr);
                let end_v = self.unitigs[curr].end_node;
                let next = out_e[end_v][0];
                if next == uid || cycle.len() > n {
                    break;
                }
                curr = next;
            }

            let rc_cycle: Vec<usize> = cycle.iter().rev().map(|&id| self.unitigs[id].twin).collect();
            let same_cycle = cycle.iter().any(|&id| id == rc_cycle[0]);
            for &id in &cycle {
                visited[id] = true;
            }
            for &id in &rc_cycle {
                visited[id] = true;
            }

            let mut circ_seq: Vec<u32> = Vec::new();
            let mut total_edges: usize = 0;
            let mut cov_sum: f64 = 0.0;
            for &id in &cycle {
                let u = &self.unitigs[id];
                circ_seq.extend_from_slice(&u.seq[..u.num_edges]);
                total_edges += u.num_edges;
                cov_sum += (u.cov as f64) * (u.num_edges as f64);
            }
            let mean_cov = (cov_sum / (total_edges.max(1) as f64)) as f32;
            let new_id = new_unitigs.len();

            if same_cycle {
                new_unitigs.push(Unitig {
                    start_node: 0,
                    end_node: 0,
                    seq: circ_seq,
                    cov: mean_cov,
                    num_edges: total_edges,
                    is_circular: true,
                    twin: new_id,
                    alive: true,
                });
            } else {
                let rc_seq = revcomp_mins(&circ_seq);
                new_unitigs.push(Unitig {
                    start_node: 0,
                    end_node: 0,
                    seq: circ_seq,
                    cov: mean_cov,
                    num_edges: total_edges,
                    is_circular: true,
                    twin: new_id + 1,
                    alive: true,
                });
                new_unitigs.push(Unitig {
                    start_node: 0,
                    end_node: 0,
                    seq: rc_seq,
                    cov: mean_cov,
                    num_edges: total_edges,
                    is_circular: true,
                    twin: new_id,
                    alive: true,
                });
            }
        }

        self.unitigs = new_unitigs;
    }

    fn merge_linear_chain(&self, chain: &[usize]) -> Unitig {
        let first = &self.unitigs[chain[0]];
        let last = &self.unitigs[*chain.last().unwrap()];
        let total_edges: usize = chain.iter().map(|&id| self.unitigs[id].num_edges).sum();
        let mut seq = Vec::with_capacity(total_edges + self.k - 1);
        seq.extend_from_slice(&first.seq);
        let mut cov_sum = (first.cov as f64) * (first.num_edges as f64);
        for &id in &chain[1..] {
            let u = &self.unitigs[id];
            seq.extend_from_slice(&u.seq[self.k - 1..]);
            cov_sum += (u.cov as f64) * (u.num_edges as f64);
        }
        Unitig {
            start_node: first.start_node,
            end_node: last.end_node,
            seq,
            cov: (cov_sum / (total_edges.max(1) as f64)) as f32,
            num_edges: total_edges,
            is_circular: false,
            twin: 0,
            alive: true,
        }
    }

    /// Clips dead-end tips shorter than `max_tip_edges` when a stronger competing
    /// branch leaves the same junction.
    fn clip_tips(&mut self) -> usize {
        let max_tip_edges = ((self.k * 3) / 2).max(10);
        let (in_e, out_e) = self.build_adj();
        let mut live_out_deg: Vec<usize> = out_e.iter().map(|v| v.len()).collect();
        let mut clipped = 0usize;

        // Evaluate shorter and lower-coverage tips first.
        let mut candidates: Vec<usize> = (0..self.unitigs.len())
            .filter(|&uid| {
                let u = &self.unitigs[uid];
                u.alive
                    && !u.is_circular
                    && u.start_node != u.end_node
                    && u.num_edges <= max_tip_edges
                    && out_e[u.end_node].is_empty()
                    && in_e[u.end_node].len() == 1
                    && out_e[u.start_node].len() >= 2
            })
            .collect();

        candidates.sort_unstable_by(|&a, &b| {
            let ua = &self.unitigs[a];
            let ub = &self.unitigs[b];
            ua.num_edges
                .cmp(&ub.num_edges)
                .then_with(|| ua.cov.total_cmp(&ub.cov))
                .then_with(|| a.cmp(&b))
        });

        for uid in candidates {
            if !self.unitigs[uid].alive {
                continue;
            }
            let s = self.unitigs[uid].start_node;
            if live_out_deg[s] < 2 {
                continue;
            }
            let u_edges = self.unitigs[uid].num_edges;
            let u_cov = self.unitigs[uid].cov;

            let has_better_alt = out_e[s].iter().any(|&v| {
                if v == uid || !self.unitigs[v].alive {
                    return false;
                }
                let uv = &self.unitigs[v];
                let v_is_not_short_tip = !out_e[uv.end_node].is_empty() || uv.num_edges > max_tip_edges;
                v_is_not_short_tip
                    || (uv.num_edges > u_edges && uv.cov >= u_cov * 0.5)
                    || (uv.cov > u_cov * 1.5 && uv.num_edges >= u_edges)
                    || (uv.num_edges == u_edges && uv.cov > u_cov)
            });

            if has_better_alt {
                let tw = self.unitigs[uid].twin;
                let tw_s = self.unitigs[tw].start_node;
                self.delete_pair(uid);
                live_out_deg[s] = live_out_deg[s].saturating_sub(1);
                if tw != uid {
                    live_out_deg[tw_s] = live_out_deg[tw_s].saturating_sub(1);
                }
                clipped += 1;
            }
        }
        clipped
    }

    /// Pops simple 2+ parallel path bubbles sharing `(start_node, end_node)`.
    fn pop_simple_bubbles(&mut self) -> usize {
        let mut groups: FxHashMap<(usize, usize), Vec<usize>> = Default::default();
        for (uid, u) in self.unitigs.iter().enumerate() {
            if u.alive && !u.is_circular && u.start_node != u.end_node {
                groups.entry((u.start_node, u.end_node)).or_default().push(uid);
            }
        }

        let mut pairs: Vec<((usize, usize), Vec<usize>)> = groups
            .into_iter()
            .filter(|(_, v)| v.len() >= 2)
            .collect();
        pairs.sort_unstable_by_key(|(k, _)| *k);

        let mut popped = 0usize;
        for (_, mut grp) in pairs {
            grp.retain(|&id| self.unitigs[id].alive);
            if grp.len() < 2 {
                continue;
            }
            grp.sort_unstable_by(|&a, &b| {
                let ua = &self.unitigs[a];
                let ub = &self.unitigs[b];
                ub.cov
                    .total_cmp(&ua.cov)
                    .then_with(|| ub.num_edges.cmp(&ua.num_edges))
                    .then_with(|| ua.seq.cmp(&ub.seq))
            });

            let winner = grp[0];
            let w_edges = self.unitigs[winner].num_edges;
            let w_cov = self.unitigs[winner].cov;
            let w_twin = self.unitigs[winner].twin;
            // Only pop genuine local SNP/indel bubbles, never large chromosome arms
            // separated by an unresolved repeat.
            let max_bubble_edges = self.k * 2 + 8;

            for &alt in &grp[1..] {
                if !self.unitigs[alt].alive || alt == winner || alt == w_twin {
                    continue;
                }
                let a_edges = self.unitigs[alt].num_edges;
                let a_cov = self.unitigs[alt].cov;
                let mn = w_edges.min(a_edges);
                let mx = w_edges.max(a_edges);
                if mx <= max_bubble_edges && (mx <= mn + self.k.max(8) || mn * 2 >= mx) {
                    self.delete_pair(alt);
                    if a_cov < w_cov {
                        self.unitigs[winner].cov += a_cov;
                        if w_twin != winner {
                            self.unitigs[w_twin].cov += a_cov;
                        }
                    }
                    popped += 1;
                }
            }
        }
        popped
    }

    /// Pops bounded DAG superbubbles (nested error/indel bubbles up to `2*k' + 8` edges)
    /// by keeping the highest-coverage path between source `s` and unique sink `t`.
    fn pop_superbubbles(&mut self) -> usize {
        let max_edges = (self.k * 2 + 8).min(60);
        let max_nodes = 24usize;
        let (in_e, out_e) = self.build_adj();

        let mut popped = 0usize;
        let mut sources: Vec<usize> = (0..self.num_nodes)
            .filter(|&v| out_e[v].len() >= 2)
            .collect();
        sources.sort_unstable();

        for s in sources {
            // Re-verify live out-degree >= 2.
            let live_out_s: Vec<usize> = out_e[s]
                .iter()
                .copied()
                .filter(|&uid| self.unitigs[uid].alive)
                .collect();
            if live_out_s.len() < 2 {
                continue;
            }

            if let Some((t, sub_nodes, sub_edges)) =
                self.find_superbubble(s, &in_e, &out_e, max_nodes, max_edges)
            {
                if let Some(best_path) = self.best_superbubble_path(s, t, &sub_nodes, &sub_edges, &out_e) {
                    let keep: FxHashSet<usize> = best_path.into_iter().collect();
                    // Guard against collapsing a twin of a kept edge inside a palindromic bubble.
                    let mut conflict = false;
                    for &e in &keep {
                        let tw = self.unitigs[e].twin;
                        if tw != e && sub_edges.contains(&tw) && !keep.contains(&tw) {
                            conflict = true;
                            break;
                        }
                    }
                    if conflict {
                        continue;
                    }
                    for &e in &sub_edges {
                        if !keep.contains(&e) && self.unitigs[e].alive {
                            self.delete_pair(e);
                            popped += 1;
                        }
                    }
                }
            }
        }
        popped
    }

    fn find_superbubble(
        &self,
        s: usize,
        in_e: &[Vec<usize>],
        out_e: &[Vec<usize>],
        max_nodes: usize,
        max_edges: usize,
    ) -> Option<(usize, Vec<usize>, FxHashSet<usize>)> {
        let mut visited: FxHashSet<usize> = Default::default();
        let mut seen: FxHashSet<usize> = Default::default();
        let mut dist: FxHashMap<usize, usize> = Default::default();
        let mut sub_edges: FxHashSet<usize> = Default::default();
        let mut ready: Vec<usize> = vec![s];
        let mut topo_nodes: Vec<usize> = Vec::new();

        seen.insert(s);
        dist.insert(s, 0);

        while let Some(v) = ready.pop() {
            visited.insert(v);
            topo_nodes.push(v);
            let dv = dist[&v];

            let live_out: Vec<usize> = out_e[v]
                .iter()
                .copied()
                .filter(|&e| self.unitigs[e].alive)
                .collect();
            if live_out.is_empty() {
                // Dead-end inside candidate superbubble: abort (handled by tip clipping).
                return None;
            }

            for e in live_out {
                let u = &self.unitigs[e];
                let w = u.end_node;
                if w == s || visited.contains(&w) {
                    // Back-edge / cycle: not a DAG superbubble.
                    return None;
                }
                let nd = dv + u.num_edges;
                if nd > max_edges {
                    return None;
                }
                sub_edges.insert(e);
                seen.insert(w);
                if seen.len() > max_nodes {
                    return None;
                }
                let entry = dist.entry(w).or_insert(0);
                if nd > *entry {
                    *entry = nd;
                }

                // `w` becomes ready once every alive incoming edge to `w` originates in `visited`.
                let all_in_visited = in_e[w]
                    .iter()
                    .filter(|&&ie| self.unitigs[ie].alive)
                    .all(|&ie| visited.contains(&self.unitigs[ie].start_node));
                if all_in_visited && !ready.contains(&w) {
                    ready.push(w);
                }
            }

            // Superbubble sink condition: exactly one unvisited node `t` in `seen`,
            // all its predecessors in the bubble are visited, and no edges remain unexpanded.
            if ready.len() == 1 && seen.len() == visited.len() + 1 {
                let t = ready[0];
                if t != s && sub_edges.len() >= 2 {
                    // Verify `t` has no back-edge to any visited node.
                    let has_back = out_e[t]
                        .iter()
                        .filter(|&&oe| self.unitigs[oe].alive)
                        .any(|&oe| visited.contains(&self.unitigs[oe].end_node));
                    if !has_back {
                        topo_nodes.push(t);
                        return Some((t, topo_nodes, sub_edges));
                    }
                }
            }
        }
        None
    }

    fn best_superbubble_path(
        &self,
        s: usize,
        t: usize,
        topo_nodes: &[usize],
        sub_edges: &FxHashSet<usize>,
        out_e: &[Vec<usize>],
    ) -> Option<Vec<usize>> {
        // Score = (bottleneck_cov, weighted_mean_cov)
        let mut best_score: FxHashMap<usize, (f32, f64, usize)> = Default::default();
        let mut pred_edge: FxHashMap<usize, usize> = Default::default();
        best_score.insert(s, (f32::INFINITY, 0.0, 0));

        for &v in topo_nodes {
            if v == t {
                continue;
            }
            let Some(&(bn_v, cov_sum_v, len_v)) = best_score.get(&v) else {
                continue;
            };
            for &e in &out_e[v] {
                if !sub_edges.contains(&e) || !self.unitigs[e].alive {
                    continue;
                }
                let u = &self.unitigs[e];
                let w = u.end_node;
                let new_bn = bn_v.min(u.cov);
                let new_sum = cov_sum_v + (u.cov as f64) * (u.num_edges as f64);
                let new_len = len_v + u.num_edges;
                let new_mean = new_sum / (new_len.max(1) as f64);

                let better = match best_score.get(&w) {
                    None => true,
                    Some(&(old_bn, old_sum, old_len)) => {
                        let old_mean = old_sum / (old_len.max(1) as f64);
                        new_bn > old_bn
                            || ((new_bn - old_bn).abs() < 1e-4 && new_mean > old_mean)
                    }
                };
                if better {
                    best_score.insert(w, (new_bn, new_sum, new_len));
                    pred_edge.insert(w, e);
                }
            }
        }

        if !pred_edge.contains_key(&t) {
            return None;
        }
        let mut path = Vec::new();
        let mut curr = t;
        while curr != s {
            let e = *pred_edge.get(&curr)?;
            path.push(e);
            curr = self.unitigs[e].start_node;
            if path.len() > sub_edges.len() {
                return None;
            }
        }
        path.reverse();
        Some(path)
    }

    /// Metagenome-aware local abundance filter: removes low-coverage spurious
    /// branches at high-depth junctions without disturbing low-abundance genomes.
    fn filter_local_abundance(&mut self, min_abund: u32) -> usize {
        let (_, out_e) = self.build_adj();
        let mut live_out_deg: Vec<usize> = out_e.iter().map(|v| v.len()).collect();
        let mut removed = 0usize;

        for v in 0..self.num_nodes {
            if live_out_deg[v] < 2 {
                continue;
            }
            let max_cov = out_e[v]
                .iter()
                .filter(|&&e| self.unitigs[e].alive)
                .map(|&e| self.unitigs[e].cov)
                .fold(0.0f32, f32::max);
            if max_cov < 8.0 {
                continue;
            }

            let mut out_sorted: Vec<usize> = out_e[v]
                .iter()
                .copied()
                .filter(|&e| self.unitigs[e].alive)
                .collect();
            out_sorted.sort_unstable_by(|&a, &b| {
                self.unitigs[a].cov.total_cmp(&self.unitigs[b].cov)
            });

            for uid in out_sorted {
                if !self.unitigs[uid].alive || live_out_deg[v] < 2 {
                    continue;
                }
                let u = &self.unitigs[uid];
                if u.is_circular || u.start_node == u.end_node {
                    continue;
                }
                let low_ratio = u.cov < 0.12 * max_cov;
                let short_or_barely_solid =
                    u.num_edges <= self.k * 2 || u.cov <= (min_abund as f32) * 1.1;
                if low_ratio && short_or_barely_solid {
                    // Do not cut an edge leading directly into a high-coverage destination.
                    let dst_max = out_e[u.end_node]
                        .iter()
                        .filter(|&&e| self.unitigs[e].alive)
                        .map(|&e| self.unitigs[e].cov)
                        .fold(0.0f32, f32::max);
                    if dst_max >= 0.35 * max_cov {
                        continue;
                    }
                    let tw = u.twin;
                    let tw_s = self.unitigs[tw].start_node;
                    self.delete_pair(uid);
                    live_out_deg[v] = live_out_deg[v].saturating_sub(1);
                    if tw != uid {
                        live_out_deg[tw_s] = live_out_deg[tw_s].saturating_sub(1);
                    }
                    removed += 1;
                }
            }
        }
        removed
    }

    /// Removes disconnected low-coverage error shadows whose minimizers are
    /// already largely contained inside longer, much higher-coverage unitigs.
    /// Distinct low-abundance genomes share ~0% of minimizers and remain untouched.
    fn filter_redundant_shadows(&mut self) -> usize {
        let (in_e, out_e) = self.build_adj();
        // Record the highest coverage (and edge count) of any unitig containing each canonical minimizer.
        let mut best_min_cov: FxHashMap<u32, (f32, usize)> = Default::default();
        for u in &self.unitigs {
            if !u.alive {
                continue;
            }
            for &o in &u.seq {
                let id = o >> 1;
                let e = best_min_cov.entry(id).or_insert((0.0, 0));
                if u.cov > e.0 || (u.cov == e.0 && u.num_edges > e.1) {
                    *e = (u.cov, u.num_edges);
                }
            }
        }

        let max_shadow_edges = (self.k * 2).max(20);
        let mut removed = 0usize;
        for uid in 0..self.unitigs.len() {
            let u = &self.unitigs[uid];
            if !u.alive || u.is_circular || u.num_edges > max_shadow_edges {
                continue;
            }
            // Only remove completely isolated short fragments.
            if !in_e[u.start_node].is_empty()
                || out_e[u.start_node].len() != 1
                || !out_e[u.end_node].is_empty()
                || in_e[u.end_node].len() != 1
            {
                continue;
            }
            let mut shadowed = 0usize;
            for &o in &u.seq {
                let id = o >> 1;
                if let Some(&(bcov, bedges)) = best_min_cov.get(&id) {
                    if bcov >= u.cov * 2.5 && bedges > u.num_edges * 2 {
                        shadowed += 1;
                    }
                }
            }
            if shadowed * 4 >= u.seq.len() * 3 {
                self.delete_pair(uid);
                removed += 1;
            }
        }
        removed
    }

    fn simplify(&mut self, min_abund: u32) -> (usize, usize, usize) {
        self.compact();
        let mut total_tips = 0usize;
        let mut total_bubbles = 0usize;
        let mut total_local = 0usize;

        for _round in 0..20 {
            let mut changed = 0usize;

            let tips = self.clip_tips();
            if tips > 0 {
                total_tips += tips;
                changed += tips;
                self.compact();
            }

            let simple = self.pop_simple_bubbles();
            if simple > 0 {
                total_bubbles += simple;
                changed += simple;
                self.compact();
            }

            let super_b = self.pop_superbubbles();
            if super_b > 0 {
                total_bubbles += super_b;
                changed += super_b;
                self.compact();
            }

            let local = self.filter_local_abundance(min_abund);
            if local > 0 {
                total_local += local;
                changed += local;
                self.compact();
            }

            if changed == 0 {
                break;
            }
        }

        let shadows = self.filter_redundant_shadows();
        if shadows > 0 {
            total_local += shadows;
            self.compact();
        }
        (total_tips, total_bubbles, total_local)
    }

    /// Extracts canonical unitigs (one representative per twin pair) along with
    /// degree info so isolated short unitigs can be archived between k' passes.
    fn extract_canonical(&self) -> (Vec<(FinalUnitig, bool)>, Vec<UnitigLink>) {
        let (in_e, out_e) = self.build_adj();

        let mut uid_to_canon: Vec<Option<(usize, bool)>> = vec![None; self.unitigs.len()];
        let mut out_unitigs: Vec<(FinalUnitig, bool)> = Vec::new();

        for (uid, u) in self.unitigs.iter().enumerate() {
            if !u.alive || uid_to_canon[uid].is_some() {
                continue;
            }
            let tw = u.twin;
            let cid = out_unitigs.len();
            uid_to_canon[uid] = Some((cid, true));
            if tw != uid {
                uid_to_canon[tw] = Some((cid, false));
            }
            let isolated = u.is_circular
                || (in_e[u.start_node].is_empty()
                    && out_e[u.start_node].len() == 1
                    && out_e[u.end_node].is_empty()
                    && in_e[u.end_node].len() == 1);
            out_unitigs.push((
                FinalUnitig {
                    seq: u.seq.clone(),
                    cov: u.cov,
                    num_edges: u.num_edges,
                    is_circular: u.is_circular,
                    k_origin: self.k,
                },
                isolated,
            ));
        }

        let mut link_set: FxHashSet<UnitigLink> = Default::default();
        // Self-links for isolated circular unitigs.
        for (cid, (fu, _)) in out_unitigs.iter().enumerate() {
            if fu.is_circular {
                link_set.insert(UnitigLink {
                    from_id: cid,
                    from_fwd: true,
                    to_id: cid,
                    to_fwd: true,
                    overlap_mins: 0,
                });
            }
        }
        // Junction links between linear unitigs.
        for v in 0..self.num_nodes {
            if in_e[v].is_empty() || out_e[v].is_empty() {
                continue;
            }
            for &u_in in &in_e[v] {
                let Some((c1, d1)) = uid_to_canon[u_in] else {
                    continue;
                };
                for &u_out in &out_e[v] {
                    let Some((c2, d2)) = uid_to_canon[u_out] else {
                        continue;
                    };
                    let fwd = UnitigLink {
                        from_id: c1,
                        from_fwd: d1,
                        to_id: c2,
                        to_fwd: d2,
                        overlap_mins: self.k - 1,
                    };
                    let rev = UnitigLink {
                        from_id: c2,
                        from_fwd: !d2,
                        to_id: c1,
                        to_fwd: !d1,
                        overlap_mins: self.k - 1,
                    };
                    link_set.insert(if fwd <= rev { fwd } else { rev });
                }
            }
        }

        let mut links: Vec<UnitigLink> = link_set.into_iter().collect();
        links.sort_unstable();
        (out_unitigs, links)
    }
}

/// Expands coarse k' jumps (`gap > 5`) with intermediate stepping values so
/// repeats resolve smoothly without coverage cliffs, while preserving every
/// requested value in `k_list`.
fn expand_k_schedule(k_list: &[usize]) -> Vec<usize> {
    let mut base: Vec<usize> = k_list.to_vec();
    base.sort_unstable();
    base.dedup();
    let mut out: Vec<usize> = Vec::with_capacity(base.len() * 2);
    for &k in &base {
        if let Some(&prev) = out.last() {
            let mut cur = prev;
            while k - cur > 5 {
                let step = ((k - cur) + 1) / 2;
                cur += step.min(5);
                if cur < k {
                    out.push(cur);
                }
            }
        }
        out.push(k);
    }
    out
}

/// Runs iterative multi-k' minimizer-space de Bruijn graph assembly across `k_list`.
pub fn run_pass2(
    read_mins: &[Vec<ReadMin>],
    k_list: &[usize],
    min_abund: u32,
) -> Pass2Result {
    assert!(!k_list.is_empty(), "k_list must not be empty");
    let sorted_k = expand_k_schedule(k_list);

    let mut prev_unitigs: Vec<FinalUnitig> = Vec::new();
    let mut archived_unitigs: Vec<FinalUnitig> = Vec::new();
    let mut final_links: Vec<UnitigLink> = Vec::new();
    let mut pass_stats: Vec<KPassStats> = Vec::with_capacity(sorted_k.len());

    // Pre-extract flat oriented minimizer sequences per read for tight k'-mer loops.
    let read_seqs: Vec<Vec<u32>> = read_mins
        .iter()
        .map(|rm| rm.iter().map(|m| m.oriented).collect())
        .collect();

    for (pass_idx, &k) in sorted_k.iter().enumerate() {
        assert!(k >= 2, "k' must be >= 2");

        let mut kmer_map: FxHashMap<Vec<u32>, KmerInfo> =
            FxHashMap::with_capacity_and_hasher(read_seqs.len().saturating_mul(8), Default::default());

        // 1. Count canonical k'-min-mers from raw/healed reads.
        for seq in &read_seqs {
            if seq.len() < k {
                continue;
            }
            for win in seq.windows(k) {
                let key = canonical_kmer(win);
                let info = kmer_map.entry(key).or_default();
                info.read_count = info.read_count.saturating_add(1);
            }
        }

        // 2. Carry forward unitigs from the previous k' iteration.
        let mut wrap_buf: Vec<u32> = Vec::new();
        for u in &prev_unitigs {
            if u.is_circular {
                let l = u.seq.len();
                if l == 0 {
                    continue;
                }
                wrap_buf.clear();
                for start in 0..l {
                    wrap_buf.clear();
                    for j in 0..k {
                        wrap_buf.push(u.seq[(start + j) % l]);
                    }
                    let key = canonical_kmer(&wrap_buf);
                    let info = kmer_map.entry(key).or_default();
                    info.from_prev = true;
                    if u.cov > info.prev_cov {
                        info.prev_cov = u.cov;
                    }
                }
            } else if u.seq.len() >= k {
                for win in u.seq.windows(k) {
                    let key = canonical_kmer(win);
                    let info = kmer_map.entry(key).or_default();
                    info.from_prev = true;
                    if u.cov > info.prev_cov {
                        info.prev_cov = u.cov;
                    }
                }
            }
        }

        // 3. Retain solid k'-min-mers in deterministic order.
        let mut solid_kmers: Vec<(Vec<u32>, f32)> = kmer_map
            .into_iter()
            .filter_map(|(km, info)| {
                if info.read_count >= min_abund || info.from_prev {
                    let eff = (info.read_count as f32).max(info.prev_cov).max(1.0);
                    Some((km, eff))
                } else {
                    None
                }
            })
            .collect();
        solid_kmers.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let n_solid = solid_kmers.len();

        // 4. Build doubled edge-centric MDBG, compact, and simplify.
        let mut graph = UnitigGraph::build_from_kmers(k, solid_kmers);
        graph.compact();
        let initial_unitigs = graph.unitigs.iter().filter(|u| u.alive).count() / 2;

        let (tips_clipped, bubbles_popped, local_filtered) = graph.simplify(min_abund);
        // Bridge unique dead-end gaps (1x coverage dips and 1-edge circularization gaps)
        // supported by spanning reads, then re-compact and simplify.
        let bridged = bridge_dead_ends(&mut graph, &read_seqs, k);
        let (t2, b2, l2) = if bridged > 0 {
            graph.simplify(min_abund)
        } else {
            (0, 0, 0)
        };
        let tips_clipped = tips_clipped + t2;
        let bubbles_popped = bubbles_popped + b2;
        let local_filtered = local_filtered + l2;
        let (canon_with_iso, links) = graph.extract_canonical();

        let n_final = canon_with_iso.len();
        let n_circ = canon_with_iso.iter().filter(|(u, _)| u.is_circular).count();
        pass_stats.push(KPassStats {
            k,
            solid_kmers: n_solid,
            initial_unitigs,
            final_unitigs: n_final,
            circular_unitigs: n_circ,
            tips_clipped,
            bubbles_popped,
            local_filtered,
        });

        let next_k = sorted_k.get(pass_idx + 1).copied();
        let mut next_prev: Vec<FinalUnitig> = Vec::with_capacity(canon_with_iso.len());
        for (fu, isolated) in canon_with_iso {
            if let Some(nk) = next_k {
                if !fu.is_circular && fu.seq.len() < nk && isolated {
                    archived_unitigs.push(fu.clone());
                }
            }
            next_prev.push(fu);
        }

        prev_unitigs = next_prev;
        final_links = links;
    }

    // Rescue archived isolated short unitigs not covered by final-k' unitigs.
    if !archived_unitigs.is_empty() {
        let mut covered_pairs: FxHashSet<(u32, u32)> = Default::default();
        for u in &prev_unitigs {
            add_unitig_pairs(&u.seq, u.is_circular, &mut covered_pairs);
        }
        for au in archived_unitigs {
            let mut total_p = 0usize;
            let mut hit_p = 0usize;
            for w in au.seq.windows(2) {
                total_p += 1;
                if covered_pairs.contains(&canon_pair(w[0], w[1])) {
                    hit_p += 1;
                }
            }
            if total_p > 0 && hit_p * 2 < total_p {
                add_unitig_pairs(&au.seq, au.is_circular, &mut covered_pairs);
                prev_unitigs.push(au);
            }
        }
    }

    Pass2Result {
        unitigs: prev_unitigs,
        links: final_links,
        pass_stats,
    }
}

#[inline]
fn canon_pair(a: u32, b: u32) -> (u32, u32) {
    let f = (a, b);
    let r = (b ^ 1, a ^ 1);
    if f <= r { f } else { r }
}

fn add_unitig_pairs(seq: &[u32], is_circular: bool, set: &mut FxHashSet<(u32, u32)>) {
    for w in seq.windows(2) {
        set.insert(canon_pair(w[0], w[1]));
    }
    if is_circular && seq.len() >= 2 {
        set.insert(canon_pair(*seq.last().unwrap(), seq[0]));
    }
}

/// Bridges unique dead-end pairs (`out_deg(u.end) == 0` to `in_deg(v.start) == 0`,
/// including self-closure `u == v`) when spanning reads directly connect their
/// short tip anchors (`anchor = min(k'-1, 5)` minimizers) within `max_gap` steps.
fn bridge_dead_ends(graph: &mut UnitigGraph, read_seqs: &[Vec<u32>], k: usize) -> usize {
    let (in_e, out_e) = graph.build_adj();
    let k1 = k - 1;
    let anchor = k1.min(5);
    let max_gap = (k * 3).max(40);

    // Map unique tip anchors of solid dead-end unitigs to their unitig IDs.
    let mut end_counts: FxHashMap<Vec<u32>, usize> = Default::default();
    let mut start_counts: FxHashMap<Vec<u32>, usize> = Default::default();
    let mut end_raw: Vec<(Vec<u32>, usize)> = Vec::new();
    let mut start_raw: Vec<(Vec<u32>, usize)> = Vec::new();

    for (uid, u) in graph.unitigs.iter().enumerate() {
        if !u.alive || u.is_circular || u.num_edges < 2 || u.seq.len() < k1 {
            continue;
        }
        if out_e[u.end_node].is_empty() && in_e[u.end_node].len() == 1 {
            let key = u.seq[u.seq.len() - anchor..].to_vec();
            *end_counts.entry(key.clone()).or_insert(0) += 1;
            end_raw.push((key, uid));
        }
        if in_e[u.start_node].is_empty() && out_e[u.start_node].len() == 1 {
            let key = u.seq[..anchor].to_vec();
            *start_counts.entry(key.clone()).or_insert(0) += 1;
            start_raw.push((key, uid));
        }
    }

    let mut end_map: FxHashMap<Vec<u32>, usize> = Default::default();
    for (key, uid) in end_raw {
        if end_counts.get(&key).copied().unwrap_or(0) == 1 {
            end_map.insert(key, uid);
        }
    }
    let mut start_map: FxHashMap<Vec<u32>, usize> = Default::default();
    for (key, uid) in start_raw {
        if start_counts.get(&key).copied().unwrap_or(0) == 1 {
            start_map.insert(key, uid);
        }
    }

    if end_map.is_empty() || start_map.is_empty() {
        return 0;
    }

    // Scan reads (both strands) to find direct bridges between unique dead-end anchors.
    // Value stores the relative step `q - p` and interior minimizers `R[p + anchor .. q]` (when `q >= p + anchor`).
    let mut bridge_obs: FxHashMap<(usize, usize), Vec<(usize, Vec<u32>)>> = Default::default();
    let mut rc_buf: Vec<u32> = Vec::new();

    for seq in read_seqs {
        if seq.len() <= anchor {
            continue;
        }
        scan_read_for_bridges(seq, anchor, max_gap, &end_map, &start_map, &mut bridge_obs);
        rc_buf.clear();
        for &o in seq.iter().rev() {
            rc_buf.push(o ^ 1);
        }
        scan_read_for_bridges(&rc_buf, anchor, max_gap, &end_map, &start_map, &mut bridge_obs);
    }

    if bridge_obs.is_empty() {
        return 0;
    }

    // Filter out hairpin self-bridges (`u -> twin(u)`) and require unambiguous
    // out-partner for `u` and in-partner for `v`.
    let mut best_out: FxHashMap<usize, (usize, usize, usize)> = Default::default();
    let mut best_in: FxHashMap<usize, (usize, usize, usize)> = Default::default();

    for (&(u, v), obs) in &bridge_obs {
        if graph.unitigs[u].twin == v {
            continue;
        }
        let cnt = obs.len();
        let eo = best_out.entry(u).or_insert((v, 0, 0));
        if cnt > eo.1 {
            eo.2 = eo.1;
            eo.1 = cnt;
            eo.0 = v;
        } else if cnt > eo.2 {
            eo.2 = cnt;
        }

        let ei = best_in.entry(v).or_insert((u, 0, 0));
        if cnt > ei.1 {
            ei.2 = ei.1;
            ei.1 = cnt;
            ei.0 = u;
        } else if cnt > ei.2 {
            ei.2 = cnt;
        }
    }

    // Collect accepted bridging k'-min-mers alongside all existing alive k'-min-mers.
    let mut accepted_kmers: FxHashMap<Vec<u32>, f32> = Default::default();
    let mut bridged_pairs = 0usize;

    for (&(u, v), obs) in &bridge_obs {
        if graph.unitigs[u].twin == v {
            continue;
        }
        let Some(&(bo_v, bo_c1, bo_c2)) = best_out.get(&u) else {
            continue;
        };
        let Some(&(bi_u, bi_c1, bi_c2)) = best_in.get(&v) else {
            continue;
        };
        if bo_v != v || bi_u != u {
            continue;
        }
        if (bo_c2 > 0 && bo_c1 < bo_c2 * 2) || (bi_c2 > 0 && bi_c1 < bi_c2 * 2) {
            continue;
        }
        // Choose the most frequent bridging path.
        let mut counts: FxHashMap<(usize, &[u32]), usize> = Default::default();
        for (step, inter) in obs {
            *counts.entry((*step, inter.as_slice())).or_insert(0) += 1;
        }
        let ((best_step, best_inter), _) = counts
            .into_iter()
            .max_by(|a, b| {
                a.1.cmp(&b.1)
                    .then_with(|| b.0 .0.cmp(&a.0 .0))
                    .then_with(|| b.0 .1.cmp(a.0 .1))
            })
            .unwrap();

        let u_seq = &graph.unitigs[u].seq;
        let v_seq = &graph.unitigs[v].seq;
        let u_suffix = &u_seq[u_seq.len() - k1..];
        let v_prefix = &v_seq[..k1];

        let mut full_bridge: Vec<u32> = Vec::with_capacity(2 * k1 + best_inter.len());
        if best_step >= anchor {
            full_bridge.extend_from_slice(u_suffix);
            full_bridge.extend_from_slice(best_inter);
            full_bridge.extend_from_slice(v_prefix);
        } else {
            // Overlapping anchors: verify exact overlap before stitching.
            let ovl = anchor - best_step;
            if ovl >= k1 || u_suffix[u_suffix.len() - ovl..] != v_prefix[..ovl] {
                continue;
            }
            full_bridge.extend_from_slice(u_suffix);
            full_bridge.extend_from_slice(&v_prefix[ovl..]);
        }

        if full_bridge.len() < k {
            continue;
        }
        let bridge_cov = (obs.len() as f32).max(1.0);
        for win in full_bridge.windows(k) {
            let key = canonical_kmer(win);
            let e = accepted_kmers.entry(key).or_insert(0.0);
            if bridge_cov > *e {
                *e = bridge_cov;
            }
        }
        bridged_pairs += 1;
    }

    if accepted_kmers.is_empty() {
        return 0;
    }

    // Rebuild the unitig graph with existing alive unitigs plus the accepted bridge k'-min-mers.
    let mut all_kmers: FxHashMap<Vec<u32>, f32> = accepted_kmers;
    let mut wrap_buf: Vec<u32> = Vec::with_capacity(k);
    for u in &graph.unitigs {
        if !u.alive {
            continue;
        }
        if u.is_circular {
            let l = u.seq.len();
            for start in 0..l {
                wrap_buf.clear();
                for j in 0..k {
                    wrap_buf.push(u.seq[(start + j) % l]);
                }
                let key = canonical_kmer(&wrap_buf);
                let e = all_kmers.entry(key).or_insert(0.0);
                if u.cov > *e {
                    *e = u.cov;
                }
            }
        } else {
            for win in u.seq.windows(k) {
                let key = canonical_kmer(win);
                let e = all_kmers.entry(key).or_insert(0.0);
                if u.cov > *e {
                    *e = u.cov;
                }
            }
        }
    }

    let mut solid: Vec<(Vec<u32>, f32)> = all_kmers.into_iter().collect();
    solid.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    *graph = UnitigGraph::build_from_kmers(k, solid);
    graph.compact();
    bridged_pairs
}

fn scan_read_for_bridges(
    seq: &[u32],
    anchor: usize,
    max_gap: usize,
    end_map: &FxHashMap<Vec<u32>, usize>,
    start_map: &FxHashMap<Vec<u32>, usize>,
    bridge_obs: &mut FxHashMap<(usize, usize), Vec<(usize, Vec<u32>)>>,
) {
    if seq.len() <= anchor {
        return;
    }
    let n_pos = seq.len() - anchor + 1;
    let mut hits_end: Vec<(usize, usize)> = Vec::new();
    let mut hits_start: Vec<(usize, usize)> = Vec::new();

    for p in 0..n_pos {
        let win = &seq[p..p + anchor];
        if let Some(&u) = end_map.get(win) {
            hits_end.push((p, u));
        }
        if let Some(&v) = start_map.get(win) {
            hits_start.push((p, v));
        }
    }

    for &(p, u) in &hits_end {
        for &(q, v) in &hits_start {
            if q > p && q - p <= max_gap {
                let step = q - p;
                let inter = if step >= anchor {
                    seq[p + anchor..q].to_vec()
                } else {
                    Vec::new()
                };
                bridge_obs.entry((u, v)).or_default().push((step, inter));
            }
        }
    }
}

