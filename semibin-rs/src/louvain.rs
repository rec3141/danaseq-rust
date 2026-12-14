use crate::encoder::{Rng, EMB_DIM};
use crate::features::{FeatureDataset, TNF_DIM};
use crate::graph::Edge;
use std::collections::{HashMap, HashSet, VecDeque};
use std::thread;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClusterObjective {
    /// Two-level Map Equation (Infomap-style flow compression, resolution-limit-free).
    MapEquation,
    /// Constant Potts Model: sum_c (e_c - gamma * n_c * (n_c - 1) / 2), resolution-limit-free.
    Cpm,
    /// Newman-Girvan modularity with resolution gamma.
    Modularity,
}

impl ClusterObjective {
    pub fn as_str(&self) -> &'static str {
        match self {
            ClusterObjective::MapEquation => "map",
            ClusterObjective::Cpm => "cpm",
            ClusterObjective::Modularity => "modularity",
        }
    }

    pub fn from_str(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "map" | "mapeq" | "infomap" => Ok(ClusterObjective::MapEquation),
            "cpm" | "potts" => Ok(ClusterObjective::Cpm),
            "modularity" | "mod" | "louvain" => Ok(ClusterObjective::Modularity),
            _ => Err(format!(
                "Invalid --objective '{}': expected 'map', 'cpm', or 'modularity'",
                s
            )),
        }
    }
}

#[inline]
fn plogp(x: f64) -> f64 {
    if x > 1e-15 {
        x * x.ln()
    } else {
        0.0
    }
}

struct LevelGraph {
    n: usize,
    offsets: Vec<usize>,
    nbrs: Vec<usize>,
    weights: Vec<f64>,
    self_loops: Vec<f64>,
    deg: Vec<f64>,
    ext_deg: Vec<f64>,
    node_size: Vec<f64>,
    m2: f64,
    /// Base-graph node entropy constant `sum_{v in V_0} plogp(k_v)`, preserved across coarsening.
    node_entropy: f64,
}

impl LevelGraph {
    fn from_edges(n: usize, edges: &[Edge]) -> Self {
        let mut counts = vec![0usize; n];
        let mut deg = vec![0.0f64; n];
        let mut m2 = 0.0f64;
        for e in edges {
            if e.u == e.v || e.w <= 0.0 {
                continue;
            }
            let w = e.w as f64;
            counts[e.u] += 1;
            counts[e.v] += 1;
            deg[e.u] += w;
            deg[e.v] += w;
            m2 += 2.0 * w;
        }
        let mut offsets = vec![0usize; n + 1];
        for i in 0..n {
            offsets[i + 1] = offsets[i] + counts[i];
        }
        let total = offsets[n];
        let mut nbrs = vec![0usize; total];
        let mut weights = vec![0.0f64; total];
        let mut cursor = offsets[..n].to_vec();
        for e in edges {
            if e.u == e.v || e.w <= 0.0 {
                continue;
            }
            let w = e.w as f64;
            let pu = cursor[e.u];
            nbrs[pu] = e.v;
            weights[pu] = w;
            cursor[e.u] += 1;

            let pv = cursor[e.v];
            nbrs[pv] = e.u;
            weights[pv] = w;
            cursor[e.v] += 1;
        }
        let ext_deg = deg.clone();
        let node_entropy: f64 = deg.iter().map(|&d| plogp(d)).sum();
        Self {
            n,
            offsets,
            nbrs,
            weights,
            self_loops: vec![0.0; n],
            deg,
            ext_deg,
            node_size: vec![1.0; n],
            m2,
            node_entropy,
        }
    }

    fn coarsen(&self, comm: &[usize], n_comm: usize) -> Self {
        let mut self_loops = vec![0.0f64; n_comm];
        let mut node_size = vec![0.0f64; n_comm];
        let mut inter: HashMap<(usize, usize), f64> = HashMap::new();

        for u in 0..self.n {
            let cu = comm[u];
            self_loops[cu] += self.self_loops[u];
            node_size[cu] += self.node_size[u];
            for idx in self.offsets[u]..self.offsets[u + 1] {
                let v = self.nbrs[idx];
                let w = self.weights[idx];
                let cv = comm[v];
                if cu == cv {
                    self_loops[cu] += w;
                } else if cu < cv {
                    *inter.entry((cu, cv)).or_insert(0.0) += w;
                }
            }
        }

        let mut counts = vec![0usize; n_comm];
        let mut ext_deg = vec![0.0f64; n_comm];
        for (&(u, v), &w) in &inter {
            counts[u] += 1;
            counts[v] += 1;
            ext_deg[u] += w;
            ext_deg[v] += w;
        }
        let mut deg = vec![0.0f64; n_comm];
        for c in 0..n_comm {
            deg[c] = self_loops[c] + ext_deg[c];
        }

        let mut offsets = vec![0usize; n_comm + 1];
        for i in 0..n_comm {
            offsets[i + 1] = offsets[i] + counts[i];
        }
        let total = offsets[n_comm];
        let mut nbrs = vec![0usize; total];
        let mut weights = vec![0.0f64; total];
        let mut cursor = offsets[..n_comm].to_vec();

        // Sort inter-community edges for deterministic CSR layout across runs.
        let mut inter_vec: Vec<((usize, usize), f64)> = inter.into_iter().collect();
        inter_vec.sort_unstable_by_key(|&(k, _)| k);
        for ((u, v), w) in inter_vec {
            let pu = cursor[u];
            nbrs[pu] = v;
            weights[pu] = w;
            cursor[u] += 1;

            let pv = cursor[v];
            nbrs[pv] = u;
            weights[pv] = w;
            cursor[v] += 1;
        }

        Self {
            n: n_comm,
            offsets,
            nbrs,
            weights,
            self_loops,
            deg,
            ext_deg,
            node_size,
            m2: self.m2,
            node_entropy: self.node_entropy,
        }
    }

    /// Evaluates the partition score (higher is always better: -L for MapEquation, H for CPM, Q for Modularity).
    fn score(&self, comm: &[usize], objective: ClusterObjective, resolution: f64) -> f64 {
        if self.m2 <= 0.0 {
            return 0.0;
        }
        let max_c = comm.iter().copied().max().unwrap_or(0) + 1;
        match objective {
            ClusterObjective::MapEquation => {
                let tau = 1.0 / resolution.max(1e-6);
                let mut p_c = vec![0.0f64; max_c];
                let mut q_c = vec![0.0f64; max_c];
                for u in 0..self.n {
                    let cu = comm[u];
                    p_c[cu] += self.deg[u];
                    for idx in self.offsets[u]..self.offsets[u + 1] {
                        if comm[self.nbrs[idx]] != cu {
                            q_c[cu] += self.weights[idx];
                        }
                    }
                }
                let mut q_tot = 0.0f64;
                for &q in &q_c {
                    q_tot += q;
                }
                let mut l_tilde = plogp(tau * q_tot) - self.node_entropy;
                for c in 0..max_c {
                    if p_c[c] > 0.0 {
                        let tq = tau * q_c[c];
                        l_tilde += -2.0 * plogp(tq) + plogp(tq + p_c[c]);
                    }
                }
                // Return negative codelength in bits per step so higher is better.
                let codelength = l_tilde / (self.m2 * std::f64::consts::LN_2);
                -codelength
            }
            ClusterObjective::Cpm => {
                let mut in_w = vec![0.0f64; max_c];
                let mut size_c = vec![0.0f64; max_c];
                for u in 0..self.n {
                    let cu = comm[u];
                    size_c[cu] += self.node_size[u];
                    in_w[cu] += self.self_loops[u];
                    for idx in self.offsets[u]..self.offsets[u + 1] {
                        if comm[self.nbrs[idx]] == cu {
                            in_w[cu] += self.weights[idx];
                        }
                    }
                }
                let mut h = 0.0f64;
                for c in 0..max_c {
                    if size_c[c] > 0.0 {
                        h += 0.5 * in_w[c] - 0.5 * resolution * size_c[c] * (size_c[c] - 1.0);
                    }
                }
                h / (0.5 * self.m2)
            }
            ClusterObjective::Modularity => {
                let mut in_w = vec![0.0f64; max_c];
                let mut tot_w = vec![0.0f64; max_c];
                for u in 0..self.n {
                    let cu = comm[u];
                    tot_w[cu] += self.deg[u];
                    in_w[cu] += self.self_loops[u];
                    for idx in self.offsets[u]..self.offsets[u + 1] {
                        if comm[self.nbrs[idx]] == cu {
                            in_w[cu] += self.weights[idx];
                        }
                    }
                }
                let inv_m2 = 1.0 / self.m2;
                let mut q = 0.0f64;
                for c in 0..max_c {
                    if tot_w[c] > 0.0 {
                        let frac = tot_w[c] * inv_m2;
                        q += in_w[c] * inv_m2 - resolution * frac * frac;
                    }
                }
                q
            }
        }
    }
}

/// Fast queue-based Leiden local moving on `g` starting from `comm` (with IDs in 0..n).
/// Returns whether any node moved.
fn fast_local_move(
    g: &LevelGraph,
    comm: &mut [usize],
    objective: ClusterObjective,
    resolution: f64,
    rng: &mut Rng,
) -> bool {
    let n = g.n;
    let tau = 1.0 / resolution.max(1e-6);
    let inv_m2 = 1.0 / g.m2;

    // Initialize community aggregates from `comm`.
    let mut comm_count = vec![0usize; n];
    let mut p_c = vec![0.0f64; n];
    let mut q_c = vec![0.0f64; n];
    let mut size_c = vec![0.0f64; n];
    for u in 0..n {
        let cu = comm[u];
        comm_count[cu] += 1;
        p_c[cu] += g.deg[u];
        size_c[cu] += g.node_size[u];
        if objective == ClusterObjective::MapEquation {
            for idx in g.offsets[u]..g.offsets[u + 1] {
                if comm[g.nbrs[idx]] != cu {
                    q_c[cu] += g.weights[idx];
                }
            }
        }
    }
    let mut q_tot: f64 = if objective == ClusterObjective::MapEquation {
        q_c.iter().sum()
    } else {
        0.0
    };

    let mut free_comms: Vec<usize> = Vec::new();
    for c in (0..n).rev() {
        if comm_count[c] == 0 {
            free_comms.push(c);
        }
    }

    let mut order: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut order);
    let mut queue: VecDeque<usize> = VecDeque::with_capacity(n);
    let mut in_queue = vec![false; n];
    for &u in &order {
        if g.deg[u] > 0.0 {
            queue.push_back(u);
            in_queue[u] = true;
        }
    }

    let mut w_to = vec![0.0f64; n];
    let mut stamp = vec![0u32; n];
    let mut cur_stamp = 0u32;
    let mut touched: Vec<usize> = Vec::with_capacity(64);

    let mut any_move = false;
    let max_visits = n.saturating_mul(40).max(1000);
    let mut visits = 0usize;

    while let Some(u) = queue.pop_front() {
        in_queue[u] = false;
        visits += 1;
        if visits > max_visits {
            break;
        }
        let ku = g.deg[u];
        let ext_u = g.ext_deg[u];
        let su = g.node_size[u];
        if ku <= 0.0 {
            continue;
        }
        let c_old = comm[u];

        // Accumulate edge weights from u to neighboring communities.
        cur_stamp = cur_stamp.wrapping_add(1);
        if cur_stamp == 0 {
            stamp.fill(0);
            cur_stamp = 1;
        }
        touched.clear();
        stamp[c_old] = cur_stamp;
        w_to[c_old] = 0.0;
        touched.push(c_old);

        for idx in g.offsets[u]..g.offsets[u + 1] {
            let v = g.nbrs[idx];
            let w = g.weights[idx];
            let cv = comm[v];
            if stamp[cv] != cur_stamp {
                stamp[cv] = cur_stamp;
                w_to[cv] = w;
                touched.push(cv);
            } else {
                w_to[cv] += w;
            }
        }

        // Remove u from c_old.
        comm_count[c_old] -= 1;
        p_c[c_old] = (p_c[c_old] - ku).max(0.0);
        size_c[c_old] = (size_c[c_old] - su).max(0.0);
        if objective == ClusterObjective::MapEquation {
            let dq_rem = -ext_u + 2.0 * w_to[c_old];
            q_c[c_old] = (q_c[c_old] + dq_rem).max(0.0);
            q_tot = (q_tot + dq_rem).max(0.0);
        }

        let can_split_new = comm_count[c_old] > 0 && !free_comms.is_empty();

        // Evaluate candidate target communities (higher gain is better).
        let eval_gain = |c_cand: usize, w_cand: f64, p_cand: f64, q_cand: f64, s_cand: f64| -> f64 {
            let _ = c_cand;
            match objective {
                ClusterObjective::MapEquation => {
                    let dq = ext_u - 2.0 * w_cand;
                    let q_new = (q_cand + dq).max(0.0);
                    let p_new = p_cand + ku;
                    let qt_new = (q_tot + dq).max(0.0);
                    let dl = plogp(tau * qt_new)
                        - 2.0 * (plogp(tau * q_new) - plogp(tau * q_cand))
                        + (plogp(tau * q_new + p_new) - plogp(tau * q_cand + p_cand));
                    -dl
                }
                ClusterObjective::Cpm => w_cand - resolution * su * s_cand,
                ClusterObjective::Modularity => w_cand - resolution * p_cand * ku * inv_m2,
            }
        };

        let gain_old = eval_gain(c_old, w_to[c_old], p_c[c_old], q_c[c_old], size_c[c_old]);
        let mut best_c = c_old;
        let mut best_gain = gain_old;
        let mut move_to_new = false;

        for &c in &touched {
            if c == c_old {
                continue;
            }
            let gain = eval_gain(c, w_to[c], p_c[c], q_c[c], size_c[c]);
            if gain > best_gain + 1e-11
                || ((gain - best_gain).abs() <= 1e-11 && c < best_c && gain > gain_old + 1e-11)
            {
                best_gain = gain;
                best_c = c;
                move_to_new = false;
            }
        }

        if can_split_new {
            let gain_empty = eval_gain(usize::MAX, 0.0, 0.0, 0.0, 0.0);
            if gain_empty > best_gain + 1e-11 {
                move_to_new = true;
            }
        }

        let target_c = if move_to_new {
            free_comms.pop().unwrap()
        } else {
            best_c
        };

        // Insert u into target_c.
        let w_target = if move_to_new { 0.0 } else { w_to[target_c] };
        comm[u] = target_c;
        comm_count[target_c] += 1;
        p_c[target_c] += ku;
        size_c[target_c] += su;
        if objective == ClusterObjective::MapEquation {
            let dq_ins = ext_u - 2.0 * w_target;
            q_c[target_c] = (q_c[target_c] + dq_ins).max(0.0);
            q_tot = (q_tot + dq_ins).max(0.0);
        }

        if target_c != c_old {
            if comm_count[c_old] == 0 {
                free_comms.push(c_old);
            }
            any_move = true;
            for idx in g.offsets[u]..g.offsets[u + 1] {
                let v = g.nbrs[idx];
                if comm[v] != target_c && !in_queue[v] {
                    queue.push_back(v);
                    in_queue[v] = true;
                }
            }
        }
    }

    any_move
}

/// Leiden refinement phase: builds a strictly connected refined sub-partition within each
/// parent community of `parent_comm`, preventing disconnected or weakly-bridged mega-communities.
fn leiden_refine(
    g: &LevelGraph,
    parent_comm: &[usize],
    objective: ClusterObjective,
    resolution: f64,
    rng: &mut Rng,
) -> (Vec<usize>, usize) {
    let n = g.n;
    let tau = 1.0 / resolution.max(1e-6);
    let inv_m2 = 1.0 / g.m2;

    // Precompute parent-community totals for well-connectedness filtering.
    let mut par_deg = vec![0.0f64; n];
    let mut par_size = vec![0.0f64; n];
    for u in 0..n {
        let p = parent_comm[u];
        par_deg[p] += g.deg[u];
        par_size[p] += g.node_size[u];
    }

    // Start with singleton refined sub-communities.
    let mut r_comm: Vec<usize> = (0..n).collect();
    let mut r_count = vec![1usize; n];
    let mut r_p = g.deg.clone();
    let mut r_q = g.ext_deg.clone();
    let mut r_size = g.node_size.clone();
    let mut r_ext_in_par = vec![0.0f64; n];
    for u in 0..n {
        let pu = parent_comm[u];
        let mut s = 0.0f64;
        for idx in g.offsets[u]..g.offsets[u + 1] {
            if parent_comm[g.nbrs[idx]] == pu {
                s += g.weights[idx];
            }
        }
        r_ext_in_par[u] = s;
    }
    let mut q_tot: f64 = if objective == ClusterObjective::MapEquation {
        r_q.iter().sum()
    } else {
        0.0
    };

    let mut order: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut order);

    let mut w_to = vec![0.0f64; n];
    let mut stamp = vec![0u32; n];
    let mut cur_stamp = 0u32;
    let mut touched: Vec<usize> = Vec::with_capacity(64);

    for &u in &order {
        if r_count[r_comm[u]] != 1 || g.deg[u] <= 0.0 {
            continue;
        }
        let pu = parent_comm[u];
        let ku = g.deg[u];
        let ext_u = g.ext_deg[u];
        let su = g.node_size[u];

        // Check that u is well-connected within its parent community.
        let u_well_conn = match objective {
            ClusterObjective::Cpm => {
                r_ext_in_par[u] >= resolution * su * (par_size[pu] - su).max(0.0) * 0.5
            }
            ClusterObjective::Modularity => {
                r_ext_in_par[u] >= resolution * ku * (par_deg[pu] - ku).max(0.0) * inv_m2 * 0.5
            }
            ClusterObjective::MapEquation => r_ext_in_par[u] > 0.0,
        };
        if !u_well_conn {
            continue;
        }

        cur_stamp = cur_stamp.wrapping_add(1);
        if cur_stamp == 0 {
            stamp.fill(0);
            cur_stamp = 1;
        }
        touched.clear();
        for idx in g.offsets[u]..g.offsets[u + 1] {
            let v = g.nbrs[idx];
            if parent_comm[v] != pu {
                continue;
            }
            let rv = r_comm[v];
            let w = g.weights[idx];
            if stamp[rv] != cur_stamp {
                stamp[rv] = cur_stamp;
                w_to[rv] = w;
                touched.push(rv);
            } else {
                w_to[rv] += w;
            }
        }
        if touched.is_empty() {
            continue;
        }

        let r_old = r_comm[u];
        // Evaluate best connected refined sub-community r inside parent pu.
        let mut best_r = r_old;
        let mut best_delta = 0.0f64;

        let q_tot_rem = if objective == ClusterObjective::MapEquation {
            (q_tot - ext_u).max(0.0)
        } else {
            0.0
        };
        let self_score = if objective == ClusterObjective::MapEquation {
            // Staying singleton r_old: q=ext_u, p=ku, qt=q_tot.
            let dl_stay = plogp(tau * q_tot) - 2.0 * plogp(tau * ext_u) + plogp(tau * ext_u + ku);
            -dl_stay
        } else {
            0.0
        };

        for &r in &touched {
            if r == r_old {
                continue;
            }
            let w = w_to[r];
            if w <= 0.0 {
                continue;
            }
            let delta = match objective {
                ClusterObjective::MapEquation => {
                    let dq = ext_u - 2.0 * w;
                    let q_new = (r_q[r] + dq).max(0.0);
                    let p_new = r_p[r] + ku;
                    let qt_new = (q_tot_rem + dq).max(0.0);
                    let dl = plogp(tau * qt_new)
                        - 2.0 * (plogp(tau * q_new) - plogp(tau * r_q[r]))
                        + (plogp(tau * q_new + p_new) - plogp(tau * r_q[r] + r_p[r]));
                    (-dl) - self_score
                }
                ClusterObjective::Cpm => w - resolution * su * r_size[r],
                ClusterObjective::Modularity => w - resolution * r_p[r] * ku * inv_m2,
            };
            if delta > best_delta + 1e-11
                || ((delta - best_delta).abs() <= 1e-11 && r < best_r && delta > 1e-11)
            {
                best_delta = delta;
                best_r = r;
            }
        }

        if best_r != r_old {
            r_comm[u] = best_r;
            r_count[r_old] = 0;
            r_count[best_r] += 1;
            r_p[r_old] = 0.0;
            r_p[best_r] += ku;
            r_size[r_old] = 0.0;
            r_size[best_r] += su;
            if objective == ClusterObjective::MapEquation {
                let w = w_to[best_r];
                let dq = ext_u - 2.0 * w;
                r_q[r_old] = 0.0;
                r_q[best_r] = (r_q[best_r] + dq).max(0.0);
                q_tot = (q_tot_rem + dq).max(0.0);
            }
        }
    }

    // Compact refined community IDs to 0..n_ref deterministically.
    let mut remap = vec![usize::MAX; n];
    let mut n_ref = 0usize;
    for u in 0..n {
        let r = r_comm[u];
        if remap[r] == usize::MAX {
            remap[r] = n_ref;
            n_ref += 1;
        }
        r_comm[u] = remap[r];
    }
    (r_comm, n_ref)
}

fn compact_labels(comm: &mut [usize]) -> usize {
    let n = comm.len();
    let max_c = comm.iter().copied().max().unwrap_or(0);
    let mut remap = vec![usize::MAX; max_c + 1];
    let mut n_comm = 0usize;
    for i in 0..n {
        let c = comm[i];
        if remap[c] == usize::MAX {
            remap[c] = n_comm;
            n_comm += 1;
        }
        comm[i] = remap[c];
    }
    n_comm
}

fn leiden_single(
    base: &LevelGraph,
    objective: ClusterObjective,
    resolution: f64,
    seed: u64,
) -> (Vec<usize>, f64) {
    let n0 = base.n;
    if n0 == 0 || base.m2 <= 0.0 {
        return ((0..n0).collect(), 0.0);
    }

    let mut rng = Rng::from_seed(seed);
    let mut node_to_super: Vec<usize> = (0..n0).collect();
    let mut owned_graph: Option<LevelGraph> = None;
    let mut init_comm: Vec<usize> = (0..n0).collect();

    let mut best_comm: Vec<usize> = (0..n0).collect();
    let mut best_score = base.score(&best_comm, objective, resolution);

    for _level in 0..25 {
        let g: &LevelGraph = match &owned_graph {
            Some(ref cg) => cg,
            None => base,
        };
        let n = g.n;
        let mut comm = init_comm;

        let moved = fast_local_move(g, &mut comm, objective, resolution, &mut rng);
        let n_comm = compact_labels(&mut comm);

        // Lift current partition to original nodes and track best objective.
        let mut lifted = vec![0usize; n0];
        for i in 0..n0 {
            lifted[i] = comm[node_to_super[i]];
        }
        let sc = base.score(&lifted, objective, resolution);
        if sc > best_score + 1e-12 {
            best_score = sc;
            best_comm = lifted;
        }

        if n_comm >= n {
            break;
        }

        // Leiden refinement guarantees every aggregate supernode is strictly connected.
        let (ref_comm, n_ref) = leiden_refine(g, &comm, objective, resolution, &mut rng);
        if n_ref >= n || (!moved && n_ref == n_comm) {
            break;
        }

        // Map each refined supernode to its parent community ID so the next level preserves
        // the current partition monotonically.
        let mut next_init = vec![0usize; n_ref];
        for u in 0..n {
            next_init[ref_comm[u]] = comm[u];
        }
        for s in &mut node_to_super {
            *s = ref_comm[*s];
        }
        owned_graph = Some(g.coarsen(&ref_comm, n_ref));
        init_comm = next_init;
    }

    compact_labels(&mut best_comm);
    (best_comm, best_score)
}

/// Runs multi-level Leiden clustering across `restarts` seeded trials in parallel and returns
/// the partition with the highest objective score (-codelength for MapEquation, H for CPM, Q for Modularity).
pub fn cluster_leiden(
    n_nodes: usize,
    edges: &[Edge],
    objective: ClusterObjective,
    resolution: f64,
    restarts: usize,
    seed: u64,
    threads: usize,
) -> (Vec<usize>, f64) {
    if n_nodes == 0 {
        return (Vec::new(), 0.0);
    }
    let base = LevelGraph::from_edges(n_nodes, edges);
    if base.m2 <= 0.0 {
        return ((0..n_nodes).collect(), 0.0);
    }

    let n_trials = restarts.max(1);
    let n_threads = threads.max(1).min(n_trials);
    let mut results: Vec<(Vec<usize>, f64)> = vec![(Vec::new(), f64::NEG_INFINITY); n_trials];

    let chunk = (n_trials + n_threads - 1) / n_threads;
    thread::scope(|sc| {
        let mut rem = results.as_mut_slice();
        let base_ref = &base;
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n_trials {
                break;
            }
            let end = (start + chunk).min(n_trials);
            let (sl, rest) = rem.split_at_mut(end - start);
            rem = rest;
            sc.spawn(move || {
                for (li, trial) in (start..end).enumerate() {
                    let tseed = seed
                        .wrapping_add((trial as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                    sl[li] = leiden_single(base_ref, objective, resolution, tseed);
                }
            });
        }
    });

    let mut best_idx = 0usize;
    for i in 1..n_trials {
        if results[i].1 > results[best_idx].1 + 1e-12 {
            best_idx = i;
        }
    }
    results.swap_remove(best_idx)
}

/// Counts unique markers and duplicated markers inside a set of contig indices.
fn count_marker_dups(
    members: &[usize],
    contig_names: &[String],
    markers: &HashMap<String, Vec<String>>,
) -> (usize, usize, Vec<(String, Vec<usize>)>) {
    let mut by_mk: HashMap<&str, Vec<usize>> = HashMap::new();
    for &ci in members {
        if let Some(ms) = markers.get(&contig_names[ci]) {
            for m in ms {
                by_mk.entry(m.as_str()).or_default().push(ci);
            }
        }
    }
    let n_unique = by_mk.len();
    let mut n_dup = 0usize;
    let mut dup_list: Vec<(String, Vec<usize>)> = Vec::new();
    for (mk, ctgs) in by_mk {
        if ctgs.len() > 1 {
            n_dup += 1;
            dup_list.push((mk.to_string(), ctgs));
        }
    }
    dup_list.sort_unstable_by(|a, b| b.1.len().cmp(&a.1.len()).then_with(|| a.0.cmp(&b.0)));
    (n_unique, n_dup, dup_list)
}

/// Evaluates a proposed partition `assign` of `members` into `k` sub-clusters:
/// returns (valid_subs, total_remaining_dups, quality_score, max_child_unique_markers, children_with_10_markers).
/// `quality_score` sums (unique_markers - 5 * dup_markers) across valid children minus a small
/// split penalty per extra cluster so complete-genome splits beat over-fragmentation.
fn eval_sub_partition(
    members: &[usize],
    assign: &[usize],
    k: usize,
    lengths: &[usize],
    contig_names: &[String],
    markers: &HashMap<String, Vec<String>>,
    min_bin_bp: usize,
) -> (usize, usize, f64, usize, usize) {
    let mut sub_bp = vec![0usize; k];
    let mut sub_seen: Vec<HashMap<&str, usize>> = (0..k).map(|_| HashMap::new()).collect();
    for (li, &ci) in members.iter().enumerate() {
        let c = assign[li];
        sub_bp[c] += lengths[ci];
        if let Some(ms) = markers.get(&contig_names[ci]) {
            for m in ms {
                *sub_seen[c].entry(m.as_str()).or_insert(0) += 1;
            }
        }
    }
    let mut valid_subs = 0usize;
    let mut dup_total = 0usize;
    let mut max_uniq = 0usize;
    let mut rich_children = 0usize;
    let mut quality_sum = 0.0f64;
    for c in 0..k {
        let u = sub_seen[c].len();
        let d = sub_seen[c].values().filter(|&&cnt| cnt > 1).count();
        dup_total += d;
        if sub_bp[c] >= min_bin_bp {
            valid_subs += 1;
            quality_sum += (u as f64) - 5.0 * (d as f64);
        }
        if u > max_uniq {
            max_uniq = u;
        }
        if u >= 10 && sub_bp[c] >= min_bin_bp / 2 {
            rich_children += 1;
        }
    }
    // Penalize excess fragmentation so k=2 complete genomes strictly beats k=4 half-genomes.
    let quality = quality_sum - 8.0 * (valid_subs.saturating_sub(1) as f64);
    (valid_subs, dup_total, quality, max_uniq, rich_children)
}

/// Recursive SCG marker-aware reclustering: iteratively splits chimeric bins with duplicated
/// single-copy markers by comparing elevated-resolution induced-subgraph Leiden against
/// marker-seeded balanced-feature length-weighted k-means, keeping only splits that genuinely
/// reduce duplicate SCGs without shattering pure genomes.
pub fn recluster_with_markers(
    labels: &mut [usize],
    lengths: &[usize],
    contig_names: &[String],
    markers: &HashMap<String, Vec<String>>,
    ds: &FeatureDataset,
    emb: &[f32],
    edges: &[Edge],
    objective: ClusterObjective,
    resolution: f64,
    min_bin_bp: usize,
    seed: u64,
) -> usize {
    if labels.is_empty() || markers.is_empty() {
        return 0;
    }

    // Build adjacency list over global edges once for fast induced-subgraph extraction.
    let n = labels.len();
    let mut adj: Vec<Vec<(usize, f32)>> = vec![Vec::new(); n];
    for e in edges {
        adj[e.u].push((e.v, e.w));
        adj[e.v].push((e.u, e.w));
    }

    // Build marker-conflict lookup on contigs to suppress cross-copy bridges in subgraphs.
    let mut by_mk_global: HashMap<&str, Vec<usize>> = HashMap::new();
    for (ci, name) in contig_names.iter().enumerate() {
        if let Some(ms) = markers.get(name) {
            for m in ms {
                by_mk_global.entry(m.as_str()).or_default().push(ci);
            }
        }
    }

    let mut max_lbl = labels.iter().copied().max().unwrap_or(0);
    let mut rng = Rng::from_seed(seed ^ 0x5555_AAAA_1111_2222);
    let mut total_splits = 0usize;

    // Up to 4 recursive rounds so multi-genome mega-bins peel cleanly to single-copy genomes.
    for round in 0..4 {
        let mut bins: Vec<Vec<usize>> = vec![Vec::new(); max_lbl + 1];
        let mut bin_bp: Vec<usize> = vec![0; max_lbl + 1];
        for (i, &c) in labels.iter().enumerate() {
            bins[c].push(i);
            bin_bp[c] += lengths[i];
        }

        let mut splits_in_round = 0usize;

        for b in 0..bins.len() {
            if bin_bp[b] < min_bin_bp || bins[b].len() < 6 {
                continue;
            }
            let members = &bins[b];
            let (n_unique, n_dup, dup_list) = count_marker_dups(members, contig_names, markers);
            if n_unique < 10 {
                continue;
            }
            let dup_rate = (n_dup as f64) / (n_unique as f64);
            if n_dup < 3 || (dup_rate < 0.10 && n_dup < 6) {
                continue;
            }

            // Estimate multiplicity target k from 90th-percentile marker copy count.
            let mut copy_counts: Vec<usize> = Vec::with_capacity(n_unique);
            for (_, v) in &dup_list {
                copy_counts.push(v.len());
            }
            while copy_counts.len() < n_unique {
                copy_counts.push(1);
            }
            copy_counts.sort_unstable();
            let p90 = copy_counts[(copy_counts.len() * 90) / 100];
            let k = p90.clamp(2, 6).min(members.len() / 3);
            if k < 2 {
                continue;
            }

            let m_len = members.len();
            let mut member_pos: HashMap<usize, usize> = HashMap::with_capacity(m_len);
            for (li, &ci) in members.iter().enumerate() {
                member_pos.insert(ci, li);
            }

            // Build local marker-conflict set inside this bin.
            let mut local_conflicts: HashSet<(usize, usize)> = HashSet::new();
            for (_, ctgs) in &dup_list {
                for a in 0..ctgs.len() {
                    for c in (a + 1)..ctgs.len() {
                        let u = ctgs[a];
                        let v = ctgs[c];
                        if u != v {
                            let key = if u < v { (u, v) } else { (v, u) };
                            local_conflicts.insert(key);
                        }
                    }
                }
            }

            // Candidate 1: Elevated-resolution Leiden on the induced subgraph (pruning marker conflicts).
            let mut sub_edges: Vec<Edge> = Vec::new();
            for (li, &ci) in members.iter().enumerate() {
                for &(nb, w) in &adj[ci] {
                    if nb <= ci {
                        continue;
                    }
                    if let Some(&lj) = member_pos.get(&nb) {
                        let key = (ci, nb);
                        if !local_conflicts.contains(&key) {
                            sub_edges.push(Edge { u: li, v: lj, w });
                        }
                    }
                }
            }

            let parent_quality = (n_unique as f64) - 5.0 * (n_dup as f64);
            let mut best_assign: Option<(Vec<usize>, usize, f64)> = None; // (assign, n_clusters, quality)

            let mut try_candidate = |cand_assign: Vec<usize>, cand_k: usize| {
                if cand_k < 2 {
                    return;
                }
                let (valid_subs, sub_dups, quality, max_uniq, rich_children) = eval_sub_partition(
                    members,
                    &cand_assign,
                    cand_k,
                    lengths,
                    contig_names,
                    markers,
                    min_bin_bp,
                );
                let min_drop = (n_dup / 4).max(2);
                let ok_drop = sub_dups == 0 || (sub_dups + min_drop <= n_dup);
                let ok_cohesion =
                    rich_children >= 2 || (valid_subs >= 1 && max_uniq * 2 >= n_unique);
                let ok_quality = quality > parent_quality + 4.0;
                if valid_subs >= 1 && ok_drop && ok_cohesion && ok_quality {
                    let take = match &best_assign {
                        None => true,
                        Some((_, prev_k, prev_q)) => {
                            quality > *prev_q + 1e-6
                                || ((quality - *prev_q).abs() <= 1e-6 && cand_k < *prev_k)
                        }
                    };
                    if take {
                        best_assign = Some((cand_assign, cand_k, quality));
                    }
                }
            };

            // Candidate 0: Isolate any near-complete single-contig chromosome (>= 800 kb carrying
            // >= 25 distinct SCGs on its own) when the remaining contigs still duplicate its SCGs.
            let mut single_ctg_anchors: Vec<usize> = Vec::new();
            for (li, &ci) in members.iter().enumerate() {
                if lengths[ci] >= 800_000 {
                    if let Some(ms) = markers.get(&contig_names[ci]) {
                        if ms.len() >= 25 {
                            single_ctg_anchors.push(li);
                        }
                    }
                }
            }
            if !single_ctg_anchors.is_empty() && single_ctg_anchors.len() < m_len {
                let mut cand = vec![0usize; m_len];
                for (idx, &li) in single_ctg_anchors.iter().enumerate() {
                    cand[li] = idx + 1;
                }
                let n_c = compact_labels(&mut cand);
                try_candidate(cand, n_c);
            }

            if !sub_edges.is_empty() {
                let sub_obj = match objective {
                    ClusterObjective::Modularity => ClusterObjective::MapEquation,
                    other => other,
                };
                for &mult in &[2.0f64, 4.0f64] {
                    let sub_res = match sub_obj {
                        ClusterObjective::MapEquation => (resolution * mult).max(1.5),
                        ClusterObjective::Cpm => (resolution * mult).max(0.02),
                        ClusterObjective::Modularity => resolution * mult,
                    };
                    let (mut sub_lbl, _) = cluster_leiden(
                        m_len,
                        &sub_edges,
                        sub_obj,
                        sub_res,
                        2,
                        seed ^ ((round as u64 + 1) * 131 + b as u64),
                        1,
                    );
                    let n_sub = compact_labels(&mut sub_lbl);
                    if n_sub >= 2 && n_sub <= (k * 3).max(8) {
                        try_candidate(sub_lbl, n_sub);
                    }
                }
            }

            // Candidate 2: Marker-seeded length-weighted k-means on balanced [emb, tnf, depth] features.
            let depth_dim = ds.feat_dim - TNF_DIM;
            let dim = EMB_DIM + TNF_DIM + depth_dim;
            let mut feats = vec![0.0f32; m_len * dim];
            for (li, &ci) in members.iter().enumerate() {
                let dst = &mut feats[li * dim..(li + 1) * dim];
                dst[..EMB_DIM].copy_from_slice(&emb[ci * EMB_DIM..(ci + 1) * EMB_DIM]);
                let t_src = &ds.tnf_norm[ci * TNF_DIM..(ci + 1) * TNF_DIM];
                for d in 0..TNF_DIM {
                    dst[EMB_DIM + d] = 0.50 * t_src[d];
                }
                if depth_dim > 0 {
                    let d_src = &ds.x[ci * ds.feat_dim + TNF_DIM..(ci + 1) * ds.feat_dim];
                    for d in 0..depth_dim {
                        dst[EMB_DIM + TNF_DIM + d] = 1.25 * d_src[d];
                    }
                }
            }

            let mut seed_indices: Vec<usize> = Vec::new();
            if let Some((_, ctgs)) = dup_list.iter().find(|(_, v)| v.len() >= k).or(dup_list.first()) {
                let mut sorted_ctgs = ctgs.clone();
                sorted_ctgs.sort_unstable_by(|&a, &b| {
                    lengths[b].cmp(&lengths[a]).then_with(|| a.cmp(&b))
                });
                for &ci in sorted_ctgs.iter().take(k) {
                    if let Some(&li) = member_pos.get(&ci) {
                        if !seed_indices.contains(&li) {
                            seed_indices.push(li);
                        }
                    }
                }
            }
            if seed_indices.is_empty() {
                let longest = (0..m_len)
                    .max_by_key(|&li| lengths[members[li]])
                    .unwrap_or(0);
                seed_indices.push(longest);
            }
            while seed_indices.len() < k {
                let mut best_li = 0usize;
                let mut best_d = -1.0f32;
                for li in 0..m_len {
                    if seed_indices.contains(&li) {
                        continue;
                    }
                    let mut min_d = f32::INFINITY;
                    for &si in &seed_indices {
                        let d = sq_dist(
                            &feats[li * dim..(li + 1) * dim],
                            &feats[si * dim..(si + 1) * dim],
                        );
                        if d < min_d {
                            min_d = d;
                        }
                    }
                    let score = min_d * (lengths[members[li]] as f32).sqrt();
                    if score > best_d {
                        best_d = score;
                        best_li = li;
                    }
                }
                seed_indices.push(best_li);
            }

            let mut centroids = vec![0.0f32; k * dim];
            for (c, &si) in seed_indices.iter().enumerate() {
                centroids[c * dim..(c + 1) * dim]
                    .copy_from_slice(&feats[si * dim..(si + 1) * dim]);
            }

            let mut assign = vec![0usize; m_len];
            for _iter in 0..25 {
                let mut changed = false;
                for li in 0..m_len {
                    let f = &feats[li * dim..(li + 1) * dim];
                    let mut best_c = 0usize;
                    let mut best_d = f32::INFINITY;
                    for c in 0..k {
                        let d = sq_dist(f, &centroids[c * dim..(c + 1) * dim]);
                        if d < best_d {
                            best_d = d;
                            best_c = c;
                        }
                    }
                    if assign[li] != best_c {
                        assign[li] = best_c;
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
                centroids.fill(0.0);
                let mut w_sum = vec![0.0f64; k];
                for li in 0..m_len {
                    let c = assign[li];
                    let w = lengths[members[li]] as f64;
                    w_sum[c] += w;
                    let f = &feats[li * dim..(li + 1) * dim];
                    let dst = &mut centroids[c * dim..(c + 1) * dim];
                    for d in 0..dim {
                        dst[d] += (w as f32) * f[d];
                    }
                }
                for c in 0..k {
                    if w_sum[c] > 0.0 {
                        let inv = (1.0 / w_sum[c]) as f32;
                        for d in 0..dim {
                            centroids[c * dim + d] *= inv;
                        }
                    } else {
                        let pick = rng.next_usize(m_len);
                        centroids[c * dim..(c + 1) * dim]
                            .copy_from_slice(&feats[pick * dim..(pick + 1) * dim]);
                    }
                }
            }
            let n_km = compact_labels(&mut assign);
            try_candidate(assign, n_km);

            if let Some((final_assign, final_k, _)) = best_assign {
                let mut new_ids = vec![b; final_k];
                for c in 1..final_k {
                    max_lbl += 1;
                    new_ids[c] = max_lbl;
                }
                for (li, &ci) in members.iter().enumerate() {
                    labels[ci] = new_ids[final_assign[li]];
                }
                splits_in_round += 1;
                total_splits += 1;
            }
        }

        if splits_in_round == 0 {
            break;
        }
    }

    total_splits
}

#[inline]
fn sq_dist(a: &[f32], b: &[f32]) -> f32 {
    let mut s = 0.0f32;
    for (&x, &y) in a.iter().zip(b.iter()) {
        let d = x - y;
        s += d * d;
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leiden_recovers_two_cliques_all_objectives() {
        let mut edges = Vec::new();
        for i in 0..6 {
            for j in (i + 1)..6 {
                edges.push(Edge { u: i, v: j, w: 1.0 });
                edges.push(Edge { u: i + 6, v: j + 6, w: 1.0 });
            }
        }
        edges.push(Edge { u: 0, v: 6, w: 0.05 });

        for &(obj, res) in &[
            (ClusterObjective::MapEquation, 1.0),
            (ClusterObjective::Cpm, 0.2),
            (ClusterObjective::Modularity, 1.0),
        ] {
            let (comm, _score) = cluster_leiden(12, &edges, obj, res, 4, 42, 2);
            for i in 1..6 {
                assert_eq!(comm[i], comm[0], "obj={:?} split clique A", obj);
                assert_eq!(comm[i + 6], comm[6], "obj={:?} split clique B", obj);
            }
            assert_ne!(comm[0], comm[6], "obj={:?} merged cliques", obj);
        }
    }

    #[test]
    fn resolution_limit_ring_of_cliques() {
        // Classic Fortunato-Barthelemy resolution-limit benchmark: a ring of 30 cliques of size 5
        // connected by single weak bridges. Modularity (gamma=1.0) merges adjacent cliques, whereas
        // MapEquation and CPM resolve all 30 cliques cleanly.
        let n_cliques = 30usize;
        let clique_sz = 5usize;
        let n = n_cliques * clique_sz;
        let mut edges = Vec::new();
        for c in 0..n_cliques {
            let base = c * clique_sz;
            for i in 0..clique_sz {
                for j in (i + 1)..clique_sz {
                    edges.push(Edge { u: base + i, v: base + j, w: 1.0 });
                }
            }
            let next_base = ((c + 1) % n_cliques) * clique_sz;
            edges.push(Edge { u: base, v: next_base, w: 0.5 });
        }

        let (comm_map, _) = cluster_leiden(n, &edges, ClusterObjective::MapEquation, 1.0, 4, 42, 2);
        let n_map = comm_map.iter().copied().max().unwrap() + 1;
        assert_eq!(n_map, n_cliques, "MapEquation must resolve all {} cliques, got {}", n_cliques, n_map);

        let (comm_cpm, _) = cluster_leiden(n, &edges, ClusterObjective::Cpm, 0.25, 4, 42, 2);
        let n_cpm = comm_cpm.iter().copied().max().unwrap() + 1;
        assert_eq!(n_cpm, n_cliques, "CPM must resolve all {} cliques, got {}", n_cliques, n_cpm);
    }

    #[test]
    fn map_equation_score_matches_incremental_moves() {
        // Verify that coarsening preserves the exact Map Equation score.
        let edges = vec![
            Edge { u: 0, v: 1, w: 1.0 },
            Edge { u: 1, v: 2, w: 1.0 },
            Edge { u: 0, v: 2, w: 0.8 },
            Edge { u: 2, v: 3, w: 0.2 },
            Edge { u: 3, v: 4, w: 1.0 },
            Edge { u: 4, v: 5, w: 1.0 },
            Edge { u: 3, v: 5, w: 0.9 },
        ];
        let g = LevelGraph::from_edges(6, &edges);
        let comm = vec![0, 0, 0, 1, 1, 1];
        let s_orig = g.score(&comm, ClusterObjective::MapEquation, 1.0);
        let cg = g.coarsen(&comm, 2);
        let s_coarse = cg.score(&[0, 1], ClusterObjective::MapEquation, 1.0);
        // Note: edge weights are f32, so check within f32 precision.
        assert!((cg.m2 - g.m2).abs() < 1e-6);
        assert!((cg.ext_deg[0] - 0.2).abs() < 1e-6);
        assert!((cg.ext_deg[1] - 0.2).abs() < 1e-6);
        assert!(
            (s_orig - s_coarse).abs() < 1e-6,
            "Coarsened Map Equation score must match base graph: s_orig={}, s_coarse={}",
            s_orig,
            s_coarse
        );

        // Also verify coarsened scoring under a non-trivial merge and an intermediate coarsening.
        let s_merged_orig = g.score(&[0, 0, 0, 0, 0, 0], ClusterObjective::MapEquation, 1.0);
        let s_merged_coarse = cg.score(&[0, 0], ClusterObjective::MapEquation, 1.0);
        assert!(
            (s_merged_orig - s_merged_coarse).abs() < 1e-6,
            "Merged coarsened score mismatch: orig={}, coarse={}",
            s_merged_orig,
            s_merged_coarse
        );

        let sub = vec![0, 0, 1, 2, 3, 3];
        let cg_sub = g.coarsen(&sub, 4);
        let s_sub = cg_sub.score(&[0, 0, 1, 1], ClusterObjective::MapEquation, 1.0);
        assert!(
            (s_orig - s_sub).abs() < 1e-6,
            "Intermediate coarsened score mismatch: orig={}, sub={}",
            s_orig,
            s_sub
        );
    }
}
