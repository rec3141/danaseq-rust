//! Multi-level Leiden community detection supporting both Constant Potts Model (CPM)
//! and Reichardt-Bornholdt (RB) modularity objectives with deterministic tie-breaking.

use crate::graph::{CsrGraph, Edge};
use crate::rng::Rng;
use std::collections::{HashMap, VecDeque};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LeidenMode {
    Cpm,
    RbConfiguration,
}

/// Runs multi-level Leiden community detection on `graph` with `resolution` and `mode`.
/// Returns a contiguous community label `0..n_comms` for each node.
pub fn run_leiden(
    graph: &CsrGraph,
    resolution: f64,
    mode: LeidenMode,
    seed: u64,
) -> Vec<usize> {
    let n0 = graph.n;
    if n0 == 0 {
        return Vec::new();
    }
    if graph.total_weight <= 0.0 {
        return (0..n0).collect();
    }

    let gamma_eff = match mode {
        LeidenMode::RbConfiguration => resolution / graph.total_weight,
        LeidenMode::Cpm => resolution,
    };

    let mut cur_graph = graph.clone();
    let mut cur_nu: Vec<f64> = match mode {
        LeidenMode::RbConfiguration => graph.degrees.clone(),
        LeidenMode::Cpm => vec![1.0; n0],
    };

    let mut base_to_cur: Vec<usize> = (0..n0).collect();
    let mut cur_comm: Vec<usize> = (0..n0).collect();

    for level in 0..12 {
        let nc = cur_graph.n;
        let mut rng = Rng::from_seed(seed ^ ((level as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));

        let moved = fast_local_move(&cur_graph, &cur_nu, gamma_eff, &mut cur_comm, &mut rng);
        relabel_contiguous(&mut cur_comm);

        if !moved {
            break;
        }

        let (ref_comm, n_ref) =
            refine_partition(&cur_graph, &cur_nu, gamma_eff, &cur_comm, &mut rng);

        if n_ref >= nc || n_ref <= 1 {
            break;
        }

        for b in &mut base_to_cur {
            *b = ref_comm[*b];
        }

        let (next_graph, next_nu, next_comm) =
            aggregate_graph(&cur_graph, &cur_nu, &ref_comm, &cur_comm, n_ref);

        cur_graph = next_graph;
        cur_nu = next_nu;
        cur_comm = next_comm;
        relabel_contiguous(&mut cur_comm);
    }

    let mut final_comm = vec![0usize; n0];
    for i in 0..n0 {
        final_comm[i] = cur_comm[base_to_cur[i]];
    }
    relabel_contiguous(&mut final_comm);
    final_comm
}

fn relabel_contiguous(comm: &mut [usize]) -> usize {
    let mut map: HashMap<usize, usize> = HashMap::new();
    let mut next_id = 0usize;
    for c in comm.iter_mut() {
        let id = *map.entry(*c).or_insert_with(|| {
            let v = next_id;
            next_id += 1;
            v
        });
        *c = id;
    }
    next_id
}

/// Queue-based fast local moving maximizing the Potts/RB objective.
fn fast_local_move(
    g: &CsrGraph,
    nu: &[f64],
    gamma: f64,
    comm: &mut [usize],
    rng: &mut Rng,
) -> bool {
    let n = g.n;
    let max_c = comm.iter().copied().max().unwrap_or(0) + 1;
    let mut comm_nu = vec![0.0f64; max_c.max(n)];
    let mut comm_size = vec![0usize; max_c.max(n)];
    for i in 0..n {
        let c = comm[i];
        comm_nu[c] += nu[i];
        comm_size[c] += 1;
    }
    let mut empty_comms: Vec<usize> = (0..comm_size.len())
        .filter(|&c| comm_size[c] == 0)
        .collect();

    let mut order: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut order);

    let mut queue: VecDeque<usize> = VecDeque::with_capacity(n);
    let mut in_queue = vec![true; n];
    for &u in &order {
        queue.push_back(u);
    }

    let mut neigh_w = vec![0.0f64; comm_nu.len()];
    let mut touched: Vec<usize> = Vec::with_capacity(64);
    let mut any_moved = false;
    let max_pops = n.saturating_mul(25).max(10_000);
    let mut pops = 0usize;

    while let Some(u) = queue.pop_front() {
        in_queue[u] = false;
        pops += 1;
        if pops > max_pops {
            break;
        }

        let start = g.offsets[u];
        let end = g.offsets[u + 1];
        if start == end {
            continue;
        }

        let old_c = comm[u];
        let nu_u = nu[u];

        touched.clear();
        for idx in start..end {
            let v = g.nbrs[idx];
            let cv = comm[v];
            if neigh_w[cv] == 0.0 {
                touched.push(cv);
            }
            neigh_w[cv] += g.weights[idx] as f64;
        }

        let w_old = neigh_w[old_c];
        let nu_old_without = comm_nu[old_c] - nu_u;

        let mut best_c = old_c;
        let mut best_gain = 0.0f64;

        for &cand_c in &touched {
            if cand_c == old_c {
                continue;
            }
            let gain = (neigh_w[cand_c] - w_old) - gamma * nu_u * (comm_nu[cand_c] - nu_old_without);
            if gain > best_gain + 1e-12 || ((gain - best_gain).abs() <= 1e-12 && gain > 1e-12 && cand_c < best_c) {
                best_gain = gain;
                best_c = cand_c;
            }
        }

        // Consider moving to a singleton community if currently in a multi-node community.
        let mut used_empty = false;
        if comm_size[old_c] > 1 {
            let gain_empty = -w_old + gamma * nu_u * nu_old_without;
            if gain_empty > best_gain + 1e-12 {
                if let Some(&empty_c) = empty_comms.last() {
                    best_c = empty_c;
                    used_empty = true;
                }
            }
        }

        for &c in &touched {
            neigh_w[c] = 0.0;
        }

        if best_c != old_c {
            if used_empty {
                empty_comms.pop();
            }
            comm[u] = best_c;
            comm_nu[old_c] -= nu_u;
            comm_size[old_c] -= 1;
            if comm_size[old_c] == 0 {
                empty_comms.push(old_c);
            }
            comm_nu[best_c] += nu_u;
            comm_size[best_c] += 1;
            any_moved = true;

            for idx in start..end {
                let v = g.nbrs[idx];
                if comm[v] != best_c && !in_queue[v] {
                    in_queue[v] = true;
                    queue.push_back(v);
                }
            }
        }
    }

    any_moved
}

/// Leiden refinement phase: splits each coarse community into well-connected refined sub-communities.
fn refine_partition(
    g: &CsrGraph,
    nu: &[f64],
    gamma: f64,
    coarse_comm: &[usize],
    rng: &mut Rng,
) -> (Vec<usize>, usize) {
    let n = g.n;
    let n_coarse = coarse_comm.iter().copied().max().map_or(0, |m| m + 1);
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n_coarse];
    for i in 0..n {
        members[coarse_comm[i]].push(i);
    }

    let mut ref_comm = vec![usize::MAX; n];
    let mut next_ref = 0usize;

    let mut sub_nu: Vec<f64> = Vec::new();
    let mut sub_ext: Vec<f64> = Vec::new();
    let mut neigh_w: Vec<f64> = Vec::new();
    let mut touched: Vec<usize> = Vec::new();

    for c_nodes in &mut members {
        if c_nodes.is_empty() {
            continue;
        }
        if c_nodes.len() == 1 {
            ref_comm[c_nodes[0]] = next_ref;
            next_ref += 1;
            continue;
        }

        let mut total_nu = 0.0f64;
        for &u in c_nodes.iter() {
            total_nu += nu[u];
        }

        // Start each node in its own refined singleton within the coarse community.
        let base_ref = next_ref;
        let local_k = c_nodes.len();
        sub_nu.clear();
        sub_nu.resize(local_k, 0.0);
        sub_ext.clear();
        sub_ext.resize(local_k, 0.0);
        if neigh_w.len() < local_k {
            neigh_w.resize(local_k, 0.0);
        }

        let mut singleton_flag = vec![true; local_k];
        let mut node_in_c_deg = vec![0.0f64; local_k];

        for (li, &u) in c_nodes.iter().enumerate() {
            ref_comm[u] = base_ref + li;
            sub_nu[li] = nu[u];
            let cc = coarse_comm[u];
            let mut in_w = 0.0f64;
            for idx in g.offsets[u]..g.offsets[u + 1] {
                if coarse_comm[g.nbrs[idx]] == cc {
                    in_w += g.weights[idx] as f64;
                }
            }
            node_in_c_deg[li] = in_w;
            sub_ext[li] = in_w;
        }

        let mut order: Vec<usize> = (0..local_k).collect();
        rng.shuffle(&mut order);

        for &li in &order {
            let u = c_nodes[li];
            let cur_sub = ref_comm[u] - base_ref;
            if !singleton_flag[cur_sub] {
                continue;
            }
            let nu_u = nu[u];
            // Only merge well-connected nodes within the coarse community.
            if node_in_c_deg[li] < gamma * nu_u * (total_nu - nu_u) - 1e-12 {
                continue;
            }

            let cc = coarse_comm[u];
            touched.clear();
            for idx in g.offsets[u]..g.offsets[u + 1] {
                let v = g.nbrs[idx];
                if coarse_comm[v] != cc {
                    continue;
                }
                let sv = ref_comm[v] - base_ref;
                if sv == cur_sub {
                    continue;
                }
                if neigh_w[sv] == 0.0 {
                    touched.push(sv);
                }
                neigh_w[sv] += g.weights[idx] as f64;
            }

            let mut best_sub = cur_sub;
            let mut best_gain = 0.0f64;
            for &cand in &touched {
                // Target sub-community must also be well-connected to the rest of the coarse community.
                if sub_ext[cand] < gamma * sub_nu[cand] * (total_nu - sub_nu[cand]) - 1e-12 {
                    continue;
                }
                let gain = neigh_w[cand] - gamma * nu_u * sub_nu[cand];
                if gain > best_gain + 1e-12
                    || ((gain - best_gain).abs() <= 1e-12 && gain > 1e-12 && cand < best_sub)
                {
                    best_gain = gain;
                    best_sub = cand;
                }
            }

            let w_to_best = if best_sub != cur_sub {
                neigh_w[best_sub]
            } else {
                0.0
            };
            for &cand in &touched {
                neigh_w[cand] = 0.0;
            }

            if best_sub != cur_sub {
                ref_comm[u] = base_ref + best_sub;
                sub_nu[cur_sub] = 0.0;
                sub_ext[cur_sub] = 0.0;
                singleton_flag[cur_sub] = false;
                sub_nu[best_sub] += nu_u;
                sub_ext[best_sub] += node_in_c_deg[li] - 2.0 * w_to_best;
                singleton_flag[best_sub] = false;
            }
        }

        next_ref += local_k;
    }

    let n_ref = relabel_contiguous(&mut ref_comm);
    (ref_comm, n_ref)
}

/// Aggregates refined communities into supernodes while preserving coarse community assignment.
fn aggregate_graph(
    g: &CsrGraph,
    nu: &[f64],
    ref_comm: &[usize],
    coarse_comm: &[usize],
    n_ref: usize,
) -> (CsrGraph, Vec<f64>, Vec<usize>) {
    let mut next_nu = vec![0.0f64; n_ref];
    let mut next_comm = vec![0usize; n_ref];
    for u in 0..g.n {
        let ru = ref_comm[u];
        next_nu[ru] += nu[u];
        next_comm[ru] = coarse_comm[u];
    }

    let mut edge_acc: HashMap<(usize, usize), f64> = HashMap::new();
    for u in 0..g.n {
        let ru = ref_comm[u];
        for idx in g.offsets[u]..g.offsets[u + 1] {
            let v = g.nbrs[idx];
            if v <= u {
                continue;
            }
            let rv = ref_comm[v];
            if ru == rv {
                continue;
            }
            let key = if ru < rv { (ru, rv) } else { (rv, ru) };
            *edge_acc.entry(key).or_insert(0.0) += g.weights[idx] as f64;
        }
    }

    let mut edges: Vec<Edge> = Vec::with_capacity(edge_acc.len());
    for ((u, v), w) in edge_acc {
        if w > 1e-8 {
            edges.push(Edge { u, v, w: w as f32 });
        }
    }
    edges.sort_unstable_by(|a, b| a.u.cmp(&b.u).then_with(|| a.v.cmp(&b.v)));
    (CsrGraph::from_edges(n_ref, &edges), next_nu, next_comm)
}
