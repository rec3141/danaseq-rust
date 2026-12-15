use crate::encoder::EMB_DIM;
use crate::graph::{dot64, CsrGraph, Edge};
use crate::markers::{BinMarkerStats, MarkerIndex};
use crate::rng::Rng;
use std::collections::{HashMap, VecDeque};
use std::thread;

/// Leiden objective mode:
/// - `RbConfiguration`: degree-weighted CPM (`nu_i = deg(i)`, `gamma_eff = resolution / (2m)`).
/// - `Cpm`: unweighted Constant Potts Model (`nu_i = 1.0`, `gamma_eff = resolution`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(dead_code)]
pub enum LeidenMode {
    RbConfiguration,
    Cpm,
}

/// Summary of the resolution grid sweep and refinement stage.
pub struct ClusterResult {
    /// Final per-contig bin assignment (`Some(0..n_bins)` or `None` if unbinned / below `min_bin_bp`).
    pub assignments: Vec<Option<usize>>,
    pub n_bins: usize,
    pub selected_resolution: f64,
    pub n_splits: usize,
    pub resolution_scores: Vec<(f64, usize, f64)>,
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

    // Maps each original base node `0..n0` to its current supernode index.
    let mut base_to_cur: Vec<usize> = (0..n0).collect();
    let mut cur_comm: Vec<usize> = (0..n0).collect();

    for level in 0..12 {
        let nc = cur_graph.n;
        let mut rng = Rng::from_seed(seed ^ ((level as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));

        // Phase 1: Fast queue-based local moving.
        let moved = fast_local_move(&cur_graph, &cur_nu, gamma_eff, &mut cur_comm, &mut rng);
        relabel_contiguous(&mut cur_comm);

        if level > 0 && !moved {
            break;
        }
        if level == 0 && !moved {
            break;
        }

        // Phase 2: Leiden refinement within each coarse community.
        let (ref_comm, n_ref) =
            refine_partition(&cur_graph, &cur_nu, gamma_eff, &cur_comm, &mut rng);

        if n_ref >= nc || n_ref <= 1 {
            break;
        }

        // Compose base node mapping onto refined supernodes.
        for b in &mut base_to_cur {
            *b = ref_comm[*b];
        }

        // Phase 3: Aggregate refined communities into supernodes, preserving coarse membership.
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

fn relabel_contiguous(labels: &mut [usize]) -> usize {
    let mut map: HashMap<usize, usize> = HashMap::new();
    let mut next_id = 0usize;
    for l in labels.iter_mut() {
        let id = *map.entry(*l).or_insert_with(|| {
            let v = next_id;
            next_id += 1;
            v
        });
        *l = id;
    }
    next_id
}

/// Phase 1 of Leiden: fast queue-based local moving maximizing `H = sum_c (e_c - gamma_eff * W_c^2 / 2)`.
fn fast_local_move(
    graph: &CsrGraph,
    nu: &[f64],
    gamma_eff: f64,
    comm: &mut [usize],
    rng: &mut Rng,
) -> bool {
    let n = graph.n;
    if n <= 1 {
        return false;
    }
    let max_c = comm.iter().copied().max().unwrap_or(0) + 1;
    let mut comm_w = vec![0.0f64; max_c.max(n)];
    let mut comm_size = vec![0usize; max_c.max(n)];
    for i in 0..n {
        let c = comm[i];
        comm_w[c] += nu[i];
        comm_size[c] += 1;
    }

    let mut empty_comms: Vec<usize> = (0..comm_size.len())
        .filter(|&c| comm_size[c] == 0)
        .collect();

    let mut order: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut order);
    let mut queue: VecDeque<usize> = VecDeque::with_capacity(n);
    let mut in_queue = vec![false; n];
    for &u in &order {
        queue.push_back(u);
        in_queue[u] = true;
    }

    let mut touched_comms: Vec<usize> = Vec::with_capacity(64);
    let mut nbr_w = vec![0.0f64; comm_w.len()];
    let mut any_moved = false;
    let max_visits = n.saturating_mul(25).max(1024);
    let mut visits = 0usize;

    while let Some(u) = queue.pop_front() {
        in_queue[u] = false;
        visits += 1;
        if visits > max_visits {
            break;
        }

        let old_c = comm[u];
        let nu_u = nu[u];
        let start = graph.offsets[u];
        let end = graph.offsets[u + 1];
        if start == end {
            continue;
        }

        touched_comms.clear();
        for idx in start..end {
            let v = graph.nbrs[idx];
            if v == u {
                continue;
            }
            let cv = comm[v];
            if nbr_w[cv] == 0.0 {
                touched_comms.push(cv);
            }
            nbr_w[cv] += graph.weights[idx] as f64;
        }

        let k_old = nbr_w[old_c];
        let w_old_without = comm_w[old_c] - nu_u;

        let mut best_c = old_c;
        let mut best_delta = 0.0f64;

        for &cand in &touched_comms {
            if cand == old_c {
                continue;
            }
            let k_cand = nbr_w[cand];
            let delta = (k_cand - k_old) - gamma_eff * nu_u * (comm_w[cand] - w_old_without);
            if delta > best_delta + 1e-10
                || ((delta - best_delta).abs() <= 1e-10 && delta > 1e-10 && cand < best_c)
            {
                best_delta = delta;
                best_c = cand;
            }
        }

        // Consider isolating `u` into an empty community when `old_c` has other members.
        let mut use_empty = false;
        if comm_size[old_c] > 1 {
            let delta_empty = -k_old + gamma_eff * nu_u * w_old_without;
            if delta_empty > best_delta + 1e-10 {
                use_empty = true;
            }
        }

        for &cand in &touched_comms {
            nbr_w[cand] = 0.0;
        }

        if use_empty {
            let new_c = match empty_comms.pop() {
                Some(c) => c,
                None => {
                    let c = comm_w.len();
                    comm_w.push(0.0);
                    comm_size.push(0);
                    nbr_w.push(0.0);
                    c
                }
            };
            comm_w[old_c] -= nu_u;
            comm_size[old_c] -= 1;
            comm_w[new_c] = nu_u;
            comm_size[new_c] = 1;
            comm[u] = new_c;
            any_moved = true;

            for idx in start..end {
                let v = graph.nbrs[idx];
                if v != u && comm[v] != new_c && !in_queue[v] {
                    in_queue[v] = true;
                    queue.push_back(v);
                }
            }
        } else if best_c != old_c {
            comm_w[old_c] -= nu_u;
            comm_size[old_c] -= 1;
            if comm_size[old_c] == 0 {
                comm_w[old_c] = 0.0;
                empty_comms.push(old_c);
            }
            comm_w[best_c] += nu_u;
            comm_size[best_c] += 1;
            comm[u] = best_c;
            any_moved = true;

            for idx in start..end {
                let v = graph.nbrs[idx];
                if v != u && comm[v] != best_c && !in_queue[v] {
                    in_queue[v] = true;
                    queue.push_back(v);
                }
            }
        }
    }

    any_moved
}

/// Phase 2 of Leiden: refines each coarse community into well-connected sub-communities.
fn refine_partition(
    graph: &CsrGraph,
    nu: &[f64],
    gamma_eff: f64,
    coarse_comm: &[usize],
    rng: &mut Rng,
) -> (Vec<usize>, usize) {
    let n = graph.n;
    let n_coarse = coarse_comm.iter().copied().max().map(|m| m + 1).unwrap_or(0);
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n_coarse];
    let mut coarse_w = vec![0.0f64; n_coarse];

    for u in 0..n {
        let c = coarse_comm[u];
        members[c].push(u);
        coarse_w[c] += nu[u];
    }

    // Initialize singleton refined partition.
    let mut ref_comm: Vec<usize> = (0..n).collect();
    let mut ref_w: Vec<f64> = nu.to_vec();
    let mut ref_size: Vec<usize> = vec![1; n];
    // External edge weight from each refined sub-community to the rest of its coarse community.
    let mut ref_ext_in_coarse = vec![0.0f64; n];

    let mut nbr_ref_w = vec![0.0f64; n];
    let mut touched_refs: Vec<usize> = Vec::with_capacity(64);

    for c in 0..n_coarse {
        let nodes = &mut members[c];
        if nodes.len() <= 1 {
            continue;
        }
        let wc = coarse_w[c];

        // Compute initial edge weight from each singleton node to the rest of coarse community `c`.
        for &u in nodes.iter() {
            let mut ew = 0.0f64;
            for idx in graph.offsets[u]..graph.offsets[u + 1] {
                let v = graph.nbrs[idx];
                if v != u && coarse_comm[v] == c {
                    ew += graph.weights[idx] as f64;
                }
            }
            ref_ext_in_coarse[u] = ew;
        }

        rng.shuffle(nodes);

        for &u in nodes.iter() {
            let ru = ref_comm[u];
            if ref_size[ru] != 1 {
                continue;
            }
            let nu_u = nu[u];
            let deg_in_c = ref_ext_in_coarse[ru];
            // Only merge nodes that are well-connected within coarse community `c`.
            if deg_in_c + 1e-12 < gamma_eff * nu_u * (wc - nu_u) {
                continue;
            }

            touched_refs.clear();
            for idx in graph.offsets[u]..graph.offsets[u + 1] {
                let v = graph.nbrs[idx];
                if v == u || coarse_comm[v] != c {
                    continue;
                }
                let rv = ref_comm[v];
                if rv == ru {
                    continue;
                }
                if nbr_ref_w[rv] == 0.0 {
                    touched_refs.push(rv);
                }
                nbr_ref_w[rv] += graph.weights[idx] as f64;
            }

            let mut best_r = ru;
            let mut best_delta = -1e-12f64;

            for &r in &touched_refs {
                let wr = ref_w[r];
                if ref_ext_in_coarse[r] + 1e-12 < gamma_eff * wr * (wc - wr) {
                    continue;
                }
                let k_ur = nbr_ref_w[r];
                let delta = k_ur - gamma_eff * nu_u * wr;
                if delta > best_delta + 1e-12
                    || ((delta - best_delta).abs() <= 1e-12 && delta >= 0.0 && r < best_r)
                {
                    best_delta = delta;
                    best_r = r;
                }
            }

            if best_r != ru {
                let k_ur = nbr_ref_w[best_r];
                ref_comm[u] = best_r;
                ref_size[ru] = 0;
                ref_w[ru] = 0.0;
                ref_size[best_r] += 1;
                ref_w[best_r] += nu_u;
                // Update edge weight from `best_r` to `C \ best_r`.
                ref_ext_in_coarse[best_r] =
                    (ref_ext_in_coarse[best_r] + deg_in_c - 2.0 * k_ur).max(0.0);
            }

            for &r in &touched_refs {
                nbr_ref_w[r] = 0.0;
            }
        }
    }

    let n_ref = relabel_contiguous(&mut ref_comm);
    (ref_comm, n_ref)
}

/// Phase 3 of Leiden: contracts refined sub-communities into supernodes.
fn aggregate_graph(
    graph: &CsrGraph,
    nu: &[f64],
    ref_comm: &[usize],
    coarse_comm: &[usize],
    n_ref: usize,
) -> (CsrGraph, Vec<f64>, Vec<usize>) {
    let mut new_nu = vec![0.0f64; n_ref];
    let mut new_comm = vec![0usize; n_ref];
    for u in 0..graph.n {
        let r = ref_comm[u];
        new_nu[r] += nu[u];
        new_comm[r] = coarse_comm[u];
    }

    let mut edge_weights: HashMap<(usize, usize), f64> = HashMap::new();
    for u in 0..graph.n {
        let ru = ref_comm[u];
        for idx in graph.offsets[u]..graph.offsets[u + 1] {
            let v = graph.nbrs[idx];
            if v <= u {
                continue;
            }
            let rv = ref_comm[v];
            if ru == rv {
                continue;
            }
            let key = if ru < rv { (ru, rv) } else { (rv, ru) };
            *edge_weights.entry(key).or_insert(0.0) += graph.weights[idx] as f64;
        }
    }

    let mut edges: Vec<Edge> = Vec::with_capacity(edge_weights.len());
    for ((u, v), w) in edge_weights {
        if w > 0.0 {
            edges.push(Edge { u, v, w: w as f32 });
        }
    }
    edges.sort_unstable_by(|a, b| a.u.cmp(&b.u).then_with(|| a.v.cmp(&b.v)));

    (CsrGraph::from_edges(n_ref, &edges), new_nu, new_comm)
}

/// Groups nodes by community label, returning only communities whose total length >= `min_bin_bp`.
fn collect_bins(labels: &[usize], lengths: &[usize], min_bin_bp: usize) -> Vec<Vec<usize>> {
    let n_c = labels.iter().copied().max().map(|m| m + 1).unwrap_or(0);
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_c];
    let mut bp = vec![0usize; n_c];
    for (i, &c) in labels.iter().enumerate() {
        groups[c].push(i);
        bp[c] += lengths[i];
    }
    let mut out = Vec::new();
    for (c, g) in groups.into_iter().enumerate() {
        if bp[c] >= min_bin_bp && !g.is_empty() {
            out.push(g);
        }
    }
    out
}

/// Evaluates embedding cohesion (length-weighted mean cosine to centroid) for a bin.
fn bin_embedding_cohesion(members: &[usize], lengths: &[usize], emb: &[f32]) -> (usize, f64) {
    let mut bp = 0usize;
    let mut centroid = [0.0f64; EMB_DIM];
    for &i in members {
        let w = lengths[i] as f64;
        bp += lengths[i];
        let e = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
        for d in 0..EMB_DIM {
            centroid[d] += w * (e[d] as f64);
        }
    }
    let mut sq = 0.0f64;
    for &v in &centroid {
        sq += v * v;
    }
    if sq <= 1e-12 {
        return (bp, 0.0);
    }
    let inv = sq.sqrt().recip();
    let mut c32 = [0.0f32; EMB_DIM];
    for d in 0..EMB_DIM {
        c32[d] = (centroid[d] * inv) as f32;
    }

    let mut w_cos = 0.0f64;
    for &i in members {
        let e = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
        let cos = dot64(e, &c32).clamp(0.0, 1.0) as f64;
        w_cos += (lengths[i] as f64) * cos;
    }
    (bp, w_cos / (bp.max(1) as f64))
}

/// Evaluates an unsupervised embedding-cohesion + biological size score for a single bin.
fn unsupervised_bin_score(members: &[usize], lengths: &[usize], emb: &[f32]) -> f64 {
    let (bp, cohesion) = bin_embedding_cohesion(members, lengths, emb);
    if cohesion <= 0.0 {
        return 0.0;
    }
    let size_penalty = if bp <= 8_000_000 {
        1.0
    } else {
        (8_000_000.0 / (bp as f64)).powf(1.25)
    };
    let mb = (bp as f64) / 1_000_000.0;
    mb * (cohesion.powi(2) - 0.10).max(0.0) * size_penalty - 0.05
}

/// Evaluates a candidate bin list either via single-copy marker quality (when markers are present)
/// or via size-penalized graph modularity + internal cohesion (when markers are absent).
/// Returns `f64::NEG_INFINITY` for an empty bin list so empty partitions never beat non-empty ones.
fn score_bins(
    graph: &CsrGraph,
    bins: &[Vec<usize>],
    lengths: &[usize],
    emb: &[f32],
    markers: &MarkerIndex,
) -> f64 {
    if bins.is_empty() {
        return f64::NEG_INFINITY;
    }
    // Compute size-penalized graph modularity Q over kept bins (used for unsupervised
    // scoring and as a fragmentation regularizer when markers are present).
    let graph_q = if graph.total_weight > 0.0 {
        let mut node_bin = vec![usize::MAX; graph.n];
        for (bi, b) in bins.iter().enumerate() {
            for &u in b {
                if u < graph.n {
                    node_bin[u] = bi;
                }
            }
        }
        let two_m = graph.total_weight;
        let mut q_sum = 0.0f64;
        for (bi, b) in bins.iter().enumerate() {
            let mut e_in_dir = 0.0f64;
            let mut w_deg = 0.0f64;
            for &u in b {
                if u >= graph.n {
                    continue;
                }
                w_deg += graph.degrees[u];
                for idx in graph.offsets[u]..graph.offsets[u + 1] {
                    let v = graph.nbrs[idx];
                    if node_bin[v] == bi {
                        e_in_dir += graph.weights[idx] as f64;
                    }
                }
            }
            let (bp, cohesion) = bin_embedding_cohesion(b, lengths, emb);
            let q_b = (e_in_dir / two_m) - (w_deg / two_m).powi(2);
            let internal_frac = if w_deg > 1e-12 {
                (e_in_dir / w_deg).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let size_pen = if bp <= 8_000_000 {
                1.0
            } else {
                (8_000_000.0 / (bp as f64)).powf(1.5)
            };
            let coh_term = 0.15 * (w_deg / two_m) * (internal_frac - 0.5) * cohesion;
            q_sum += size_pen * (q_b + coh_term) - 0.002;
        }
        q_sum
    } else {
        0.0
    };

    if !markers.is_empty() {
        let mut scratch = vec![0u16; markers.n_unique_markers];
        let mut total = 0.0f64;
        let mut n_shards = 0usize;
        for b in bins {
            let st = markers.eval_bin(b, &mut scratch);
            total += MarkerIndex::bin_quality_score(&st);
            if st.completeness < 0.35 {
                n_shards += 1;
            }
        }
        // Regularize with graph modularity and penalize marker-poor orphan shards so
        // resolutions that split ribosomal-operon cores away from the rest of a genome lose.
        total + 4.0 * graph_q - 0.25 * (n_shards as f64)
    } else if graph.total_weight > 0.0 {
        graph_q
    } else {
        let mut total = 0.0f64;
        for b in bins {
            total += unsupervised_bin_score(b, lengths, emb);
        }
        total
    }
}

/// Runs Leiden across a resolution grid in parallel, performs targeted refinement on each
/// candidate resolution (in parallel when markers are provided), and selects the best partition.
pub fn cluster_with_resolution_selection(
    graph: &CsrGraph,
    lengths: &[usize],
    emb: &[f32],
    markers: &MarkerIndex,
    resolutions: &[f64],
    min_bin_bp: usize,
    seed: u64,
    threads: usize,
) -> ClusterResult {
    let n = graph.n;
    if n == 0 || resolutions.is_empty() {
        return ClusterResult {
            assignments: vec![None; n],
            n_bins: 0,
            selected_resolution: 1.0,
            n_splits: 0,
            resolution_scores: Vec::new(),
        };
    }

    // Parallel Leiden sweep across the resolution grid (with post-split evaluation when markers exist).
    let n_res = resolutions.len();
    let mut candidates: Vec<(Vec<Vec<usize>>, usize, f64)> =
        (0..n_res).map(|_| (Vec::new(), 0usize, 0.0f64)).collect();
    let n_threads = threads.max(1).min(n_res);
    let chunk = (n_res + n_threads - 1) / n_threads;

    thread::scope(|sc| {
        let mut rem = candidates.as_mut_slice();
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n_res {
                break;
            }
            let end = (start + chunk).min(n_res);
            let (sl, rest) = rem.split_at_mut(end - start);
            rem = rest;
            sc.spawn(move || {
                for (li, ri) in (start..end).enumerate() {
                    let gamma = resolutions[ri];
                    let rseed = seed ^ ((ri as u64 + 1).wrapping_mul(0x517c_c1b7_2722_0a95));
                    let part = run_leiden(graph, gamma, LeidenMode::RbConfiguration, rseed);
                    let init_bins = collect_bins(&part, lengths, min_bin_bp);
                    let (refined_bins, splits) = if !markers.is_empty() {
                        split_contaminated_bins_markers(
                            graph,
                            lengths,
                            markers,
                            init_bins,
                            min_bin_bp,
                            rseed,
                        )
                    } else {
                        split_megabins_unsupervised(
                            graph,
                            lengths,
                            emb,
                            init_bins,
                            min_bin_bp,
                            rseed,
                        )
                    };
                    let sc_val = score_bins(graph, &refined_bins, lengths, emb, markers);
                    sl[li] = (refined_bins, splits, sc_val);
                }
            });
        }
    });

    // Select the resolution maximizing post-refinement quality score.
    let mut resolution_scores = Vec::with_capacity(n_res);
    let mut best_idx = 0usize;
    let mut best_score = f64::NEG_INFINITY;
    for (ri, (bins_r, _, sc)) in candidates.iter().enumerate() {
        resolution_scores.push((resolutions[ri], bins_r.len(), *sc));
        if *sc > best_score + 1e-9 || (sc.is_finite() && !best_score.is_finite()) {
            best_score = *sc;
            best_idx = ri;
        }
    }

    let selected_resolution = resolutions[best_idx];
    let (mut bins, n_splits, _) = candidates.swap_remove(best_idx);

    // Conservative graph-based recruitment of unbinned contigs whose k-NN edges point
    // overwhelmingly to a single bin without introducing marker conflicts.
    recruit_unbinned_contigs(graph, lengths, emb, markers, &mut bins);

    // Sort final bins deterministically by descending total bp, then smallest member contig index.
    let mut bin_bp: Vec<(usize, usize, Vec<usize>)> = bins
        .into_iter()
        .map(|mut b| {
            b.sort_unstable();
            let bp: usize = b.iter().map(|&i| lengths[i]).sum();
            let first = b[0];
            (bp, first, b)
        })
        .collect();
    bin_bp.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    let mut assignments = vec![None; n];
    let n_bins = bin_bp.len();
    for (bin_id, (_, _, members)) in bin_bp.into_iter().enumerate() {
        for cid in members {
            assignments[cid] = Some(bin_id);
        }
    }

    ClusterResult {
        assignments,
        n_bins,
        selected_resolution,
        n_splits,
        resolution_scores,
    }
}

/// Iteratively splits bins showing single-copy marker duplication (`contam > 0.05` and `dups >= 3`)
/// using local Leiden on normal and edge-sharpened induced subgraphs.
fn split_contaminated_bins_markers(
    graph: &CsrGraph,
    lengths: &[usize],
    markers: &MarkerIndex,
    initial_bins: Vec<Vec<usize>>,
    min_bin_bp: usize,
    seed: u64,
) -> (Vec<Vec<usize>>, usize) {
    let mut scratch = vec![0u16; markers.n_unique_markers];
    let mut queue: VecDeque<(Vec<usize>, usize)> =
        initial_bins.into_iter().map(|b| (b, 0usize)).collect();
    let mut final_bins = Vec::new();
    let mut n_splits = 0usize;

    let sub_gammas_raw = [0.25f64, 0.5, 0.8, 1.2, 2.0, 3.5];
    let sub_gammas_sharp = [0.5f64, 1.0, 2.0];

    while let Some((members, depth)) = queue.pop_front() {
        let total_bp: usize = members.iter().map(|&i| lengths[i]).sum();
        let parent_stats: BinMarkerStats = markers.eval_bin(&members, &mut scratch);
        let parent_score = MarkerIndex::bin_quality_score(&parent_stats);

        let needs_split = depth < 4
            && total_bp >= 2 * min_bin_bp
            && members.len() >= 2
            && (parent_stats.contamination > 0.15 && parent_stats.cross_contig_dups >= 5);

        if !needs_split {
            final_bins.push(members);
            continue;
        }

        let mut best_children: Option<Vec<Vec<usize>>> = None;
        let mut best_score = parent_score + 0.05;

        // Candidate 0: isolate a large single-contig chromosome (>= min_bin_bp) that has
        // marker conflicts with the remaining contigs of the bin.
        for &u in &members {
            if lengths[u] < min_bin_bp || markers.contig_markers[u].len() < 3 {
                continue;
            }
            let rest_bp = total_bp - lengths[u];
            if rest_bp < min_bin_bp {
                continue;
            }
            let rest: Vec<usize> = members.iter().copied().filter(|&x| x != u).collect();
            let st_u = markers.eval_bin(&[u], &mut scratch);
            let st_r = markers.eval_bin(&rest, &mut scratch);
            let sc = MarkerIndex::bin_quality_score(&st_u) + MarkerIndex::bin_quality_score(&st_r);
            if sc > best_score {
                best_score = sc;
                best_children = Some(vec![vec![u], rest]);
            }
        }

        let sub_raw = graph.induced_subgraph(&members, false, markers);
        let sub_sharp = graph.induced_subgraph(&members, true, markers);

        let try_candidates = |sub_g: &CsrGraph,
                              gammas: &[f64],
                              seed_salt: u64,
                              best_score: &mut f64,
                              best_children: &mut Option<Vec<Vec<usize>>>,
                              scratch: &mut [u16]| {
            if sub_g.total_weight <= 0.0 {
                return;
            }
            for (gi, &g) in gammas.iter().enumerate() {
                let s = seed
                    ^ seed_salt
                    ^ ((depth as u64 + 1).wrapping_mul(0x9e37_79b9))
                    ^ ((gi as u64 + 1).wrapping_mul(0xbf58_476d));
                let labels = run_leiden(sub_g, g, LeidenMode::RbConfiguration, s);
                let n_c = labels.iter().copied().max().map(|m| m + 1).unwrap_or(0);
                if n_c <= 1 {
                    continue;
                }
                let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_c];
                let mut g_bp = vec![0usize; n_c];
                for (li, &c) in labels.iter().enumerate() {
                    let gid = members[li];
                    groups[c].push(gid);
                    g_bp[c] += lengths[gid];
                }
                let kept: Vec<Vec<usize>> = groups
                    .into_iter()
                    .enumerate()
                    .filter(|(c, g)| g_bp[*c] >= min_bin_bp && !g.is_empty())
                    .map(|(_, g)| g)
                    .collect();
                if kept.len() < 2 {
                    continue;
                }
                let retained_bp: usize = kept
                    .iter()
                    .flat_map(|ch| ch.iter())
                    .map(|&cid| lengths[cid])
                    .sum();
                if retained_bp * 100 < total_bp * 65 {
                    continue;
                }

                // Require a genuine graph cut on the unsharpened induced subgraph so densely
                // connected single genomes are not arbitrarily bisected by marker noise.
                let mut cut_w = 0.0f64;
                let mut sub_w = 0.0f64;
                for lu in 0..sub_raw.n {
                    let cu = labels[lu];
                    for idx in sub_raw.offsets[lu]..sub_raw.offsets[lu + 1] {
                        let lv = sub_raw.nbrs[idx];
                        let w = sub_raw.weights[idx] as f64;
                        sub_w += w;
                        if labels[lv] != cu {
                            cut_w += w;
                        }
                    }
                }
                let cut_limit = if parent_stats.contamination >= 0.40 {
                    0.50
                } else {
                    0.35
                };
                if sub_w > 0.0 && (cut_w / sub_w) > cut_limit {
                    continue;
                }

                let mut sc = -0.05 * (kept.len().saturating_sub(1) as f64);
                let mut meaningful_children = 0usize;
                let mut sum_child_comp = 0.0f64;
                for child in &kept {
                    let cst = markers.eval_bin(child, scratch);
                    if cst.completeness >= 0.25 {
                        meaningful_children += 1;
                    }
                    sum_child_comp += cst.completeness;
                    sc += MarkerIndex::bin_quality_score(&cst);
                }
                if meaningful_children < 2 {
                    continue;
                }
                // Splitting a chimeric merge must genuinely recover duplicated genome copies
                // rather than chopping a single genome in half to shave off a few paralogs.
                let min_comp_gain = (0.5 * parent_stats.contamination).clamp(0.10, 0.35);
                if sum_child_comp < parent_stats.completeness + min_comp_gain {
                    continue;
                }
                if sc > *best_score {
                    *best_score = sc;
                    *best_children = Some(kept);
                }
            }
        };

        try_candidates(
            &sub_raw,
            &sub_gammas_raw,
            0x1111_2222_3333_4444,
            &mut best_score,
            &mut best_children,
            &mut scratch,
        );
        try_candidates(
            &sub_sharp,
            &sub_gammas_sharp,
            0x5555_6666_7777_8888,
            &mut best_score,
            &mut best_children,
            &mut scratch,
        );

        if let Some(children) = best_children {
            n_splits += 1;
            for ch in children {
                queue.push_back((ch, depth + 1));
            }
        } else {
            final_bins.push(members);
        }
    }

    (final_bins, n_splits)
}

/// Unsupervised splitting of implausibly large mega-bins (> 7.5 Mb) when local Leiden
/// increases embedding cohesion + biological size score.
fn split_megabins_unsupervised(
    graph: &CsrGraph,
    lengths: &[usize],
    emb: &[f32],
    initial_bins: Vec<Vec<usize>>,
    min_bin_bp: usize,
    seed: u64,
) -> (Vec<Vec<usize>>, usize) {
    let empty_markers = MarkerIndex::empty(0);
    let mut queue: VecDeque<(Vec<usize>, usize)> =
        initial_bins.into_iter().map(|b| (b, 0usize)).collect();
    let mut final_bins = Vec::new();
    let mut n_splits = 0usize;

    while let Some((members, depth)) = queue.pop_front() {
        let total_bp: usize = members.iter().map(|&i| lengths[i]).sum();
        if depth >= 2 || total_bp <= 8_500_000 || members.len() < 8 {
            final_bins.push(members);
            continue;
        }
        let parent_score = unsupervised_bin_score(&members, lengths, emb);
        let sub_sharp = graph.induced_subgraph(&members, true, &empty_markers);
        if sub_sharp.total_weight <= 0.0 {
            final_bins.push(members);
            continue;
        }

        let mut best_children: Option<Vec<Vec<usize>>> = None;
        let mut best_score = parent_score + 0.25;

        for (gi, &g) in [1.0f64, 2.0].iter().enumerate() {
            let s = seed ^ ((depth as u64 + 1) * 0x9e37_79b9) ^ ((gi as u64 + 1) * 0x7f4a_7c15);
            let labels = run_leiden(&sub_sharp, g, LeidenMode::RbConfiguration, s);
            let n_c = labels.iter().copied().max().map(|m| m + 1).unwrap_or(0);
            if n_c <= 1 {
                continue;
            }
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_c];
            let mut g_bp = vec![0usize; n_c];
            for (li, &c) in labels.iter().enumerate() {
                let gid = members[li];
                groups[c].push(gid);
                g_bp[c] += lengths[gid];
            }
            let kept: Vec<Vec<usize>> = groups
                .into_iter()
                .enumerate()
                .filter(|(c, g)| g_bp[*c] >= min_bin_bp && !g.is_empty())
                .map(|(_, g)| g)
                .collect();
            if kept.len() < 2 {
                continue;
            }
            let sc: f64 = kept
                .iter()
                .map(|ch| unsupervised_bin_score(ch, lengths, emb))
                .sum();
            if sc > best_score {
                best_score = sc;
                best_children = Some(kept);
            }
        }

        if let Some(children) = best_children {
            n_splits += 1;
            for ch in children {
                queue.push_back((ch, depth + 1));
            }
        } else {
            final_bins.push(members);
        }
    }

    (final_bins, n_splits)
}

/// Recruits unbinned contigs into an existing bin when >= 80% of their k-NN edge weight
/// connects to that single bin, embedding cosine to the bin centroid is >= 0.85,
/// and no single-copy marker conflict is introduced.
fn recruit_unbinned_contigs(
    graph: &CsrGraph,
    lengths: &[usize],
    emb: &[f32],
    markers: &MarkerIndex,
    bins: &mut [Vec<usize>],
) {
    let n = graph.n;
    let n_bins = bins.len();
    if n == 0 || n_bins == 0 {
        return;
    }

    let mut contig_bin: Vec<Option<usize>> = vec![None; n];
    let mut centroids: Vec<[f32; EMB_DIM]> = vec![[0.0; EMB_DIM]; n_bins];
    let mut bin_marker_present: Vec<Vec<bool>> = if !markers.is_empty() {
        vec![vec![false; markers.n_unique_markers]; n_bins]
    } else {
        Vec::new()
    };

    for (bi, members) in bins.iter().enumerate() {
        let mut acc = [0.0f64; EMB_DIM];
        for &cid in members {
            contig_bin[cid] = Some(bi);
            let w = lengths[cid] as f64;
            let e = &emb[cid * EMB_DIM..(cid + 1) * EMB_DIM];
            for d in 0..EMB_DIM {
                acc[d] += w * (e[d] as f64);
            }
            if !markers.is_empty() {
                for &m in &markers.contig_markers[cid] {
                    bin_marker_present[bi][m as usize] = true;
                }
            }
        }
        let mut sq = 0.0f64;
        for &v in &acc {
            sq += v * v;
        }
        let inv = if sq > 1e-12 { sq.sqrt().recip() } else { 0.0 };
        for d in 0..EMB_DIM {
            centroids[bi][d] = (acc[d] * inv) as f32;
        }
    }

    let mut bin_w = vec![0.0f64; n_bins];
    let mut touched: Vec<usize> = Vec::with_capacity(16);

    for u in 0..n {
        if contig_bin[u].is_some() {
            continue;
        }
        // Do not blindly recruit large chromosome-scale contigs (>= 100 kb).
        if lengths[u] >= 100_000 {
            continue;
        }
        let start = graph.offsets[u];
        let end = graph.offsets[u + 1];
        if start == end {
            continue;
        }

        touched.clear();
        let mut total_w = 0.0f64;
        for idx in start..end {
            let v = graph.nbrs[idx];
            let w = graph.weights[idx] as f64;
            total_w += w;
            if let Some(bi) = contig_bin[v] {
                if bin_w[bi] == 0.0 {
                    touched.push(bi);
                }
                bin_w[bi] += w;
            }
        }

        let mut best_bi = None;
        let mut best_w = 0.0f64;
        for &bi in &touched {
            if bin_w[bi] > best_w {
                best_w = bin_w[bi];
                best_bi = Some(bi);
            }
            bin_w[bi] = 0.0;
        }

        let bi = match best_bi {
            Some(b) => b,
            None => continue,
        };
        if total_w <= 0.0 || best_w < 0.80 * total_w || best_w < 0.35 {
            continue;
        }

        let eu = &emb[u * EMB_DIM..(u + 1) * EMB_DIM];
        if dot64(eu, &centroids[bi]) < 0.85 {
            continue;
        }

        if !markers.is_empty() {
            let mut conflict = false;
            for &m in &markers.contig_markers[u] {
                if bin_marker_present[bi][m as usize] {
                    conflict = true;
                    break;
                }
            }
            if conflict {
                continue;
            }
            for &m in &markers.contig_markers[u] {
                bin_marker_present[bi][m as usize] = true;
            }
        }

        bins[bi].push(u);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leiden_separates_two_cliques_with_weak_bridge() {
        // Two 6-node cliques connected by a single weak bridge edge.
        let mut edges = Vec::new();
        for i in 0..6 {
            for j in (i + 1)..6 {
                edges.push(Edge { u: i, v: j, w: 1.0 });
                edges.push(Edge {
                    u: i + 6,
                    v: j + 6,
                    w: 1.0,
                });
            }
        }
        edges.push(Edge {
            u: 5,
            v: 6,
            w: 0.05,
        });
        let g = CsrGraph::from_edges(12, &edges);

        let comm_rb = run_leiden(&g, 1.0, LeidenMode::RbConfiguration, 42);
        let c0 = comm_rb[0];
        let c1 = comm_rb[6];
        assert_ne!(c0, c1, "Two cliques should be separated by Leiden RB");
        for i in 0..6 {
            assert_eq!(comm_rb[i], c0);
            assert_eq!(comm_rb[i + 6], c1);
        }

        let comm_cpm = run_leiden(&g, 0.25, LeidenMode::Cpm, 42);
        assert_ne!(comm_cpm[0], comm_cpm[6], "Two cliques should be separated by Leiden CPM");
        for i in 0..6 {
            assert_eq!(comm_cpm[i], comm_cpm[0]);
            assert_eq!(comm_cpm[i + 6], comm_cpm[6]);
        }
    }

    #[test]
    fn score_bins_empty_is_neg_infinity_and_clean_half_mb_is_positive() {
        let n = 10;
        let lengths = vec![50_000usize; n]; // 500 kb total
        let mut emb = vec![0.0f32; n * EMB_DIM];
        for i in 0..n {
            emb[i * EMB_DIM] = 0.9;
            emb[i * EMB_DIM + 1] = (1.0f32 - 0.81).sqrt();
        }
        let empty_markers = MarkerIndex::empty(n);

        let mut edges = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                edges.push(Edge { u: i, v: j, w: 1.0 });
            }
        }
        let g = CsrGraph::from_edges(n, &edges);

        // Empty partition must score NEG_INFINITY so it never beats a non-empty partition.
        assert_eq!(
            score_bins(&g, &[], &lengths, &emb, &empty_markers),
            f64::NEG_INFINITY
        );

        // A clean 0.5 Mb genome with high cohesion must score strictly positive.
        let clean_bin = vec![(0..n).collect::<Vec<usize>>()];
        let clean_score = score_bins(&g, &clean_bin, &lengths, &emb, &empty_markers);
        assert!(
            clean_score > 0.0,
            "expected positive unsupervised score for clean 0.5 Mb bin, got {}",
            clean_score
        );

        // Splitting a clean homogeneous bin into two halves must score lower than keeping it whole.
        let split_bins = vec![(0..5).collect::<Vec<usize>>(), (5..10).collect::<Vec<usize>>()];
        let split_score = score_bins(&g, &split_bins, &lengths, &emb, &empty_markers);
        assert!(
            clean_score > split_score,
            "expected unsplit ({}) > over-split ({})",
            clean_score,
            split_score
        );
    }
}
