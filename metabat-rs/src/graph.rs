//! Sparse adaptive k-NN similarity graph built via PCA + Random-Projection Trees + NN-Descent.

use crate::io::Dataset;
use crate::math::{abundance_similarity_precomp, jacobi_top_eigenvectors, Rng};
use crate::tnf::{tnf_similarity, TNF_DIM};
use std::cmp::Ordering;
use std::thread;

/// Edge-scoring and k-NN graph construction parameters.
#[derive(Clone, Copy, Debug)]
pub struct GraphParams {
    pub min_s: f64,
    pub min_s_tnf: f64,
    pub min_s_abd: f64,
    pub min_cv: f32,
    pub max_edges: usize,
    pub k_search: usize,
    pub n_trees: usize,
    pub max_leaf: usize,
    pub nnd_rounds: usize,
    pub threads: usize,
    pub seed: u64,
}

impl GraphParams {
    pub fn from_cli(min_s_pct: f64, max_edges: usize, n_samples: usize, threads: usize, seed: u64) -> Self {
        let min_s = (min_s_pct / 100.0).clamp(0.01, 0.99);
        // TNF gate prevents single-sample depth collisions from linking unrelated genomes,
        // while allowing slightly more TNF noise when multi-sample coverage adds strong support.
        let min_s_tnf = if n_samples <= 1 { 0.45 } else { 0.30 };
        let min_s_abd = if n_samples == 0 {
            0.0
        } else if n_samples == 1 {
            0.30
        } else {
            0.35
        };
        Self {
            min_s,
            min_s_tnf,
            min_s_abd,
            min_cv: 1.0,
            max_edges: max_edges.max(4),
            k_search: max_edges.min(60).max(16),
            n_trees: 16,
            max_leaf: 48,
            nnd_rounds: 2,
            threads: threads.max(1),
            seed,
        }
    }

    pub fn with_min_cv(mut self, min_cv: f32) -> Self {
        self.min_cv = min_cv.max(0.0);
        self
    }
}

/// Abundance exponent alpha(M) in w = s_tnf^(1 - alpha) * s_abd^alpha.
#[inline]
pub fn abd_weight_exponent(n_samples: usize) -> f64 {
    match n_samples {
        0 => 0.0,
        1 => 0.40,
        m => (0.45 + 0.05 * (m as f64).ln()).min(0.60),
    }
}

/// Computes the combined TNF/abundance edge weight w(i, j) in [0, 1] for two dataset contigs.
/// Returns `None` if either modality fails its specificity gate or if w < min_s.
#[inline]
pub fn score_contig_pair(ds: &Dataset, i: usize, j: usize, params: &GraphParams) -> Option<f32> {
    let s_abd = if ds.n_samples > 0 {
        let s = abundance_similarity_precomp(
            ds.depth_row(i),
            ds.eff_var_row(i),
            ds.eff_std_row(i),
            ds.log_eff_std_row(i),
            ds.depth_row(j),
            ds.eff_var_row(j),
            ds.eff_std_row(j),
            ds.log_eff_std_row(j),
            params.min_cv,
            params.min_s_abd,
        );
        if s < params.min_s_abd {
            return None;
        }
        s
    } else {
        1.0
    };

    let s_tnf = tnf_similarity(
        &ds.tnf_hellinger[i],
        ds.len_var[i],
        &ds.tnf_hellinger[j],
        ds.len_var[j],
    );
    if s_tnf < params.min_s_tnf {
        return None;
    }

    let w = if ds.n_samples == 0 {
        s_tnf
    } else {
        let alpha = abd_weight_exponent(ds.n_samples);
        s_tnf.powf(1.0 - alpha) * s_abd.powf(alpha)
    };

    if w >= params.min_s {
        Some(w as f32)
    } else {
        None
    }
}

/// Symmetric undirected weighted graph stored in compressed sparse row (CSR) format.
pub struct SparseGraph {
    pub n_nodes: usize,
    pub offsets: Vec<usize>,
    pub neighbors: Vec<u32>,
    pub weights: Vec<f32>,
    pub n_undirected_edges: usize,
}

impl SparseGraph {
    #[inline]
    pub fn adj(&self, u: usize) -> (&[u32], &[f32]) {
        let start = self.offsets[u];
        let end = self.offsets[u + 1];
        (&self.neighbors[start..end], &self.weights[start..end])
    }
}

/// Builds a compact joint search vector per core contig (top-24 TNF PCs + scaled log-abundance)
/// for fast RP-Tree candidate generation.
fn build_search_vectors(ds: &Dataset, core_ids: &[usize], threads: usize) -> (Vec<f32>, usize) {
    let n = core_ids.len();
    // 1. Compute mean Hellinger TNF vector.
    let mut mean_tnf = [0.0f64; TNF_DIM];
    for &cid in core_ids {
        let h = &ds.tnf_hellinger[cid];
        for k in 0..TNF_DIM {
            mean_tnf[k] += h[k] as f64;
        }
    }
    let inv_n = 1.0 / (n.max(1) as f64);
    for m in &mut mean_tnf {
        *m *= inv_n;
    }

    // 2. Parallel covariance matrix C = (H - mean)^T (H - mean) / n.
    // Partition into a fixed number of slices independent of `threads` so f64
    // summation order is bit-identical across any thread count.
    const PCA_CHUNKS: usize = 16;
    let n_chunks = PCA_CHUNKS.min(n.max(1));
    let slice_sz = (n + n_chunks - 1) / n_chunks;
    let n_workers = threads.max(1).min(n_chunks);
    let chunks_per_worker = (n_chunks + n_workers - 1) / n_workers;

    let mut partial_covs: Vec<Vec<f64>> = (0..n_chunks)
        .map(|_| vec![0.0f64; TNF_DIM * TNF_DIM])
        .collect();
    thread::scope(|s| {
        let mut rem = partial_covs.as_mut_slice();
        for w in 0..n_workers {
            let c_start = w * chunks_per_worker;
            if c_start >= n_chunks {
                break;
            }
            let c_end = (c_start + chunks_per_worker).min(n_chunks);
            let (slot_slice, rest) = rem.split_at_mut(c_end - c_start);
            rem = rest;
            let mean_ref = &mean_tnf;
            s.spawn(move || {
                let mut diff = [0.0f64; TNF_DIM];
                for (offset, cov) in slot_slice.iter_mut().enumerate() {
                    let c_idx = c_start + offset;
                    let start = c_idx * slice_sz;
                    let end = (start + slice_sz).min(n);
                    if start >= end {
                        continue;
                    }
                    for &cid in &core_ids[start..end] {
                        let h = &ds.tnf_hellinger[cid];
                        for k in 0..TNF_DIM {
                            diff[k] = h[k] as f64 - mean_ref[k];
                        }
                        for r in 0..TNF_DIM {
                            let dr = diff[r];
                            let row_off = r * TNF_DIM;
                            for c in r..TNF_DIM {
                                cov[row_off + c] += dr * diff[c];
                            }
                        }
                    }
                }
            });
        }
    });

    let mut cov = vec![0.0f64; TNF_DIM * TNF_DIM];
    for pc in &partial_covs {
        for i in 0..cov.len() {
            cov[i] += pc[i];
        }
    }
    for r in 0..TNF_DIM {
        for c in r..TNF_DIM {
            let v = cov[r * TNF_DIM + c] * inv_n;
            cov[r * TNF_DIM + c] = v;
            cov[c * TNF_DIM + r] = v;
        }
    }

    let k_pca = 24usize.min(TNF_DIM);
    let basis = jacobi_top_eigenvectors(&cov, TNF_DIM, k_pca);

    // 3. Determine abundance block representation.
    let m = ds.n_samples;
    let (abd_dim, abd_basis): (usize, Vec<Vec<f64>>) = if m == 0 {
        (0, Vec::new())
    } else if m <= 24 {
        (m, Vec::new())
    } else {
        // Compress high-dimensional sample abundance (>24 samples) via top-20 PCA on log1p depth.
        let mut mean_a = vec![0.0f64; m];
        for &cid in core_ids {
            let row = ds.depth_row(cid);
            for k in 0..m {
                mean_a[k] += (1.0 + row[k] as f64).ln();
            }
        }
        for v in &mut mean_a {
            *v *= inv_n;
        }
        let mut acov = vec![0.0f64; m * m];
        let mut diff = vec![0.0f64; m];
        for &cid in core_ids {
            let row = ds.depth_row(cid);
            for k in 0..m {
                diff[k] = (1.0 + row[k] as f64).ln() - mean_a[k];
            }
            for r in 0..m {
                let dr = diff[r];
                for c in r..m {
                    acov[r * m + c] += dr * diff[c];
                }
            }
        }
        for r in 0..m {
            for c in r..m {
                let v = acov[r * m + c] * inv_n;
                acov[r * m + c] = v;
                acov[c * m + r] = v;
            }
        }
        let kb = 20usize.min(m);
        (kb, jacobi_top_eigenvectors(&acov, m, kb))
    };

    let dim = k_pca + abd_dim;
    let mut vecs = vec![0.0f32; n * dim];

    // 4. Project contigs in parallel and compute RMS norms for balanced scaling.
    let mut tnf_sq_sum = 0.0f64;
    let mut abd_sq_sum = 0.0f64;

    let mut mean_log_abd = vec![0.0f64; m];
    if m > 0 {
        for &cid in core_ids {
            let row = ds.depth_row(cid);
            for k in 0..m {
                mean_log_abd[k] += (1.0 + row[k] as f64).ln();
            }
        }
        for v in &mut mean_log_abd {
            *v *= inv_n;
        }
    }

    let mut partial_sums = vec![(0.0f64, 0.0f64); n_chunks];
    thread::scope(|s| {
        let mut rem_vecs = vecs.as_mut_slice();
        let mut rem_sums = partial_sums.as_mut_slice();
        for w in 0..n_workers {
            let c_start = w * chunks_per_worker;
            if c_start >= n_chunks {
                break;
            }
            let c_end = (c_start + chunks_per_worker).min(n_chunks);
            let row_start = (c_start * slice_sz).min(n);
            let row_end = (c_end * slice_sz).min(n);
            let (vec_slice, rest_vecs) = rem_vecs.split_at_mut((row_end - row_start) * dim);
            rem_vecs = rest_vecs;
            let (sum_slice, rest_sums) = rem_sums.split_at_mut(c_end - c_start);
            rem_sums = rest_sums;
            let basis_ref = &basis;
            let mean_tnf_ref = &mean_tnf;
            let mean_abd_ref = &mean_log_abd;
            let abd_basis_ref = &abd_basis;
            s.spawn(move || {
                let mut tmp_a = vec![0.0f64; m];
                for (offset, sum_slot) in sum_slice.iter_mut().enumerate() {
                    let c_idx = c_start + offset;
                    let start = (c_idx * slice_sz).min(n);
                    let end = (start + slice_sz).min(n);
                    if start >= end {
                        continue;
                    }
                    let mut local_tnf_sq = 0.0f64;
                    let mut local_abd_sq = 0.0f64;
                    for row_idx in start..end {
                        let cid = core_ids[row_idx];
                        let local_i = row_idx - row_start;
                        let out = &mut vec_slice[local_i * dim..(local_i + 1) * dim];
                        let h = &ds.tnf_hellinger[cid];
                        for p in 0..k_pca {
                            let b = &basis_ref[p];
                            let mut dot = 0.0f64;
                            for k in 0..TNF_DIM {
                                dot += (h[k] as f64 - mean_tnf_ref[k]) * b[k];
                            }
                            out[p] = dot as f32;
                            local_tnf_sq += dot * dot;
                        }
                        if m > 0 {
                            let row = ds.depth_row(cid);
                            for k in 0..m {
                                tmp_a[k] = (1.0 + row[k] as f64).ln() - mean_abd_ref[k];
                            }
                            if abd_basis_ref.is_empty() {
                                for k in 0..m {
                                    out[k_pca + k] = tmp_a[k] as f32;
                                    local_abd_sq += tmp_a[k] * tmp_a[k];
                                }
                            } else {
                                for p in 0..abd_dim {
                                    let b = &abd_basis_ref[p];
                                    let mut dot = 0.0f64;
                                    for k in 0..m {
                                        dot += tmp_a[k] * b[k];
                                    }
                                    out[k_pca + p] = dot as f32;
                                    local_abd_sq += dot * dot;
                                }
                            }
                        }
                    }
                    *sum_slot = (local_tnf_sq, local_abd_sq);
                }
            });
        }
    });

    for (ts, asq) in partial_sums {
        tnf_sq_sum += ts;
        abd_sq_sum += asq;
    }

    let tnf_scale = if tnf_sq_sum > 0.0 {
        (1.0 / (tnf_sq_sum * inv_n).sqrt()) as f32
    } else {
        1.0
    };
    let abd_target = if m == 1 { 0.85 } else { 1.40 };
    let abd_scale = if m > 0 && abd_sq_sum > 0.0 {
        (abd_target / (abd_sq_sum * inv_n).sqrt()) as f32
    } else {
        1.0
    };

    for i in 0..n {
        let row = &mut vecs[i * dim..(i + 1) * dim];
        for v in &mut row[..k_pca] {
            *v *= tnf_scale;
        }
        for v in &mut row[k_pca..] {
            *v *= abd_scale;
        }
    }

    (vecs, dim)
}

/// One RP-Tree stored as contiguous leaf slices plus per-node leaf assignment.
struct RpTree {
    leaf_offsets: Vec<usize>,
    leaf_items: Vec<u32>,
    node_to_leaf: Vec<u32>,
}

fn build_single_rp_tree(vecs: &[f32], dim: usize, n: usize, max_leaf: usize, seed: u64) -> RpTree {
    let mut rng = Rng::new(seed);
    let mut items: Vec<u32> = (0..n as u32).collect();
    let mut projs: Vec<(f32, u32)> = Vec::with_capacity(n);
    let mut dir = vec![0.0f32; dim];

    let mut leaf_offsets = Vec::new();
    leaf_offsets.push(0usize);
    let mut leaf_items = Vec::with_capacity(n);
    let mut node_to_leaf = vec![0u32; n];

    // Explicit stack of index ranges into `items` avoids recursion depth limits.
    let mut stack: Vec<(usize, usize)> = vec![(0, n)];
    while let Some((lo, hi)) = stack.pop() {
        let len = hi - lo;
        if len <= max_leaf {
            let leaf_id = (leaf_offsets.len() - 1) as u32;
            for &id in &items[lo..hi] {
                leaf_items.push(id);
                node_to_leaf[id as usize] = leaf_id;
            }
            leaf_offsets.push(leaf_items.len());
            continue;
        }

        // Sample two distinct points to define a manifold-aligned separating hyperplane.
        let mut found = false;
        for _ in 0..6 {
            let a = items[lo + rng.gen_range(len)] as usize;
            let b = items[lo + rng.gen_range(len)] as usize;
            if a == b {
                continue;
            }
            let va = &vecs[a * dim..(a + 1) * dim];
            let vb = &vecs[b * dim..(b + 1) * dim];
            let mut norm_sq = 0.0f32;
            for d in 0..dim {
                let diff = va[d] - vb[d];
                dir[d] = diff;
                norm_sq += diff * diff;
            }
            if norm_sq > 1e-12 {
                found = true;
                break;
            }
        }
        if !found {
            // Identical points in bucket: emit directly as one leaf.
            let leaf_id = (leaf_offsets.len() - 1) as u32;
            for &id in &items[lo..hi] {
                leaf_items.push(id);
                node_to_leaf[id as usize] = leaf_id;
            }
            leaf_offsets.push(leaf_items.len());
            continue;
        }

        projs.clear();
        for &id in &items[lo..hi] {
            let v = &vecs[(id as usize) * dim..((id as usize) + 1) * dim];
            let mut dot = 0.0f32;
            for d in 0..dim {
                dot += v[d] * dir[d];
            }
            projs.push((dot, id));
        }

        let mid = len / 2;
        projs.select_nth_unstable_by(mid, |x, y| {
            x.0.partial_cmp(&y.0)
                .unwrap_or(Ordering::Equal)
                .then_with(|| x.1.cmp(&y.1))
        });
        for (k, &(_, id)) in projs.iter().enumerate() {
            items[lo + k] = id;
        }

        stack.push((lo + mid, hi));
        stack.push((lo, lo + mid));
    }

    RpTree {
        leaf_offsets,
        leaf_items,
        node_to_leaf,
    }
}

#[inline]
fn insert_top_k(list: &mut Vec<(u32, f32)>, node: u32, w: f32, k: usize) {
    if list.len() == k {
        let last = list[k - 1];
        if w < last.1 || (w == last.1 && node >= last.0) {
            return;
        }
    }
    let pos = list.partition_point(|&(id, pw)| pw > w || (pw == w && id < node));
    if pos < k {
        if list.len() == k {
            list.pop();
        }
        list.insert(pos, (node, w));
    }
}

/// Builds the symmetric sparse adaptive k-NN similarity graph on `core_ids`.
pub fn build_core_graph(ds: &Dataset, core_ids: &[usize], params: &GraphParams) -> SparseGraph {
    build_core_graph_with_exact_limit(ds, core_ids, params, 2000)
}

/// Internal entry point parameterized by `exact_limit` so tests can exercise the
/// approximate PCA + RP-Tree + NN-Descent path directly on smaller synthetic datasets.
pub(crate) fn build_core_graph_with_exact_limit(
    ds: &Dataset,
    core_ids: &[usize],
    params: &GraphParams,
    exact_limit: usize,
) -> SparseGraph {
    let n = core_ids.len();
    if n <= 1 {
        return SparseGraph {
            n_nodes: n,
            offsets: vec![0; n + 1],
            neighbors: Vec::new(),
            weights: Vec::new(),
            n_undirected_edges: 0,
        };
    }

    let threads = params.threads.min(n).max(1);
    let k_search = params.k_search.min(n - 1);

    let mut knn: Vec<Vec<(u32, f32)>>;

    if n <= exact_limit {
        // Exact all-pairs search for small assemblies and unit tests.
        let chunk = (n + threads - 1) / threads;
        let parts: Vec<Vec<Vec<(u32, f32)>>> = thread::scope(|s| {
            let mut handles = Vec::with_capacity(threads);
            for t in 0..threads {
                let start = t * chunk;
                let end = (start + chunk).min(n);
                if start >= end {
                    continue;
                }
                handles.push(s.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for u in start..end {
                        let cu = core_ids[u];
                        let mut top = Vec::with_capacity(k_search);
                        for v in 0..n {
                            if u == v {
                                continue;
                            }
                            if let Some(w) = score_contig_pair(ds, cu, core_ids[v], params) {
                                insert_top_k(&mut top, v as u32, w, k_search);
                            }
                        }
                        out.push(top);
                    }
                    out
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        knn = Vec::with_capacity(n);
        for p in parts {
            knn.extend(p);
        }
    } else {
        // 1. Build PCA + log-abundance joint search space.
        let (vecs, dim) = build_search_vectors(ds, core_ids, threads);

        // 2. Build RP-Tree forest in parallel (deterministic per-tree seeds).
        let n_trees = params.n_trees;
        let max_leaf = params.max_leaf;
        let base_seed = params.seed;
        let trees: Vec<RpTree> = thread::scope(|s| {
            let mut handles = Vec::with_capacity(threads);
            let t_chunk = (n_trees + threads - 1) / threads;
            for tid in 0..threads {
                let t0 = tid * t_chunk;
                let t1 = (t0 + t_chunk).min(n_trees);
                if t0 >= t1 {
                    continue;
                }
                let vecs_ref = &vecs;
                handles.push(s.spawn(move || {
                    let mut local = Vec::with_capacity(t1 - t0);
                    for tree_idx in t0..t1 {
                        let tseed = base_seed
                            .wrapping_add((tree_idx as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                        local.push(build_single_rp_tree(vecs_ref, dim, n, max_leaf, tseed));
                    }
                    local
                }));
            }
            let mut all = Vec::with_capacity(n_trees);
            for h in handles {
                all.extend(h.join().unwrap());
            }
            all
        });

        // 3. Round 0: score all distinct leaf co-members with exact TNF/abundance pair weights.
        let chunk = (n + threads - 1) / threads;
        let parts: Vec<Vec<Vec<(u32, f32)>>> = thread::scope(|s| {
            let mut handles = Vec::with_capacity(threads);
            let trees_ref = &trees;
            for t in 0..threads {
                let start = t * chunk;
                let end = (start + chunk).min(n);
                if start >= end {
                    continue;
                }
                handles.push(s.spawn(move || {
                    let mut seen = vec![0u32; n];
                    let mut stamp = 0u32;
                    let mut out = Vec::with_capacity(end - start);
                    for u in start..end {
                        stamp += 1;
                        seen[u] = stamp;
                        let cu = core_ids[u];
                        let mut top = Vec::with_capacity(k_search);
                        for tree in trees_ref {
                            let lid = tree.node_to_leaf[u] as usize;
                            let lo = tree.leaf_offsets[lid];
                            let hi = tree.leaf_offsets[lid + 1];
                            for &v_u32 in &tree.leaf_items[lo..hi] {
                                let v = v_u32 as usize;
                                if seen[v] == stamp {
                                    continue;
                                }
                                seen[v] = stamp;
                                if let Some(w) = score_contig_pair(ds, cu, core_ids[v], params) {
                                    insert_top_k(&mut top, v_u32, w, k_search);
                                }
                            }
                        }
                        out.push(top);
                    }
                    out
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        knn = Vec::with_capacity(n);
        for p in parts {
            knn.extend(p);
        }

        // 4. NN-Descent refinement rounds over symmetric top-k_nnd neighborhoods.
        let k_nnd = 24usize.min(k_search);
        for _round in 0..params.nnd_rounds {
            let mut sym_adj: Vec<Vec<u32>> = vec![Vec::new(); n];
            for u in 0..n {
                for &(v, _) in knn[u].iter().take(k_nnd) {
                    sym_adj[u].push(v);
                    sym_adj[v as usize].push(u as u32);
                }
            }
            for list in &mut sym_adj {
                list.sort_unstable();
                list.dedup();
                if list.len() > 2 * k_nnd {
                    list.truncate(2 * k_nnd);
                }
            }

            let refined_parts: Vec<Vec<Vec<(u32, f32)>>> = thread::scope(|s| {
                let mut handles = Vec::with_capacity(threads);
                let sym_ref = &sym_adj;
                let knn_ref = &knn;
                for t in 0..threads {
                    let start = t * chunk;
                    let end = (start + chunk).min(n);
                    if start >= end {
                        continue;
                    }
                    handles.push(s.spawn(move || {
                        let mut seen = vec![0u32; n];
                        let mut stamp = 0u32;
                        let mut out = Vec::with_capacity(end - start);
                        for u in start..end {
                            stamp += 1;
                            seen[u] = stamp;
                            let mut top = knn_ref[u].clone();
                            for &(v, _) in &top {
                                seen[v as usize] = stamp;
                            }
                            let cu = core_ids[u];
                            for &v in &sym_ref[u] {
                                for &cand in &sym_ref[v as usize] {
                                    let c = cand as usize;
                                    if seen[c] == stamp {
                                        continue;
                                    }
                                    seen[c] = stamp;
                                    if let Some(w) = score_contig_pair(ds, cu, core_ids[c], params) {
                                        insert_top_k(&mut top, cand, w, k_search);
                                    }
                                }
                            }
                            out.push(top);
                        }
                        out
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            knn.clear();
            for p in refined_parts {
                knn.extend(p);
            }
        }
    }

    // 5. Symmetrize into an undirected weighted CSR graph capped at `max_edges` per node.
    let mut sym: Vec<Vec<(u32, f32)>> = vec![Vec::new(); n];
    for u in 0..n {
        for &(v, w) in &knn[u] {
            sym[u].push((v, w));
            sym[v as usize].push((u as u32, w));
        }
    }

    let max_edges = params.max_edges;
    for list in &mut sym {
        // Deduplicate by neighbor id, keeping max weight.
        list.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let mut write = 0usize;
        for read in 0..list.len() {
            let (id, w) = list[read];
            if write > 0 && list[write - 1].0 == id {
                if w > list[write - 1].1 {
                    list[write - 1].1 = w;
                }
            } else {
                list[write] = (id, w);
                write += 1;
            }
        }
        list.truncate(write);

        // Retain top `max_edges` by descending weight (tie-broken by smaller node id).
        list.sort_unstable_by(|a, b| {
            b.1.partial_cmp(&a.1)
                .unwrap_or(Ordering::Equal)
                .then_with(|| a.0.cmp(&b.0))
        });
        if list.len() > max_edges {
            list.truncate(max_edges);
        }
        // Sort by neighbor id to support O(log deg) mutual-retention symmetry enforcement.
        list.sort_unstable_by_key(|&(id, _)| id);
    }

    // Enforce exact undirected symmetry after per-node truncation by retaining (u, v)
    // only when both endpoints kept each other within their top `max_edges` lists.
    let mut offsets = Vec::with_capacity(n + 1);
    offsets.push(0usize);
    let mut neighbors = Vec::new();
    let mut weights = Vec::new();
    let mut directed_count = 0usize;
    let mut mutual = Vec::new();

    for u in 0..n {
        mutual.clear();
        for &(v, w) in &sym[u] {
            if sym[v as usize]
                .binary_search_by_key(&(u as u32), |&(id, _)| id)
                .is_ok()
            {
                mutual.push((v, w));
            }
        }
        // Order CSR neighbors by descending weight (tie-broken by smaller node id).
        mutual.sort_unstable_by(|a, b| {
            b.1.partial_cmp(&a.1)
                .unwrap_or(Ordering::Equal)
                .then_with(|| a.0.cmp(&b.0))
        });
        for &(v, w) in &mutual {
            neighbors.push(v);
            weights.push(w);
        }
        directed_count += mutual.len();
        offsets.push(neighbors.len());
    }
    debug_assert_eq!(directed_count % 2, 0);

    SparseGraph {
        n_nodes: n,
        offsets,
        neighbors,
        weights,
        n_undirected_edges: directed_count / 2,
    }
}
