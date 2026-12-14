use crate::encoder::EMB_DIM;
use crate::features::{FeatureDataset, TNF_DIM};
use crate::markers::MarkerIndex;
use crate::rng::Rng;
use std::collections::{HashMap, HashSet};
use std::thread;

#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub u: usize,
    pub v: usize,
    pub w: f32,
}

/// Undirected weighted graph stored in Compressed Sparse Row (CSR) format.
#[derive(Clone)]
pub struct CsrGraph {
    pub n: usize,
    pub offsets: Vec<usize>,
    pub nbrs: Vec<usize>,
    pub weights: Vec<f32>,
    pub degrees: Vec<f64>,
    pub total_weight: f64,
}

impl CsrGraph {
    pub fn from_edges(n: usize, edges: &[Edge]) -> Self {
        let mut counts = vec![0usize; n];
        for e in edges {
            if e.u != e.v && e.w > 0.0 {
                counts[e.u] += 1;
                counts[e.v] += 1;
            }
        }
        let mut offsets = vec![0usize; n + 1];
        for i in 0..n {
            offsets[i + 1] = offsets[i] + counts[i];
        }
        let m2 = offsets[n];
        let mut nbrs = vec![0usize; m2];
        let mut weights = vec![0.0f32; m2];
        let mut cur = offsets[..n].to_vec();
        let mut degrees = vec![0.0f64; n];
        let mut total_weight = 0.0f64;

        for e in edges {
            if e.u == e.v || e.w <= 0.0 {
                continue;
            }
            let pu = cur[e.u];
            nbrs[pu] = e.v;
            weights[pu] = e.w;
            cur[e.u] += 1;

            let pv = cur[e.v];
            nbrs[pv] = e.u;
            weights[pv] = e.w;
            cur[e.v] += 1;

            let wd = e.w as f64;
            degrees[e.u] += wd;
            degrees[e.v] += wd;
            total_weight += 2.0 * wd;
        }

        Self {
            n,
            offsets,
            nbrs,
            weights,
            degrees,
            total_weight,
        }
    }

    /// Extracts the induced subgraph on `nodes`, optionally squaring edge weights (`sharpen = true`)
    /// and dropping any edges between marker-conflicting contigs.
    pub fn induced_subgraph(
        &self,
        nodes: &[usize],
        sharpen: bool,
        markers: &MarkerIndex,
    ) -> Self {
        let sub_n = nodes.len();
        let mut g2l: HashMap<usize, usize> = HashMap::with_capacity(sub_n * 2);
        for (li, &gi) in nodes.iter().enumerate() {
            g2l.insert(gi, li);
        }
        let use_markers = !markers.is_empty();
        let mut edges = Vec::new();
        for (lu, &gu) in nodes.iter().enumerate() {
            let start = self.offsets[gu];
            let end = self.offsets[gu + 1];
            for idx in start..end {
                let gv = self.nbrs[idx];
                if gv <= gu {
                    continue;
                }
                if let Some(&lv) = g2l.get(&gv) {
                    if use_markers && markers.has_conflict(gu, gv) {
                        continue;
                    }
                    let raw_w = self.weights[idx];
                    let w = if sharpen { raw_w * raw_w } else { raw_w };
                    if w > 1e-6 {
                        edges.push(Edge { u: lu, v: lv, w });
                    }
                }
            }
        }
        Self::from_edges(sub_n, &edges)
    }
}

#[inline]
pub fn dot64(a: &[f32], b: &[f32]) -> f32 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0;
    while i < EMB_DIM {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
        i += 4;
    }
    (s0 + s1) + (s2 + s3)
}

#[inline]
fn mean_sq_diff136(a: &[f32], b: &[f32]) -> f32 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0;
    while i < TNF_DIM {
        let d0 = a[i] - b[i];
        let d1 = a[i + 1] - b[i + 1];
        let d2 = a[i + 2] - b[i + 2];
        let d3 = a[i + 3] - b[i + 3];
        s0 += d0 * d0;
        s1 += d1 * d1;
        s2 += d2 * d2;
        s3 += d3 * d3;
        i += 4;
    }
    ((s0 + s1) + (s2 + s3)) * (1.0 / (TNF_DIM as f32))
}

#[inline]
fn depth_affinity(ds: &FeatureDataset, i: usize, j: usize) -> f32 {
    let ns = ds.n_samples;
    if ns == 0 {
        return 1.0;
    }
    let off_i = i * ns;
    let off_j = j * ns;

    let level_sim = if ds.has_var {
        let mut kl_sum = 0.0f32;
        for s in 0..ns {
            let mi = ds.depth_mean[off_i + s].max(0.05);
            let mj = ds.depth_mean[off_j + s].max(0.05);
            let vi = ds.depth_var[off_i + s].max(0.5 * mi + 1.0);
            let vj = ds.depth_var[off_j + s].max(0.5 * mj + 1.0);
            let dm = mi - mj;
            let dm2 = dm * dm;
            let kl_ij = 0.5 * ((vi + dm2) / vj - 1.0 + (vj / vi).ln());
            let kl_ji = 0.5 * ((vj + dm2) / vi - 1.0 + (vi / vj).ln());
            let sym_kl = (0.5 * (kl_ij + kl_ji)).clamp(0.0, 2.0);
            kl_sum += sym_kl;
        }
        (-(kl_sum / (ns as f32)) * 0.9).exp()
    } else {
        let mut sq_sum = 0.0f32;
        for s in 0..ns {
            let d = ds.log_depth[off_i + s] - ds.log_depth[off_j + s];
            sq_sum += d * d;
        }
        let mean_sq = sq_sum / (ns as f32);
        let sigma = if ns > 1 { 0.32 } else { 0.45 };
        (-0.5 * mean_sq / (sigma * sigma)).exp()
    };

    if ns > 1 {
        let hi = &ds.depth_hellinger[off_i..off_i + ns];
        let hj = &ds.depth_hellinger[off_j..off_j + ns];
        let mut dot = 0.0f32;
        for s in 0..ns {
            dot += hi[s] * hj[s];
        }
        let h_cos = dot.clamp(0.0, 1.0);
        let h2 = h_cos * h_cos;
        level_sim * h2 * h2
    } else {
        level_sim
    }
}

/// Computes blended pairwise distance between contigs `i` and `j` (smaller is closer).
/// Returns `None` if the pair fails fast pre-filters.
#[inline]
fn pair_distance(
    ds: &FeatureDataset,
    emb: &[f32],
    i: usize,
    j: usize,
    markers: &MarkerIndex,
) -> Option<f32> {
    let ei = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
    let ej = &emb[j * EMB_DIM..(j + 1) * EMB_DIM];
    let s_emb = dot64(ei, ej);
    if s_emb <= 0.35 {
        return None;
    }
    if markers.has_conflict(i, j) {
        return None;
    }
    let s_depth = depth_affinity(ds, i, j);
    if s_depth <= 0.05 {
        return None;
    }
    let ti = &ds.tnf_z[i * TNF_DIM..(i + 1) * TNF_DIM];
    let tj = &ds.tnf_z[j * TNF_DIM..(j + 1) * TNF_DIM];
    let tnf_msd = mean_sq_diff136(ti, tj);
    if tnf_msd > 2.2 {
        return None;
    }

    let d_emb = (1.0 - s_emb).max(0.0);
    let d_tnf = (tnf_msd * 0.45).min(2.0);
    let d_depth = -(s_depth.max(1e-4).ln());
    let w_depth = if ds.n_samples > 1 { 0.35 } else { 0.22 };
    Some(0.50 * d_emb + 0.25 * d_tnf + w_depth * d_depth)
}

/// Builds a spherical k-means inverted file index over 64-d unit embeddings.
fn build_spherical_ivf(
    emb: &[f32],
    n: usize,
    n_clusters: usize,
    seed: u64,
    threads: usize,
) -> (Vec<f32>, Vec<Vec<usize>>) {
    let c = n_clusters.min(n).max(1);
    let mut rng = Rng::from_seed(seed ^ 0x243f_6a88_85a3_08d3);

    // Deterministically initialize centroids from uniformly sampled embeddings.
    let mut perm: Vec<usize> = (0..n).collect();
    for i in 0..c {
        let j = i + rng.gen_range_usize(n - i);
        perm.swap(i, j);
    }
    let mut centroids = vec![0.0f32; c * EMB_DIM];
    for k in 0..c {
        let src = perm[k] * EMB_DIM;
        centroids[k * EMB_DIM..(k + 1) * EMB_DIM].copy_from_slice(&emb[src..src + EMB_DIM]);
    }

    let mut assign = vec![0usize; n];
    let n_threads = threads.max(1).min(n);
    let chunk = (n + n_threads - 1) / n_threads;

    // 7 iterations of spherical Lloyd k-means.
    for _iter in 0..7 {
        thread::scope(|sc| {
            let mut rem = assign.as_mut_slice();
            let c_ref = &centroids;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    for (li, i) in (start..end).enumerate() {
                        let ei = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
                        let mut best_k = 0usize;
                        let mut best_s = f32::NEG_INFINITY;
                        for k in 0..c {
                            let s = dot64(ei, &c_ref[k * EMB_DIM..(k + 1) * EMB_DIM]);
                            if s > best_s {
                                best_s = s;
                                best_k = k;
                            }
                        }
                        sl[li] = best_k;
                    }
                });
            }
        });

        let mut sums = vec![0.0f32; c * EMB_DIM];
        let mut counts = vec![0usize; c];
        for i in 0..n {
            let k = assign[i];
            counts[k] += 1;
            let dst = &mut sums[k * EMB_DIM..(k + 1) * EMB_DIM];
            let src = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
            for e in 0..EMB_DIM {
                dst[e] += src[e];
            }
        }
        for k in 0..c {
            if counts[k] == 0 {
                continue;
            }
            let row = &sums[k * EMB_DIM..(k + 1) * EMB_DIM];
            let mut sq = 0.0f32;
            for &v in row {
                sq += v * v;
            }
            let inv = if sq > 1e-12 { sq.sqrt().recip() } else { 0.0 };
            let dst = &mut centroids[k * EMB_DIM..(k + 1) * EMB_DIM];
            for e in 0..EMB_DIM {
                dst[e] = row[e] * inv;
            }
        }
    }

    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); c];
    for (i, &k) in assign.iter().enumerate() {
        buckets[k].push(i);
    }
    (centroids, buckets)
}

/// Inserts `(dist, j)` into a small top-k sorted list (ascending by `dist`, tie-breaking by `j`).
#[inline]
fn insert_topk(list: &mut Vec<(f32, usize)>, k: usize, dist: f32, j: usize) {
    if list.len() == k {
        let last = list[k - 1];
        if dist > last.0 || (dist == last.0 && j >= last.1) {
            return;
        }
    }
    let pos = list.partition_point(|&(d, id)| d < dist || (d == dist && id < j));
    if pos < k {
        if list.len() < k {
            list.insert(pos, (dist, j));
        } else {
            list.pop();
            list.insert(pos, (dist, j));
        }
    }
}

/// Builds a sparse symmetric cosine k-NN graph with adaptive RBF bandwidth scaling,
/// mutual-kNN boosting, and optional marker-conflict pruning.
pub fn build_knn_graph(
    ds: &FeatureDataset,
    emb: &[f32],
    k_neighbors: usize,
    markers: &MarkerIndex,
    seed: u64,
    threads: usize,
) -> (CsrGraph, f32) {
    let n = ds.n_contigs;
    if n < 2 || k_neighbors == 0 {
        return (CsrGraph::from_edges(n, &[]), 0.1);
    }
    let k = k_neighbors.min(n - 1);
    let n_threads = threads.max(1).min(n);
    let chunk = (n + n_threads - 1) / n_threads;

    let mut directed: Vec<Vec<(f32, usize)>> = vec![Vec::new(); n];

    if n <= 8_000 {
        // Exact parallel brute-force k-NN search.
        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut top = Vec::with_capacity(k + 1);
                    for (li, i) in (start..end).enumerate() {
                        top.clear();
                        for j in 0..n {
                            if j == i {
                                continue;
                            }
                            if let Some(d) = pair_distance(ds, emb, i, j, markers) {
                                insert_topk(&mut top, k, d, j);
                            }
                        }
                        sl[li] = top.clone();
                    }
                });
            }
        });
    } else {
        // Spherical k-means IVF + multi-probe search followed by 2-hop NN-Descent refinement.
        let n_clusters = ((n as f64).sqrt().round() as usize).clamp(64, 384);
        let n_probe = 16usize.min(n_clusters);
        let (centroids, buckets) = build_spherical_ivf(emb, n, n_clusters, seed, n_threads);

        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            let c_ref = &centroids;
            let b_ref = &buckets;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut c_scores: Vec<(f32, usize)> = Vec::with_capacity(n_clusters);
                    let mut top: Vec<(f32, usize)> = Vec::with_capacity(k + 1);
                    for (li, i) in (start..end).enumerate() {
                        let ei = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
                        c_scores.clear();
                        for c_idx in 0..n_clusters {
                            let s = dot64(ei, &c_ref[c_idx * EMB_DIM..(c_idx + 1) * EMB_DIM]);
                            c_scores.push((s, c_idx));
                        }
                        if c_scores.len() > n_probe {
                            c_scores.select_nth_unstable_by(n_probe, |a, b| {
                                b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                            });
                            c_scores.truncate(n_probe);
                        }
                        top.clear();
                        for &(_, c_idx) in &c_scores {
                            for &j in &b_ref[c_idx] {
                                if j == i {
                                    continue;
                                }
                                if let Some(d) = pair_distance(ds, emb, i, j, markers) {
                                    insert_topk(&mut top, k, d, j);
                                }
                            }
                        }
                        sl[li] = top.clone();
                    }
                });
            }
        });

        // One round of 2-hop neighbor-of-neighbor refinement to recover boundary neighbors.
        let snapshot = directed.clone();
        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            let snap_ref = &snapshot;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut seen: HashSet<usize> = HashSet::with_capacity(k * 16);
                    for (li, i) in (start..end).enumerate() {
                        seen.clear();
                        seen.insert(i);
                        for &(_, j) in &sl[li] {
                            seen.insert(j);
                        }
                        let cur_nbrs = &snap_ref[i];
                        let check_hops = cur_nbrs.len().min(12);
                        for &(_, j) in &cur_nbrs[..check_hops] {
                            let hop2 = &snap_ref[j];
                            let check_h2 = hop2.len().min(12);
                            for &(_, u) in &hop2[..check_h2] {
                                if seen.insert(u) {
                                    if let Some(d) = pair_distance(ds, emb, i, u, markers) {
                                        insert_topk(&mut sl[li], k, d, u);
                                    }
                                }
                            }
                        }
                    }
                });
            }
        });
    }

    // Estimate global RBF bandwidth from the median (k/3)-th neighbor distance.
    let rank_idx = (k / 3).max(1);
    let mut kth_dists: Vec<f32> = Vec::with_capacity(n);
    for nbrs in &directed {
        if nbrs.len() > rank_idx {
            kth_dists.push(nbrs[rank_idx].0);
        } else if let Some(&(d, _)) = nbrs.last() {
            kth_dists.push(d);
        }
    }
    let bw = if kth_dists.is_empty() {
        0.12f32
    } else {
        let mid = kth_dists.len() / 2;
        kth_dists.select_nth_unstable_by(mid, |a, b| a.total_cmp(b));
        (kth_dists[mid] * 0.80).clamp(0.035, 0.35)
    };
    let inv_bw = 1.0 / bw;

    // Symmetrize with mutual-kNN boosting: mutual edges retain full weight, short contigs can
    // attach via moderate one-way edges, while chromosome-scale contigs (>=100 kb) require tight
    // affinity on one-way edges so lone complete chromosomes do not glue onto foreign bins.
    let mut edge_map: HashMap<(usize, usize), (f32, u8)> = HashMap::with_capacity(n * k / 2);
    for (u, nbrs) in directed.iter().enumerate() {
        for &(dist, v) in nbrs {
            let w = (-dist * inv_bw).exp();
            if w <= 0.05 {
                continue;
            }
            let key = if u < v { (u, v) } else { (v, u) };
            let entry = edge_map.entry(key).or_insert((0.0, 0));
            entry.0 += w;
            entry.1 += 1;
        }
    }

    let mut edges: Vec<Edge> = Vec::with_capacity(edge_map.len());
    for ((u, v), (w_sum, count)) in edge_map {
        if count == 2 {
            let w = 0.5 * w_sum;
            if w > 0.06 {
                edges.push(Edge { u, v, w });
            }
        } else {
            let has_large_contig = ds.lengths[u] >= 100_000 || ds.lengths[v] >= 100_000;
            let min_oneway = if has_large_contig { 0.55 } else { 0.22 };
            if w_sum > min_oneway {
                edges.push(Edge {
                    u,
                    v,
                    w: 0.30 * w_sum,
                });
            }
        }
    }
    edges.sort_unstable_by(|a, b| a.u.cmp(&b.u).then_with(|| a.v.cmp(&b.v)));
    (CsrGraph::from_edges(n, &edges), bw)
}
