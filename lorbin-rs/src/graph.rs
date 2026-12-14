//! Sparse symmetric kNN graph construction using adaptive multi-kmer (4-mer + 5-mer)
//! composition similarity and single/multi-sample coverage affinity.
//! Uses exact parallel all-pairs search for N <= 6000 and spherical k-means IVF +
//! multi-probe + 2-hop NN-descent refinement for larger assemblies.

use crate::features::{dot64, FeatureDataset, IVF_DIM};
use crate::markers::MarkerIndex;
use crate::rng::Rng;
use std::collections::HashMap;
use std::thread;

#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub u: usize,
    pub v: usize,
    pub w: f32,
}

/// Undirected weighted graph in Compressed Sparse Row (CSR) format.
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

    /// Extracts the induced subgraph on `local_nodes` (indices into `self`), optionally
    /// sharpening weights (`w^2`) and dropping edges between marker-conflicting global contigs.
    pub fn induced_subgraph(
        &self,
        local_nodes: &[usize],
        local_to_global: &[usize],
        sharpen: bool,
        strict_markers: bool,
        markers: &MarkerIndex,
    ) -> Self {
        let sub_n = local_nodes.len();
        let mut old2new: HashMap<usize, usize> = HashMap::with_capacity(sub_n * 2);
        for (ni, &oi) in local_nodes.iter().enumerate() {
            old2new.insert(oi, ni);
        }
        let use_markers = !markers.is_empty();
        let mut edges = Vec::new();
        for (nu, &ou) in local_nodes.iter().enumerate() {
            let gu = local_to_global[ou];
            let start = self.offsets[ou];
            let end = self.offsets[ou + 1];
            for idx in start..end {
                let ov = self.nbrs[idx];
                if ov <= ou {
                    continue;
                }
                if let Some(&nv) = old2new.get(&ov) {
                    if use_markers {
                        let gv = local_to_global[ov];
                        let conflict = if strict_markers {
                            markers.has_any_conflict(gu, gv)
                        } else {
                            markers.has_hard_conflict(gu, gv)
                        };
                        if conflict {
                            continue;
                        }
                    }
                    let raw_w = self.weights[idx];
                    let w = if sharpen { raw_w * raw_w } else { raw_w };
                    if w > 1e-6 {
                        edges.push(Edge { u: nu, v: nv, w });
                    }
                }
            }
        }
        Self::from_edges(sub_n, &edges)
    }
}

/// Blended pairwise distance between global contigs `gi` and `gj` (smaller is closer).
/// Returns `None` if the pair fails fast filters or has a hard SCG marker conflict.
#[inline]
pub fn pair_distance(
    ds: &FeatureDataset,
    gi: usize,
    gj: usize,
    markers: &MarkerIndex,
) -> Option<f32> {
    if markers.has_hard_conflict(gi, gj) {
        return None;
    }

    let s_depth = ds.depth_affinity(gi, gj);
    if ds.has_depth_signal {
        let min_d = if ds.n_samples > 1 { 0.04 } else { 0.08 };
        if s_depth <= min_d {
            return None;
        }
    }

    let s_comp = ds.comp_similarity(gi, gj);
    let min_c = if ds.n_samples > 1 { 0.35 } else { 0.45 };
    if s_comp <= min_c {
        return None;
    }

    let d_comp = (1.0 - s_comp).max(0.0);
    if !ds.has_depth_signal {
        return Some(d_comp);
    }

    let (w_depth, depth_scale) = if ds.n_samples > 1 {
        (0.56f32, 0.32f32)
    } else {
        (0.28f32, 0.25f32)
    };
    let d_depth = (-(s_depth.max(1e-4).ln()) * depth_scale).min(1.5);
    Some((1.0 - w_depth) * d_comp + w_depth * d_depth)
}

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

/// Builds a spherical k-means inverted file index over the 64-d fused IVF vectors of `nodes`.
fn build_spherical_ivf(
    ds: &FeatureDataset,
    nodes: &[usize],
    n_clusters: usize,
    seed: u64,
    threads: usize,
) -> (Vec<f32>, Vec<Vec<usize>>) {
    let m = nodes.len();
    let c = n_clusters.min(m).max(1);
    let mut rng = Rng::from_seed(seed ^ 0x243f_6a88_85a3_08d3);

    let mut perm: Vec<usize> = (0..m).collect();
    for i in 0..c {
        let j = i + rng.gen_range_usize(m - i);
        perm.swap(i, j);
    }
    let mut centroids = vec![0.0f32; c * IVF_DIM];
    for k in 0..c {
        let g = nodes[perm[k]];
        centroids[k * IVF_DIM..(k + 1) * IVF_DIM]
            .copy_from_slice(&ds.ivf_vec[g * IVF_DIM..(g + 1) * IVF_DIM]);
    }

    let mut assign = vec![0usize; m];
    let n_threads = threads.max(1).min(m);
    let chunk = (m + n_threads - 1) / n_threads;

    for _iter in 0..7 {
        thread::scope(|sc| {
            let mut rem = assign.as_mut_slice();
            let c_ref = &centroids;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= m {
                    break;
                }
                let end = (start + chunk).min(m);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    for (li, loc) in (start..end).enumerate() {
                        let g = nodes[loc];
                        let ei = &ds.ivf_vec[g * IVF_DIM..(g + 1) * IVF_DIM];
                        let mut best_k = 0usize;
                        let mut best_s = f32::NEG_INFINITY;
                        for k in 0..c {
                            let s = dot64(ei, &c_ref[k * IVF_DIM..(k + 1) * IVF_DIM]);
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

        let mut sums = vec![0.0f32; c * IVF_DIM];
        let mut counts = vec![0usize; c];
        for loc in 0..m {
            let k = assign[loc];
            counts[k] += 1;
            let g = nodes[loc];
            let dst = &mut sums[k * IVF_DIM..(k + 1) * IVF_DIM];
            let src = &ds.ivf_vec[g * IVF_DIM..(g + 1) * IVF_DIM];
            for e in 0..IVF_DIM {
                dst[e] += src[e];
            }
        }
        for k in 0..c {
            if counts[k] == 0 {
                continue;
            }
            let row = &sums[k * IVF_DIM..(k + 1) * IVF_DIM];
            let mut sq = 0.0f32;
            for &v in row {
                sq += v * v;
            }
            let inv = if sq > 1e-12 { sq.sqrt().recip() } else { 0.0 };
            let dst = &mut centroids[k * IVF_DIM..(k + 1) * IVF_DIM];
            for e in 0..IVF_DIM {
                dst[e] = row[e] * inv;
            }
        }
    }

    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); c];
    for (loc, &k) in assign.iter().enumerate() {
        buckets[k].push(loc);
    }
    (centroids, buckets)
}

/// Builds a sparse symmetric kNN graph over the subset of contigs `nodes` (`local -> global`).
pub fn build_knn_graph(
    ds: &FeatureDataset,
    nodes: &[usize],
    k_neighbors: usize,
    markers: &MarkerIndex,
    seed: u64,
    threads: usize,
) -> CsrGraph {
    let m = nodes.len();
    if m < 2 || k_neighbors == 0 {
        return CsrGraph::from_edges(m, &[]);
    }
    let k = k_neighbors.min(m - 1);
    let n_threads = threads.max(1).min(m);
    let chunk = (m + n_threads - 1) / n_threads;

    let mut directed: Vec<Vec<(f32, usize)>> = vec![Vec::new(); m];

    if m <= 6_000 {
        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= m {
                    break;
                }
                let end = (start + chunk).min(m);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut top = Vec::with_capacity(k + 1);
                    for (li, lu) in (start..end).enumerate() {
                        let gu = nodes[lu];
                        top.clear();
                        for lv in 0..m {
                            if lv == lu {
                                continue;
                            }
                            if let Some(d) = pair_distance(ds, gu, nodes[lv], markers) {
                                insert_topk(&mut top, k, d, lv);
                            }
                        }
                        sl[li] = top.clone();
                    }
                });
            }
        });
    } else {
        let n_clusters = (((m as f64).sqrt() * 2.0).round() as usize).clamp(128, 640);
        let n_probe = 16usize.min(n_clusters);
        let (centroids, buckets) = build_spherical_ivf(ds, nodes, n_clusters, seed, n_threads);

        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            let c_ref = &centroids;
            let b_ref = &buckets;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= m {
                    break;
                }
                let end = (start + chunk).min(m);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut c_scores: Vec<(f32, usize)> = Vec::with_capacity(n_clusters);
                    let mut top = Vec::with_capacity(k + 1);
                    for (li, lu) in (start..end).enumerate() {
                        let gu = nodes[lu];
                        let ei = &ds.ivf_vec[gu * IVF_DIM..(gu + 1) * IVF_DIM];
                        c_scores.clear();
                        for c_idx in 0..n_clusters {
                            let s = dot64(ei, &c_ref[c_idx * IVF_DIM..(c_idx + 1) * IVF_DIM]);
                            c_scores.push((s, c_idx));
                        }
                        c_scores.select_nth_unstable_by(n_probe - 1, |a, b| {
                            b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                        });
                        top.clear();
                        for &(_, c_idx) in &c_scores[..n_probe] {
                            for &lv in &b_ref[c_idx] {
                                if lv == lu {
                                    continue;
                                }
                                let gv = nodes[lv];
                                // Cheap 64-d IVF prefilter before exact distance.
                                if dot64(ei, &ds.ivf_vec[gv * IVF_DIM..(gv + 1) * IVF_DIM]) < 0.40 {
                                    continue;
                                }
                                if let Some(d) = pair_distance(ds, gu, gv, markers) {
                                    insert_topk(&mut top, k, d, lv);
                                }
                            }
                        }
                        sl[li] = top.clone();
                    }
                });
            }
        });

        // One pass of 2-hop NN-descent refinement to recover boundary neighbors.
        let mut reverse: Vec<Vec<usize>> = vec![Vec::new(); m];
        for lu in 0..m {
            for &(_, lv) in &directed[lu] {
                if reverse[lv].len() < k {
                    reverse[lv].push(lu);
                }
            }
        }
        let prev = directed.clone();
        let rev_ref = &reverse;
        let prev_ref = &prev;

        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= m {
                    break;
                }
                let end = (start + chunk).min(m);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut seen: Vec<usize> = Vec::with_capacity(k * 8);
                    for (li, lu) in (start..end).enumerate() {
                        let gu = nodes[lu];
                        let top = &mut sl[li];
                        seen.clear();
                        seen.push(lu);
                        for &(_, lv) in top.iter() {
                            seen.push(lv);
                        }
                        let cur_len = top.len();
                        let mut cand_hops = Vec::with_capacity(k * 2);
                        for idx in 0..cur_len.min(12) {
                            cand_hops.push(top[idx].1);
                        }
                        for &rv in rev_ref[lu].iter().take(12) {
                            cand_hops.push(rv);
                        }
                        for &mid in &cand_hops {
                            for &(_, lv) in prev_ref[mid].iter().take(12) {
                                if seen.contains(&lv) {
                                    continue;
                                }
                                seen.push(lv);
                                if let Some(d) = pair_distance(ds, gu, nodes[lv], markers) {
                                    insert_topk(top, k, d, lv);
                                }
                            }
                        }
                    }
                });
            }
        });
    }

    // Compute self-tuning local bandwidth per node (median distance of retained kNN) and global floor.
    let mut all_d: Vec<f32> = Vec::with_capacity(m * 4);
    let mut local_sigma = vec![0.15f32; m];
    for lu in 0..m {
        let lst = &directed[lu];
        if !lst.is_empty() {
            let mid = lst[lst.len() / 2].0;
            local_sigma[lu] = mid;
            all_d.push(mid);
        }
    }
    let global_sigma = if all_d.is_empty() {
        0.15f32
    } else {
        all_d.sort_unstable_by(|a, b| a.total_cmp(b));
        all_d[all_d.len() / 2].clamp(0.06, 0.35)
    };
    for s in &mut local_sigma {
        *s = (0.5 * (*s) + 0.5 * global_sigma).clamp(0.05, 0.38);
    }

    // Symmetrize into undirected weighted edges with mutual-kNN boost.
    let mut edge_map: HashMap<(usize, usize), (f32, u8)> = HashMap::with_capacity(m * k);
    for lu in 0..m {
        let su = local_sigma[lu];
        for &(dist, lv) in &directed[lu] {
            let sv = local_sigma[lv];
            let denom = (2.0 * su * sv).max(1e-4);
            let w = (-(dist * dist) / denom).exp();
            if w < 1e-4 {
                continue;
            }
            let key = if lu < lv { (lu, lv) } else { (lv, lu) };
            edge_map
                .entry(key)
                .and_modify(|e| {
                    e.0 = e.0.max(w);
                    e.1 = e.1.saturating_add(1);
                })
                .or_insert((w, 1));
        }
    }

    let mut edges: Vec<Edge> = Vec::with_capacity(edge_map.len());
    for ((u, v), (w, cnt)) in edge_map {
        // Mutual kNN edges receive full weight; one-way edges are attenuated.
        let final_w = if cnt >= 2 { w } else { w * 0.60 };
        if final_w > 1e-4 {
            edges.push(Edge { u, v, w: final_w });
        }
    }
    edges.sort_unstable_by(|a, b| a.u.cmp(&b.u).then_with(|| a.v.cmp(&b.v)));
    CsrGraph::from_edges(m, &edges)
}
