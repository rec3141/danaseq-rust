use crate::encoder::{Rng, EMB_DIM};
use crate::features::{FeatureDataset, TNF_DIM};
use std::collections::HashMap;
use std::thread;

#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub u: usize,
    pub v: usize,
    pub w: f32,
}

/// Compact bitset encoding per-contig single-copy markers for O(1) exact conflict detection
/// across arbitrary marker counts without quadratic pair truncation.
pub struct MarkerBitset {
    words_per_contig: usize,
    bits: Vec<u64>,
    has_any: Vec<bool>,
}

impl MarkerBitset {
    pub fn empty(n: usize) -> Self {
        Self {
            words_per_contig: 0,
            bits: Vec::new(),
            has_any: vec![false; n],
        }
    }

    pub fn from_markers(contig_names: &[String], markers: &HashMap<String, Vec<String>>) -> Self {
        let n = contig_names.len();
        if markers.is_empty() || n == 0 {
            return Self::empty(n);
        }
        let mut mk_to_id: HashMap<&str, usize> = HashMap::new();
        for name in contig_names {
            if let Some(ms) = markers.get(name) {
                for m in ms {
                    let next = mk_to_id.len();
                    mk_to_id.entry(m.as_str()).or_insert(next);
                }
            }
        }
        let n_mk = mk_to_id.len();
        if n_mk == 0 {
            return Self::empty(n);
        }
        let words = (n_mk + 63) / 64;
        let mut bits = vec![0u64; n * words];
        let mut has_any = vec![false; n];
        for (ci, name) in contig_names.iter().enumerate() {
            if let Some(ms) = markers.get(name) {
                let row = &mut bits[ci * words..(ci + 1) * words];
                for m in ms {
                    if let Some(&id) = mk_to_id.get(m.as_str()) {
                        row[id >> 6] |= 1u64 << (id & 63);
                        has_any[ci] = true;
                    }
                }
            }
        }
        Self {
            words_per_contig: words,
            bits,
            has_any,
        }
    }

    #[inline]
    pub fn conflicts(&self, i: usize, j: usize) -> bool {
        if self.words_per_contig == 0 || !self.has_any[i] || !self.has_any[j] {
            return false;
        }
        let w = self.words_per_contig;
        let ai = &self.bits[i * w..(i + 1) * w];
        let aj = &self.bits[j * w..(j + 1) * w];
        for k in 0..w {
            if (ai[k] & aj[k]) != 0 {
                return true;
            }
        }
        false
    }
}

#[inline]
fn dot64(a: &[f32], b: &[f32]) -> f32 {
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
fn dot136(a: &[f32], b: &[f32]) -> f32 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0;
    while i < TNF_DIM {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
        i += 4;
    }
    (s0 + s1) + (s2 + s3)
}

/// Computes symmetric depth compatibility in [0, 1] between contigs `i` and `j`.
/// For multi-sample inputs, weights per-sample log-depth divergence by abundance share
/// `(d_i + d_j) / sum(d_i + d_j)` so sparse zero columns do not dilute genuine shifts and
/// trace cross-mapping noise in zero samples does not break true same-genome edges.
#[inline]
pub fn depth_affinity(ds: &FeatureDataset, i: usize, j: usize) -> f32 {
    let ns = ds.n_samples;
    if ns == 0 {
        return 1.0;
    }
    let off_i = i * ns;
    let off_j = j * ns;

    if ns == 1 {
        if ds.has_var {
            let mi = ds.depth_mean[off_i].max(0.05);
            let mj = ds.depth_mean[off_j].max(0.05);
            let vi = ds.depth_var[off_i].max(0.5 * mi + 1.0);
            let vj = ds.depth_var[off_j].max(0.5 * mj + 1.0);
            let dm = mi - mj;
            let dm2 = dm * dm;
            let kl_ij = 0.5 * ((vi + dm2) / vj - 1.0 + (vj / vi).ln());
            let kl_ji = 0.5 * ((vj + dm2) / vi - 1.0 + (vi / vj).ln());
            let sym_kl = (0.5 * (kl_ij + kl_ji)).clamp(0.0, 1.0);
            return 1.0 - sym_kl;
        } else {
            let d = ds.log_depth[off_i] - ds.log_depth[off_j];
            return (-0.5 * d * d / (0.45 * 0.45)).exp();
        }
    }

    let mut dot = 0.0f32;
    let mag_weight = if ds.has_var {
        let mut kl_wsum = 0.0f32;
        let mut w_tot = 0.0f32;
        for s in 0..ns {
            let raw_i = ds.depth_mean[off_i + s];
            let raw_j = ds.depth_mean[off_j + s];
            dot += raw_i * raw_j;
            let ws = raw_i + raw_j;
            if ws > 0.0 {
                let mi = raw_i.max(0.05);
                let mj = raw_j.max(0.05);
                let vi = ds.depth_var[off_i + s].max(0.5 * mi + 1.0);
                let vj = ds.depth_var[off_j + s].max(0.5 * mj + 1.0);
                let dm = mi - mj;
                let dm2 = dm * dm;
                let kl_ij = 0.5 * ((vi + dm2) / vj - 1.0 + (vj / vi).ln());
                let kl_ji = 0.5 * ((vj + dm2) / vi - 1.0 + (vi / vj).ln());
                kl_wsum += ws * (0.5 * (kl_ij + kl_ji)).clamp(0.0, 1.0);
                w_tot += ws;
            }
        }
        if w_tot <= 1e-6 {
            1.0
        } else {
            1.0 - (kl_wsum / w_tot)
        }
    } else {
        let mut wsq_sum = 0.0f32;
        let denom_sum = ds.depth_sum[i] + ds.depth_sum[j];
        for s in 0..ns {
            let raw_i = ds.depth_mean[off_i + s];
            let raw_j = ds.depth_mean[off_j + s];
            dot += raw_i * raw_j;
            let ws = raw_i + raw_j;
            if ws > 0.0 {
                let d = ds.log_depth[off_i + s] - ds.log_depth[off_j + s];
                wsq_sum += ws * d * d;
            }
        }
        if denom_sum <= 1e-6 {
            1.0
        } else {
            let mean_sq = wsq_sum / denom_sum;
            (-0.5 * mean_sq / (0.45 * 0.45)).exp()
        }
    };

    let denom = ds.depth_l2[i] * ds.depth_l2[j];
    let cos = if denom > 1e-12 {
        (dot / denom).clamp(0.0, 1.0)
    } else {
        1.0
    };
    mag_weight * cos * cos
}

/// Deterministic spherical k-means inverted file (IVF) index over L2-normalized 64-d embeddings.
struct SphericalIvf {
    n_cells: usize,
    centroids: Vec<f32>,
    offsets: Vec<usize>,
    members: Vec<usize>,
    packed_emb: Vec<f32>,
}

impl SphericalIvf {
    fn build(emb: &[f32], n: usize, seed: u64, threads: usize) -> Self {
        let n_cells = ((n as f64).sqrt() * 2.0).round().clamp(128.0, 640.0) as usize;
        let n_cells = n_cells.min(n);

        let sub_n = n.min(24_576);
        let mut rng = Rng::from_seed(seed ^ 0x1F2E_3D4C_5B6A_7988);
        let mut sub_idx: Vec<usize> = if sub_n == n {
            (0..n).collect()
        } else {
            let mut v = Vec::with_capacity(sub_n);
            let stride = (n as f64) / (sub_n as f64);
            for i in 0..sub_n {
                v.push(((i as f64) * stride) as usize);
            }
            v
        };
        rng.shuffle(&mut sub_idx);

        let init_pool = sub_n.min(2048);
        let mut centroids = vec![0.0f32; n_cells * EMB_DIM];
        let mut min_sim = vec![-2.0f32; init_pool];
        let first_ci = sub_idx[0];
        centroids[..EMB_DIM].copy_from_slice(&emb[first_ci * EMB_DIM..(first_ci + 1) * EMB_DIM]);
        for p in 0..init_pool {
            let ci = sub_idx[p];
            min_sim[p] = dot64(&emb[ci * EMB_DIM..(ci + 1) * EMB_DIM], &centroids[..EMB_DIM]);
        }
        for c in 1..n_cells {
            let mut worst_p = 0usize;
            let mut worst_s = f32::INFINITY;
            for p in 0..init_pool {
                if min_sim[p] < worst_s {
                    worst_s = min_sim[p];
                    worst_p = p;
                }
            }
            let ci = sub_idx[worst_p];
            let src = &emb[ci * EMB_DIM..(ci + 1) * EMB_DIM];
            centroids[c * EMB_DIM..(c + 1) * EMB_DIM].copy_from_slice(src);
            for p in 0..init_pool {
                let pci = sub_idx[p];
                let s = dot64(&emb[pci * EMB_DIM..(pci + 1) * EMB_DIM], src);
                if s > min_sim[p] {
                    min_sim[p] = s;
                }
            }
        }

        let n_threads = threads.max(1).min(8);
        let mut sub_assign = vec![0usize; sub_n];
        let sub_chunk = (sub_n + n_threads - 1) / n_threads;
        for _iter in 0..8 {
            thread::scope(|sc| {
                let mut rem = sub_assign.as_mut_slice();
                let cent_ref = &centroids;
                let sub_ref = &sub_idx;
                for t in 0..n_threads {
                    let start = t * sub_chunk;
                    if start >= sub_n {
                        break;
                    }
                    let end = (start + sub_chunk).min(sub_n);
                    let (sl, rest) = rem.split_at_mut(end - start);
                    rem = rest;
                    sc.spawn(move || {
                        for (li, p) in (start..end).enumerate() {
                            let ci = sub_ref[p];
                            let ei = &emb[ci * EMB_DIM..(ci + 1) * EMB_DIM];
                            let mut best_c = 0usize;
                            let mut best_s = f32::NEG_INFINITY;
                            for c in 0..n_cells {
                                let s = dot64(ei, &cent_ref[c * EMB_DIM..(c + 1) * EMB_DIM]);
                                if s > best_s {
                                    best_s = s;
                                    best_c = c;
                                }
                            }
                            sl[li] = best_c;
                        }
                    });
                }
            });

            let mut sums = vec![0.0f32; n_cells * EMB_DIM];
            let mut counts = vec![0usize; n_cells];
            for (p, &c) in sub_assign.iter().enumerate() {
                counts[c] += 1;
                let ci = sub_idx[p];
                let src = &emb[ci * EMB_DIM..(ci + 1) * EMB_DIM];
                let dst = &mut sums[c * EMB_DIM..(c + 1) * EMB_DIM];
                for d in 0..EMB_DIM {
                    dst[d] += src[d];
                }
            }
            for c in 0..n_cells {
                if counts[c] > 0 {
                    let row = &sums[c * EMB_DIM..(c + 1) * EMB_DIM];
                    let norm = dot64(row, row).sqrt();
                    if norm > 1e-8 {
                        let inv = 1.0 / norm;
                        let dst = &mut centroids[c * EMB_DIM..(c + 1) * EMB_DIM];
                        for d in 0..EMB_DIM {
                            dst[d] = row[d] * inv;
                        }
                    }
                }
            }
        }

        let mut assign = vec![0usize; n];
        let chunk = (n + n_threads - 1) / n_threads;
        thread::scope(|sc| {
            let mut rem = assign.as_mut_slice();
            let cent_ref = &centroids;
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
                        let mut best_c = 0usize;
                        let mut best_s = f32::NEG_INFINITY;
                        for c in 0..n_cells {
                            let s = dot64(ei, &cent_ref[c * EMB_DIM..(c + 1) * EMB_DIM]);
                            if s > best_s {
                                best_s = s;
                                best_c = c;
                            }
                        }
                        sl[li] = best_c;
                    }
                });
            }
        });

        let mut counts = vec![0usize; n_cells];
        for &c in &assign {
            counts[c] += 1;
        }
        let mut offsets = vec![0usize; n_cells + 1];
        for c in 0..n_cells {
            offsets[c + 1] = offsets[c] + counts[c];
        }
        let mut members = vec![0usize; n];
        let mut packed_emb = vec![0.0f32; n * EMB_DIM];
        let mut cursor = offsets[..n_cells].to_vec();
        for i in 0..n {
            let c = assign[i];
            let pos = cursor[c];
            members[pos] = i;
            packed_emb[pos * EMB_DIM..(pos + 1) * EMB_DIM]
                .copy_from_slice(&emb[i * EMB_DIM..(i + 1) * EMB_DIM]);
            cursor[c] += 1;
        }

        Self {
            n_cells,
            centroids,
            offsets,
            members,
            packed_emb,
        }
    }
}

#[inline]
fn eval_candidate(
    ds: &FeatureDataset,
    marker_bits: &MarkerBitset,
    i: usize,
    ti: &[f32],
    j: usize,
    s_emb: f32,
) -> Option<f32> {
    if s_emb <= 0.50 {
        return None;
    }
    if marker_bits.conflicts(i, j) {
        return None;
    }
    let s_depth = depth_affinity(ds, i, j);
    let min_depth = if ds.n_samples > 1 { 0.15 } else { 0.10 };
    if s_depth <= min_depth {
        return None;
    }
    let tj = &ds.tnf_norm[j * TNF_DIM..(j + 1) * TNF_DIM];
    let s_tnf = dot136(ti, tj);
    if s_tnf <= 0.20 {
        return None;
    }
    let comb = (0.75 * s_emb + 0.25 * s_tnf).clamp(0.0, 1.0);
    let w = comb * comb * s_depth;
    if w > 0.15 {
        Some(w)
    } else {
        None
    }
}

/// Builds a symmetric kNN affinity graph in the learned 64-d embedding space weighted by
/// raw TNF agreement and depth similarity, with mutual-kNN boosting and exact O(1) marker-conflict pruning.
/// Uses exact search for N <= 10,000 and deterministic spherical k-means IVF for larger assemblies.
pub fn build_knn_graph(
    ds: &FeatureDataset,
    emb: &[f32],
    k_neighbors: usize,
    marker_bits: &MarkerBitset,
    seed: u64,
    threads: usize,
) -> Vec<Edge> {
    let n = ds.n_contigs;
    if n < 2 || k_neighbors == 0 {
        return Vec::new();
    }
    let k = k_neighbors.min(n - 1);

    let mut directed: Vec<Vec<(usize, f32)>> = vec![Vec::new(); n];
    let n_threads = threads.max(1).min(n);
    let chunk = (n + n_threads - 1) / n_threads;

    if n <= 10_000 {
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
                    let mut scores: Vec<(f32, usize)> = Vec::with_capacity(n);
                    for (li, i) in (start..end).enumerate() {
                        let ei = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
                        let ti = &ds.tnf_norm[i * TNF_DIM..(i + 1) * TNF_DIM];
                        scores.clear();

                        for j in 0..n {
                            if j == i {
                                continue;
                            }
                            let s_emb = dot64(ei, &emb[j * EMB_DIM..(j + 1) * EMB_DIM]);
                            if let Some(w) = eval_candidate(ds, marker_bits, i, ti, j, s_emb) {
                                scores.push((w, j));
                            }
                        }

                        if scores.len() > k {
                            scores.select_nth_unstable_by(k, |a, b| {
                                b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                            });
                            scores.truncate(k);
                        }
                        scores.sort_unstable_by(|a, b| {
                            b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                        });
                        sl[li] = scores.iter().map(|&(w, j)| (j, w)).collect();
                    }
                });
            }
        });
    } else {
        let ivf = SphericalIvf::build(emb, n, seed, n_threads);
        let base_probe = (22usize + k / 20).min(ivf.n_cells);
        let max_probe = (40usize + k / 10).min(ivf.n_cells);

        thread::scope(|sc| {
            let mut rem = directed.as_mut_slice();
            let ivf_ref = &ivf;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (sl, rest) = rem.split_at_mut(end - start);
                rem = rest;
                sc.spawn(move || {
                    let mut cell_scores: Vec<(f32, usize)> = Vec::with_capacity(ivf_ref.n_cells);
                    let mut scores: Vec<(f32, usize)> = Vec::with_capacity(512);
                    for (li, i) in (start..end).enumerate() {
                        let ei = &emb[i * EMB_DIM..(i + 1) * EMB_DIM];
                        let ti = &ds.tnf_norm[i * TNF_DIM..(i + 1) * TNF_DIM];

                        cell_scores.clear();
                        for c in 0..ivf_ref.n_cells {
                            let s = dot64(ei, &ivf_ref.centroids[c * EMB_DIM..(c + 1) * EMB_DIM]);
                            cell_scores.push((s, c));
                        }
                        cell_scores.select_nth_unstable_by(max_probe.saturating_sub(1), |a, b| {
                            b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                        });
                        let top = &mut cell_scores[..max_probe];
                        top.sort_unstable_by(|a, b| {
                            b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                        });

                        scores.clear();
                        for (rank, &(csim, c)) in top.iter().enumerate() {
                            if rank >= base_probe && csim < 0.65 {
                                break;
                            }
                            let c0 = ivf_ref.offsets[c];
                            let c1 = ivf_ref.offsets[c + 1];
                            for pos in c0..c1 {
                                let j = ivf_ref.members[pos];
                                if j == i {
                                    continue;
                                }
                                let s_emb = dot64(
                                    ei,
                                    &ivf_ref.packed_emb[pos * EMB_DIM..(pos + 1) * EMB_DIM],
                                );
                                if let Some(w) = eval_candidate(ds, marker_bits, i, ti, j, s_emb) {
                                    scores.push((w, j));
                                }
                            }
                        }

                        if scores.len() > k {
                            scores.select_nth_unstable_by(k, |a, b| {
                                b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                            });
                            scores.truncate(k);
                        }
                        scores.sort_unstable_by(|a, b| {
                            b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                        });
                        sl[li] = scores.iter().map(|&(w, j)| (j, w)).collect();
                    }
                });
            }
        });
    }

    // Symmetrize: mutual kNN edges retain full weight; one-way edges are attenuated to suppress hubs.
    let mut edge_map: HashMap<(usize, usize), (f32, u8)> = HashMap::with_capacity(n * k / 2);
    for (u, nbrs) in directed.iter().enumerate() {
        for &(v, w) in nbrs {
            let key = if u < v { (u, v) } else { (v, u) };
            let entry = edge_map.entry(key).or_insert((0.0, 0));
            entry.0 += w;
            entry.1 += 1;
        }
    }

    let mut edges: Vec<Edge> = Vec::with_capacity(edge_map.len());
    for ((u, v), (w_sum, count)) in edge_map {
        let w = if count == 2 {
            0.5 * w_sum
        } else {
            0.25 * w_sum
        };
        if w > 0.15 {
            edges.push(Edge { u, v, w });
        }
    }
    edges.sort_unstable_by(|a, b| a.u.cmp(&b.u).then_with(|| a.v.cmp(&b.v)));
    edges
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::build_features_from_precomputed;

    #[test]
    fn multi_sample_active_depth_separates_sparse_disjoint_genomes() {
        let n = 2;
        let ns = 20;
        let raw_tnf = vec![0.0f32; n * TNF_DIM];
        let lengths = vec![5000, 5000];
        let mut depth_mean = vec![0.0f32; n * ns];
        depth_mean[0] = 20.0;
        depth_mean[1] = 15.0;
        depth_mean[ns + 2] = 20.0;
        depth_mean[ns + 3] = 15.0;
        let depth_var = vec![0.0f32; n * ns];
        let ds = build_features_from_precomputed(
            raw_tnf, &lengths, ns, false, depth_mean, depth_var, 4000, 42,
        );
        let aff = depth_affinity(&ds, 0, 1);
        assert!(aff < 0.01, "disjoint-sample genomes must have near-zero affinity, got {}", aff);
    }

    #[test]
    fn multi_sample_active_depth_separates_scale_shifted_sparse_genomes() {
        let n = 2;
        let ns = 20;
        let raw_tnf = vec![0.0f32; n * TNF_DIM];
        let lengths = vec![5000, 5000];
        let mut depth_mean = vec![0.0f32; n * ns];
        depth_mean[0] = 10.0;
        depth_mean[1] = 10.0;
        depth_mean[ns] = 10.0;
        depth_mean[ns + 1] = 2.0;
        let depth_var = vec![0.0f32; n * ns];
        let ds = build_features_from_precomputed(
            raw_tnf, &lengths, ns, false, depth_mean, depth_var, 4000, 42,
        );
        let aff = depth_affinity(&ds, 0, 1);
        assert!(aff < 0.05, "5x depth shift on active sample must strongly decay affinity, got {}", aff);
    }

    #[test]
    fn multi_sample_wlog_resists_trace_noise_in_zero_sample() {
        // Same genome at ~32x in samples 0 and 1, with 0.7x trace cross-mapping noise in sample 2.
        let n = 2;
        let ns = 20;
        let raw_tnf = vec![0.0f32; n * TNF_DIM];
        let lengths = vec![100_000, 100_000];
        let mut depth_mean = vec![0.0f32; n * ns];
        depth_mean[0] = 31.0;
        depth_mean[1] = 31.2;
        depth_mean[2] = 0.7;
        depth_mean[ns] = 32.8;
        depth_mean[ns + 1] = 33.0;
        let depth_var = vec![0.0f32; n * ns];
        let ds = build_features_from_precomputed(
            raw_tnf, &lengths, ns, false, depth_mean, depth_var, 4000, 42,
        );
        let aff = depth_affinity(&ds, 0, 1);
        assert!(aff > 0.90, "trace noise in zero sample must not break same-genome affinity, got {}", aff);
    }

    #[test]
    fn marker_bitset_detects_exact_conflicts() {
        let names = vec!["c0".to_string(), "c1".to_string(), "c2".to_string()];
        let mut mk = HashMap::new();
        mk.insert("c0".to_string(), vec!["PF001".to_string(), "PF002".to_string()]);
        mk.insert("c1".to_string(), vec!["PF002".to_string(), "PF003".to_string()]);
        mk.insert("c2".to_string(), vec!["PF004".to_string()]);
        let bs = MarkerBitset::from_markers(&names, &mk);
        assert!(bs.conflicts(0, 1));
        assert!(!bs.conflicts(0, 2));
        assert!(!bs.conflicts(1, 2));
    }
}
