use std::collections::{HashMap, HashSet};

use crate::features::TNF_DIM;
use crate::linalg::{kmeans_pp_weighted, sq_dist, top_right_singular_vectors};
use crate::markers::MarkerScratch;
use crate::workspace::Workspace;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PeelFeatureMode {
    Depth,
    DepthTnf,
    TnfGc,
}

impl PeelFeatureMode {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Depth => "depth",
            Self::DepthTnf => "depth_tnf",
            Self::TnfGc => "tnf_gc",
        }
    }
}

#[derive(Debug, Clone)]
pub struct PeelSplitRecord {
    pub round: usize,
    pub parent_bin: String,
    pub source: String,
    pub mode: String,
    pub tag: String,
    pub peeled_bins: Vec<String>,
}

#[derive(Debug, Clone, Default)]
pub struct PeelSummary {
    pub rounds_run: usize,
    pub n_splits: usize,
    pub n_anchor_splits: usize,
    pub n_unseeded_splits: usize,
    pub n_mega_splits: usize,
    pub peeled_bin_ids: Vec<String>,
    pub splits: Vec<PeelSplitRecord>,
}

/// Builds the observable feature matrix (`n x dim`, row-major) for recursive chimera peeling,
/// matching `v4_rescue.py:_build_peel_features`.
pub fn build_peel_features(
    ws: &Workspace,
    arr: &[u32],
    mode: PeelFeatureMode,
) -> (usize, Vec<f64>) {
    let n = arr.len();
    let ns = ws.n_samples;

    if ns > 1 && matches!(mode, PeelFeatureMode::Depth | PeelFeatureMode::DepthTnf) {
        let mut active: Vec<usize> = Vec::with_capacity(ns);
        for s in 0..ns {
            let mut cnt = 0usize;
            for &cid in arr {
                if ws.log_depths_row(cid)[s] > 0.3 {
                    cnt += 1;
                }
            }
            if (cnt as f64) / (n.max(1) as f64) >= 0.05 {
                active.push(s);
            }
        }
        if active.is_empty() {
            active.extend(0..ns);
        }
        let na = active.len();

        if mode == PeelFeatureMode::Depth {
            let dim = 2 * na + 1;
            let mut out = vec![0.0f64; n * dim];
            for (i, &cid) in arr.iter().enumerate() {
                let ld = ws.log_depths_row(cid);
                let mut row_s = 0.0f64;
                for (a_i, &s) in active.iter().enumerate() {
                    let v = ld[s] as f64;
                    out[i * dim + a_i] = v;
                    row_s += v;
                }
                let denom = row_s.max(1e-6);
                for a_i in 0..na {
                    out[i * dim + na + a_i] = (out[i * dim + a_i] / denom) * 2.5;
                }
                out[i * dim + 2 * na] = ws.total_depth_l2[cid as usize] * 0.8;
            }
            return (dim, out);
        }

        // Depth + TNF PCA(10) + GC.
        let (kp, tp) = compute_tnf_pca_standardized(ws, arr, 10, 0.45);
        let gc_z = compute_gc_standardized(ws, arr, 0.6);
        let dim = 2 * na + 1 + kp + 1;
        let mut out = vec![0.0f64; n * dim];
        for (i, &cid) in arr.iter().enumerate() {
            let ld = ws.log_depths_row(cid);
            let mut row_s = 0.0f64;
            for (a_i, &s) in active.iter().enumerate() {
                let v = ld[s] as f64;
                out[i * dim + a_i] = v;
                row_s += v;
            }
            let denom = row_s.max(1e-6);
            for a_i in 0..na {
                out[i * dim + na + a_i] = (out[i * dim + a_i] / denom) * 2.5;
            }
            out[i * dim + 2 * na] = ws.total_depth_l2[cid as usize] * 0.8;
            let tp_off = 2 * na + 1;
            for p in 0..kp {
                out[i * dim + tp_off + p] = tp[i * kp + p];
            }
            out[i * dim + tp_off + kp] = gc_z[i];
        }
        return (dim, out);
    }

    // TNF PCA(12) + GC + standardized total log2-depth.
    let (kp, tp) = compute_tnf_pca_standardized(ws, arr, 12, 1.0);
    let gc_z = compute_gc_standardized(ws, arr, 1.5);
    let mut tot_mean = 0.0f64;
    for &cid in arr {
        tot_mean += ws.total_depth_l2[cid as usize];
    }
    tot_mean /= n.max(1) as f64;
    let mut tot_var = 0.0f64;
    for &cid in arr {
        let d = ws.total_depth_l2[cid as usize] - tot_mean;
        tot_var += d * d;
    }
    let tot_std = (tot_var / (n.max(1) as f64)).sqrt().max(0.1);

    let dim = kp + 2;
    let mut out = vec![0.0f64; n * dim];
    for (i, &cid) in arr.iter().enumerate() {
        for p in 0..kp {
            out[i * dim + p] = tp[i * kp + p];
        }
        out[i * dim + kp] = gc_z[i];
        out[i * dim + kp + 1] = ((ws.total_depth_l2[cid as usize] - tot_mean) / tot_std) * 1.2;
    }
    (dim, out)
}

fn compute_tnf_pca_standardized(
    ws: &Workspace,
    arr: &[u32],
    max_kp: usize,
    scale: f64,
) -> (usize, Vec<f64>) {
    let n = arr.len();
    let mut mean = [0.0f64; TNF_DIM];
    for &cid in arr {
        let row = ws.tnf_clr_row(cid);
        for j in 0..TNF_DIM {
            mean[j] += row[j] as f64;
        }
    }
    let inv_n = 1.0 / (n.max(1) as f64);
    for j in 0..TNF_DIM {
        mean[j] *= inv_n;
    }
    let mut tc = vec![0.0f64; n * TNF_DIM];
    for (i, &cid) in arr.iter().enumerate() {
        let row = ws.tnf_clr_row(cid);
        let dst = &mut tc[i * TNF_DIM..(i + 1) * TNF_DIM];
        for j in 0..TNF_DIM {
            dst[j] = (row[j] as f64) - mean[j];
        }
    }
    let (kp, vt) = top_right_singular_vectors(&tc, n, TNF_DIM, max_kp);
    if kp == 0 {
        return (0, Vec::new());
    }

    let mut tp = vec![0.0f64; n * kp];
    let mut col_mean = vec![0.0f64; kp];
    for i in 0..n {
        let x_row = &tc[i * TNF_DIM..(i + 1) * TNF_DIM];
        for p in 0..kp {
            let v_row = &vt[p * TNF_DIM..(p + 1) * TNF_DIM];
            let mut dot = 0.0f64;
            for j in 0..TNF_DIM {
                dot += x_row[j] * v_row[j];
            }
            tp[i * kp + p] = dot;
            col_mean[p] += dot;
        }
    }
    for p in 0..kp {
        col_mean[p] *= inv_n;
    }
    let mut col_std = vec![0.0f64; kp];
    for i in 0..n {
        for p in 0..kp {
            let d = tp[i * kp + p] - col_mean[p];
            col_std[p] += d * d;
        }
    }
    for p in 0..kp {
        col_std[p] = (col_std[p] * inv_n).sqrt().max(1e-6);
    }
    for i in 0..n {
        for p in 0..kp {
            tp[i * kp + p] = (tp[i * kp + p] / col_std[p]) * scale;
        }
    }
    (kp, tp)
}

fn compute_gc_standardized(ws: &Workspace, arr: &[u32], scale: f64) -> Vec<f64> {
    let n = arr.len();
    let inv_n = 1.0 / (n.max(1) as f64);
    let mut mean = 0.0f64;
    for &cid in arr {
        mean += ws.gc[cid as usize] as f64;
    }
    mean *= inv_n;
    let mut var = 0.0f64;
    for &cid in arr {
        let d = (ws.gc[cid as usize] as f64) - mean;
        var += d * d;
    }
    let std = (var * inv_n).sqrt().max(0.01);
    arr.iter()
        .map(|&cid| (((ws.gc[cid as usize] as f64) - mean) / std) * scale)
        .collect()
}

/// Requires at least one observable physical divergence between a peeled daughter and remainder,
/// matching `v4_rescue.py:_physically_separated`.
pub fn physically_separated(ws: &Workspace, sub: &[u32], rem: &[u32]) -> bool {
    if sub.len() <= 1 || rem.is_empty() {
        return true;
    }
    let mut sum_wd = 0.0f64;
    let mut sum_wr = 0.0f64;
    for &c in sub {
        sum_wd += ws.lengths[c as usize] as f64;
    }
    for &c in rem {
        sum_wr += ws.lengths[c as usize] as f64;
    }
    let inv_wd = 1.0 / sum_wd.max(1.0);
    let inv_wr = 1.0 / sum_wr.max(1.0);

    // 1. Length-weighted TNF cosine between daughter and remainder.
    let mut cd = [0.0f64; TNF_DIM];
    let mut cr = [0.0f64; TNF_DIM];
    for &c in sub {
        let w = (ws.lengths[c as usize] as f64) * inv_wd;
        let row = ws.tnf_norm_row(c);
        for j in 0..TNF_DIM {
            cd[j] += w * (row[j] as f64);
        }
    }
    for &c in rem {
        let w = (ws.lengths[c as usize] as f64) * inv_wr;
        let row = ws.tnf_norm_row(c);
        for j in 0..TNF_DIM {
            cr[j] += w * (row[j] as f64);
        }
    }
    let cd_n = cd.iter().map(|x| x * x).sum::<f64>().sqrt();
    let cr_n = cr.iter().map(|x| x * x).sum::<f64>().sqrt();
    if cd_n > 0.0 && cr_n > 0.0 {
        let mut dot = 0.0f64;
        for j in 0..TNF_DIM {
            dot += (cd[j] / cd_n) * (cr[j] / cr_n);
        }
        if dot < 0.988 {
            return true;
        }
    }

    // 2. Length-weighted GC divergence.
    let mut gc_d = 0.0f64;
    let mut gc_r = 0.0f64;
    for &c in sub {
        gc_d += (ws.lengths[c as usize] as f64) * inv_wd * (ws.gc[c as usize] as f64);
    }
    for &c in rem {
        gc_r += (ws.lengths[c as usize] as f64) * inv_wr * (ws.gc[c as usize] as f64);
    }
    if (gc_d - gc_r).abs() >= 0.010 {
        return true;
    }

    // 3. Length-weighted total log2-depth divergence.
    let mut tot_d = 0.0f64;
    let mut tot_r = 0.0f64;
    for &c in sub {
        tot_d += (ws.lengths[c as usize] as f64) * inv_wd * ws.total_depth_l2[c as usize];
    }
    for &c in rem {
        tot_r += (ws.lengths[c as usize] as f64) * inv_wr * ws.total_depth_l2[c as usize];
    }
    if (tot_d - tot_r).abs() >= 0.35 {
        return true;
    }

    // 4. Multi-sample depth profile RMS and Pearson correlation divergence.
    if ws.n_samples > 1 {
        let ns = ws.n_samples;
        let mut prof_d = vec![0.0f64; ns];
        let mut prof_r = vec![0.0f64; ns];
        for &c in sub {
            let w = (ws.lengths[c as usize] as f64) * inv_wd;
            let ld = ws.log_depths_row(c);
            for s in 0..ns {
                prof_d[s] += w * (ld[s] as f64);
            }
        }
        for &c in rem {
            let w = (ws.lengths[c as usize] as f64) * inv_wr;
            let ld = ws.log_depths_row(c);
            for s in 0..ns {
                prof_r[s] += w * (ld[s] as f64);
            }
        }
        let mut rms2 = 0.0f64;
        for s in 0..ns {
            let diff = prof_d[s] - prof_r[s];
            rms2 += diff * diff;
        }
        let profile_rms = (rms2 / (ns as f64)).sqrt();
        if profile_rms >= 0.28 {
            return true;
        }
        let mean_d = prof_d.iter().sum::<f64>() / (ns as f64);
        let mean_r = prof_r.iter().sum::<f64>() / (ns as f64);
        let sd_d = (prof_d.iter().map(|&x| (x - mean_d).powi(2)).sum::<f64>() / (ns as f64)).sqrt();
        let sd_r = (prof_r.iter().map(|&x| (x - mean_r).powi(2)).sum::<f64>() / (ns as f64)).sqrt();
        if sd_d > 1e-6 && sd_r > 1e-6 {
            let mut corr = 0.0f64;
            for s in 0..ns {
                corr += ((prof_d[s] - mean_d) / sd_d) * ((prof_r[s] - mean_r) / sd_r);
            }
            corr /= ns as f64;
            if corr < 0.92 {
                return true;
            }
        } else if sd_d > 1e-6 || sd_r > 1e-6 {
            return true;
        }
    }

    false
}

/// Evaluates a candidate cluster partition, returning `(score, clean_groups)` with exact
/// short-circuited quality, coherence, and physical separation gates.
fn evaluate_peel_partition(
    ws: &Workspace,
    arr: &[u32],
    labels: &[usize],
    k: usize,
    tag_prefix: &str,
    min_bin_bp: u64,
    scratch: &mut MarkerScratch,
) -> (f64, Vec<(String, Vec<u32>)>) {
    let n_total = arr.len();
    let mut clean_groups: Vec<(String, Vec<u32>)> = Vec::new();
    let mut score = 0.0f64;
    let mut sub = Vec::new();
    let mut rem = Vec::new();

    for j in 0..k {
        sub.clear();
        let mut total_bp = 0u64;
        for (pos, &cid) in arr.iter().enumerate() {
            if labels[pos] == j {
                sub.push(cid);
                total_bp += ws.lengths[cid as usize] as u64;
            }
        }
        if sub.is_empty() || sub.len() == n_total || total_bp < min_bin_bp {
            continue;
        }
        let ms = ws.score_markers(&sub, scratch);
        if ms.completeness < 50.0 || ms.contamination > 5.0 {
            continue;
        }
        if sub.len() > 1 {
            let (tnf_cos_mean, cov_corr_mean) = ws.compute_coherence_fast(&sub);
            if tnf_cos_mean < 0.93 {
                continue;
            }
            if ws.n_samples > 1 {
                if let Some(cc) = cov_corr_mean {
                    if cc < 0.80 {
                        continue;
                    }
                }
            }
            rem.clear();
            for (pos, &cid) in arr.iter().enumerate() {
                if labels[pos] != j {
                    rem.push(cid);
                }
            }
            if !rem.is_empty() && !physically_separated(ws, &sub, &rem) {
                continue;
            }
        }
        clean_groups.push((format!("{}_c{}", tag_prefix, j), sub.clone()));
        score += (if ms.completeness >= 90.0 {
            300.0
        } else {
            120.0
        }) + ms.completeness
            - 5.0 * ms.contamination;
    }

    (score, clean_groups)
}

type PeelProposal = (f64, PeelFeatureMode, String, Vec<(String, Vec<u32>)>);

/// Marker-conflict anchor Voronoi EM peeling (`v4_rescue.py:_find_anchor_peel`).
fn find_anchor_peel(
    ws: &Workspace,
    arr: &[u32],
    parent_domain_idx: usize,
    min_bin_bp: u64,
    scratch: &mut MarkerScratch,
) -> Option<PeelProposal> {
    let n = arr.len();
    let mut pos_of: HashMap<u32, usize> = HashMap::with_capacity(n * 2);
    for (i, &cid) in arr.iter().enumerate() {
        pos_of.insert(cid, i);
    }

    let mut m_to_ctgs: HashMap<u16, Vec<u32>> = HashMap::new();
    let mut seen_in_ctg: HashSet<u16> = HashSet::new();
    for &cid in arr {
        seen_in_ctg.clear();
        for &mid in ws.markers.slice(cid) {
            if ws.marker_model.marker_in_domain(parent_domain_idx, mid) && seen_in_ctg.insert(mid) {
                m_to_ctgs.entry(mid).or_default().push(cid);
            }
        }
    }

    // (k, median_len, min_len, marker_name, long_ctgs)
    let mut cand_markers: Vec<(usize, u32, u32, String, Vec<u32>)> = Vec::new();
    for &min_len in &[25_000u32, 10_000u32] {
        for (&mid, clist) in &m_to_ctgs {
            let long_ctgs: Vec<u32> = clist
                .iter()
                .copied()
                .filter(|&c| ws.lengths[c as usize] >= min_len)
                .collect();
            if long_ctgs.len() >= 2 {
                let mut lens: Vec<u32> = long_ctgs
                    .iter()
                    .map(|&c| ws.lengths[c as usize])
                    .collect();
                lens.sort_unstable();
                let med_len = if lens.len() % 2 == 1 {
                    lens[lens.len() / 2]
                } else {
                    ((lens[lens.len() / 2 - 1] as u64 + lens[lens.len() / 2] as u64) / 2) as u32
                };
                let min_l = lens[0];
                cand_markers.push((
                    long_ctgs.len(),
                    med_len,
                    min_l,
                    ws.marker_model.id_to_marker[mid as usize].clone(),
                    long_ctgs,
                ));
            }
        }
        if !cand_markers.is_empty() {
            break;
        }
    }
    if cand_markers.is_empty() {
        return None;
    }

    // Sort descending by (k, med_len, min_len, marker_name).
    cand_markers.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| b.1.cmp(&a.1))
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| b.3.cmp(&a.3))
    });

    let mut tried = Vec::with_capacity(12);
    let mut seen_k: HashMap<usize, usize> = HashMap::new();
    for item in cand_markers {
        let entry = seen_k.entry(item.0).or_insert(0);
        if *entry < 3 && tried.len() < 12 {
            *entry += 1;
            tried.push(item);
        }
    }

    let modes: &[PeelFeatureMode] = if ws.n_samples > 1 {
        &[
            PeelFeatureMode::Depth,
            PeelFeatureMode::DepthTnf,
            PeelFeatureMode::TnfGc,
        ]
    } else {
        &[PeelFeatureMode::TnfGc]
    };

    let weights: Vec<f64> = arr.iter().map(|&c| ws.lengths[c as usize] as f64).collect();
    let mut best: Option<PeelProposal> = None;

    for &mode in modes {
        let (dim, x_mat) = build_peel_features(ws, arr, mode);
        if dim == 0 {
            continue;
        }
        for (k, _med_l, _min_l, mk, anchors) in &tried {
            let k = *k;
            let mut centroids = vec![0.0f64; k * dim];
            for (j, &anc_cid) in anchors.iter().enumerate() {
                let p = pos_of[&anc_cid];
                centroids[j * dim..(j + 1) * dim].copy_from_slice(&x_mat[p * dim..(p + 1) * dim]);
            }

            let mut labels = vec![0usize; n];
            let mut new_labels = vec![0usize; n];
            let mut c_sums = vec![0.0f64; k * dim];
            let mut c_w = vec![0.0f64; k];

            for it in 0..5 {
                for i in 0..n {
                    let xi = &x_mat[i * dim..(i + 1) * dim];
                    let mut best_c = 0usize;
                    let mut best_d = f64::INFINITY;
                    for j in 0..k {
                        let d2 = sq_dist(xi, &centroids[j * dim..(j + 1) * dim]);
                        if d2 < best_d {
                            best_d = d2;
                            best_c = j;
                        }
                    }
                    new_labels[i] = best_c;
                }
                if it > 0 && new_labels == labels {
                    break;
                }
                labels.copy_from_slice(&new_labels);

                c_sums.fill(0.0);
                c_w.fill(0.0);
                for i in 0..n {
                    let c = labels[i];
                    let wi = weights[i];
                    c_w[c] += wi;
                    let xi = &x_mat[i * dim..(i + 1) * dim];
                    let cs = &mut c_sums[c * dim..(c + 1) * dim];
                    for d_i in 0..dim {
                        cs[d_i] += wi * xi[d_i];
                    }
                }
                for j in 0..k {
                    if c_w[j] > 0.0 {
                        let inv = 1.0 / c_w[j];
                        for d_i in 0..dim {
                            centroids[j * dim + d_i] = c_sums[j * dim + d_i] * inv;
                        }
                    }
                }
            }

            let tag_prefix = format!("anc_{}_{}", mode.as_str(), mk);
            let (score, clean_groups) =
                evaluate_peel_partition(ws, arr, &labels, k, &tag_prefix, min_bin_bp, scratch);
            if !clean_groups.is_empty() && best.as_ref().map_or(true, |b| score > b.0) {
                best = Some((score, mode, mk.clone(), clean_groups));
            }
        }
    }

    best
}

/// Counts unique rounded feature rows (matching `len(np.unique(np.round(x_mat, 6), axis=0))`).
fn count_unique_rows(x_mat: &[f64], n: usize, dim: usize) -> usize {
    let mut seen: HashSet<Vec<i64>> = HashSet::with_capacity(n);
    for i in 0..n {
        let row: Vec<i64> = x_mat[i * dim..(i + 1) * dim]
            .iter()
            .map(|&v| (v * 1_000_000.0).round() as i64)
            .collect();
        seen.insert(row);
    }
    seen.len()
}

/// Fallback length-weighted KMeans++ peeling (`v4_rescue.py:_find_unseeded_peel`).
fn find_unseeded_peel(
    ws: &Workspace,
    arr: &[u32],
    parent_contam: f64,
    min_bin_bp: u64,
    seed: u64,
    scratch: &mut MarkerScratch,
) -> Option<PeelProposal> {
    let n = arr.len();
    let max_k = 8usize
        .min(3usize.max(((parent_contam / 80.0) as usize) + 2))
        .min(n / 2);
    if max_k < 2 {
        return None;
    }

    let modes: &[PeelFeatureMode] = if ws.n_samples > 1 {
        &[
            PeelFeatureMode::Depth,
            PeelFeatureMode::DepthTnf,
            PeelFeatureMode::TnfGc,
        ]
    } else {
        &[PeelFeatureMode::TnfGc]
    };

    let weights: Vec<f64> = arr.iter().map(|&c| ws.lengths[c as usize] as f64).collect();
    let mut best: Option<PeelProposal> = None;

    for &mode in modes {
        let (dim, x_mat) = build_peel_features(ws, arr, mode);
        if dim == 0 {
            continue;
        }
        let n_unique = count_unique_rows(&x_mat, n, dim);
        for k in 2..=max_k {
            if k > n_unique {
                continue;
            }
            let labels = kmeans_pp_weighted(&x_mat, n, dim, &weights, k, 2, 20, seed);
            let tag_prefix = format!("km_{}_k{}", mode.as_str(), k);
            let (score, clean_groups) =
                evaluate_peel_partition(ws, arr, &labels, k, &tag_prefix, min_bin_bp, scratch);
            if !clean_groups.is_empty() && best.as_ref().map_or(true, |b| score > b.0) {
                best = Some((score, mode, format!("k{}", k), clean_groups));
            }
        }
    }

    best
}

enum BinPeelDecision {
    Unpeelable,
    Split {
        source: &'static str,
        mode: String,
        tag: String,
        groups: Vec<(String, Vec<u32>)>,
    },
}

fn compute_single_bin_peel(
    ws: &Workspace,
    arr: &[u32],
    parent_domain_idx: usize,
    parent_contam: f64,
    min_bin_bp: u64,
    enable_unseeded_fallback: bool,
    seed: u64,
    scratch: &mut MarkerScratch,
) -> BinPeelDecision {
    let mut res: Option<PeelProposal> = None;
    let mut source: &'static str = "";

    if arr.len() >= 4 {
        res = find_anchor_peel(ws, arr, parent_domain_idx, min_bin_bp, scratch);
        if res.is_some() {
            source = "anchor";
        } else if enable_unseeded_fallback {
            res = find_unseeded_peel(ws, arr, parent_contam, min_bin_bp, seed, scratch);
            if res.is_some() {
                source = "unseeded";
            }
        }
    }

    if let Some((_, mode, tag, clean_groups)) = res {
        let claimed_count: usize = clean_groups.iter().map(|(_, g)| g.len()).sum();
        if clean_groups.len() == 1 && claimed_count == arr.len() {
            return BinPeelDecision::Unpeelable;
        }
        return BinPeelDecision::Split {
            source,
            mode: mode.as_str().to_owned(),
            tag,
            groups: clean_groups,
        };
    }

    // Single-mega contig fallback (>= 400 kb, C >= 50%, X <= 5%).
    if arr.len() >= 2 {
        let mut by_len: Vec<u32> = arr.to_vec();
        by_len.sort_unstable_by(|&a, &b| {
            ws.lengths[b as usize]
                .cmp(&ws.lengths[a as usize])
                .then_with(|| a.cmp(&b))
        });
        for &cid in by_len.iter().take(5) {
            if ws.lengths[cid as usize] < 400_000 {
                break;
            }
            let ms = ws.score_markers(&[cid], scratch);
            if ms.completeness >= 50.0 && ms.contamination <= 5.0 {
                return BinPeelDecision::Split {
                    source: "mega",
                    mode: "single_contig".to_owned(),
                    tag: format!("mega_{}", cid),
                    groups: vec![(format!("mega_{}", cid), vec![cid])],
                };
            }
        }
    }

    BinPeelDecision::Unpeelable
}

/// Recursively peels physically coherent clean daughters from contaminated bins,
/// preserving unpeeled remainders (`drop_unassigned=false`), evaluating dirty bins
/// in parallel across `threads` within each round and applying splits deterministically.
pub fn peel_contaminated_bins(
    ws: &mut Workspace,
    min_bin_bp: u64,
    min_contam: f64,
    max_rounds: usize,
    enable_unseeded_fallback: bool,
    threads: usize,
    seed: u64,
) -> PeelSummary {
    let mut summary = PeelSummary::default();
    let mut unpeelable: HashSet<String> = HashSet::new();
    let min_parent_bp = min_bin_bp.max(400_000);
    let mut main_scratch = MarkerScratch::new(ws.marker_model.num_markers);

    for r in 1..=max_rounds {
        summary.rounds_run = r;

        let mut dirty: Vec<(String, usize, f64)> = Vec::new();
        for (bid, members) in &ws.bin_to_contigs {
            if unpeelable.contains(bid) || members.len() < 2 {
                continue;
            }
            let total_bp: u64 = members.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
            if total_bp < min_parent_bp {
                continue;
            }
            let ms = ws.score_markers(members, &mut main_scratch);
            if ms.contamination < min_contam {
                continue;
            }
            // Check euk/host fraction < 0.30.
            let euk_host_bp: u64 = members
                .iter()
                .filter(|&&c| {
                    matches!(
                        ws.contig_domain(c),
                        crate::io::ContigDomain::Host | crate::io::ContigDomain::Eukaryote
                    )
                })
                .map(|&c| ws.lengths[c as usize] as u64)
                .sum();
            if (euk_host_bp as f64) / (total_bp.max(1) as f64) >= 0.30 {
                continue;
            }
            dirty.push((bid.clone(), ms.domain_idx, ms.contamination));
        }

        if dirty.is_empty() {
            break;
        }

        // Parallel read-only peel proposal across all dirty bins in this round.
        let n_dirty = dirty.len();
        let n_threads = threads.max(1).min(n_dirty);
        let mut decisions: Vec<Option<BinPeelDecision>> = (0..n_dirty).map(|_| None).collect();

        if n_threads <= 1 {
            for (idx, (bid, dom_idx, contam)) in dirty.iter().enumerate() {
                let arr = &ws.bin_to_contigs[bid];
                decisions[idx] = Some(compute_single_bin_peel(
                    ws,
                    arr,
                    *dom_idx,
                    *contam,
                    min_bin_bp,
                    enable_unseeded_fallback,
                    seed,
                    &mut main_scratch,
                ));
            }
        } else {
            let ws_ref: &Workspace = &*ws;
            let dirty_ref = &dirty;
            let num_markers = ws_ref.marker_model.num_markers;
            let next_job = std::sync::atomic::AtomicUsize::new(0);
            let out_mutex = std::sync::Mutex::new(&mut decisions);

            std::thread::scope(|s| {
                for _ in 0..n_threads {
                    let next_ref = &next_job;
                    let out_ref = &out_mutex;
                    s.spawn(move || {
                        let mut scratch = MarkerScratch::new(num_markers);
                        loop {
                            let idx = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            if idx >= n_dirty {
                                break;
                            }
                            let (ref bid, dom_idx, contam) = dirty_ref[idx];
                            let arr = &ws_ref.bin_to_contigs[bid];
                            let dec = compute_single_bin_peel(
                                ws_ref,
                                arr,
                                dom_idx,
                                contam,
                                min_bin_bp,
                                enable_unseeded_fallback,
                                seed,
                                &mut scratch,
                            );
                            let mut guard = out_ref.lock().unwrap();
                            guard[idx] = Some(dec);
                        }
                    });
                }
            });
        }

        // Commit splits deterministically in sorted `bin_id` order.
        let mut did_any = 0usize;
        for (idx, (bid, _, _)) in dirty.into_iter().enumerate() {
            match decisions[idx].take().unwrap() {
                BinPeelDecision::Unpeelable => {
                    unpeelable.insert(bid);
                }
                BinPeelDecision::Split {
                    source,
                    mode,
                    tag,
                    groups,
                } => {
                    if let Ok(daughters) = ws.apply_split(&bid, groups, false) {
                        let new_peeled: Vec<String> = daughters
                            .into_iter()
                            .filter(|(_, lbl)| lbl != "remainder")
                            .map(|(did, _)| did)
                            .collect();
                        summary.peeled_bin_ids.extend(new_peeled.iter().cloned());
                        summary.splits.push(PeelSplitRecord {
                            round: r,
                            parent_bin: bid,
                            source: source.to_owned(),
                            mode,
                            tag,
                            peeled_bins: new_peeled,
                        });
                        did_any += 1;
                        summary.n_splits += 1;
                        match source {
                            "anchor" => summary.n_anchor_splits += 1,
                            "unseeded" => summary.n_unseeded_splits += 1,
                            "mega" => summary.n_mega_splits += 1,
                            _ => {}
                        }
                    }
                }
            }
        }

        if did_any == 0 {
            break;
        }
    }

    summary
}
