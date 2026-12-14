//! Eukaryotic feature-space builder, GMM-BIC + Silhouette clustering,
//! observable physical inter-cluster separation guard, and recursive partitioning.

use crate::features::{ContigFeatures, DINUC_DIM, K4_DIM, K5_DIM};
use crate::io::DepthMatrix;
use crate::linalg::{
    fisher_centroid_separation, fit_diag_gmm, kmeans_pp_weighted, weighted_pca,
    weighted_silhouette,
};

/// In-memory eukaryotic contig dataset pairing sequence features with optional multi-sample depths.
pub struct EukDataset {
    pub features: Vec<ContigFeatures>,
    pub n_samples: usize,
    /// Flat row-major `n_contigs * n_samples` coverage matrix.
    pub depths: Vec<f32>,
    /// Per-contig total coverage depth.
    pub total_depth: Vec<f32>,
}

impl EukDataset {
    pub fn build(features: Vec<ContigFeatures>, depth_mat: Option<&DepthMatrix>) -> Self {
        let n = features.len();
        let n_samples = depth_mat.map(|d| d.n_samples).unwrap_or(0);
        let mut depths = vec![0.0f32; n * n_samples];
        let mut total_depth = vec![0.0f32; n];

        if let Some(dm) = depth_mat {
            for (i, feat) in features.iter().enumerate() {
                if let Some(row) = dm.rows.get(&feat.id) {
                    let dst = &mut depths[i * n_samples..(i + 1) * n_samples];
                    let copy_n = row.len().min(n_samples);
                    dst[..copy_n].copy_from_slice(&row[..copy_n]);
                }
                if let Some(&tot) = dm.total_depth.get(&feat.id) {
                    total_depth[i] = tot;
                } else if n_samples > 0 {
                    total_depth[i] = depths[i * n_samples..(i + 1) * n_samples].iter().sum();
                }
            }
        }

        Self {
            features,
            n_samples,
            depths,
            total_depth,
        }
    }

    #[inline]
    pub fn depth_row(&self, idx: usize) -> &[f32] {
        &self.depths[idx * self.n_samples..(idx + 1) * self.n_samples]
    }

    #[inline]
    pub fn total_bp(&self, subset: &[usize]) -> u64 {
        subset.iter().map(|&i| self.features[i].len as u64).sum()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureView {
    JointDepthComp,
    DepthClr,
    CompOnly,
}

impl FeatureView {
    #[allow(dead_code)]
    pub fn as_str(&self) -> &'static str {
        match self {
            FeatureView::JointDepthComp => "joint_depth_comp",
            FeatureView::DepthClr => "depth_clr",
            FeatureView::CompOnly => "comp_only",
        }
    }
}

/// Pairwise observable physical separation statistics between two clusters.
#[derive(Debug, Clone)]
pub struct PhysicalSep {
    pub delta_gc: f64,
    pub gc_fisher: f64,
    pub delta_cpg: f64,
    pub tnf_l2: f64,
    pub tnf_sep: f64,
    #[allow(dead_code)]
    pub k5_sep: f64,
    pub comp_fisher: f64,
    pub depth_log2_max: f64,
    pub depth_fisher: f64,
    pub depth_cos_dist: f64,
    pub depth_sv1: f64,
    pub min_cluster_n: usize,
    pub active_samples: usize,
    pub single_depth_informative: bool,
}

impl PhysicalSep {
    /// Returns a continuous strength score (higher = stronger physical separation).
    pub fn strength(&self) -> f64 {
        let comp_s = self.comp_fisher * 0.45 + self.tnf_l2 * 0.55 + self.delta_gc * 12.0;
        let dep_s = self.depth_fisher * 0.7 + self.depth_log2_max * 1.2 + self.depth_cos_dist * 5.0;
        comp_s.max(dep_s)
    }

    /// Evaluates whether two clusters satisfy observable physical separation.
    /// Requiring absolute 4-mer CLR centroid L2 (`tnf_l2 >= 2.25`) keeps the guard invariant
    /// to contig N50 and eukaryotic chromosomal isochores so pure fungal genomes never split.
    pub fn passes(&self, relaxed_mega: bool) -> bool {
        // Guard against small-sample variance collapse on high-N50 single genomes (e.g. 5-10 chromosomes).
        let comp_sample_ok =
            self.min_cluster_n >= 12 || self.delta_gc >= 0.048 || self.tnf_l2 >= 2.60;

        // 1. Composition axis: requires true species-level 4-mer CLR L2 shift or clear GC/CpG separation
        // well above intra-genome fungal isochore variation and the unimodal Gaussian split null (Fisher ~= 1.87).
        let strong_comp = comp_sample_ok
            && self.comp_fisher >= 2.05
            && ((self.tnf_l2 >= 2.25 && self.tnf_sep >= 1.00)
                || (self.delta_gc >= 0.042 && self.gc_fisher >= 2.10 && self.tnf_l2 >= 1.40)
                || (self.delta_cpg >= 0.18 && self.tnf_l2 >= 1.85 && self.tnf_sep >= 0.90));
        if strong_comp {
            return true;
        }

        // 2. Multi-sample abundance axis (requires strong within-pair depth spread SV1 >= 0.28).
        if self.active_samples >= 2 && self.depth_sv1 >= 0.28 {
            let strong_multi_depth = self.depth_fisher >= 1.75
                && (self.depth_log2_max >= 0.38 || self.depth_cos_dist >= 0.04);
            if strong_multi_depth {
                return true;
            }
            if relaxed_mega
                && self.depth_sv1 >= 0.32
                && self.depth_fisher >= 1.35
                && (self.depth_log2_max >= 0.26 || self.depth_cos_dist >= 0.015)
            {
                return true;
            }
            // Combined moderate depth + composition.
            if comp_sample_ok
                && self.depth_fisher >= 1.45
                && self.comp_fisher >= 1.85
                && self.tnf_l2 >= 1.75
                && (self.depth_log2_max >= 0.30 || self.tnf_sep >= 0.85)
            {
                return true;
            }
        }

        // 3. Single-sample depth axis (only when depth has real dynamic range).
        if self.single_depth_informative {
            if self.depth_fisher >= 2.05 && self.depth_log2_max >= 1.05 {
                return true;
            }
            if comp_sample_ok
                && self.depth_fisher >= 1.60
                && self.depth_log2_max >= 0.65
                && self.comp_fisher >= 1.75
                && (self.tnf_l2 >= 1.75 || self.delta_gc >= 0.036)
            {
                return true;
            }
        }

        // 4. Relaxed composition guard for oversized megachimeras.
        if relaxed_mega
            && comp_sample_ok
            && self.comp_fisher >= 2.00
            && ((self.tnf_l2 >= 2.05 && self.tnf_sep >= 0.92)
                || (self.delta_gc >= 0.040 && self.gc_fisher >= 2.00 && self.tnf_l2 >= 1.35))
        {
            return true;
        }

        false
    }
}

/// Parameters controlling clustering and megachimera peeling.
#[derive(Debug, Clone)]
pub struct PartitionConfig {
    pub min_child_bp: u64,
    pub min_child_contigs: usize,
    pub mega_bp: u64,
    #[allow(dead_code)]
    pub max_bin_bp: u64,
    pub max_depth: usize,
    pub max_k_step: usize,
    pub min_silhouette: f64,
    pub min_bic_gain_per_ctg: f64,
    pub seed: u64,
}

impl Default for PartitionConfig {
    fn default() -> Self {
        Self {
            min_child_bp: 2_000_000,
            min_child_contigs: 5,
            mega_bp: 25_000_000,
            max_bin_bp: 80_000_000,
            max_depth: 5,
            max_k_step: 4,
            min_silhouette: 0.22,
            min_bic_gain_per_ctg: 0.15,
            seed: 42,
        }
    }
}

/// Summary of one accepted recursive split.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct SplitEvent {
    pub depth: usize,
    pub parent_bp: u64,
    pub parent_contigs: usize,
    pub view: FeatureView,
    pub k_daughters: usize,
    pub silhouette: f64,
    pub bic_gain_per_ctg: f64,
    pub min_sep_strength: f64,
    pub daughter_bps: Vec<u64>,
}

/// Detects active depth samples (`weighted_mean >= 0.25` and `nonzero_frac >= 0.05`) on `subset`.
pub fn detect_active_samples(ds: &EukDataset, subset: &[usize]) -> Vec<usize> {
    if ds.n_samples == 0 || subset.is_empty() {
        return Vec::new();
    }
    let mut w_sum = 0.0f64;
    for &idx in subset {
        w_sum += ds.features[idx].len as f64;
    }
    w_sum = w_sum.max(1.0);

    let mut active = Vec::new();
    for s in 0..ds.n_samples {
        let mut mean = 0.0f64;
        let mut nz = 0usize;
        for &idx in subset {
            let v = ds.depth_row(idx)[s] as f64;
            mean += v * (ds.features[idx].len as f64);
            if v > 0.05 {
                nz += 1;
            }
        }
        mean /= w_sum;
        let nz_frac = nz as f64 / subset.len() as f64;
        if mean >= 0.25 && nz_frac >= 0.05 {
            active.push(s);
        }
    }
    active
}

/// Checks whether single-sample total depth on `subset` carries informative spread (not flat/near-zero).
pub fn is_single_depth_informative(ds: &EukDataset, subset: &[usize]) -> bool {
    if ds.n_samples == 0 || subset.len() < 6 {
        return false;
    }
    let mut vals: Vec<f64> = subset
        .iter()
        .map(|&i| ds.total_depth[i] as f64)
        .filter(|v| v.is_finite() && *v >= 0.0)
        .collect();
    if vals.len() < 6 {
        return false;
    }
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = vals.len();
    let p10 = vals[n / 10];
    let med = vals[n / 2];
    let p90 = vals[(n * 9) / 10];
    med >= 0.5 && (p90 + 0.25) / (p10 + 0.25) >= 1.45
}

/// Computes the primary singular value of within-subset multi-sample CLR log-depth.
/// Pure fungal genomes show SV1 <= 0.10, while co-binned multi-species megachimeras show SV1 >= 0.20.
pub fn depth_clr_top_sv(ds: &EukDataset, subset: &[usize], seed: u64) -> f64 {
    let active = detect_active_samples(ds, subset);
    if active.len() < 2 || subset.len() < 6 {
        return 0.0;
    }
    let (d, mat) = build_depth_clr_raw(ds, subset, &active);
    let weights: Vec<f64> = subset.iter().map(|&i| ds.features[i].len as f64).collect();
    let (_, svals, _) = weighted_pca(&mat, &weights, subset.len(), d, 1, seed);
    svals.first().copied().unwrap_or(0.0)
}

fn build_depth_clr_raw(ds: &EukDataset, subset: &[usize], active: &[usize]) -> (usize, Vec<f64>) {
    let n = subset.len();
    let na = active.len();
    // Active-sample CLR log2(d + 0.25) + scaled log2(d + 0.25) + scaled total log2-depth.
    let d = 2 * na + 1;
    let mut mat = vec![0.0f64; n * d];
    for (row_i, &idx) in subset.iter().enumerate() {
        let dep = ds.depth_row(idx);
        let mut logs = vec![0.0f64; na];
        let mut mean_l = 0.0;
        let mut tot = 0.0;
        for (a_i, &s) in active.iter().enumerate() {
            let v = dep[s] as f64;
            tot += v;
            let l = (v + 0.25).log2();
            logs[a_i] = l;
            mean_l += l;
        }
        mean_l /= na.max(1) as f64;
        let dst = &mut mat[row_i * d..(row_i + 1) * d];
        for a_i in 0..na {
            dst[a_i] = logs[a_i] - mean_l;
            dst[na + a_i] = logs[a_i] * 0.5;
        }
        dst[2 * na] = (tot + 0.25).log2() * 0.5;
    }
    (d, mat)
}

/// Builds the full raw eukaryotic composition matrix:
/// `136` 4-mer CLR + `512` 5-mer CLR (scaled 0.55) + `10` dinuc O/E + GC + CpG O/E + codon periodicity + coding density + intron proxy.
fn build_comp_raw(ds: &EukDataset, subset: &[usize]) -> (usize, Vec<f64>) {
    let n = subset.len();
    let d = K4_DIM + K5_DIM + DINUC_DIM + 5;
    let mut mat = vec![0.0f64; n * d];

    for (row_i, &idx) in subset.iter().enumerate() {
        let f = &ds.features[idx];
        let dst = &mut mat[row_i * d..(row_i + 1) * d];
        let mut off = 0;
        for j in 0..K4_DIM {
            dst[off + j] = f.k4_clr[j] as f64;
        }
        off += K4_DIM;
        for j in 0..K5_DIM {
            dst[off + j] = (f.k5_clr[j] as f64) * 0.55;
        }
        off += K5_DIM;
        for j in 0..DINUC_DIM {
            dst[off + j] = (f.dinuc_oe[j] as f64 - 1.0) * 1.5;
        }
        off += DINUC_DIM;
        dst[off] = (f.gc as f64) * 4.5;
        dst[off + 1] = (f.cpg_oe as f64 - 1.0) * 3.0;
        dst[off + 2] = (f.codon_periodicity as f64) * 0.15;
        dst[off + 3] = (f.coding_density as f64) * 1.5;
        dst[off + 4] = (f.intron_proxy as f64) * 1.5;
    }
    (d, mat)
}

/// Builds the low-dimensional clustering feature matrix for `subset` under `view`.
pub fn build_view_matrix(
    ds: &EukDataset,
    subset: &[usize],
    view: FeatureView,
    seed: u64,
) -> Option<(usize, Vec<f64>)> {
    let n = subset.len();
    if n < 6 {
        return None;
    }
    let weights: Vec<f64> = subset
        .iter()
        .map(|&i| (ds.features[i].len as f64).powf(0.75))
        .collect();
    let active = detect_active_samples(ds, subset);
    let single_info = active.len() <= 1 && is_single_depth_informative(ds, subset);

    match view {
        FeatureView::DepthClr => {
            if active.len() < 2 {
                return None;
            }
            let (dr, raw) = build_depth_clr_raw(ds, subset, &active);
            let max_k = 3.min(dr).min(n - 1);
            let (k, svals, proj) = weighted_pca(&raw, &weights, n, dr, max_k, seed);
            let keep = keep_informative_pcs(&svals, 0.35, 2, k);
            Some(slice_cols(&proj, n, k, keep))
        }
        FeatureView::CompOnly => {
            let (dr, raw) = build_comp_raw(ds, subset);
            let max_k = 5.min(n - 1);
            let (k, svals, proj) = weighted_pca(&raw, &weights, n, dr, max_k, seed ^ 0x1234);
            let keep = keep_informative_pcs(&svals, 0.22, 3, k);
            Some(slice_cols(&proj, n, k, keep))
        }
        FeatureView::JointDepthComp => {
            let (dc_raw, comp_raw) = build_comp_raw(ds, subset);
            let max_kc = 4.min(n - 1);
            let (kc, sc, pc) =
                weighted_pca(&comp_raw, &weights, n, dc_raw, max_kc, seed ^ 0x5678);
            let keep_c = keep_informative_pcs(&sc, 0.22, 3, kc);

            if active.len() >= 2 {
                let (dd_raw, dep_raw) = build_depth_clr_raw(ds, subset, &active);
                let max_kd = 3.min(dd_raw).min(n - 1);
                let (kd, sd, pd) =
                    weighted_pca(&dep_raw, &weights, n, dd_raw, max_kd, seed ^ 0x9ABC);
                let keep_d = keep_informative_pcs(&sd, 0.30, 2, kd);

                // Balance depth and composition scales so neither dominates trivially.
                let comp_scale = 1.0 / sc.first().copied().unwrap_or(1.0).max(0.5);
                let depth_sv1 = sd.first().copied().unwrap_or(0.0);
                // When depth has genuine spread (SV1 >= 0.20), give it strong co-abundance weight.
                let depth_scale = if depth_sv1 >= 0.20 {
                    1.45 / depth_sv1.max(0.25)
                } else {
                    0.45 / depth_sv1.max(0.25)
                };

                let dim = keep_c + keep_d;
                let mut out = vec![0.0f64; n * dim];
                for i in 0..n {
                    for j in 0..keep_c {
                        out[i * dim + j] = pc[i * kc + j] * comp_scale;
                    }
                    for j in 0..keep_d {
                        out[i * dim + keep_c + j] = pd[i * kd + j] * depth_scale;
                    }
                }
                Some((dim, out))
            } else if single_info {
                // Single informative depth sample: append standardized log2(depth + 0.25).
                let comp_scale = 1.0 / sc.first().copied().unwrap_or(1.0).max(0.5);
                let mut ldeps = vec![0.0f64; n];
                let mut w_sum = 0.0;
                let mut mean = 0.0;
                for (i, &idx) in subset.iter().enumerate() {
                    let ld = (ds.total_depth[idx] as f64 + 0.25).log2();
                    ldeps[i] = ld;
                    mean += weights[i] * ld;
                    w_sum += weights[i];
                }
                mean /= w_sum.max(1e-12);
                let mut var = 0.0;
                for i in 0..n {
                    let diff = ldeps[i] - mean;
                    var += weights[i] * diff * diff;
                }
                let sd = (var / w_sum.max(1e-12)).sqrt().max(0.25);

                let dim = keep_c + 1;
                let mut out = vec![0.0f64; n * dim];
                for i in 0..n {
                    for j in 0..keep_c {
                        out[i * dim + j] = pc[i * kc + j] * comp_scale;
                    }
                    out[i * dim + keep_c] = ((ldeps[i] - mean) / sd) * 1.15;
                }
                Some((dim, out))
            } else {
                Some(slice_cols(&pc, n, kc, keep_c))
            }
        }
    }
}

fn keep_informative_pcs(svals: &[f64], rel_cut: f64, min_keep: usize, max_keep: usize) -> usize {
    if svals.is_empty() {
        return 0;
    }
    let top = svals[0].max(1e-12);
    let mut keep = 0usize;
    for &sv in svals {
        if sv / top >= rel_cut {
            keep += 1;
        }
    }
    keep.clamp(min_keep.min(max_keep), max_keep)
}

fn slice_cols(mat: &[f64], n: usize, full_k: usize, keep: usize) -> (usize, Vec<f64>) {
    if keep == full_k {
        return (full_k, mat.to_vec());
    }
    let mut out = vec![0.0f64; n * keep];
    for i in 0..n {
        out[i * keep..(i + 1) * keep].copy_from_slice(&mat[i * full_k..i * full_k + keep]);
    }
    (keep, out)
}

/// Evaluates observable physical separation between two subsets of global contig indices `a` and `b`.
pub fn evaluate_physical_separation(
    ds: &EukDataset,
    a: &[usize],
    b: &[usize],
    seed: u64,
) -> PhysicalSep {
    let mut union: Vec<usize> = Vec::with_capacity(a.len() + b.len());
    union.extend_from_slice(a);
    union.extend_from_slice(b);
    let na = a.len();
    let nb = b.len();
    let loc_a: Vec<usize> = (0..na).collect();
    let loc_b: Vec<usize> = (na..na + nb).collect();
    let weights_u: Vec<f64> = union
        .iter()
        .map(|&i| (ds.features[i].len as f64).powf(0.75))
        .collect();

    // GC & CpG O/E statistics.
    let (gc_a, gc_va) = weighted_mean_var(a, |i| ds.features[i].gc as f64, |i| ds.features[i].len as f64);
    let (gc_b, gc_vb) = weighted_mean_var(b, |i| ds.features[i].gc as f64, |i| ds.features[i].len as f64);
    let delta_gc = (gc_a - gc_b).abs();
    let gc_fisher = delta_gc / (gc_va + gc_vb + 1e-6).sqrt();

    let (cpg_a, _) = weighted_mean_var(a, |i| ds.features[i].cpg_oe as f64, |i| ds.features[i].len as f64);
    let (cpg_b, _) = weighted_mean_var(b, |i| ds.features[i].cpg_oe as f64, |i| ds.features[i].len as f64);
    let delta_cpg = (cpg_a - cpg_b).abs();

    // 4-mer & 5-mer CLR absolute centroid L2 and scale-free separation (`centroid_L2 / pooled_within_rms_L2`).
    let (tnf_l2, tnf_sep) = clr_centroid_sep_pair::<K4_DIM, _>(ds, a, b, |f| &f.k4_clr);
    let (_k5_l2, k5_sep) = clr_centroid_sep_pair::<K5_DIM, _>(ds, a, b, |f| &f.k5_clr);

    // Fast exact 1D Fisher separation along centroid-difference axis in 4-mer CLR + GC + CpG space
    // (avoids redundant 663-dim PCA during pairwise merge checks).
    let comp_fisher = fast_comp_fisher(ds, a, b);

    // Depth separation across active samples (or single-sample total depth).
    let active = detect_active_samples(ds, &union);
    let single_info = active.len() <= 1 && is_single_depth_informative(ds, &union);
    let mut depth_log2_max = 0.0f64;
    let mut depth_fisher = 0.0f64;
    let mut depth_cos_dist = 0.0f64;
    let mut depth_sv1 = 0.0f64;

    if active.len() >= 2 {
        let mut ma = vec![0.0f64; active.len()];
        let mut mb = vec![0.0f64; active.len()];
        let mut wa = 0.0;
        let mut wb = 0.0;
        for &idx in a {
            let w = ds.features[idx].len as f64;
            wa += w;
            let row = ds.depth_row(idx);
            for (k, &s) in active.iter().enumerate() {
                ma[k] += w * row[s] as f64;
            }
        }
        for &idx in b {
            let w = ds.features[idx].len as f64;
            wb += w;
            let row = ds.depth_row(idx);
            for (k, &s) in active.iter().enumerate() {
                mb[k] += w * row[s] as f64;
            }
        }
        let mut dot = 0.0;
        let mut na_l = 0.0;
        let mut nb_l = 0.0;
        for k in 0..active.len() {
            ma[k] /= wa.max(1.0);
            mb[k] /= wb.max(1.0);
            if ma[k].max(mb[k]) >= 0.4 {
                let lr = ((ma[k] + 0.25) / (mb[k] + 0.25)).log2().abs();
                if lr > depth_log2_max {
                    depth_log2_max = lr;
                }
            }
            let la = (ma[k] + 1.0).ln();
            let lb = (mb[k] + 1.0).ln();
            dot += la * lb;
            na_l += la * la;
            nb_l += lb * lb;
        }
        let denom = (na_l.sqrt() * nb_l.sqrt()).max(1e-12);
        depth_cos_dist = (1.0 - (dot / denom).clamp(-1.0, 1.0)).max(0.0);

        let (dd, md) = build_depth_clr_raw(ds, &union, &active);
        depth_fisher = fisher_centroid_separation(&md, &weights_u, dd, &loc_a, &loc_b);
        depth_sv1 = depth_clr_top_sv(ds, &union, seed);
    } else if single_info {
        let (da, dva) = weighted_mean_var(
            a,
            |i| (ds.total_depth[i] as f64 + 0.25).log2(),
            |i| ds.features[i].len as f64,
        );
        let (db, dvb) = weighted_mean_var(
            b,
            |i| (ds.total_depth[i] as f64 + 0.25).log2(),
            |i| ds.features[i].len as f64,
        );
        depth_log2_max = (da - db).abs();
        depth_fisher = depth_log2_max / (dva + dvb + 1e-6).sqrt();
    }

    PhysicalSep {
        delta_gc,
        gc_fisher,
        delta_cpg,
        tnf_l2,
        tnf_sep,
        k5_sep,
        comp_fisher,
        depth_log2_max,
        depth_fisher,
        depth_cos_dist,
        depth_sv1,
        min_cluster_n: na.min(nb),
        active_samples: active.len(),
        single_depth_informative: single_info,
    }
}

/// Computes exact 1D length-weighted Fisher separation along the centroid-difference vector
/// in `[4-mer CLR (136), GC * 14, (CpG - 1) * 3]` space.
fn fast_comp_fisher(ds: &EukDataset, a: &[usize], b: &[usize]) -> f64 {
    if a.is_empty() || b.is_empty() {
        return 0.0;
    }
    const D: usize = K4_DIM + 2;
    let mut ma = [0.0f64; D];
    let mut mb = [0.0f64; D];
    let mut wa = 0.0;
    let mut wb = 0.0;
    for &i in a {
        let w = (ds.features[i].len as f64).powf(0.75);
        wa += w;
        let f = &ds.features[i];
        for j in 0..K4_DIM {
            ma[j] += w * f.k4_clr[j] as f64;
        }
        ma[K4_DIM] += w * (f.gc as f64) * 4.5;
        ma[K4_DIM + 1] += w * ((f.cpg_oe as f64) - 1.0) * 3.0;
    }
    for &i in b {
        let w = (ds.features[i].len as f64).powf(0.75);
        wb += w;
        let f = &ds.features[i];
        for j in 0..K4_DIM {
            mb[j] += w * f.k4_clr[j] as f64;
        }
        mb[K4_DIM] += w * (f.gc as f64) * 4.5;
        mb[K4_DIM + 1] += w * ((f.cpg_oe as f64) - 1.0) * 3.0;
    }
    let mut dir = [0.0f64; D];
    let mut norm2 = 0.0;
    for j in 0..D {
        ma[j] /= wa.max(1e-12);
        mb[j] /= wb.max(1e-12);
        dir[j] = ma[j] - mb[j];
        norm2 += dir[j] * dir[j];
    }
    let norm = norm2.sqrt();
    if norm <= 1e-12 {
        return 0.0;
    }
    for v in &mut dir {
        *v /= norm;
    }
    let mut mean_a = 0.0;
    let mut mean_b = 0.0;
    for j in 0..D {
        mean_a += ma[j] * dir[j];
        mean_b += mb[j] * dir[j];
    }
    let mut va = 0.0;
    for &i in a {
        let f = &ds.features[i];
        let mut p = (f.gc as f64) * 4.5 * dir[K4_DIM] + ((f.cpg_oe as f64) - 1.0) * 3.0 * dir[K4_DIM + 1];
        for j in 0..K4_DIM {
            p += (f.k4_clr[j] as f64) * dir[j];
        }
        let d = p - mean_a;
        va += (ds.features[i].len as f64).powf(0.75) * d * d;
    }
    va /= wa.max(1e-12);

    let mut vb = 0.0;
    for &i in b {
        let f = &ds.features[i];
        let mut p = (f.gc as f64) * 4.5 * dir[K4_DIM] + ((f.cpg_oe as f64) - 1.0) * 3.0 * dir[K4_DIM + 1];
        for j in 0..K4_DIM {
            p += (f.k4_clr[j] as f64) * dir[j];
        }
        let d = p - mean_b;
        vb += (ds.features[i].len as f64).powf(0.75) * d * d;
    }
    vb /= wb.max(1e-12);

    (mean_a - mean_b).abs() / (va + vb).sqrt().max(1e-9)
}

fn weighted_mean_var<F, W>(idxs: &[usize], val_fn: F, w_fn: W) -> (f64, f64)
where
    F: Fn(usize) -> f64,
    W: Fn(usize) -> f64,
{
    let mut ws = 0.0;
    let mut sum = 0.0;
    for &i in idxs {
        let w = w_fn(i);
        ws += w;
        sum += w * val_fn(i);
    }
    let mean = sum / ws.max(1e-12);
    let mut var = 0.0;
    for &i in idxs {
        let w = w_fn(i);
        let d = val_fn(i) - mean;
        var += w * d * d;
    }
    (mean, var / ws.max(1e-12))
}

fn clr_centroid_sep_pair<const D: usize, F>(
    ds: &EukDataset,
    a: &[usize],
    b: &[usize],
    vec_fn: F,
) -> (f64, f64)
where
    F: Fn(&ContigFeatures) -> &[f32; D],
{
    let (ma, sca) = clr_centroid_and_scatter::<D, _>(ds, a, &vec_fn);
    let (mb, scb) = clr_centroid_and_scatter::<D, _>(ds, b, &vec_fn);
    let mut dist2 = 0.0;
    for j in 0..D {
        let diff = ma[j] - mb[j];
        dist2 += diff * diff;
    }
    let l2 = dist2.sqrt();
    let pooled = 0.5 * (sca + scb);
    (l2, l2 / pooled.max(1e-6))
}

fn clr_centroid_and_scatter<const D: usize, F>(
    ds: &EukDataset,
    idxs: &[usize],
    vec_fn: &F,
) -> ([f64; D], f64)
where
    F: Fn(&ContigFeatures) -> &[f32; D],
{
    let mut mean = [0.0f64; D];
    let mut ws = 0.0;
    for &i in idxs {
        let w = ds.features[i].len as f64;
        ws += w;
        let v = vec_fn(&ds.features[i]);
        for j in 0..D {
            mean[j] += w * v[j] as f64;
        }
    }
    let inv = 1.0 / ws.max(1e-12);
    for j in 0..D {
        mean[j] *= inv;
    }
    let mut sc_sum = 0.0;
    for &i in idxs {
        let w = ds.features[i].len as f64;
        let v = vec_fn(&ds.features[i]);
        let mut d2 = 0.0;
        for j in 0..D {
            let diff = v[j] as f64 - mean[j];
            d2 += diff * diff;
        }
        sc_sum += w * d2.sqrt();
    }
    (mean, sc_sum * inv)
}

/// Evaluates whether a single subset can be cleanly split into `>= 2` physically separated clusters.
pub fn try_best_split(
    ds: &EukDataset,
    subset: &[usize],
    cfg: &PartitionConfig,
    depth: usize,
    allow_relaxed_mega: bool,
) -> Option<(Vec<Vec<usize>>, SplitEvent)> {
    let n = subset.len();
    let total_bp = ds.total_bp(subset);
    if n < cfg.min_child_contigs * 2 || total_bp < cfg.min_child_bp * 2 {
        return None;
    }

    let weights: Vec<f64> = subset
        .iter()
        .map(|&i| (ds.features[i].len as f64).powf(0.75))
        .collect();
    let active = detect_active_samples(ds, subset);
    let depth_sv1 = if active.len() >= 2 {
        depth_clr_top_sv(ds, subset, cfg.seed ^ (depth as u64))
    } else {
        0.0
    };
    let relaxed_mega = allow_relaxed_mega
        && ((total_bp >= cfg.mega_bp && depth_sv1 >= 0.22)
            || (total_bp >= 60_000_000 && depth_sv1 >= 0.16));

    // Candidate views: always test JointDepthComp and CompOnly; add DepthClr when multi-sample active.
    let mut views = vec![FeatureView::JointDepthComp, FeatureView::CompOnly];
    if active.len() >= 2 && depth_sv1 >= 0.14 {
        views.insert(0, FeatureView::DepthClr);
    }

    let mut best_score = f64::NEG_INFINITY;
    let mut best_result: Option<(Vec<Vec<usize>>, SplitEvent)> = None;

    for (v_idx, &view) in views.iter().enumerate() {
        let view_seed = cfg
            .seed
            .wrapping_add((depth as u64 + 1) * 1_000_003)
            .wrapping_add((v_idx as u64 + 1) * 97);
        let (dim, mat) = match build_view_matrix(ds, subset, view, view_seed) {
            Some(m) => m,
            None => continue,
        };

        let gmm1 = fit_diag_gmm(&mat, &weights, n, dim, 1, view_seed);
        let max_k = cfg
            .max_k_step
            .min(((total_bp / cfg.min_child_bp.max(1)) as usize).clamp(2, 6))
            .min(n / cfg.min_child_contigs.max(1));

        for k in 2..=max_k {
            let gmm = fit_diag_gmm(&mat, &weights, n, dim, k, view_seed ^ (k as u64 * 17));
            let bic_gain = (gmm1.bic - gmm.bic) / (n.max(1) as f64);
            if bic_gain < cfg.min_bic_gain_per_ctg {
                continue;
            }

            // Evaluate both unequal-variance GMM labels and isotropic K-Means++ labels;
            // K-Means++ prevents a wide-variance GMM component from absorbing displaced genomes
            // in multi-species megachimeras, while GMM excels when two species differ in coverage variance.
            let (km_labels, _, _) =
                kmeans_pp_weighted(&mat, &weights, n, dim, k, 6, 30, view_seed ^ (k as u64 * 31));
            let label_candidates: [&[usize]; 2] = [&gmm.labels, &km_labels];

            for cand_labels in label_candidates {
                let mut clusters: Vec<Vec<usize>> = vec![Vec::new(); k];
                for (loc_i, &c) in cand_labels.iter().enumerate() {
                    clusters[c].push(subset[loc_i]);
                }
                clusters.retain(|c| !c.is_empty());

                let merged = merge_unseparated_clusters(ds, clusters, cfg, relaxed_mega, view_seed);
                let major_count = merged
                    .iter()
                    .filter(|c| {
                        ds.total_bp(c) >= cfg.min_child_bp && c.len() >= cfg.min_child_contigs
                    })
                    .count();
                if major_count < 2 {
                    continue;
                }

                let mut idx_to_cluster = vec![0usize; n];
                let mut g_to_loc = std::collections::HashMap::with_capacity(n);
                for (loc_i, &g_idx) in subset.iter().enumerate() {
                    g_to_loc.insert(g_idx, loc_i);
                }
                for (c_id, cl) in merged.iter().enumerate() {
                    for &g_idx in cl {
                        if let Some(&loc_i) = g_to_loc.get(&g_idx) {
                            idx_to_cluster[loc_i] = c_id;
                        }
                    }
                }

                let sil = weighted_silhouette(
                    &mat,
                    &weights,
                    &idx_to_cluster,
                    n,
                    dim,
                    merged.len(),
                    view_seed,
                );
                let min_sil = if relaxed_mega {
                    (cfg.min_silhouette - 0.04).max(0.16)
                } else {
                    cfg.min_silhouette
                };
                if sil < min_sil {
                    continue;
                }

                let major_idxs: Vec<usize> = merged
                    .iter()
                    .enumerate()
                    .filter(|(_, c)| {
                        ds.total_bp(c) >= cfg.min_child_bp && c.len() >= cfg.min_child_contigs
                    })
                    .map(|(i, _)| i)
                    .collect();

                let mut all_pass = true;
                let mut min_strength = f64::INFINITY;
                for a_i in 0..major_idxs.len() {
                    for b_i in (a_i + 1)..major_idxs.len() {
                        let sep = evaluate_physical_separation(
                            ds,
                            &merged[major_idxs[a_i]],
                            &merged[major_idxs[b_i]],
                            view_seed,
                        );
                        if !sep.passes(relaxed_mega) {
                            all_pass = false;
                            break;
                        }
                        let st = sep.strength();
                        if st < min_strength {
                            min_strength = st;
                        }
                    }
                    if !all_pass {
                        break;
                    }
                }
                if !all_pass || !min_strength.is_finite() {
                    continue;
                }

                let score = sil * (1.0 + min_strength.min(4.0)) + (bic_gain.min(8.0) * 0.05);
                if score > best_score {
                    best_score = score;
                    let daughter_bps: Vec<u64> = merged.iter().map(|c| ds.total_bp(c)).collect();
                    let ev = SplitEvent {
                        depth,
                        parent_bp: total_bp,
                        parent_contigs: n,
                        view,
                        k_daughters: merged.len(),
                        silhouette: sil,
                        bic_gain_per_ctg: bic_gain,
                        min_sep_strength: min_strength,
                        daughter_bps,
                    };
                    best_result = Some((merged, ev));
                }
            }
        }
    }

    best_result
}

/// Iteratively merges the least-separated cluster pair whenever two substantial clusters fail
/// the physical separation guard.
pub fn merge_unseparated_clusters(
    ds: &EukDataset,
    mut clusters: Vec<Vec<usize>>,
    cfg: &PartitionConfig,
    relaxed_mega: bool,
    seed: u64,
) -> Vec<Vec<usize>> {
    loop {
        if clusters.len() <= 1 {
            break;
        }
        let mut worst_pair: Option<(usize, usize, f64)> = None;
        for i in 0..clusters.len() {
            for j in (i + 1)..clusters.len() {
                let bp_i = ds.total_bp(&clusters[i]);
                let bp_j = ds.total_bp(&clusters[j]);
                let major_i = bp_i >= cfg.min_child_bp && clusters[i].len() >= cfg.min_child_contigs;
                let major_j = bp_j >= cfg.min_child_bp && clusters[j].len() >= cfg.min_child_contigs;
                if !major_i && !major_j {
                    continue;
                }
                let sep = evaluate_physical_separation(ds, &clusters[i], &clusters[j], seed);
                if !sep.passes(relaxed_mega) {
                    let st = sep.strength();
                    if worst_pair.map(|w| st < w.2).unwrap_or(true) {
                        worst_pair = Some((i, j, st));
                    }
                }
            }
        }
        match worst_pair {
            Some((i, j, _)) => {
                let mut moved = clusters.remove(j);
                clusters[i].append(&mut moved);
            }
            None => break,
        }
    }
    // Sort clusters deterministically by descending total bp.
    clusters.sort_by(|a, b| ds.total_bp(b).cmp(&ds.total_bp(a)));
    clusters
}

/// Recursively partitions `subset` into physically separated eukaryotic clusters,
/// followed by a conservative bottom-up merge check across all leaves.
pub fn recursive_partition(
    ds: &EukDataset,
    subset: Vec<usize>,
    cfg: &PartitionConfig,
    allow_relaxed_mega: bool,
) -> (Vec<Vec<usize>>, Vec<SplitEvent>) {
    let mut leaves: Vec<Vec<usize>> = Vec::new();
    let mut events: Vec<SplitEvent> = Vec::new();
    let mut stack: Vec<(Vec<usize>, usize)> = vec![(subset, 0)];

    while let Some((node, depth)) = stack.pop() {
        let node_bp = ds.total_bp(&node);
        let can_split = depth < cfg.max_depth
            && node.len() >= cfg.min_child_contigs * 2
            && node_bp >= cfg.min_child_bp * 2;
        if can_split {
            if let Some((children, ev)) =
                try_best_split(ds, &node, cfg, depth, allow_relaxed_mega)
            {
                events.push(ev);
                // Push in reverse so largest daughters are processed deterministically.
                for child in children.into_iter().rev() {
                    stack.push((child, depth + 1));
                }
                continue;
            }
        }
        leaves.push(node);
    }

    // Final global merge pass prevents accidental over-splitting of a single genome across branches.
    let final_clusters =
        merge_unseparated_clusters(ds, leaves, cfg, allow_relaxed_mega, cfg.seed ^ 0xBEEF);
    (final_clusters, events)
}
