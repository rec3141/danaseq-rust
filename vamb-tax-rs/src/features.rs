//! Joint compositional (103-dim canonical 4-mer TNF) and coverage abundance
//! feature engineering with decoupled whitened PCA latent encoding.

use crate::io::{ContigRecord, DepthTable, PrecomputedTable};
use crate::tnf::{
    build_canon4_lut, build_tnf_kernel_103, count_canon4_clr, project_and_zscore_tnf,
    N_CANON_4MERS, N_TNF_KERNEL,
};

pub struct FeatureDataset {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub n_contigs: usize,
    pub n_samples: usize,
    /// Row-major `(n_contigs, 103)` z-scored orthonormal TNF.
    pub tnf: Vec<f32>,
    /// Multi-sample (`n_samples > 1`): row-major `(n_contigs, n_samples)` L1-normalized
    /// co-abundance profiles summing to 1 per contig.
    /// Single-sample (`n_samples == 1`): length `n_contigs` z-scored `ln(depth + 0.1)`.
    pub abundance: Vec<f32>,
    /// Length `n_contigs` z-scored `log10(total_depth + 1.0)`.
    pub log_total_depth: Vec<f32>,
}

pub struct LatentFeatures {
    /// Row-major `(n_contigs, dim)` L2-normalized joint TNF + abundance unit vectors.
    pub embeddings: Vec<f32>,
    pub dim: usize,
    pub tnf_explained_var: f32,
}

/// Normalize raw per-contig depths into L1 co-abundance profiles and z-scored `log10(total_depth + 1)`.
pub fn normalize_abundances(
    raw_depths: &[f32],
    n_contigs: usize,
    n_samples: usize,
) -> (Vec<f32>, Vec<f32>) {
    if n_contigs == 0 {
        return (Vec::new(), Vec::new());
    }
    if n_samples > 1 {
        let mut coab = vec![0.0f32; n_contigs * n_samples];
        let mut log_tot = vec![0.0f32; n_contigs];
        let uniform = 1.0f32 / (n_samples as f32);
        let mut sum_lt = 0.0f64;

        for i in 0..n_contigs {
            let src = &raw_depths[i * n_samples..(i + 1) * n_samples];
            let dst = &mut coab[i * n_samples..(i + 1) * n_samples];
            let mut tot = 0.0f64;
            for &v in src {
                let vc = if v.is_finite() && v > 0.0 { v as f64 } else { 0.0 };
                tot += vc;
            }
            if tot > 1e-12 {
                let inv = (1.0 / tot) as f32;
                for s in 0..n_samples {
                    let vc = if src[s].is_finite() && src[s] > 0.0 { src[s] } else { 0.0 };
                    dst[s] = vc * inv;
                }
            } else {
                for s in 0..n_samples {
                    dst[s] = uniform;
                }
            }
            let lt = (tot + 1.0).log10() as f32;
            log_tot[i] = lt;
            sum_lt += lt as f64;
        }

        let inv_n = 1.0 / (n_contigs as f64);
        let mean = sum_lt * inv_n;
        let var: f64 = log_tot
            .iter()
            .map(|&v| {
                let d = v as f64 - mean;
                d * d
            })
            .sum::<f64>()
            * inv_n;
        // Variance floor prevents single-genome depth jitter from being blown up to unit variance.
        const LOG10_DEPTH_VAR_FLOOR: f64 = 0.0225;
        let inv_std = (1.0 / (var + LOG10_DEPTH_VAR_FLOOR).sqrt()) as f32;
        let mean_f = mean as f32;
        for v in &mut log_tot {
            *v = (*v - mean_f) * inv_std;
        }
        (coab, log_tot)
    } else {
        let mut ab = vec![0.0f32; n_contigs];
        let mut sum = 0.0f64;
        for i in 0..n_contigs {
            let raw = raw_depths[i];
            let d = if raw.is_finite() && raw > 0.0 { raw as f64 } else { 0.0 };
            let v = (d + 0.1).ln();
            ab[i] = v as f32;
            sum += v;
        }
        let mean = sum / (n_contigs as f64);
        let var: f64 = ab
            .iter()
            .map(|&v| {
                let diff = v as f64 - mean;
                diff * diff
            })
            .sum::<f64>()
            / (n_contigs as f64);
        const LN_DEPTH_VAR_FLOOR: f64 = 0.1225;
        let inv_std = (1.0 / (var + LN_DEPTH_VAR_FLOOR).sqrt()) as f32;
        let mean_f = mean as f32;
        for v in &mut ab {
            *v = (*v - mean_f) * inv_std;
        }
        let log_tot = ab.clone();
        (ab, log_tot)
    }
}

/// Build features from FASTA contigs and a JGI or VAMB depth table.
/// Fails if any contig is absent from `depth_table` unless `allow_missing_depths` is true
/// (still fails if zero contigs match).
pub fn build_features_from_fasta(
    contigs: &[ContigRecord],
    depth_table: &DepthTable,
    threads: usize,
    allow_missing_depths: bool,
) -> Result<FeatureDataset, String> {
    let n_contigs = contigs.len();
    if n_contigs == 0 {
        return Err("No contigs passed minimum length filter".to_string());
    }
    let n_samples = depth_table.n_samples.max(1);

    let mut raw_depths = vec![0.0f32; n_contigs * n_samples];
    let mut names = Vec::with_capacity(n_contigs);
    let mut lengths = Vec::with_capacity(n_contigs);
    let mut missing_count = 0usize;
    let mut missing_examples: Vec<String> = Vec::new();
    for (i, rec) in contigs.iter().enumerate() {
        names.push(rec.name.clone());
        lengths.push(rec.seq.len());
        if let Some(vals) = depth_table.depths.get(&rec.name) {
            if vals.len() != depth_table.n_samples {
                return Err(format!(
                    "Depth table entry for contig '{}' has {} sample value(s), expected {}",
                    rec.name,
                    vals.len(),
                    depth_table.n_samples
                ));
            }
            let copy_len = vals.len().min(n_samples);
            raw_depths[i * n_samples..i * n_samples + copy_len].copy_from_slice(&vals[..copy_len]);
        } else {
            missing_count += 1;
            if missing_examples.len() < 5 {
                missing_examples.push(rec.name.clone());
            }
        }
    }

    if missing_count == n_contigs {
        return Err(format!(
            "0/{n_contigs} FASTA contigs matched the depth/abundance table (e.g. {}). Verify contig identifiers match",
            missing_examples.join(", ")
        ));
    }
    if missing_count > 0 {
        let preview = missing_examples.join(", ");
        if allow_missing_depths {
            eprintln!(
                "[vamb-tax-rs] Warning: {missing_count}/{n_contigs} FASTA contigs are missing from the depth table (e.g. {preview}); zero-filling missing depths"
            );
        } else {
            return Err(format!(
                "{missing_count}/{n_contigs} FASTA contigs are missing from the depth/abundance table (e.g. {preview}). Verify contig identifiers match, or pass --allow-missing-depths to zero-fill missing contigs"
            ));
        }
    }

    let lut4 = build_canon4_lut();
    let kernel_103 = build_tnf_kernel_103();

    let mut tnf_136 = vec![0.0f32; n_contigs * N_CANON_4MERS];
    let n_threads = threads.max(1).min(n_contigs);
    let chunk_rows = (n_contigs + n_threads - 1) / n_threads;

    std::thread::scope(|s| {
        for (t_idx, out_chunk) in tnf_136.chunks_mut(chunk_rows * N_CANON_4MERS).enumerate() {
            let row_start = t_idx * chunk_rows;
            let n_rows = out_chunk.len() / N_CANON_4MERS;
            let c_slice = &contigs[row_start..row_start + n_rows];
            let lut_ref = &lut4;
            s.spawn(move || {
                let mut buf = [0.0f32; N_CANON_4MERS];
                for (i, rec) in c_slice.iter().enumerate() {
                    count_canon4_clr(&rec.seq, lut_ref, &mut buf);
                    out_chunk[i * N_CANON_4MERS..(i + 1) * N_CANON_4MERS].copy_from_slice(&buf);
                }
            });
        }
    });

    let tnf = project_and_zscore_tnf(&tnf_136, n_contigs, false, &kernel_103, threads);
    let (abundance, log_total_depth) = normalize_abundances(&raw_depths, n_contigs, n_samples);

    Ok(FeatureDataset {
        names,
        lengths,
        n_contigs,
        n_samples,
        tnf,
        abundance,
        log_total_depth,
    })
}

/// Build features from a precomputed 136-TNF + depth TSV.
pub fn build_features_from_precomputed(
    table: PrecomputedTable,
    threads: usize,
) -> Result<FeatureDataset, String> {
    let n_contigs = table.names.len();
    if n_contigs == 0 {
        return Err("No contigs passed minimum length filter in features TSV".to_string());
    }
    if table.tnf_dim != N_CANON_4MERS {
        return Err(format!(
            "Expected {} canonical TNF columns, found {}",
            N_CANON_4MERS, table.tnf_dim
        ));
    }
    let kernel_103 = build_tnf_kernel_103();
    let tnf = project_and_zscore_tnf(
        &table.tnf,
        n_contigs,
        table.tnf_is_raw_freq,
        &kernel_103,
        threads,
    );
    let (abundance, log_total_depth) =
        normalize_abundances(&table.depths, n_contigs, table.n_samples);

    Ok(FeatureDataset {
        names: table.names,
        lengths: table.lengths,
        n_contigs,
        n_samples: table.n_samples,
        tnf,
        abundance,
        log_total_depth,
    })
}

/// Build the decoupled whitened-PCA TNF + normalized abundance unit latent space.
///
/// Denoising TNF independently via top-`tnf_dim` whitened PCA preserves compositional
/// resolution without letting multi-sample or single-sample coverage eigenvalues distort
/// TNF axes (or vice versa).
pub fn encode_joint_features(
    dataset: &FeatureDataset,
    tnf_dim: usize,
    alpha_override: Option<f32>,
    threads: usize,
) -> LatentFeatures {
    let n = dataset.n_contigs;
    let s = dataset.n_samples;
    if n == 0 {
        return LatentFeatures {
            embeddings: Vec::new(),
            dim: 0,
            tnf_explained_var: 0.0,
        };
    }

    let alpha = alpha_override
        .unwrap_or_else(|| if s > 1 { 0.24 } else { 0.65 })
        .clamp(0.05, 0.95);
    let k_tnf = tnf_dim.clamp(8, N_TNF_KERNEL);

    // Step 1: Compute exact 103 x 103 covariance matrix of z-scored TNF in parallel.
    let n_threads = threads.max(1).min(n);
    let chunk_rows = (n + n_threads - 1) / n_threads;
    let tnf_ref = &dataset.tnf;
    let mut partial_covs: Vec<Vec<f64>> = (0..n_threads)
        .map(|_| vec![0.0f64; N_TNF_KERNEL * N_TNF_KERNEL])
        .collect();

    std::thread::scope(|sc| {
        for (t_idx, cov) in partial_covs.iter_mut().enumerate() {
            let start = t_idx * chunk_rows;
            if start >= n {
                continue;
            }
            let end = (start + chunk_rows).min(n);
            sc.spawn(move || {
                for r in start..end {
                    let row = &tnf_ref[r * N_TNF_KERNEL..(r + 1) * N_TNF_KERNEL];
                    for a in 0..N_TNF_KERNEL {
                        let xa = row[a] as f64;
                        let ca = &mut cov[a * N_TNF_KERNEL..(a + 1) * N_TNF_KERNEL];
                        for b in a..N_TNF_KERNEL {
                            ca[b] += xa * (row[b] as f64);
                        }
                    }
                }
            });
        }
    });

    let mut cov = vec![0.0f64; N_TNF_KERNEL * N_TNF_KERNEL];
    let inv_n = 1.0 / (n as f64);
    for p in &partial_covs {
        for a in 0..N_TNF_KERNEL {
            for b in a..N_TNF_KERNEL {
                cov[a * N_TNF_KERNEL + b] += p[a * N_TNF_KERNEL + b];
            }
        }
    }
    for a in 0..N_TNF_KERNEL {
        for b in a..N_TNF_KERNEL {
            let v = cov[a * N_TNF_KERNEL + b] * inv_n;
            cov[a * N_TNF_KERNEL + b] = v;
            cov[b * N_TNF_KERNEL + a] = v;
        }
    }

    let (eigvals, eigvecs) = jacobi_eigen_sym(&mut cov, N_TNF_KERNEL);
    let mut order: Vec<usize> = (0..N_TNF_KERNEL).collect();
    order.sort_by(|&a, &b| eigvals[b].total_cmp(&eigvals[a]));

    let trace: f64 = eigvals.iter().map(|&v| v.max(0.0)).sum();
    let lam_max = order.first().map(|&i| eigvals[i].max(0.0)).unwrap_or(1.0);
    // Estimate Marchenko-Pastur within-genome 4-mer noise edge from contig lengths and sample count
    // so pure sampling noise on homogeneous or 1-2 genome inputs is shrunk toward zero while
    // true inter-genome TNF axes pass through cleanly.
    const TNF_VAR_FLOOR: f64 = 0.04;
    let mean_poisson_var: f64 = dataset
        .lengths
        .iter()
        .map(|&len| 136.0 / (len as f64 + 136.0))
        .sum::<f64>()
        * inv_n;
    let sigma0_sq = (1.6 * mean_poisson_var / (mean_poisson_var + TNF_VAR_FLOOR)).clamp(0.14, 0.70);
    let mp_edge = sigma0_sq * (1.0 + ((N_TNF_KERNEL as f64) / (n as f64)).sqrt()).powi(2);
    let reg = (0.03 * lam_max + 1e-6).max(0.60);

    let mut tnf_proj = vec![0.0f32; k_tnf * N_TNF_KERNEL];
    let mut proj_var_sum = 0.0f64;
    for (out_j, &eig_idx) in order.iter().take(k_tnf).enumerate() {
        let lam = eigvals[eig_idx].max(0.0);
        let lam_sig = (lam - mp_edge).max(0.0);
        let scale = if lam_sig > 0.0 {
            ((lam_sig * lam_sig / lam.max(1e-12)).sqrt() / (lam + reg).powf(0.70)) as f32
        } else {
            0.0f32
        };
        proj_var_sum += lam * (scale as f64) * (scale as f64);
        for col in 0..N_TNF_KERNEL {
            tnf_proj[out_j * N_TNF_KERNEL + col] =
                (eigvecs[col * N_TNF_KERNEL + eig_idx] as f32) * scale;
        }
    }
    const MIN_TNF_PROJ_VAR: f64 = 1.0;
    let tnf_norm_factor = ((alpha as f64) / proj_var_sum.max(MIN_TNF_PROJ_VAR)).sqrt() as f32;
    for v in &mut tnf_proj {
        *v *= tnf_norm_factor;
    }

    let explained = order
        .iter()
        .take(k_tnf)
        .map(|&i| eigvals[i].max(0.0))
        .sum::<f64>()
        / trace.max(1e-12);

    // Step 2: Prepare abundance block (Hellinger L1 co-abundance + log10 total depth).
    let ab_dim = if s > 1 { s + 1 } else { 1 };
    let mut mean_hell = vec![0.0f64; s];
    let mut w_coab = 1.0f32;
    let w_tot: f32;

    if s > 1 {
        for i in 0..n {
            let ab = &dataset.abundance[i * s..(i + 1) * s];
            for j in 0..s {
                mean_hell[j] += (ab[j].max(0.0) as f64).sqrt();
            }
        }
        for m in &mut mean_hell {
            *m *= inv_n;
        }
        let mut tot_var = 0.0f64;
        for i in 0..n {
            let ab = &dataset.abundance[i * s..(i + 1) * s];
            for j in 0..s {
                let d = (ab[j].max(0.0) as f64).sqrt() - mean_hell[j];
                tot_var += d * d;
            }
        }
        tot_var *= inv_n;
        const COAB_VAR_FLOOR: f64 = 0.02;
        w_coab = (((1.0 - alpha) * 0.80) as f64 / (tot_var + COAB_VAR_FLOOR)).sqrt() as f32;
        w_tot = ((1.0 - alpha) * 0.20).sqrt();
    } else {
        w_tot = (1.0 - alpha).sqrt();
    }

    // Step 3: Project TNF + concatenate abundance + 1 homogeneous anchor slot into `(n, out_dim)`.
    // The anchor slot is zero on diverse metagenomes (`mean_norm2 >= 0.70`) and lifts
    // low-variance single-genome inputs so centering does not scatter one genome onto the unit sphere.
    let feat_dim = k_tnf + ab_dim;
    let out_dim = feat_dim + 1;
    let mut embeddings = vec![0.0f32; n * out_dim];
    let proj_ref = &tnf_proj;
    let ab_ref = &dataset.abundance;
    let lt_ref = &dataset.log_total_depth;
    let mh_ref: Vec<f32> = mean_hell.iter().map(|&v| v as f32).collect();
    let mh_slice = &mh_ref;

    std::thread::scope(|sc| {
        for (t_idx, out_chunk) in embeddings.chunks_mut(chunk_rows * out_dim).enumerate() {
            let start = t_idx * chunk_rows;
            let n_rows = out_chunk.len() / out_dim;
            sc.spawn(move || {
                for local_i in 0..n_rows {
                    let i = start + local_i;
                    let tr = &tnf_ref[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
                    let dst = &mut out_chunk[local_i * out_dim..(local_i + 1) * out_dim];
                    for o in 0..k_tnf {
                        let pr = &proj_ref[o * N_TNF_KERNEL..(o + 1) * N_TNF_KERNEL];
                        let mut acc = 0.0f32;
                        for j in 0..N_TNF_KERNEL {
                            acc += tr[j] * pr[j];
                        }
                        dst[o] = acc;
                    }
                    if s > 1 {
                        let ab = &ab_ref[i * s..(i + 1) * s];
                        for j in 0..s {
                            dst[k_tnf + j] = (ab[j].max(0.0).sqrt() - mh_slice[j]) * w_coab;
                        }
                        dst[k_tnf + s] = lt_ref[i] * w_tot;
                    } else {
                        dst[k_tnf] = ab_ref[i] * w_tot;
                    }
                    dst[feat_dim] = 0.0;
                }
            });
        }
    });

    center_anchor_and_l2_normalize(&mut embeddings, n, feat_dim, out_dim);

    LatentFeatures {
        embeddings,
        dim: out_dim,
        tnf_explained_var: explained as f32,
    }
}

/// Center feature columns `[0..feat_dim)`, add an isotropic low-variance anchor in slot `feat_dim`
/// when dataset energy `mean_norm2` is below `0.70`, and L2-normalize each row.
fn center_anchor_and_l2_normalize(mat: &mut [f32], n_rows: usize, feat_dim: usize, out_dim: usize) {
    if n_rows == 0 || out_dim == 0 {
        return;
    }
    let mut mean = vec![0.0f64; feat_dim];
    for i in 0..n_rows {
        let row = &mat[i * out_dim..i * out_dim + feat_dim];
        for j in 0..feat_dim {
            mean[j] += row[j] as f64;
        }
    }
    let inv_n = 1.0 / (n_rows as f64);
    let mean_f: Vec<f32> = mean.iter().map(|&m| (m * inv_n) as f32).collect();

    let mut sum_norm2 = 0.0f64;
    for i in 0..n_rows {
        let row = &mut mat[i * out_dim..i * out_dim + feat_dim];
        let mut n2 = 0.0f64;
        for j in 0..feat_dim {
            row[j] -= mean_f[j];
            n2 += (row[j] as f64) * (row[j] as f64);
        }
        sum_norm2 += n2;
    }
    let mean_norm2 = sum_norm2 * inv_n;
    // Diverse metagenomes have mean_norm2 ~ 0.85..1.0 -> anchor == 0 (pure centered cosine).
    // Homogeneous single-genome inputs have mean_norm2 << 0.3 -> anchor keeps contigs in one tight cluster.
    let anchor = if mean_norm2 < 0.70 {
        ((0.70 - mean_norm2) * 3.0).sqrt() as f32
    } else {
        0.0f32
    };

    for i in 0..n_rows {
        let row = &mut mat[i * out_dim..(i + 1) * out_dim];
        row[feat_dim] = anchor;
        let mut n2 = 0.0f32;
        for &v in row.iter() {
            n2 += v * v;
        }
        let inv = if n2 > 1e-12 { 1.0 / n2.sqrt() } else { 0.0 };
        for v in row.iter_mut() {
            *v *= inv;
        }
    }
}

/// Center every coordinate across contigs and L2-normalize each row to unit length.
#[cfg(test)]
pub fn center_and_l2_normalize(mat: &mut [f32], n_rows: usize, dim: usize) {
    if n_rows == 0 || dim == 0 {
        return;
    }
    let mut mean = vec![0.0f64; dim];
    for i in 0..n_rows {
        let row = &mat[i * dim..(i + 1) * dim];
        for j in 0..dim {
            mean[j] += row[j] as f64;
        }
    }
    let inv_n = 1.0 / (n_rows as f64);
    let mean_f: Vec<f32> = mean.iter().map(|&m| (m * inv_n) as f32).collect();

    for i in 0..n_rows {
        let row = &mut mat[i * dim..(i + 1) * dim];
        let mut n2 = 0.0f32;
        for j in 0..dim {
            row[j] -= mean_f[j];
            n2 += row[j] * row[j];
        }
        let inv = if n2 > 1e-12 { 1.0 / n2.sqrt() } else { 0.0 };
        for v in row.iter_mut() {
            *v *= inv;
        }
    }
}

/// Cyclic Jacobi eigendecomposition for a symmetric `n x n` matrix.
/// Returns `(eigenvalues, eigenvectors)` where column `j` of `eigenvectors` (row-major)
/// is the unit eigenvector for `eigenvalues[j]`.
pub fn jacobi_eigen_sym(a: &mut [f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    let max_sweeps = 60;
    for _ in 0..max_sweeps {
        let mut off_max = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                let abs_apq = apq.abs();
                if abs_apq > off_max {
                    off_max = abs_apq;
                }
                if abs_apq < 1e-12 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r * n + p];
                        let arq = a[r * n + q];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        a[r * n + p] = nrp;
                        a[p * n + r] = nrp;
                        a[r * n + q] = nrq;
                        a[q * n + r] = nrq;
                    }
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
        if off_max < 1e-11 {
            break;
        }
    }

    let eigvals: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    (eigvals, v)
}
