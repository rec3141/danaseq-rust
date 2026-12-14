//! Principal Coordinates Analysis (Classical MDS) with negative-eigenvalue awareness,
//! Lingoes (1971) and Cailliez (1983) corrections, stress diagnostics, and taxon biplot loadings.

use std::io::{self, Write};
use std::path::Path;

use crate::io::{json_escape, json_f64, open_writer, CountTable, DistanceMatrix};
use crate::math::{symmetric_eigen, SymEigen};

/// Negative-eigenvalue correction mode for PCoA.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PcoaCorrection {
    None,
    Lingoes,
    Cailliez,
}

impl PcoaCorrection {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" | "raw" => Some(Self::None),
            "lingoes" => Some(Self::Lingoes),
            "cailliez" => Some(Self::Cailliez),
            _ => None,
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Lingoes => "lingoes",
            Self::Cailliez => "cailliez",
        }
    }
}

/// Taxon biplot loading vector onto the leading PCoA axes.
#[derive(Clone, Debug)]
pub struct BiplotLoading {
    pub taxon: String,
    pub r_pc1: f64,
    pub r_pc2: f64,
    pub vec_len: f64,
}

/// Complete PCoA ordination result.
#[derive(Clone, Debug)]
pub struct PcoaResult {
    pub samples: Vec<String>,
    pub correction: PcoaCorrection,
    pub correction_constant: f64,
    pub n_axes: usize,
    /// Row-major `n_samples x n_axes` coordinates (`coords[sample * n_axes + axis]`).
    pub coords: Vec<f64>,
    /// All eigenvalues in descending order.
    pub eigenvalues: Vec<f64>,
    /// Variance explained (%) relative to sum of positive eigenvalues for the top `n_axes`.
    pub pct_var_positive: Vec<f64>,
    /// Variance explained (%) relative to sum of all eigenvalues for the top `n_axes`.
    pub pct_var_total: Vec<f64>,
    pub n_positive_eigenvalues: usize,
    pub n_negative_eigenvalues: usize,
    pub sum_positive_eigenvalues: f64,
    pub sum_all_eigenvalues: f64,
    pub negative_eigenvalue_fraction: f64,
    pub lingoes_c_est: f64,
    /// Kruskal stress-1 in the retained `n_axes` space.
    pub stress_k: f64,
    /// Kruskal stress-1 across all positive eigenvalues.
    pub stress_full: f64,
    pub biplot_loadings: Vec<BiplotLoading>,
}

/// Double-center `A_ij = -0.5 * D_ij^2` to form Gower's centered inner-product matrix `B`.
pub fn double_center_neg_half_d2(dist: &DistanceMatrix) -> Vec<f64> {
    let n = dist.n();
    let mut b = vec![0.0_f64; n * n];
    if n == 0 {
        return b;
    }
    let mut row_means = vec![0.0_f64; n];
    let inv_n = 1.0 / (n as f64);
    let mut grand_sum = 0.0_f64;
    for i in 0..n {
        let mut rsum = 0.0_f64;
        for j in 0..n {
            let d = dist.get(i, j);
            let a = -0.5 * d * d;
            b[i * n + j] = a;
            rsum += a;
        }
        row_means[i] = rsum * inv_n;
        grand_sum += rsum;
    }
    let grand_mean = grand_sum * inv_n * inv_n;
    for i in 0..n {
        let rm_i = row_means[i];
        let row_base = i * n;
        for j in 0..n {
            b[row_base + j] = b[row_base + j] - rm_i - row_means[j] + grand_mean;
        }
    }
    b
}

/// Compute only the minimum eigenvalue of `B` via Householder tridiagonalization (`tred1`)
/// and eigenvalue-only implicit QL (`tql1`). Used for fast Cailliez constant search.
fn min_eigenvalue_only(matrix: &[f64], n: usize) -> f64 {
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return matrix[0];
    }
    let mut a = matrix.to_vec();
    let mut d = vec![0.0_f64; n];
    let mut e = vec![0.0_f64; n];

    for i in (1..n).rev() {
        let l = i - 1;
        let mut h = 0.0_f64;
        let mut scale = 0.0_f64;
        let row_i = i * n;
        if l > 0 {
            for k in 0..=l {
                scale += a[row_i + k].abs();
            }
            if scale == 0.0 {
                e[i] = a[row_i + l];
            } else {
                let inv_scale = 1.0 / scale;
                for k in 0..=l {
                    let v = a[row_i + k] * inv_scale;
                    a[row_i + k] = v;
                    h += v * v;
                }
                let f = a[row_i + l];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g;
                h -= f * g;
                a[row_i + l] = f - g;
                let mut f_acc = 0.0_f64;
                for j in 0..=l {
                    let mut g_acc = 0.0_f64;
                    let row_j = j * n;
                    for k in 0..=j {
                        g_acc += a[row_j + k] * a[row_i + k];
                    }
                    for k in (j + 1)..=l {
                        g_acc += a[k * n + j] * a[row_i + k];
                    }
                    e[j] = g_acc / h;
                    f_acc += e[j] * a[row_i + j];
                }
                let hh = f_acc / (h + h);
                for j in 0..=l {
                    let f_val = a[row_i + j];
                    let g_val = e[j] - hh * f_val;
                    e[j] = g_val;
                    let row_j = j * n;
                    for k in 0..=j {
                        a[row_j + k] -= f_val * e[k] + g_val * a[row_i + k];
                    }
                }
            }
        } else {
            e[i] = a[row_i + l];
        }
        d[i] = h;
    }
    for i in 0..n {
        d[i] = a[i * n + i];
    }
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;

    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 100 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let mut s = 1.0_f64;
            let mut c = 1.0_f64;
            let mut p = 0.0_f64;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b_val = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b_val;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b_val;
            }
            if r == 0.0 {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    d.into_iter().fold(f64::INFINITY, f64::min)
}

fn shift_distance_add(dist: &DistanceMatrix, c: f64) -> DistanceMatrix {
    let n = dist.n();
    let mut vals = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..n {
            if i != j {
                vals[i * n + j] = dist.get(i, j) + c;
            }
        }
    }
    DistanceMatrix {
        samples: dist.samples.clone(),
        values: vals,
    }
}

fn shift_distance_lingoes(dist: &DistanceMatrix, c: f64) -> DistanceMatrix {
    let n = dist.n();
    let mut vals = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..n {
            if i != j {
                let d = dist.get(i, j);
                vals[i * n + j] = (d * d + 2.0 * c).max(0.0).sqrt();
            }
        }
    }
    DistanceMatrix {
        samples: dist.samples.clone(),
        values: vals,
    }
}

/// Find the exact Cailliez (1983) additive constant `c_C` such that `D + c_C` is Euclidean.
fn find_cailliez_constant(dist: &DistanceMatrix) -> f64 {
    let n = dist.n();
    let max_d = dist
        .values
        .iter()
        .copied()
        .fold(0.0_f64, f64::max)
        .max(1e-6);
    let mut lo = 0.0_f64;
    let mut hi = max_d;
    let tol = -1e-10;

    // Bracket upper bound where min eigenvalue of B(D + hi) >= 0.
    for _ in 0..30 {
        let shifted = shift_distance_add(dist, hi);
        let b = double_center_neg_half_d2(&shifted);
        if min_eigenvalue_only(&b, n) >= tol {
            break;
        }
        lo = hi;
        hi *= 2.0;
    }

    // Monotone bisection (by Cailliez Theorem 1, D + c is Euclidean iff c >= c_C).
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        let shifted = shift_distance_add(dist, mid);
        let b = double_center_neg_half_d2(&shifted);
        if min_eigenvalue_only(&b, n) >= tol {
            hi = mid;
        } else {
            lo = mid;
        }
        if (hi - lo) <= 1e-10 * hi.max(1.0) {
            break;
        }
    }
    hi
}

/// Compute Kruskal stress-1 between input distances `dist` and Euclidean distances of coordinates.
fn compute_stress(dist: &DistanceMatrix, coords: &[f64], n_axes: usize) -> f64 {
    let n = dist.n();
    if n <= 1 || n_axes == 0 {
        return 0.0;
    }
    let mut num = 0.0_f64;
    let mut den = 0.0_f64;
    for i in 0..n {
        let ci = &coords[i * n_axes..(i + 1) * n_axes];
        for j in (i + 1)..n {
            let cj = &coords[j * n_axes..(j + 1) * n_axes];
            let mut sq = 0.0_f64;
            for k in 0..n_axes {
                let diff = ci[k] - cj[k];
                sq += diff * diff;
            }
            let d_hat = sq.sqrt();
            let d_obs = dist.get(i, j);
            let err = d_obs - d_hat;
            num += err * err;
            den += d_obs * d_obs;
        }
    }
    if den <= 0.0 {
        0.0
    } else {
        (num / den).sqrt()
    }
}

/// Run Principal Coordinates Analysis on `dist`.
pub fn run_pcoa(
    dist: &DistanceMatrix,
    max_axes: usize,
    correction: PcoaCorrection,
) -> PcoaResult {
    let n = dist.n();
    let b_raw = double_center_neg_half_d2(dist);
    let eig_raw: SymEigen = symmetric_eigen(&b_raw, n);
    let min_raw = eig_raw
        .values
        .iter()
        .copied()
        .fold(0.0_f64, f64::min);
    let lingoes_c_est = if min_raw < -1e-10 { -min_raw } else { 0.0 };

    let (active_dist, eig, corr_const) = match correction {
        PcoaCorrection::None => (dist.clone(), eig_raw, 0.0),
        PcoaCorrection::Lingoes => {
            if lingoes_c_est > 0.0 {
                let d_corr = shift_distance_lingoes(dist, lingoes_c_est);
                let b_corr = double_center_neg_half_d2(&d_corr);
                let e_corr = symmetric_eigen(&b_corr, n);
                (d_corr, e_corr, lingoes_c_est)
            } else {
                (dist.clone(), eig_raw, 0.0)
            }
        }
        PcoaCorrection::Cailliez => {
            if min_raw < -1e-10 {
                let c_c = find_cailliez_constant(dist);
                let d_corr = shift_distance_add(dist, c_c);
                let b_corr = double_center_neg_half_d2(&d_corr);
                let e_corr = symmetric_eigen(&b_corr, n);
                (d_corr, e_corr, c_c)
            } else {
                (dist.clone(), eig_raw, 0.0)
            }
        }
    };

    let eps = 1e-10_f64;
    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    let mut sum_pos = 0.0_f64;
    let mut sum_neg_abs = 0.0_f64;
    let mut sum_all = 0.0_f64;
    for &lam in &eig.values {
        sum_all += lam;
        if lam > eps {
            n_pos += 1;
            sum_pos += lam;
        } else if lam < -eps {
            n_neg += 1;
            sum_neg_abs += -lam;
        }
    }
    let neg_frac = if sum_pos + sum_neg_abs > 0.0 {
        sum_neg_abs / (sum_pos + sum_neg_abs)
    } else {
        0.0
    };

    let k_out = max_axes.max(1).min(n_pos.max(1)).min(n);

    // Build full positive coordinates for full-space stress and slice top `k_out` axes.
    let mut full_coords = vec![0.0_f64; n * n_pos.max(1)];
    if n_pos > 0 {
        for r in 0..n_pos {
            let scale = eig.values[r].sqrt();
            for i in 0..n {
                full_coords[i * n_pos + r] = eig.vectors[i * n + r] * scale;
            }
        }
    }

    let mut coords = vec![0.0_f64; n * k_out];
    for r in 0..k_out {
        let scale = if eig.values[r] > 0.0 {
            eig.values[r].sqrt()
        } else {
            0.0
        };
        for i in 0..n {
            coords[i * k_out + r] = eig.vectors[i * n + r] * scale;
        }
    }

    let mut pct_var_positive = Vec::with_capacity(k_out);
    let mut pct_var_total = Vec::with_capacity(k_out);
    for r in 0..k_out {
        let lam = eig.values[r].max(0.0);
        pct_var_positive.push(if sum_pos > 0.0 {
            100.0 * lam / sum_pos
        } else {
            0.0
        });
        pct_var_total.push(if sum_all.abs() > 1e-15 {
            100.0 * lam / sum_all
        } else {
            0.0
        });
    }

    let stress_k = compute_stress(&active_dist, &coords, k_out);
    let stress_full = if n_pos > 0 {
        compute_stress(&active_dist, &full_coords, n_pos)
    } else {
        0.0
    };

    PcoaResult {
        samples: dist.samples.clone(),
        correction,
        correction_constant: corr_const,
        n_axes: k_out,
        coords,
        eigenvalues: eig.values,
        pct_var_positive,
        pct_var_total,
        n_positive_eigenvalues: n_pos,
        n_negative_eigenvalues: n_neg,
        sum_positive_eigenvalues: sum_pos,
        sum_all_eigenvalues: sum_all,
        negative_eigenvalue_fraction: neg_frac,
        lingoes_c_est,
        stress_k,
        stress_full,
        biplot_loadings: Vec::new(),
    }
}

/// Compute Pearson correlation biplot loadings of relative taxon abundances onto PC1 and PC2.
pub fn compute_biplot_loadings(
    pcoa: &PcoaResult,
    table: &CountTable,
    top_n: usize,
) -> Vec<BiplotLoading> {
    if top_n == 0 || pcoa.n_axes < 2 || table.n_taxa() == 0 {
        return Vec::new();
    }
    let n = pcoa.samples.len();
    if n < 3 {
        return Vec::new();
    }

    // Align sample order between `pcoa` and `table`.
    let mut sample_map = std::collections::HashMap::with_capacity(table.n_samples());
    for (idx, name) in table.samples.iter().enumerate() {
        sample_map.insert(name.as_str(), idx);
    }
    let mut aligned: Vec<usize> = Vec::with_capacity(n);
    for s in &pcoa.samples {
        if let Some(&idx) = sample_map.get(s.as_str()) {
            aligned.push(idx);
        } else {
            return Vec::new();
        }
    }

    // Extract standardized PC1 and PC2 vectors.
    let mut pc1 = vec![0.0_f64; n];
    let mut pc2 = vec![0.0_f64; n];
    for i in 0..n {
        pc1[i] = pcoa.coords[i * pcoa.n_axes];
        pc2[i] = pcoa.coords[i * pcoa.n_axes + 1];
    }
    let standardize = |v: &mut [f64]| -> bool {
        let mean = v.iter().sum::<f64>() / (v.len() as f64);
        let mut ss = 0.0_f64;
        for x in v.iter_mut() {
            *x -= mean;
            ss += *x * *x;
        }
        if ss <= 1e-18 {
            return false;
        }
        let inv = 1.0 / ss.sqrt();
        for x in v.iter_mut() {
            *x *= inv;
        }
        true
    };
    if !standardize(&mut pc1) || !standardize(&mut pc2) {
        return Vec::new();
    }

    // Precompute sample totals for relative abundances.
    let mut sample_totals = vec![0.0_f64; n];
    for (i, &s_idx) in aligned.iter().enumerate() {
        let tot: f64 = table.sample_slice(s_idx).iter().copied().sum();
        sample_totals[i] = if tot > 0.0 { 1.0 / tot } else { 0.0 };
    }

    let nt = table.n_taxa();
    let mut loadings = Vec::with_capacity(nt);
    let mut col = vec![0.0_f64; n];

    for t in 0..nt {
        let mut mean = 0.0_f64;
        for (i, &s_idx) in aligned.iter().enumerate() {
            let v = table.data[s_idx * nt + t] * sample_totals[i];
            col[i] = v;
            mean += v;
        }
        mean /= n as f64;
        let mut ss = 0.0_f64;
        let mut dot1 = 0.0_f64;
        let mut dot2 = 0.0_f64;
        for i in 0..n {
            let d = col[i] - mean;
            ss += d * d;
            dot1 += d * pc1[i];
            dot2 += d * pc2[i];
        }
        if ss <= 1e-18 {
            continue;
        }
        let inv = 1.0 / ss.sqrt();
        let r1 = (dot1 * inv).clamp(-1.0, 1.0);
        let r2 = (dot2 * inv).clamp(-1.0, 1.0);
        let len = r1.hypot(r2);
        loadings.push(BiplotLoading {
            taxon: table.taxa[t].clone(),
            r_pc1: r1,
            r_pc2: r2,
            vec_len: len,
        });
    }

    loadings.sort_by(|a, b| {
        b.vec_len
            .total_cmp(&a.vec_len)
            .then_with(|| a.taxon.cmp(&b.taxon))
    });
    loadings.truncate(top_n);
    loadings
}

/// Write sample PCoA coordinates to TSV.
pub fn write_pcoa_coords_tsv<P: AsRef<Path>>(path: P, pcoa: &PcoaResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    write!(w, "sample")?;
    for a in 0..pcoa.n_axes {
        write!(w, "\tPC{}", a + 1)?;
    }
    writeln!(w)?;
    for (i, s) in pcoa.samples.iter().enumerate() {
        write!(w, "{s}")?;
        for a in 0..pcoa.n_axes {
            write!(w, "\t{:.8}", pcoa.coords[i * pcoa.n_axes + a])?;
        }
        writeln!(w)?;
    }
    w.flush()
}

/// Write PCoA biplot taxon loadings to TSV.
pub fn write_pcoa_biplot_tsv<P: AsRef<Path>>(
    path: P,
    loadings: &[BiplotLoading],
) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "taxon\tPC1_r\tPC2_r\tvec_len")?;
    for b in loadings {
        writeln!(w, "{}\t{:.6}\t{:.6}\t{:.6}", b.taxon, b.r_pc1, b.r_pc2, b.vec_len)?;
    }
    w.flush()
}

/// Write PCoA summary JSON.
pub fn write_pcoa_json<P: AsRef<Path>>(path: P, pcoa: &PcoaResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "{{")?;
    writeln!(w, "  \"n_samples\": {},", pcoa.samples.len())?;
    writeln!(w, "  \"correction\": {},", json_escape(pcoa.correction.as_str()))?;
    writeln!(
        w,
        "  \"correction_constant\": {},",
        json_f64(pcoa.correction_constant)
    )?;
    writeln!(
        w,
        "  \"n_positive_eigenvalues\": {},",
        pcoa.n_positive_eigenvalues
    )?;
    writeln!(
        w,
        "  \"n_negative_eigenvalues\": {},",
        pcoa.n_negative_eigenvalues
    )?;
    writeln!(
        w,
        "  \"sum_positive_eigenvalues\": {},",
        json_f64(pcoa.sum_positive_eigenvalues)
    )?;
    writeln!(
        w,
        "  \"sum_all_eigenvalues\": {},",
        json_f64(pcoa.sum_all_eigenvalues)
    )?;
    writeln!(
        w,
        "  \"negative_eigenvalue_fraction\": {},",
        json_f64(pcoa.negative_eigenvalue_fraction)
    )?;
    writeln!(
        w,
        "  \"lingoes_c_estimate\": {},",
        json_f64(pcoa.lingoes_c_est)
    )?;
    writeln!(w, "  \"stress_k\": {},", json_f64(pcoa.stress_k))?;
    writeln!(w, "  \"stress_full\": {},", json_f64(pcoa.stress_full))?;
    writeln!(w, "  \"axes\": [")?;
    let mut cum = 0.0_f64;
    for a in 0..pcoa.n_axes {
        cum += pcoa.pct_var_positive[a];
        let comma = if a + 1 < pcoa.n_axes { "," } else { "" };
        writeln!(
            w,
            "    {{\"axis\": \"PC{}\", \"eigenvalue\": {}, \"pct_var_positive\": {}, \"pct_var_total\": {}, \"cum_pct_positive\": {}}}{}",
            a + 1,
            json_f64(pcoa.eigenvalues[a]),
            json_f64(pcoa.pct_var_positive[a]),
            json_f64(pcoa.pct_var_total[a]),
            json_f64(cum),
            comma
        )?;
    }
    writeln!(w, "  ],")?;
    writeln!(w, "  \"biplot_top\": [")?;
    for (i, b) in pcoa.biplot_loadings.iter().enumerate() {
        let comma = if i + 1 < pcoa.biplot_loadings.len() {
            ","
        } else {
            ""
        };
        writeln!(
            w,
            "    {{\"taxon\": {}, \"r_pc1\": {}, \"r_pc2\": {}, \"vec_len\": {}}}{}",
            json_escape(&b.taxon),
            json_f64(b.r_pc1),
            json_f64(b.r_pc2),
            json_f64(b.vec_len),
            comma
        )?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}
