//! Deterministic linear algebra, length-weighted PCA, K-Means++, Gaussian Mixture Model (EM + BIC),
//! weighted Silhouette, and Fisher separation utilities.

/// Deterministic 64-bit SplitMix PRNG.
#[derive(Debug, Clone)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            0
        } else {
            (self.next_u64() % (bound as u64)) as usize
        }
    }
}

/// Squared Euclidean distance between equal-length slices.
#[inline]
pub fn sq_dist(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for i in 0..a.len() {
        let d = a[i] - b[i];
        s += d * d;
    }
    s
}

/// Computes the top `k` length-weighted principal components of row-major matrix `x` (`n x d`)
/// via deterministic orthogonal subspace iteration on the weighted Gram operator `X^T W X`.
/// Returns `(actual_k, singular_values, projected_n_by_k)` where `x` is centered internally.
pub fn weighted_pca(
    x: &[f64],
    weights: &[f64],
    n: usize,
    d: usize,
    max_k: usize,
    seed: u64,
) -> (usize, Vec<f64>, Vec<f64>) {
    let k = max_k.min(n).min(d);
    if k == 0 || n == 0 || d == 0 {
        return (0, Vec::new(), Vec::new());
    }

    let w_sum: f64 = weights.iter().copied().sum::<f64>().max(1e-12);
    let mut wn = vec![0.0f64; n];
    for i in 0..n {
        wn[i] = weights[i] / w_sum;
    }

    // Compute weighted column means and center a working copy.
    let mut mean = vec![0.0f64; d];
    for i in 0..n {
        let wi = wn[i];
        let row = &x[i * d..(i + 1) * d];
        for j in 0..d {
            mean[j] += wi * row[j];
        }
    }
    let mut xc = vec![0.0f64; n * d];
    for i in 0..n {
        let src = &x[i * d..(i + 1) * d];
        let dst = &mut xc[i * d..(i + 1) * d];
        for j in 0..d {
            dst[j] = src[j] - mean[j];
        }
    }

    // For very large matrices (n > 4000), fit the orthonormal subspace basis Q on a
    // deterministic length-prioritized subsample of 4000 rows, then project all n rows in one pass.
    let fit_indices: Vec<usize> = if n <= 4000 {
        (0..n).collect()
    } else {
        let mut by_w: Vec<usize> = (0..n).collect();
        by_w.sort_by(|&a, &b| {
            weights[b]
                .partial_cmp(&weights[a])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut sel = by_w[..2000].to_vec();
        let mut sub_rng = Rng64::new(seed ^ 0xD1B5_4A32_D192_ED03);
        let rem = &by_w[2000..];
        for _ in 0..2000 {
            sel.push(rem[sub_rng.next_usize(rem.len().max(1))]);
        }
        sel.sort_unstable();
        sel.dedup();
        sel
    };
    let n_fit = fit_indices.len();
    let fit_w_sum: f64 = fit_indices.iter().map(|&i| weights[i]).sum::<f64>().max(1e-12);
    let fit_wn: Vec<f64> = fit_indices.iter().map(|&i| weights[i] / fit_w_sum).collect();

    // Oversampled block subspace iteration: Q is `d x m` stored column-major as `m` vectors of length `d`.
    let m = (k + 4).min(d).min(n_fit);
    let mut rng = Rng64::new(seed ^ 0x517C_C1B7_2722_0A95);
    let mut q: Vec<Vec<f64>> = (0..m)
        .map(|_| (0..d).map(|_| rng.next_f64() - 0.5).collect())
        .collect();
    orthonormalize(&mut q);

    let mut y_fit = vec![0.0f64; n_fit * m];
    let n_iter = 5usize;
    for _ in 0..n_iter {
        for (fi, &i) in fit_indices.iter().enumerate() {
            let row = &xc[i * d..(i + 1) * d];
            let y_row = &mut y_fit[fi * m..(fi + 1) * m];
            for c in 0..m {
                let col = &q[c];
                let mut acc = 0.0;
                for j in 0..d {
                    acc += row[j] * col[j];
                }
                y_row[c] = acc;
            }
        }
        for col in &mut q {
            col.fill(0.0);
        }
        for (fi, &i) in fit_indices.iter().enumerate() {
            let wi = fit_wn[fi];
            let row = &xc[i * d..(i + 1) * d];
            let y_row = &y_fit[fi * m..(fi + 1) * m];
            for c in 0..m {
                let scale = wi * y_row[c];
                let col = &mut q[c];
                for j in 0..d {
                    col[j] += scale * row[j];
                }
            }
        }
        orthonormalize(&mut q);
    }

    // Project all n rows onto Q (n x m) and form small m x m symmetric covariance B = (Xc Q)^T W (Xc Q).
    let mut y = vec![0.0f64; n * m];
    for i in 0..n {
        let row = &xc[i * d..(i + 1) * d];
        let y_row = &mut y[i * m..(i + 1) * m];
        for c in 0..m {
            let col = &q[c];
            let mut acc = 0.0;
            for j in 0..d {
                acc += row[j] * col[j];
            }
            y_row[c] = acc;
        }
    }

    let mut b = vec![0.0f64; m * m];
    for i in 0..n {
        let wi = wn[i];
        let y_row = &y[i * m..(i + 1) * m];
        for r in 0..m {
            let wr = wi * y_row[r];
            for c in r..m {
                b[r * m + c] += wr * y_row[c];
            }
        }
    }
    for r in 0..m {
        for c in 0..r {
            b[r * m + c] = b[c * m + r];
        }
    }

    let (eigvals, eigvecs) = jacobi_symmetric(&b, m);
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b_idx| {
        eigvals[b_idx]
            .partial_cmp(&eigvals[a])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut svals = Vec::with_capacity(k);
    let mut proj = vec![0.0f64; n * k];
    for comp in 0..k {
        let idx = order[comp];
        let sv = eigvals[idx].max(0.0).sqrt();
        svals.push(sv);
        // Eigenvector column `idx` of B rotates Y into exact PC coordinates.
        let mut v = vec![0.0f64; m];
        for r in 0..m {
            v[r] = eigvecs[r * m + idx];
        }
        // Deterministic sign canonicalization based on max-abs loading in original space.
        let mut orig_v = vec![0.0f64; d];
        for c in 0..m {
            let vc = v[c];
            let qcol = &q[c];
            for j in 0..d {
                orig_v[j] += vc * qcol[j];
            }
        }
        let mut max_j = 0usize;
        let mut max_abs = -1.0f64;
        for (j, &val) in orig_v.iter().enumerate() {
            if val.abs() > max_abs {
                max_abs = val.abs();
                max_j = j;
            }
        }
        let sign = if orig_v[max_j] < 0.0 { -1.0 } else { 1.0 };

        for i in 0..n {
            let y_row = &y[i * m..(i + 1) * m];
            let mut acc = 0.0;
            for c in 0..m {
                acc += y_row[c] * v[c];
            }
            proj[i * k + comp] = acc * sign;
        }
    }

    (k, svals, proj)
}

fn orthonormalize(cols: &mut [Vec<f64>]) {
    for i in 0..cols.len() {
        // Modified Gram-Schmidt twice for numerical stability.
        for _ in 0..2 {
            for j in 0..i {
                let mut dot = 0.0;
                for t in 0..cols[i].len() {
                    dot += cols[i][t] * cols[j][t];
                }
                for t in 0..cols[i].len() {
                    cols[i][t] -= dot * cols[j][t];
                }
            }
        }
        let norm: f64 = cols[i].iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm > 1e-12 {
            for v in &mut cols[i] {
                *v /= norm;
            }
        } else {
            cols[i].fill(0.0);
        }
    }
}

/// Cyclic Jacobi eigensolver for a small `m x m` real symmetric matrix.
/// Returns `(eigenvalues, eigenvectors_row_major)` where column `j` is eigenvector `j`.
pub fn jacobi_symmetric(mat: &[f64], m: usize) -> (Vec<f64>, Vec<f64>) {
    let mut a = mat.to_vec();
    let mut v = vec![0.0f64; m * m];
    for i in 0..m {
        v[i * m + i] = 1.0;
    }
    if m <= 1 {
        let ev = if m == 1 { vec![a[0]] } else { Vec::new() };
        return (ev, v);
    }

    for _sweep in 0..60 {
        let mut max_off = 0.0f64;
        for p in 0..m {
            for q in (p + 1)..m {
                let apq = a[p * m + q];
                if apq.abs() > max_off {
                    max_off = apq.abs();
                }
                if apq.abs() < 1e-13 {
                    continue;
                }
                let app = a[p * m + p];
                let aqq = a[q * m + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * m + p] = app - t * apq;
                a[q * m + q] = aqq + t * apq;
                a[p * m + q] = 0.0;
                a[q * m + p] = 0.0;

                for r in 0..m {
                    if r != p && r != q {
                        let arp = a[r * m + p];
                        let arq = a[r * m + q];
                        a[r * m + p] = c * arp - s * arq;
                        a[p * m + r] = a[r * m + p];
                        a[r * m + q] = s * arp + c * arq;
                        a[q * m + r] = a[r * m + q];
                    }
                }
                for r in 0..m {
                    let vrp = v[r * m + p];
                    let vrq = v[r * m + q];
                    v[r * m + p] = c * vrp - s * vrq;
                    v[r * m + q] = s * vrp + c * vrq;
                }
            }
        }
        if max_off < 1e-12 {
            break;
        }
    }

    let eigvals = (0..m).map(|i| a[i * m + i]).collect();
    (eigvals, v)
}

/// Weighted K-Means++ clustering with multiple restarts; returns `(labels, centers, inertia)`.
pub fn kmeans_pp_weighted(
    x: &[f64],
    weights: &[f64],
    n: usize,
    d: usize,
    k: usize,
    restarts: usize,
    max_iter: usize,
    seed: u64,
) -> (Vec<usize>, Vec<f64>, f64) {
    if k <= 1 || n == 0 {
        let mut center = vec![0.0f64; d];
        let mut ws = 0.0;
        for i in 0..n {
            let w = weights[i];
            ws += w;
            let row = &x[i * d..(i + 1) * d];
            for j in 0..d {
                center[j] += w * row[j];
            }
        }
        if ws > 0.0 {
            for v in &mut center {
                *v /= ws;
            }
        }
        let mut inertia = 0.0;
        for i in 0..n {
            inertia += weights[i] * sq_dist(&x[i * d..(i + 1) * d], &center);
        }
        return (vec![0usize; n], center, inertia);
    }

    let mut rng = Rng64::new(seed);
    let mut best_labels = vec![0usize; n];
    let mut best_centers = vec![0.0f64; k * d];
    let mut best_inertia = f64::INFINITY;

    let w_total: f64 = weights.iter().copied().sum::<f64>().max(1e-12);

    for _r in 0..restarts.max(1) {
        let mut centers = vec![0.0f64; k * d];
        // Pick first centroid proportional to weight.
        let target0 = rng.next_f64() * w_total;
        let mut acc = 0.0;
        let mut idx0 = n - 1;
        for i in 0..n {
            acc += weights[i];
            if acc >= target0 {
                idx0 = i;
                break;
            }
        }
        centers[0..d].copy_from_slice(&x[idx0 * d..(idx0 + 1) * d]);

        let mut min_d2 = vec![f64::INFINITY; n];
        for c in 1..k {
            let prev = &centers[(c - 1) * d..c * d];
            let mut sum_wd2 = 0.0;
            for i in 0..n {
                let d2 = sq_dist(&x[i * d..(i + 1) * d], prev);
                if d2 < min_d2[i] {
                    min_d2[i] = d2;
                }
                sum_wd2 += weights[i] * min_d2[i];
            }
            let pick = if sum_wd2 <= 1e-15 {
                rng.next_usize(n)
            } else {
                let t = rng.next_f64() * sum_wd2;
                let mut a = 0.0;
                let mut chosen = n - 1;
                for i in 0..n {
                    a += weights[i] * min_d2[i];
                    if a >= t {
                        chosen = i;
                        break;
                    }
                }
                chosen
            };
            centers[c * d..(c + 1) * d].copy_from_slice(&x[pick * d..(pick + 1) * d]);
        }

        let mut labels = vec![0usize; n];
        let mut inertia = f64::INFINITY;
        for _iter in 0..max_iter {
            let mut changed = false;
            inertia = 0.0;
            for i in 0..n {
                let row = &x[i * d..(i + 1) * d];
                let mut best_c = 0;
                let mut best_d = f64::INFINITY;
                for c in 0..k {
                    let dd = sq_dist(row, &centers[c * d..(c + 1) * d]);
                    if dd < best_d {
                        best_d = dd;
                        best_c = c;
                    }
                }
                if labels[i] != best_c {
                    labels[i] = best_c;
                    changed = true;
                }
                inertia += weights[i] * best_d;
            }
            if !changed {
                break;
            }
            let mut sums = vec![0.0f64; k * d];
            let mut wsums = vec![0.0f64; k];
            for i in 0..n {
                let c = labels[i];
                let w = weights[i];
                wsums[c] += w;
                let row = &x[i * d..(i + 1) * d];
                let dst = &mut sums[c * d..(c + 1) * d];
                for j in 0..d {
                    dst[j] += w * row[j];
                }
            }
            for c in 0..k {
                if wsums[c] > 1e-12 {
                    for j in 0..d {
                        centers[c * d + j] = sums[c * d + j] / wsums[c];
                    }
                }
            }
        }

        if inertia < best_inertia {
            best_inertia = inertia;
            best_labels = labels;
            best_centers = centers;
        }
    }

    (best_labels, best_centers, best_inertia)
}

/// Result of fitting a weighted diagonal-covariance Gaussian Mixture Model.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct GmmFit {
    pub k: usize,
    pub labels: Vec<usize>,
    pub means: Vec<f64>,
    pub vars: Vec<f64>,
    pub pis: Vec<f64>,
    pub log_likelihood: f64,
    pub bic: f64,
}

/// Fits a length-weighted diagonal-covariance Gaussian Mixture Model via EM
/// initialized from weighted K-Means++. Uses effective sample size `n_eff` for BIC.
pub fn fit_diag_gmm(
    x: &[f64],
    weights: &[f64],
    n: usize,
    d: usize,
    k: usize,
    seed: u64,
) -> GmmFit {
    let w_sum: f64 = weights.iter().copied().sum::<f64>().max(1e-12);
    // Normalize weights to sum to `n` so log-likelihood and BIC sit on contig-count scale.
    let scale = (n as f64) / w_sum;
    let wn: Vec<f64> = weights.iter().map(|&w| w * scale).collect();
    let var_floor = 1e-3f64;

    if k <= 1 || n <= 1 {
        let mut mean = vec![0.0f64; d];
        for i in 0..n {
            let w = wn[i];
            let row = &x[i * d..(i + 1) * d];
            for j in 0..d {
                mean[j] += w * row[j];
            }
        }
        for v in &mut mean {
            *v /= n.max(1) as f64;
        }
        let mut var = vec![0.0f64; d];
        for i in 0..n {
            let w = wn[i];
            let row = &x[i * d..(i + 1) * d];
            for j in 0..d {
                let diff = row[j] - mean[j];
                var[j] += w * diff * diff;
            }
        }
        for v in &mut var {
            *v = (*v / n.max(1) as f64).max(var_floor);
        }
        let ll = eval_diag_gmm_ll(x, &wn, n, d, 1, &mean, &var, &[1.0]);
        let n_params = (2 * d) as f64;
        let bic = -2.0 * ll + n_params * (n.max(2) as f64).ln();
        return GmmFit {
            k: 1,
            labels: vec![0; n],
            means: mean,
            vars: var,
            pis: vec![1.0],
            log_likelihood: ll,
            bic,
        };
    }

    let (init_labels, init_centers, _) =
        kmeans_pp_weighted(x, weights, n, d, k, 6, 30, seed);

    let mut means = init_centers;
    let mut vars = vec![0.0f64; k * d];
    let mut pis = vec![0.0f64; k];

    // Initialize variances and mixing weights from K-Means++ clusters.
    let mut wsums = vec![0.0f64; k];
    for i in 0..n {
        let c = init_labels[i];
        let w = wn[i];
        wsums[c] += w;
        let row = &x[i * d..(i + 1) * d];
        let m = &means[c * d..(c + 1) * d];
        let v = &mut vars[c * d..(c + 1) * d];
        for j in 0..d {
            let diff = row[j] - m[j];
            v[j] += w * diff * diff;
        }
    }
    for c in 0..k {
        pis[c] = (wsums[c] / n as f64).max(1e-4);
        let denom = wsums[c].max(1e-6);
        for j in 0..d {
            vars[c * d + j] = (vars[c * d + j] / denom).max(var_floor);
        }
    }
    let pi_sum: f64 = pis.iter().sum();
    for p in &mut pis {
        *p /= pi_sum;
    }

    let mut resp = vec![0.0f64; n * k];
    let mut prev_ll = f64::NEG_INFINITY;
    let mut ll = f64::NEG_INFINITY;
    let log2pi = (2.0 * std::f64::consts::PI).ln();

    for _iter in 0..45 {
        // Precompute component log-normalizers.
        let mut log_norm = vec![0.0f64; k];
        for c in 0..k {
            let mut s = 0.0;
            for j in 0..d {
                s += vars[c * d + j].ln();
            }
            log_norm[c] = pis[c].max(1e-12).ln() - 0.5 * ((d as f64) * log2pi + s);
        }

        // E-step.
        ll = 0.0;
        let mut log_probs = vec![0.0f64; k];
        for i in 0..n {
            let row = &x[i * d..(i + 1) * d];
            let mut max_lp = f64::NEG_INFINITY;
            for c in 0..k {
                let m = &means[c * d..(c + 1) * d];
                let v = &vars[c * d..(c + 1) * d];
                let mut quad = 0.0;
                for j in 0..d {
                    let diff = row[j] - m[j];
                    quad += (diff * diff) / v[j];
                }
                let lp = log_norm[c] - 0.5 * quad;
                log_probs[c] = lp;
                if lp > max_lp {
                    max_lp = lp;
                }
            }
            let mut sum_exp = 0.0;
            for c in 0..k {
                let e = (log_probs[c] - max_lp).exp();
                resp[i * k + c] = e;
                sum_exp += e;
            }
            let lse = max_lp + sum_exp.max(1e-300).ln();
            ll += wn[i] * lse;
            let inv = 1.0 / sum_exp.max(1e-300);
            for c in 0..k {
                resp[i * k + c] *= inv;
            }
        }

        if (ll - prev_ll).abs() < 1e-3 * (n as f64).max(1.0) {
            break;
        }
        prev_ll = ll;

        // M-step.
        let mut nk = vec![0.0f64; k];
        let mut new_means = vec![0.0f64; k * d];
        for i in 0..n {
            let wi = wn[i];
            let row = &x[i * d..(i + 1) * d];
            for c in 0..k {
                let r = wi * resp[i * k + c];
                nk[c] += r;
                let dst = &mut new_means[c * d..(c + 1) * d];
                for j in 0..d {
                    dst[j] += r * row[j];
                }
            }
        }
        for c in 0..k {
            if nk[c] > 1e-6 {
                for j in 0..d {
                    means[c * d + j] = new_means[c * d + j] / nk[c];
                }
            }
            pis[c] = (nk[c] / n as f64).max(1e-4);
        }
        let p_sum: f64 = pis.iter().sum();
        for p in &mut pis {
            *p /= p_sum;
        }

        vars.fill(0.0);
        for i in 0..n {
            let wi = wn[i];
            let row = &x[i * d..(i + 1) * d];
            for c in 0..k {
                let r = wi * resp[i * k + c];
                let m = &means[c * d..(c + 1) * d];
                let dst = &mut vars[c * d..(c + 1) * d];
                for j in 0..d {
                    let diff = row[j] - m[j];
                    dst[j] += r * diff * diff;
                }
            }
        }
        for c in 0..k {
            let denom = nk[c].max(1e-6);
            for j in 0..d {
                vars[c * d + j] = (vars[c * d + j] / denom).max(var_floor);
            }
        }
    }

    let mut labels = vec![0usize; n];
    for i in 0..n {
        let mut best_c = 0;
        let mut best_r = -1.0;
        for c in 0..k {
            let r = resp[i * k + c];
            if r > best_r {
                best_r = r;
                best_c = c;
            }
        }
        labels[i] = best_c;
    }

    let n_params = (k * (2 * d) + (k - 1)) as f64;
    let bic = -2.0 * ll + n_params * (n.max(2) as f64).ln();

    GmmFit {
        k,
        labels,
        means,
        vars,
        pis,
        log_likelihood: ll,
        bic,
    }
}

fn eval_diag_gmm_ll(
    x: &[f64],
    wn: &[f64],
    n: usize,
    d: usize,
    k: usize,
    means: &[f64],
    vars: &[f64],
    pis: &[f64],
) -> f64 {
    let log2pi = (2.0 * std::f64::consts::PI).ln();
    let mut log_norm = vec![0.0f64; k];
    for c in 0..k {
        let mut s = 0.0;
        for j in 0..d {
            s += vars[c * d + j].ln();
        }
        log_norm[c] = pis[c].max(1e-12).ln() - 0.5 * ((d as f64) * log2pi + s);
    }
    let mut ll = 0.0;
    for i in 0..n {
        let row = &x[i * d..(i + 1) * d];
        let mut max_lp = f64::NEG_INFINITY;
        let mut lps = vec![0.0f64; k];
        for c in 0..k {
            let m = &means[c * d..(c + 1) * d];
            let v = &vars[c * d..(c + 1) * d];
            let mut quad = 0.0;
            for j in 0..d {
                let diff = row[j] - m[j];
                quad += (diff * diff) / v[j];
            }
            let lp = log_norm[c] - 0.5 * quad;
            lps[c] = lp;
            if lp > max_lp {
                max_lp = lp;
            }
        }
        let sum_e: f64 = lps.iter().map(|&lp| (lp - max_lp).exp()).sum();
        ll += wn[i] * (max_lp + sum_e.max(1e-300).ln());
    }
    ll
}

/// Computes length-weighted Euclidean Silhouette score in `[-1, 1]`.
/// Subsamples deterministically to `<= 400` longest/stratified points when `n > 400`.
pub fn weighted_silhouette(
    x: &[f64],
    weights: &[f64],
    labels: &[usize],
    n: usize,
    d: usize,
    k: usize,
    seed: u64,
) -> f64 {
    if k < 2 || n < k {
        return -1.0;
    }

    let indices: Vec<usize> = if n <= 400 {
        (0..n).collect()
    } else {
        // Take top 200 longest contigs plus 200 deterministically sampled contigs.
        let mut by_w: Vec<usize> = (0..n).collect();
        by_w.sort_by(|&a, &b| {
            weights[b]
                .partial_cmp(&weights[a])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut sel = by_w[..200].to_vec();
        let mut rng = Rng64::new(seed ^ 0xA5A5_5A5A);
        let rem = &by_w[200..];
        let stride = rem.len().max(1);
        for _ in 0..200 {
            sel.push(rem[rng.next_usize(stride)]);
        }
        sel.sort_unstable();
        sel.dedup();
        sel
    };

    let m = indices.len();
    let mut sil_num = 0.0f64;
    let mut sil_den = 0.0f64;

    let mut cluster_w = vec![0.0f64; k];
    for &idx in &indices {
        cluster_w[labels[idx]] += weights[idx];
    }

    for &i in &indices {
        let ci = labels[i];
        let wi = weights[i];
        let ri = &x[i * d..(i + 1) * d];
        let mut dist_sum = vec![0.0f64; k];
        let mut w_acc = vec![0.0f64; k];
        for &j in &indices {
            if i == j {
                continue;
            }
            let cj = labels[j];
            let wj = weights[j];
            let dist = sq_dist(ri, &x[j * d..(j + 1) * d]).sqrt();
            dist_sum[cj] += wj * dist;
            w_acc[cj] += wj;
        }
        let a_i = if w_acc[ci] > 1e-12 {
            dist_sum[ci] / w_acc[ci]
        } else {
            0.0
        };
        let mut b_i = f64::INFINITY;
        for c in 0..k {
            if c != ci && w_acc[c] > 1e-12 {
                let avg = dist_sum[c] / w_acc[c];
                if avg < b_i {
                    b_i = avg;
                }
            }
        }
        if b_i.is_finite() {
            let denom = a_i.max(b_i);
            let s_i = if denom > 1e-12 {
                (b_i - a_i) / denom
            } else {
                0.0
            };
            sil_num += wi * s_i;
            sil_den += wi;
        }
    }

    if sil_den > 1e-12 && m >= 2 {
        sil_num / sil_den
    } else {
        -1.0
    }
}

/// Computes the 1D Fisher linear discriminant separation (`|m1 - m2| / sqrt(v1 + v2)`)
/// along the line joining two cluster centroids in feature space `x`.
pub fn fisher_centroid_separation(
    x: &[f64],
    weights: &[f64],
    d: usize,
    idx_a: &[usize],
    idx_b: &[usize],
) -> f64 {
    if idx_a.is_empty() || idx_b.is_empty() || d == 0 {
        return 0.0;
    }
    let mut ma = vec![0.0f64; d];
    let mut mb = vec![0.0f64; d];
    let mut wa = 0.0;
    let mut wb = 0.0;
    for &i in idx_a {
        let w = weights[i];
        wa += w;
        let r = &x[i * d..(i + 1) * d];
        for j in 0..d {
            ma[j] += w * r[j];
        }
    }
    for &i in idx_b {
        let w = weights[i];
        wb += w;
        let r = &x[i * d..(i + 1) * d];
        for j in 0..d {
            mb[j] += w * r[j];
        }
    }
    if wa <= 1e-12 || wb <= 1e-12 {
        return 0.0;
    }
    let mut dir = vec![0.0f64; d];
    let mut norm2 = 0.0;
    for j in 0..d {
        ma[j] /= wa;
        mb[j] /= wb;
        let diff = ma[j] - mb[j];
        dir[j] = diff;
        norm2 += diff * diff;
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
    for j in 0..d {
        mean_a += ma[j] * dir[j];
        mean_b += mb[j] * dir[j];
    }
    let mut va = 0.0;
    for &i in idx_a {
        let r = &x[i * d..(i + 1) * d];
        let mut p = 0.0;
        for j in 0..d {
            p += r[j] * dir[j];
        }
        let diff = p - mean_a;
        va += weights[i] * diff * diff;
    }
    va /= wa;

    let mut vb = 0.0;
    for &i in idx_b {
        let r = &x[i * d..(i + 1) * d];
        let mut p = 0.0;
        for j in 0..d {
            p += r[j] * dir[j];
        }
        let diff = p - mean_b;
        vb += weights[i] * diff * diff;
    }
    vb /= wb;

    (mean_a - mean_b).abs() / (va + vb).sqrt().max(1e-9)
}
