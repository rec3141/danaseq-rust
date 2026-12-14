/// Deterministic PRNG (SplitMix64 + Xoshiro256**), weighted quantiles, symmetric PCA
/// (Householder tridiagonalization + implicit QL), isotonic regression (PAVA), and
/// length-weighted KMeans++.
#[derive(Debug, Clone)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn from_seed(mut seed: u64) -> Self {
        let mut s = [0u64; 4];
        for slot in &mut s {
            seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            *slot = z ^ (z >> 31);
        }
        Self { s }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let result = (self.s[1].wrapping_mul(5)).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    #[inline]
    pub fn gen_range(&mut self, upper: usize) -> usize {
        if upper <= 1 {
            return 0;
        }
        (self.next_u64() % (upper as u64)) as usize
    }
}

/// Computes weighted quantile using cumulative weight linear interpolation (`np.interp(q*total, cumsum, v)`).
pub fn weighted_quantile(values: &[f64], weights: &[f64], q: f64) -> f64 {
    let n = values.len();
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return values[0];
    }
    let mut pairs: Vec<(f64, f64)> = values
        .iter()
        .copied()
        .zip(weights.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut cum = Vec::with_capacity(n);
    let mut total = 0.0f64;
    for &(_, w) in &pairs {
        total += w;
        cum.push(total);
    }
    if total <= 0.0 {
        let pos = q.clamp(0.0, 1.0) * ((n - 1) as f64);
        let lo = pos.floor() as usize;
        let hi = pos.ceil() as usize;
        let frac = pos - (lo as f64);
        return pairs[lo].0 * (1.0 - frac) + pairs[hi].0 * frac;
    }
    let target = q.clamp(0.0, 1.0) * total;
    if target <= cum[0] {
        return pairs[0].0;
    }
    if target >= cum[n - 1] {
        return pairs[n - 1].0;
    }
    let hi = cum.partition_point(|&c| c < target);
    if hi == 0 {
        return pairs[0].0;
    }
    let lo = hi - 1;
    let span = cum[hi] - cum[lo];
    if span <= 0.0 {
        return pairs[hi].0;
    }
    let frac = (target - cum[lo]) / span;
    pairs[lo].0 + frac * (pairs[hi].0 - pairs[lo].0)
}

/// Computes unweighted linear quantile matching NumPy's default `method='linear'`.
pub fn unweighted_quantile(values: &[f64], q: f64) -> f64 {
    let n = values.len();
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return values[0];
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let pos = q.clamp(0.0, 1.0) * ((n - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let frac = pos - (lo as f64);
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

/// Computes N50 over a slice of contig lengths.
pub fn compute_n50(lengths: &[u32]) -> u32 {
    if lengths.is_empty() {
        return 0;
    }
    let mut s = lengths.to_vec();
    s.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = s.iter().map(|&l| l as u64).sum();
    let half = (total as f64) * 0.5;
    let mut acc = 0u64;
    for &l in &s {
        acc += l as u64;
        if (acc as f64) >= half {
            return l;
        }
    }
    *s.last().unwrap_or(&0)
}

/// Computes the top `kp` right singular vectors of centered row-major matrix `x` (`n x d`)
/// via exact symmetric eigendecomposition of `C = X^T X` (`d x d`) using Householder
/// tridiagonalization and implicit QL iteration.
/// Returns a row-major `kp_actual x d` matrix (`kp_actual = kp.min(n).min(d)`).
pub fn top_right_singular_vectors(x: &[f64], n: usize, d: usize, kp: usize) -> (usize, Vec<f64>) {
    let kp_actual = kp.min(n).min(d);
    if kp_actual == 0 || n == 0 || d == 0 {
        return (0, Vec::new());
    }

    // Form symmetric Gram matrix C = X^T X (d x d).
    let mut a = vec![0.0f64; d * d];
    for i in 0..n {
        let row = &x[i * d..(i + 1) * d];
        for r in 0..d {
            let xr = row[r];
            if xr == 0.0 {
                continue;
            }
            let a_row = &mut a[r * d..];
            for c in r..d {
                a_row[c] += xr * row[c];
            }
        }
    }
    for r in 0..d {
        for c in (r + 1)..d {
            a[c * d + r] = a[r * d + c];
        }
    }

    let (evals, evecs_cols) = symmetric_eigen_ql(&mut a, d);

    // Sort eigenvalues descending, tie-break deterministically by index.
    let mut order: Vec<usize> = (0..d).collect();
    order.sort_by(|&i, &j| {
        evals[j]
            .total_cmp(&evals[i])
            .then_with(|| i.cmp(&j))
    });

    // Pack top kp_actual right singular vectors as rows, with deterministic sign.
    let mut vt = vec![0.0f64; kp_actual * d];
    for (out_r, &col_idx) in order.iter().take(kp_actual).enumerate() {
        let mut max_abs = 0.0f64;
        let mut sign = 1.0f64;
        for r in 0..d {
            let v = evecs_cols[r * d + col_idx];
            if v.abs() > max_abs {
                max_abs = v.abs();
                sign = if v < 0.0 { -1.0 } else { 1.0 };
            }
        }
        for r in 0..d {
            vt[out_r * d + r] = evecs_cols[r * d + col_idx] * sign;
        }
    }

    (kp_actual, vt)
}

/// Householder tridiagonalization (`tred2`) + implicit QL (`tql2`) for symmetric `n x n` matrix.
/// Returns `(eigenvalues, eigenvectors_column_major_in_row_major_storage)` where eigenvector `j`
/// is column `j` (`z[row * n + j]`).
fn symmetric_eigen_ql(a: &mut [f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut d = vec![0.0f64; n];
    let mut e = vec![0.0f64; n];
    let mut z = a.to_vec();

    // Householder reduction to tridiagonal form (Algol/EISPACK tred2).
    for i in (1..n).rev() {
        let l = i - 1;
        let mut h = 0.0f64;
        let mut scale = 0.0f64;
        if l > 0 {
            for k in 0..=l {
                scale += z[i * n + k].abs();
            }
            if scale == 0.0 {
                e[i] = z[i * n + l];
            } else {
                for k in 0..=l {
                    z[i * n + k] /= scale;
                    h += z[i * n + k] * z[i * n + k];
                }
                let f = z[i * n + l];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g;
                h -= f * g;
                z[i * n + l] = f - g;
                let mut f_acc = 0.0f64;
                for j in 0..=l {
                    z[j * n + i] = z[i * n + j] / h;
                    let mut g_acc = 0.0f64;
                    for k in 0..=j {
                        g_acc += z[j * n + k] * z[i * n + k];
                    }
                    for k in (j + 1)..=l {
                        g_acc += z[k * n + j] * z[i * n + k];
                    }
                    e[j] = g_acc / h;
                    f_acc += e[j] * z[i * n + j];
                }
                let hh = f_acc / (h + h);
                for j in 0..=l {
                    let fj = z[i * n + j];
                    let gj = e[j] - hh * fj;
                    e[j] = gj;
                    for k in 0..=j {
                        z[j * n + k] -= fj * e[k] + gj * z[i * n + k];
                    }
                }
            }
        } else {
            e[i] = z[i * n + l];
        }
        d[i] = h;
    }

    d[0] = 0.0;
    e[0] = 0.0;

    // Accumulate orthogonal transformation matrices.
    for i in 0..n {
        if d[i] != 0.0 {
            for j in 0..i {
                let mut g = 0.0f64;
                for k in 0..i {
                    g += z[i * n + k] * z[k * n + j];
                }
                for k in 0..i {
                    z[k * n + j] -= g * z[k * n + i];
                }
            }
        }
        d[i] = z[i * n + i];
        z[i * n + i] = 1.0;
        for j in 0..i {
            z[i * n + j] = 0.0;
            z[j * n + i] = 0.0;
        }
    }

    // Implicit QL with Wilkinson shift (tql2).
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;

    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m + 1 < n {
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
            if iter > 60 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r.abs() } else { -r.abs() });
            let mut s = 1.0f64;
            let mut c = 1.0f64;
            let mut p = 0.0f64;
            let mut i = m;
            while i > l {
                i -= 1;
                let f = s * e[i];
                let b = c * e[i];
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
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for k in 0..n {
                    let fk = z[k * n + (i + 1)];
                    z[k * n + (i + 1)] = s * z[k * n + i] + c * fk;
                    z[k * n + i] = c * z[k * n + i] - s * fk;
                }
            }
            if r == 0.0 && i >= l {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    (d, z)
}

/// Exact Pool Adjacent Violators Algorithm (PAVA) for increasing isotonic regression on sorted `x`,
/// averaging tied `x` values before pooling, clamped to `[y_min, y_max]`.
pub fn isotonic_regression_increasing(
    x_sorted: &[f64],
    y_sorted: &[f64],
    y_min: f64,
    y_max: f64,
) -> Vec<f64> {
    let n = x_sorted.len();
    if n == 0 {
        return Vec::new();
    }

    // Group tied x values first (matching sklearn IsotonicRegression).
    let mut blocks: Vec<(usize, usize, f64, f64)> = Vec::new(); // (start, end, sum_y, weight)
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        let mut sum_y = y_sorted[i];
        while j < n && (x_sorted[j] - x_sorted[i]).abs() <= 1e-12 {
            sum_y += y_sorted[j];
            j += 1;
        }
        let w = (j - i) as f64;
        blocks.push((i, j, sum_y, w));
        while blocks.len() >= 2 {
            let b_len = blocks.len();
            let prev = blocks[b_len - 2];
            let curr = blocks[b_len - 1];
            if prev.2 / prev.3 > curr.2 / curr.3 {
                blocks[b_len - 2] = (prev.0, curr.1, prev.2 + curr.2, prev.3 + curr.3);
                blocks.pop();
            } else {
                break;
            }
        }
        i = j;
    }

    let mut out = vec![0.0f64; n];
    for (start, end, sum_y, w) in blocks {
        let val = (sum_y / w).clamp(y_min, y_max);
        for slot in &mut out[start..end] {
            *slot = val;
        }
    }
    out
}

/// Length-weighted KMeans++ clustering on row-major `x` (`n x dim`), returning cluster labels in `0..k`.
pub fn kmeans_pp_weighted(
    x: &[f64],
    n: usize,
    dim: usize,
    weights: &[f64],
    k: usize,
    n_init: usize,
    max_iter: usize,
    seed: u64,
) -> Vec<usize> {
    if n == 0 || k == 0 {
        return Vec::new();
    }
    if k == 1 || n <= 1 {
        return vec![0usize; n];
    }

    let mut rng = Rng::from_seed(seed);
    let mut best_inertia = f64::INFINITY;
    let mut best_labels = vec![0usize; n];

    let mut centroids = vec![0.0f64; k * dim];
    let mut min_d2 = vec![0.0f64; n];
    let mut labels = vec![0usize; n];
    let mut new_labels = vec![0usize; n];
    let mut c_sums = vec![0.0f64; k * dim];
    let mut c_w = vec![0.0f64; k];
    let total_w: f64 = weights.iter().sum();

    for _init in 0..n_init.max(1) {
        // KMeans++ seeding weighted by sample_weight * D^2.
        let first = if total_w > 0.0 {
            let target = rng.next_f64() * total_w;
            let mut acc = 0.0f64;
            let mut chosen = n - 1;
            for (idx, &w) in weights.iter().enumerate() {
                acc += w;
                if acc >= target {
                    chosen = idx;
                    break;
                }
            }
            chosen
        } else {
            rng.gen_range(n)
        };
        centroids[0..dim].copy_from_slice(&x[first * dim..(first + 1) * dim]);

        for i in 0..n {
            min_d2[i] = sq_dist(&x[i * dim..(i + 1) * dim], &centroids[0..dim]);
        }

        for c in 1..k {
            let mut wsum = 0.0f64;
            for i in 0..n {
                wsum += weights[i] * min_d2[i];
            }
            let chosen = if wsum > 0.0 && wsum.is_finite() {
                let target = rng.next_f64() * wsum;
                let mut acc = 0.0f64;
                let mut pick = n - 1;
                for i in 0..n {
                    acc += weights[i] * min_d2[i];
                    if acc >= target {
                        pick = i;
                        break;
                    }
                }
                pick
            } else {
                rng.gen_range(n)
            };
            let c_slice = &mut centroids[c * dim..(c + 1) * dim];
            c_slice.copy_from_slice(&x[chosen * dim..(chosen + 1) * dim]);
            if c + 1 < k {
                for i in 0..n {
                    let d2 = sq_dist(&x[i * dim..(i + 1) * dim], &centroids[c * dim..(c + 1) * dim]);
                    if d2 < min_d2[i] {
                        min_d2[i] = d2;
                    }
                }
            }
        }

        // Lloyd iterations.
        let mut inertia = f64::INFINITY;
        for it in 0..max_iter {
            inertia = 0.0;
            for i in 0..n {
                let xi = &x[i * dim..(i + 1) * dim];
                let mut best_c = 0usize;
                let mut best_d = f64::INFINITY;
                for c in 0..k {
                    let d2 = sq_dist(xi, &centroids[c * dim..(c + 1) * dim]);
                    if d2 < best_d {
                        best_d = d2;
                        best_c = c;
                    }
                }
                new_labels[i] = best_c;
                inertia += weights[i] * best_d;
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
                let xi = &x[i * dim..(i + 1) * dim];
                let cs = &mut c_sums[c * dim..(c + 1) * dim];
                for j in 0..dim {
                    cs[j] += wi * xi[j];
                }
            }
            for c in 0..k {
                if c_w[c] > 0.0 {
                    let inv = 1.0 / c_w[c];
                    for j in 0..dim {
                        centroids[c * dim + j] = c_sums[c * dim + j] * inv;
                    }
                } else {
                    // Re-seed empty cluster to farthest point.
                    let mut far_idx = 0usize;
                    let mut far_d = -1.0f64;
                    for i in 0..n {
                        let d2 = sq_dist(
                            &x[i * dim..(i + 1) * dim],
                            &centroids[labels[i] * dim..(labels[i] + 1) * dim],
                        );
                        if d2 > far_d {
                            far_d = d2;
                            far_idx = i;
                        }
                    }
                    centroids[c * dim..(c + 1) * dim]
                        .copy_from_slice(&x[far_idx * dim..(far_idx + 1) * dim]);
                }
            }
        }

        if inertia < best_inertia {
            best_inertia = inertia;
            best_labels.copy_from_slice(&labels);
        }
    }

    best_labels
}

#[inline]
pub fn sq_dist(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for i in 0..a.len() {
        let d = a[i] - b[i];
        s += d * d;
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_weighted_quantile_and_n50() {
        let vals = [1.0, 2.0, 10.0];
        let w = [1.0, 1.0, 8.0];
        let med = weighted_quantile(&vals, &w, 0.5);
        assert!((med - 5.0).abs() < 1e-6);
        assert_eq!(compute_n50(&[100, 300, 600]), 600);
        assert_eq!(compute_n50(&[400, 400, 200]), 400);
    }

    #[test]
    fn test_pca_top_singular_vectors_orthogonal() {
        // 6 points along x0 = 3*t, x1 = t, x2 = 0.
        let x = [
            -6.0, -2.0, 0.0,
            -3.0, -1.0, 0.0,
             0.0,  0.0, 0.1,
             0.0,  0.0, -0.1,
             3.0,  1.0, 0.0,
             6.0,  2.0, 0.0,
        ];
        let (kp, vt) = top_right_singular_vectors(&x, 6, 3, 2);
        assert_eq!(kp, 2);
        let norm0 = (vt[0] * vt[0] + vt[1] * vt[1] + vt[2] * vt[2]).sqrt();
        assert!((norm0 - 1.0).abs() < 1e-10);
        // Principal direction is proportional to (3, 1, 0) / sqrt(10).
        let expected0 = 3.0 / 10.0f64.sqrt();
        assert!((vt[0].abs() - expected0).abs() < 1e-10);
        // Orthogonal to second vector.
        let dot = vt[0] * vt[3] + vt[1] * vt[4] + vt[2] * vt[5];
        assert!(dot.abs() < 1e-10);
    }

    #[test]
    fn test_isotonic_regression_pava() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let y = [0.0, 1.0, 0.0, 1.0, 1.0];
        let yhat = isotonic_regression_increasing(&x, &y, 0.0, 1.0);
        assert!((yhat[0] - 0.0).abs() < 1e-9);
        assert!((yhat[1] - 0.5).abs() < 1e-9);
        assert!((yhat[2] - 0.5).abs() < 1e-9);
        assert!((yhat[3] - 1.0).abs() < 1e-9);
        assert!((yhat[4] - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_kmeans_pp_weighted_two_clusters() {
        let x = [
            0.0, 0.0,
            0.1, -0.1,
            -0.1, 0.1,
            10.0, 10.0,
            10.2, 9.8,
            9.9, 10.1,
        ];
        let w = [100.0; 6];
        let labels = kmeans_pp_weighted(&x, 6, 2, &w, 2, 2, 20, 42);
        assert_eq!(labels[0], labels[1]);
        assert_eq!(labels[0], labels[2]);
        assert_eq!(labels[3], labels[4]);
        assert_eq!(labels[3], labels[5]);
        assert_ne!(labels[0], labels[3]);
    }
}
