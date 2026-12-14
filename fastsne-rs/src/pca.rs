//! Deterministic randomized SVD / power-iteration PCA with exact Jacobi eigendecomposition.

use crate::rng::Rng;

/// Result of PCA projection (`n_rows x n_components`).
pub struct PcaResult {
    pub n_rows: usize,
    pub n_components: usize,
    /// Row-major projected coordinates (`n_rows * n_components`).
    pub scores: Vec<f32>,
    /// Singular values for each retained component.
    pub singular_values: Vec<f64>,
}

/// Projects row-major `data` (`n_rows x n_dims`) onto its top `n_components` principal components.
///
/// Uses Halko-Martinsson-Tropp randomized SVD with `q = 2` power iterations and deterministic
/// column-sign normalization so projections are reproducible across thread counts.
pub fn randomized_pca(
    data: &[f32],
    n_rows: usize,
    n_dims: usize,
    n_components: usize,
    seed: u64,
    threads: usize,
) -> PcaResult {
    assert_eq!(data.len(), n_rows * n_dims);
    let r = n_components.min(n_rows).min(n_dims);
    if n_rows == 0 || n_dims == 0 || r == 0 {
        return PcaResult {
            n_rows,
            n_components: 0,
            scores: Vec::new(),
            singular_values: Vec::new(),
        };
    }

    // Center matrix X into row-major f32 buffer.
    let mut means = vec![0.0f64; n_dims];
    for i in 0..n_rows {
        let row = &data[i * n_dims..(i + 1) * n_dims];
        for j in 0..n_dims {
            means[j] += row[j] as f64;
        }
    }
    let inv_n = 1.0 / (n_rows as f64);
    for m in &mut means {
        *m *= inv_n;
    }

    let mut x = vec![0.0f32; n_rows * n_dims];
    for i in 0..n_rows {
        let src = &data[i * n_dims..(i + 1) * n_dims];
        let dst = &mut x[i * n_dims..(i + 1) * n_dims];
        for j in 0..n_dims {
            dst[j] = (src[j] as f64 - means[j]) as f32;
        }
    }

    let threads = threads.max(1);
    let oversample = 10usize;
    let l = (r + oversample).min(n_rows).min(n_dims);

    // Direct exact covariance eigendecomposition when D is small or l covers all dimensions.
    if n_dims <= 64 || l == n_dims {
        return exact_cov_pca(&x, n_rows, n_dims, r, threads);
    }

    // Draw Gaussian test matrix Omega (D x l) in column-major layout (l columns of length D).
    let mut rng = Rng::from_stream(seed, 0x5043415f52535644);
    let mut w_cols = vec![0.0f64; l * n_dims];
    for v in &mut w_cols {
        *v = rng.normal_f64();
    }

    // Y = X * Omega (N x l, stored as l columns of length N).
    let mut q_cols = vec![0.0f64; l * n_rows];
    matmul_x_cols(&x, n_rows, n_dims, &w_cols, l, &mut q_cols, threads);
    let q_rank = orthonormalize_cols(&mut q_cols, n_rows, l);

    // Power iterations: Z = X^T * Q -> orthonormalize -> Y = X * W -> orthonormalize.
    let mut z_cols = vec![0.0f64; q_rank * n_dims];
    let n_power = 2usize;
    let mut cur_rank = q_rank;
    for _ in 0..n_power {
        z_cols.resize(cur_rank * n_dims, 0.0);
        matmul_xt_cols(&x, n_rows, n_dims, &q_cols, cur_rank, &mut z_cols, threads);
        cur_rank = orthonormalize_cols(&mut z_cols, n_dims, cur_rank);
        if cur_rank == 0 {
            break;
        }
        q_cols.resize(cur_rank * n_rows, 0.0);
        matmul_x_cols(&x, n_rows, n_dims, &z_cols, cur_rank, &mut q_cols, threads);
        cur_rank = orthonormalize_cols(&mut q_cols, n_rows, cur_rank);
        if cur_rank == 0 {
            break;
        }
    }

    if cur_rank == 0 {
        return PcaResult {
            n_rows,
            n_components: r,
            scores: vec![0.0f32; n_rows * r],
            singular_values: vec![0.0f64; r],
        };
    }

    // Form B^T = X^T * Q (cur_rank columns of length D).
    let mut bt_cols = vec![0.0f64; cur_rank * n_dims];
    matmul_xt_cols(&x, n_rows, n_dims, &q_cols, cur_rank, &mut bt_cols, threads);

    // Gram matrix G = B * B^T (cur_rank x cur_rank symmetric).
    let mut gram = vec![0.0f64; cur_rank * cur_rank];
    for a in 0..cur_rank {
        let ca = &bt_cols[a * n_dims..(a + 1) * n_dims];
        for b in a..cur_rank {
            let cb = &bt_cols[b * n_dims..(b + 1) * n_dims];
            let dot = dot_f64(ca, cb);
            gram[a * cur_rank + b] = dot;
            gram[b * cur_rank + a] = dot;
        }
    }

    let (eigvals, eigvecs) = jacobi_eigen_symmetric(&gram, cur_rank);
    let keep = r.min(cur_rank);

    // Compute right singular vectors V (keep columns of length D) with deterministic sign flip.
    let mut v_cols = vec![0.0f64; keep * n_dims];
    let mut singular_values = vec![0.0f64; r];
    for k in 0..keep {
        let sigma = eigvals[k].max(0.0).sqrt();
        singular_values[k] = sigma;
        if sigma <= 1e-12 {
            continue;
        }
        let inv_sigma = 1.0 / sigma;
        let v_col = &mut v_cols[k * n_dims..(k + 1) * n_dims];
        for a in 0..cur_rank {
            let coeff = eigvecs[a * cur_rank + k] * inv_sigma;
            let bt_a = &bt_cols[a * n_dims..(a + 1) * n_dims];
            for j in 0..n_dims {
                v_col[j] += coeff * bt_a[j];
            }
        }
        canonicalize_sign(v_col);
    }

    // Project exact scores = X * V (n_rows x keep), pad to r if cur_rank < r.
    let mut scores_cols = vec![0.0f64; keep * n_rows];
    matmul_x_cols(&x, n_rows, n_dims, &v_cols, keep, &mut scores_cols, threads);

    let mut scores = vec![0.0f32; n_rows * r];
    for k in 0..keep {
        let col = &scores_cols[k * n_rows..(k + 1) * n_rows];
        for i in 0..n_rows {
            scores[i * r + k] = col[i] as f32;
        }
    }

    PcaResult {
        n_rows,
        n_components: r,
        scores,
        singular_values,
    }
}

/// Exact PCA via parallel `X^T X` covariance matrix and Jacobi eigendecomposition (for small D).
fn exact_cov_pca(
    x: &[f32],
    n_rows: usize,
    n_dims: usize,
    r: usize,
    threads: usize,
) -> PcaResult {
    let mut xtx = vec![0.0f64; n_dims * n_dims];
    let eff_threads = threads.min(n_rows).max(1);

    if eff_threads == 1 {
        accum_xtx(x, 0, n_rows, n_dims, &mut xtx);
    } else {
        let chunk = (n_rows + eff_threads - 1) / eff_threads;
        let partials: Vec<Vec<f64>> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(eff_threads);
            for t in 0..eff_threads {
                let start = t * chunk;
                if start >= n_rows {
                    break;
                }
                let end = (start + chunk).min(n_rows);
                handles.push(s.spawn(move || {
                    let mut local = vec![0.0f64; n_dims * n_dims];
                    accum_xtx(x, start, end, n_dims, &mut local);
                    local
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for p in partials {
            for i in 0..xtx.len() {
                xtx[i] += p[i];
            }
        }
    }

    // Symmetrize lower triangle from upper triangle.
    for i in 0..n_dims {
        for j in (i + 1)..n_dims {
            xtx[j * n_dims + i] = xtx[i * n_dims + j];
        }
    }

    let (eigvals, eigvecs) = jacobi_eigen_symmetric(&xtx, n_dims);
    let mut v_cols = vec![0.0f64; r * n_dims];
    let mut singular_values = vec![0.0f64; r];
    for k in 0..r {
        singular_values[k] = eigvals[k].max(0.0).sqrt();
        let v_col = &mut v_cols[k * n_dims..(k + 1) * n_dims];
        for j in 0..n_dims {
            v_col[j] = eigvecs[j * n_dims + k];
        }
        canonicalize_sign(v_col);
    }

    let mut scores_cols = vec![0.0f64; r * n_rows];
    matmul_x_cols(x, n_rows, n_dims, &v_cols, r, &mut scores_cols, threads);

    let mut scores = vec![0.0f32; n_rows * r];
    for k in 0..r {
        let col = &scores_cols[k * n_rows..(k + 1) * n_rows];
        for i in 0..n_rows {
            scores[i * r + k] = col[i] as f32;
        }
    }

    PcaResult {
        n_rows,
        n_components: r,
        scores,
        singular_values,
    }
}

fn accum_xtx(x: &[f32], start: usize, end: usize, d: usize, out: &mut [f64]) {
    for i in start..end {
        let row = &x[i * d..(i + 1) * d];
        for a in 0..d {
            let va = row[a] as f64;
            let dst = &mut out[a * d..a * d + d];
            for b in a..d {
                dst[b] += va * (row[b] as f64);
            }
        }
    }
}

/// Computes `Y = X * W`, where `X` is row-major `(N x D)`, `W` is `k` columns of length `D`,
/// and `Y` is `k` columns of length `N`.
fn matmul_x_cols(
    x: &[f32],
    n_rows: usize,
    n_dims: usize,
    w_cols: &[f64],
    k: usize,
    y_cols: &mut [f64],
    threads: usize,
) {
    // Store W as row-major f32 (k rows of length D) for fast SIMD dot products.
    let mut w_f32 = vec![0.0f32; k * n_dims];
    for c in 0..k {
        let src = &w_cols[c * n_dims..(c + 1) * n_dims];
        let dst = &mut w_f32[c * n_dims..(c + 1) * n_dims];
        for j in 0..n_dims {
            dst[j] = src[j] as f32;
        }
    }

    let eff_threads = threads.min(n_rows).max(1);
    let mut y_row_major = vec![0.0f64; n_rows * k];

    if eff_threads == 1 {
        matmul_x_chunk(x, &w_f32, 0, n_rows, n_dims, k, &mut y_row_major);
    } else {
        let chunk = (n_rows + eff_threads - 1) / eff_threads;
        std::thread::scope(|s| {
            let mut out_chunks = y_row_major.chunks_mut(chunk * k);
            for t in 0..eff_threads {
                let start = t * chunk;
                if start >= n_rows {
                    break;
                }
                let end = (start + chunk).min(n_rows);
                let out_slice = out_chunks.next().unwrap();
                let w_ref = &w_f32;
                s.spawn(move || {
                    matmul_x_chunk(x, w_ref, start, end, n_dims, k, out_slice);
                });
            }
        });
    }

    for i in 0..n_rows {
        let src = &y_row_major[i * k..(i + 1) * k];
        for c in 0..k {
            y_cols[c * n_rows + i] = src[c];
        }
    }
}

fn matmul_x_chunk(
    x: &[f32],
    w_f32: &[f32],
    start: usize,
    end: usize,
    d: usize,
    k: usize,
    out_rows: &mut [f64],
) {
    for local_i in 0..(end - start) {
        let x_row = &x[(start + local_i) * d..(start + local_i + 1) * d];
        let out_row = &mut out_rows[local_i * k..(local_i + 1) * k];
        for c in 0..k {
            let w_row = &w_f32[c * d..(c + 1) * d];
            out_row[c] = dot_f32_to_f64(x_row, w_row);
        }
    }
}

/// Computes `Z = X^T * Q`, where `X` is row-major `(N x D)`, `Q` is `k` columns of length `N`,
/// and `Z` is `k` columns of length `D`.
fn matmul_xt_cols(
    x: &[f32],
    n_rows: usize,
    n_dims: usize,
    q_cols: &[f64],
    k: usize,
    z_cols: &mut [f64],
    threads: usize,
) {
    // Transpose Q into row-major (N x k) for sequential access per row of X.
    let mut q_rm = vec![0.0f64; n_rows * k];
    for c in 0..k {
        let col = &q_cols[c * n_rows..(c + 1) * n_rows];
        for i in 0..n_rows {
            q_rm[i * k + c] = col[i];
        }
    }

    z_cols.fill(0.0);
    let eff_threads = threads.min(n_rows).max(1);

    if eff_threads == 1 {
        accum_xt_q(x, &q_rm, 0, n_rows, n_dims, k, z_cols);
    } else {
        let chunk = (n_rows + eff_threads - 1) / eff_threads;
        let partials: Vec<Vec<f64>> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(eff_threads);
            let q_ref = &q_rm;
            for t in 0..eff_threads {
                let start = t * chunk;
                if start >= n_rows {
                    break;
                }
                let end = (start + chunk).min(n_rows);
                handles.push(s.spawn(move || {
                    let mut local = vec![0.0f64; k * n_dims];
                    accum_xt_q(x, q_ref, start, end, n_dims, k, &mut local);
                    local
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        // Accumulate in deterministic thread order.
        for p in partials {
            for idx in 0..z_cols.len() {
                z_cols[idx] += p[idx];
            }
        }
    }
}

fn accum_xt_q(
    x: &[f32],
    q_rm: &[f64],
    start: usize,
    end: usize,
    d: usize,
    k: usize,
    out_z_cols: &mut [f64],
) {
    for i in start..end {
        let x_row = &x[i * d..(i + 1) * d];
        let q_row = &q_rm[i * k..(i + 1) * k];
        for c in 0..k {
            let qc = q_row[c];
            if qc == 0.0 {
                continue;
            }
            let z_col = &mut out_z_cols[c * d..(c + 1) * d];
            for j in 0..d {
                z_col[j] += qc * (x_row[j] as f64);
            }
        }
    }
}

/// Modified Gram-Schmidt with second re-orthogonalization pass; returns retained column count.
fn orthonormalize_cols(cols: &mut [f64], len: usize, k: usize) -> usize {
    let mut rank = 0usize;
    for c in 0..k {
        let src_start = c * len;
        let dst_start = rank * len;
        if dst_start != src_start {
            cols.copy_within(src_start..src_start + len, dst_start);
        }
        // Two passes of Modified Gram-Schmidt guarantee machine-precision orthogonality.
        for _pass in 0..2 {
            for prev in 0..rank {
                let dot = {
                    let p = &cols[prev * len..(prev + 1) * len];
                    let v = &cols[dst_start..dst_start + len];
                    dot_f64(p, v)
                };
                for idx in 0..len {
                    let pv = cols[prev * len + idx];
                    cols[dst_start + idx] -= dot * pv;
                }
            }
        }
        let norm = dot_f64(
            &cols[dst_start..dst_start + len],
            &cols[dst_start..dst_start + len],
        )
        .sqrt();
        if norm > 1e-11 {
            let inv = 1.0 / norm;
            for v in &mut cols[dst_start..dst_start + len] {
                *v *= inv;
            }
            rank += 1;
        }
    }
    rank
}

/// Symmetric Jacobi eigendecomposition returning eigenvalues (descending) and eigenvector matrix
/// (row-major `n x n`, where column `k` is eigenvector `k`).
pub fn jacobi_eigen_symmetric(mat: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(mat.len(), n * n);
    let mut a = mat.to_vec();
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    let max_sweeps = 64usize;
    for _sweep in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                let abs_apq = apq.abs();
                if abs_apq > max_off {
                    max_off = abs_apq;
                }
                if abs_apq <= 1e-15 {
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
                        let new_rp = c * arp - s * arq;
                        let new_rq = s * arp + c * arq;
                        a[r * n + p] = new_rp;
                        a[p * n + r] = new_rp;
                        a[r * n + q] = new_rq;
                        a[q * n + r] = new_rq;
                    }
                }
                for r in 0..n {
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
        if max_off <= 1e-13 {
            break;
        }
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        a[j * n + j]
            .partial_cmp(&a[i * n + i])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| i.cmp(&j))
    });

    let mut eigvals = Vec::with_capacity(n);
    let mut eigvecs = vec![0.0f64; n * n];
    for (new_col, &old_col) in order.iter().enumerate() {
        eigvals.push(a[old_col * n + old_col]);
        for row in 0..n {
            eigvecs[row * n + new_col] = v[row * n + old_col];
        }
    }
    (eigvals, eigvecs)
}

fn canonicalize_sign(vec: &mut [f64]) {
    let mut best_idx = 0usize;
    let mut best_abs = 0.0f64;
    for (i, &val) in vec.iter().enumerate() {
        let av = val.abs();
        if av > best_abs {
            best_abs = av;
            best_idx = i;
        }
    }
    if best_abs > 0.0 && vec[best_idx] < 0.0 {
        for v in vec.iter_mut() {
            *v = -*v;
        }
    }
}

#[inline]
fn dot_f64(a: &[f64], b: &[f64]) -> f64 {
    let mut sum0 = 0.0f64;
    let mut sum1 = 0.0f64;
    let mut sum2 = 0.0f64;
    let mut sum3 = 0.0f64;
    let chunks = a.len() / 4;
    for i in 0..chunks {
        let o = i * 4;
        sum0 += a[o] * b[o];
        sum1 += a[o + 1] * b[o + 1];
        sum2 += a[o + 2] * b[o + 2];
        sum3 += a[o + 3] * b[o + 3];
    }
    let mut rem = 0.0f64;
    for i in (chunks * 4)..a.len() {
        rem += a[i] * b[i];
    }
    (sum0 + sum1) + (sum2 + sum3) + rem
}

#[inline]
fn dot_f32_to_f64(a: &[f32], b: &[f32]) -> f64 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let chunks = a.len() / 4;
    for i in 0..chunks {
        let o = i * 4;
        s0 += a[o] * b[o];
        s1 += a[o + 1] * b[o + 1];
        s2 += a[o + 2] * b[o + 2];
        s3 += a[o + 3] * b[o + 3];
    }
    let mut rem = 0.0f32;
    for i in (chunks * 4)..a.len() {
        rem += a[i] * b[i];
    }
    ((s0 + s1) + (s2 + s3) + rem) as f64
}

/// Extracts a 2D PCA initialization scaled so `std(col 0) = target_std` (for t-SNE)
/// or `max_abs = target_max` (for UMAP).
pub fn init_pca_2d(
    data: &[f32],
    n_rows: usize,
    n_dims: usize,
    already_pca: bool,
    target_std: Option<f64>,
    target_max: Option<f64>,
    seed: u64,
    threads: usize,
) -> Vec<[f64; 2]> {
    let mut coords = vec![[0.0f64; 2]; n_rows];
    if n_rows == 0 {
        return coords;
    }

    if already_pca && n_dims >= 2 {
        for i in 0..n_rows {
            coords[i][0] = data[i * n_dims] as f64;
            coords[i][1] = data[i * n_dims + 1] as f64;
        }
    } else if n_dims == 1 {
        let mut rng = Rng::from_stream(seed, 0x494e4954);
        for i in 0..n_rows {
            coords[i][0] = data[i] as f64;
            coords[i][1] = rng.normal_f64() * 1e-4;
        }
    } else {
        let pca2 = randomized_pca(data, n_rows, n_dims, 2, seed, threads);
        let nc = pca2.n_components;
        for i in 0..n_rows {
            coords[i][0] = if nc >= 1 { pca2.scores[i * nc] as f64 } else { 0.0 };
            coords[i][1] = if nc >= 2 { pca2.scores[i * nc + 1] as f64 } else { 0.0 };
        }
    }

    // Center coordinates.
    let mut mx = 0.0f64;
    let mut my = 0.0f64;
    for xy in &coords {
        mx += xy[0];
        my += xy[1];
    }
    mx /= n_rows as f64;
    my /= n_rows as f64;
    for xy in &mut coords {
        xy[0] -= mx;
        xy[1] -= my;
    }

    if let Some(std_target) = target_std {
        let mut var0 = 0.0f64;
        for xy in &coords {
            var0 += xy[0] * xy[0];
        }
        let std0 = (var0 / n_rows as f64).sqrt();
        if std0 > 1e-12 {
            let scale = std_target / std0;
            for xy in &mut coords {
                xy[0] *= scale;
                xy[1] *= scale;
            }
        }
    } else if let Some(max_target) = target_max {
        let mut max_abs = 0.0f64;
        for xy in &coords {
            max_abs = max_abs.max(xy[0].abs()).max(xy[1].abs());
        }
        if max_abs > 1e-12 {
            let scale = max_target / max_abs;
            for xy in &mut coords {
                xy[0] *= scale;
                xy[1] *= scale;
            }
        }
        // Add tiny deterministic jitter to separate coincident points in UMAP.
        let mut rng = Rng::from_stream(seed, 0x554d4150494e4954);
        for xy in &mut coords {
            xy[0] += rng.normal_f64() * 1e-4;
            xy[1] += rng.normal_f64() * 1e-4;
        }
    }

    coords
}
