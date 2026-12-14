//! Canonical 4-mer tetranucleotide frequency (TNF) extraction and
//! 136 -> 103 orthonormal canonical-TNF subspace projection.
//!
//! Among the 136 reverse-complement-merged canonical 4-mers, 33 linear
//! constraints hold on double-stranded DNA sequences:
//! - 1 normalization constraint (sum of canonical frequencies equals 1)
//! - 32 Eulerian 3-mer flow-balance constraints (one per canonical 3-mer pair)
//!
//! Projecting onto the 103-dimensional orthogonal complement in unweighted R^136
//! (`K K^T = I_103`) removes the 33 structurally redundant dimensions without
//! data-dependent fitting. Upstream VAMB's `kernel.npz` uses the R^256 inner
//! product (`K_136^T W K_136 = I_103`, `W = diag(1 if palindrome else 2)`); on
//! valid DNA 4-mer profiles the two 103-dim projections form an invertible,
//! lossless linear bijection (singular values in `[1/sqrt(2), 1]`).

pub const N_CANON_4MERS: usize = 136;
pub const N_TNF_KERNEL: usize = 103;

/// Reverse complement of a 2-bit encoded k-mer (A=0, C=1, G=2, T=3).
#[inline]
pub const fn revcomp_kmer(code: usize, k: usize) -> usize {
    let mut x = code;
    let mut rc = 0usize;
    let mut i = 0;
    while i < k {
        let b = x & 3;
        rc = (rc << 2) | (3 - b);
        x >>= 2;
        i += 1;
    }
    rc
}

/// Build the lookup table mapping each of the 256 4-mer codes (0..256)
/// to its sorted canonical index (0..136) in standard lexicographical order.
pub fn build_canon4_lut() -> [u8; 256] {
    let mut canon_codes = Vec::with_capacity(N_CANON_4MERS);
    for code in 0..256usize {
        let rc = revcomp_kmer(code, 4);
        if code <= rc {
            canon_codes.push(code);
        }
    }
    debug_assert_eq!(canon_codes.len(), N_CANON_4MERS);
    let mut lut = [0u8; 256];
    for (idx, &code) in canon_codes.iter().enumerate() {
        lut[code] = idx as u8;
        lut[revcomp_kmer(code, 4)] = idx as u8;
    }
    lut
}

/// Construct a 136 x 103 orthonormal canonical-TNF kernel matrix (stored row-major
/// as `[103][136]`, where each row is a unit basis vector in unweighted R^136
/// orthogonal to the 33 structural linear constraints; lossless bijection with
/// VAMB's `W = diag(1, 2)` R^256-orthonormal kernel on valid DNA 4-mer vectors).
pub fn build_tnf_kernel_103() -> Vec<f32> {
    let lut4 = build_canon4_lut();

    // Build 33 constraint vectors in R^136.
    let mut constraints: Vec<[f64; N_CANON_4MERS]> = Vec::with_capacity(33);
    // Constraint 0: sum of all 136 canonical frequencies = 1.
    constraints.push([1.0f64; N_CANON_4MERS]);

    // Constraints 1..32: one per canonical 3-mer pair {T, rc(T)}.
    // On a double-stranded sequence, sum_b f_ds(bT) - sum_b f_ds(Tb) = 0,
    // where f_ds(k) = p_canon(k) if k is palindromic, else 0.5 * p_canon(k).
    for t in 0..64usize {
        let rc_t = revcomp_kmer(t, 3);
        if t > rc_t {
            continue;
        }
        let mut row = [0.0f64; N_CANON_4MERS];
        for b in 0..4usize {
            let k_in = (b << 6) | t;
            let k_out = (t << 2) | b;
            let w_in = if k_in == revcomp_kmer(k_in, 4) { 1.0 } else { 0.5 };
            let w_out = if k_out == revcomp_kmer(k_out, 4) { 1.0 } else { 0.5 };
            row[lut4[k_in] as usize] += w_in;
            row[lut4[k_out] as usize] -= w_out;
        }
        constraints.push(row);
    }
    debug_assert_eq!(constraints.len(), 33);

    // Orthonormalize the 33 constraint vectors via double modified Gram-Schmidt.
    let mut null_basis: Vec<[f64; N_CANON_4MERS]> = Vec::with_capacity(33);
    for mut v in constraints {
        for _ in 0..2 {
            for u in &null_basis {
                let dot: f64 = (0..N_CANON_4MERS).map(|j| v[j] * u[j]).sum();
                for j in 0..N_CANON_4MERS {
                    v[j] -= dot * u[j];
                }
            }
        }
        let norm = (0..N_CANON_4MERS).map(|j| v[j] * v[j]).sum::<f64>().sqrt();
        assert!(norm > 1e-8, "Constraint vectors must be linearly independent");
        for j in 0..N_CANON_4MERS {
            v[j] /= norm;
        }
        null_basis.push(v);
    }

    // Complete to an orthonormal basis of the 103-dim orthogonal complement by
    // projecting standard basis vectors e_0..e_135 and selecting the 103 with
    // full orthogonal norm via pivoted modified Gram-Schmidt.
    let mut ortho_basis: Vec<[f64; N_CANON_4MERS]> = Vec::with_capacity(N_TNF_KERNEL);
    let mut candidates: Vec<[f64; N_CANON_4MERS]> = (0..N_CANON_4MERS)
        .map(|i| {
            let mut e = [0.0f64; N_CANON_4MERS];
            e[i] = 1.0;
            // Remove projection onto the 33-dim constraint subspace.
            for _ in 0..2 {
                for u in &null_basis {
                    let dot: f64 = (0..N_CANON_4MERS).map(|j| e[j] * u[j]).sum();
                    for j in 0..N_CANON_4MERS {
                        e[j] -= dot * u[j];
                    }
                }
            }
            e
        })
        .collect();

    for _ in 0..N_TNF_KERNEL {
        // Pick remaining candidate with largest residual norm for numerical stability.
        let mut best_idx = 0usize;
        let mut best_norm2 = -1.0f64;
        for (i, c) in candidates.iter().enumerate() {
            let n2: f64 = c.iter().map(|&x| x * x).sum();
            if n2 > best_norm2 {
                best_norm2 = n2;
                best_idx = i;
            }
        }
        assert!(
            best_norm2 > 1e-6,
            "Insufficient rank while building 103-dim TNF kernel"
        );
        let mut q = candidates.swap_remove(best_idx);
        // Re-orthogonalize against both null_basis and ortho_basis.
        for u in null_basis.iter().chain(ortho_basis.iter()) {
            let dot: f64 = (0..N_CANON_4MERS).map(|j| q[j] * u[j]).sum();
            for j in 0..N_CANON_4MERS {
                q[j] -= dot * u[j];
            }
        }
        let norm = q.iter().map(|&x| x * x).sum::<f64>().sqrt();
        for x in &mut q {
            *x /= norm;
        }
        // Deflate all remaining candidates against q.
        for c in &mut candidates {
            let dot: f64 = (0..N_CANON_4MERS).map(|j| c[j] * q[j]).sum();
            for j in 0..N_CANON_4MERS {
                c[j] -= dot * q[j];
            }
        }
        ortho_basis.push(q);
    }

    let mut kernel = vec![0.0f32; N_TNF_KERNEL * N_CANON_4MERS];
    for (r, row) in ortho_basis.iter().enumerate() {
        let dst = &mut kernel[r * N_CANON_4MERS..(r + 1) * N_CANON_4MERS];
        for j in 0..N_CANON_4MERS {
            dst[j] = row[j] as f32;
        }
    }
    kernel
}

/// Compute length-stabilized canonical 4-mer frequencies for a DNA sequence
/// using Laplace pseudocount `alpha = 1.0`: `(count + 1) / (valid_4mers + 136)`.
pub fn count_canon4_freqs(seq: &[u8], lut4: &[u8; 256], out: &mut [f32; N_CANON_4MERS]) {
    let mut counts = [0u32; N_CANON_4MERS];
    let mut valid_run = 0usize;
    let mut kmer = 0usize;
    let mut total = 0u64;

    for &b in seq {
        let code = match b {
            b'A' | b'a' => 0usize,
            b'C' | b'c' => 1usize,
            b'G' | b'g' => 2usize,
            b'T' | b't' => 3usize,
            _ => {
                valid_run = 0;
                kmer = 0;
                continue;
            }
        };
        kmer = ((kmer << 2) | code) & 0xFF;
        valid_run += 1;
        if valid_run >= 4 {
            counts[lut4[kmer] as usize] += 1;
            total += 1;
        }
    }

    let denom = (total as f64) + (N_CANON_4MERS as f64);
    for i in 0..N_CANON_4MERS {
        out[i] = ((counts[i] as f64 + 1.0) / denom) as f32;
    }
}

/// Project a batch of `(n, 136)` canonical 4-mer frequency vectors through the
/// `103 x 136` kernel and z-score each of the 103 output columns across contigs.
///
/// If `input_is_clr` is true, reconstructs frequencies via `softmax(clr)` first so
/// the 103-dim kernel projection applies cleanly to CLR-exported feature tables.
pub fn project_and_zscore_tnf(
    tnf_136: &[f32],
    n_contigs: usize,
    input_is_clr: bool,
    kernel_103: &[f32],
    threads: usize,
) -> Vec<f32> {
    let mut out = vec![0.0f32; n_contigs * N_TNF_KERNEL];
    if n_contigs == 0 {
        return out;
    }

    let n_threads = threads.max(1).min(n_contigs);
    let chunk_rows = (n_contigs + n_threads - 1) / n_threads;

    std::thread::scope(|s| {
        for (t_idx, out_chunk) in out.chunks_mut(chunk_rows * N_TNF_KERNEL).enumerate() {
            let row_start = t_idx * chunk_rows;
            let n_rows = out_chunk.len() / N_TNF_KERNEL;
            let in_chunk = &tnf_136[row_start * N_CANON_4MERS..(row_start + n_rows) * N_CANON_4MERS];
            s.spawn(move || {
                let mut freq_buf = [0.0f32; N_CANON_4MERS];
                for i in 0..n_rows {
                    let src = &in_chunk[i * N_CANON_4MERS..(i + 1) * N_CANON_4MERS];
                    let vec_in: &[f32] = if input_is_clr {
                        let max_v = src.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                        let mut sum = 0.0f32;
                        for j in 0..N_CANON_4MERS {
                            let e = (src[j] - max_v).exp();
                            freq_buf[j] = e;
                            sum += e;
                        }
                        let inv = 1.0 / sum.max(1e-12);
                        for x in &mut freq_buf {
                            *x *= inv;
                        }
                        &freq_buf
                    } else {
                        src
                    };
                    let dst = &mut out_chunk[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
                    for r in 0..N_TNF_KERNEL {
                        let krow = &kernel_103[r * N_CANON_4MERS..(r + 1) * N_CANON_4MERS];
                        let mut acc = 0.0f32;
                        for j in 0..N_CANON_4MERS {
                            acc += vec_in[j] * krow[j];
                        }
                        dst[r] = acc;
                    }
                }
            });
        }
    });

    // Z-score each of the 103 columns across all contigs in f64 precision.
    let mut mean = [0.0f64; N_TNF_KERNEL];
    for i in 0..n_contigs {
        let row = &out[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
        for j in 0..N_TNF_KERNEL {
            mean[j] += row[j] as f64;
        }
    }
    let inv_n = 1.0 / (n_contigs as f64);
    for m in &mut mean {
        *m *= inv_n;
    }

    let mut var = [0.0f64; N_TNF_KERNEL];
    for i in 0..n_contigs {
        let row = &out[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
        for j in 0..N_TNF_KERNEL {
            let d = row[j] as f64 - mean[j];
            var[j] += d * d;
        }
    }
    let mut inv_std = [0.0f32; N_TNF_KERNEL];
    for j in 0..N_TNF_KERNEL {
        let sd = (var[j] * inv_n).sqrt();
        inv_std[j] = if sd > 1e-8 { (1.0 / sd) as f32 } else { 0.0 };
    }
    let mean_f32: [f32; N_TNF_KERNEL] = std::array::from_fn(|j| mean[j] as f32);

    for i in 0..n_contigs {
        let row = &mut out[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
        for j in 0..N_TNF_KERNEL {
            row[j] = (row[j] - mean_f32[j]) * inv_std[j];
        }
    }

    out
}
