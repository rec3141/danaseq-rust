//! Canonical 4-mer tetranucleotide frequency (TNF) extraction, CLR transform,
//! and exact 136 -> 103 orthonormal VAMB subspace projection.
//!
//! Among the 136 reverse-complement-merged canonical 4-mers, 33 linear
//! constraints hold on double-stranded DNA sequences:
//! - 1 normalization constraint (sum of canonical frequencies equals 1)
//! - 32 Eulerian 3-mer flow-balance constraints (one per canonical 3-mer pair)
//!
//! Projecting onto the 103-dimensional orthogonal complement removes the
//! 33 structurally redundant dimensions without data-dependent fitting.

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

/// Build lookup table mapping each 4-mer code (0..256) to its canonical index (0..136).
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

/// Construct the exact 103 x 136 orthonormal VAMB TNF kernel matrix (row-major).
pub fn build_tnf_kernel_103() -> Vec<f32> {
    let lut4 = build_canon4_lut();

    let mut constraints: Vec<[f64; N_CANON_4MERS]> = Vec::with_capacity(33);
    constraints.push([1.0f64; N_CANON_4MERS]);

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

    // Complete to an orthonormal basis of the 103-dim orthogonal complement.
    let mut ortho_basis: Vec<[f64; N_CANON_4MERS]> = Vec::with_capacity(N_TNF_KERNEL);
    let mut candidates: Vec<[f64; N_CANON_4MERS]> = (0..N_CANON_4MERS)
        .map(|i| {
            let mut e = [0.0f64; N_CANON_4MERS];
            e[i] = 1.0;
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
        let mut best_idx = 0usize;
        let mut best_norm2 = -1.0f64;
        for (i, c) in candidates.iter().enumerate() {
            let n2: f64 = c.iter().map(|&x| x * x).sum();
            if n2 > best_norm2 {
                best_norm2 = n2;
                best_idx = i;
            }
        }
        assert!(best_norm2 > 1e-6, "Insufficient rank building 103-dim TNF kernel");
        let mut q = candidates.swap_remove(best_idx);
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

/// Compute Laplace-smoothed CLR canonical 4-mer profile for a DNA sequence.
pub fn count_canon4_clr(seq: &[u8], lut4: &[u8; 256], out: &mut [f32; N_CANON_4MERS]) {
    let mut counts = [0u32; N_CANON_4MERS];
    let mut valid_run = 0usize;
    let mut kmer = 0usize;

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
        }
    }

    let mut log_sum = 0.0f64;
    let mut logs = [0.0f64; N_CANON_4MERS];
    for i in 0..N_CANON_4MERS {
        let v = (counts[i] as f64 + 1.0).ln();
        logs[i] = v;
        log_sum += v;
    }
    let mean_log = log_sum / (N_CANON_4MERS as f64);
    for i in 0..N_CANON_4MERS {
        out[i] = (logs[i] - mean_log) as f32;
    }
}

/// Project `(n, 136)` canonical 4-mer vectors (CLR or raw frequencies) through
/// the `103 x 136` orthonormal kernel and z-score each output column across contigs.
pub fn project_and_zscore_tnf(
    tnf_136: &[f32],
    n_contigs: usize,
    input_is_raw_freq: bool,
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
                let mut clr_buf = [0.0f32; N_CANON_4MERS];
                for i in 0..n_rows {
                    let src = &in_chunk[i * N_CANON_4MERS..(i + 1) * N_CANON_4MERS];
                    let vec_in: &[f32] = if input_is_raw_freq {
                        let mut sum_log = 0.0f64;
                        for j in 0..N_CANON_4MERS {
                            let l = (src[j].max(1e-7) as f64).ln();
                            clr_buf[j] = l as f32;
                            sum_log += l;
                        }
                        let mean = (sum_log / (N_CANON_4MERS as f64)) as f32;
                        for x in &mut clr_buf {
                            *x -= mean;
                        }
                        &clr_buf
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

    // Z-score each of the 103 projected columns across contigs.
    let mut mean = [0.0f64; N_TNF_KERNEL];
    for i in 0..n_contigs {
        let row = &out[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
        for r in 0..N_TNF_KERNEL {
            mean[r] += row[r] as f64;
        }
    }
    let inv_n = 1.0 / (n_contigs as f64);
    for m in &mut mean {
        *m *= inv_n;
    }

    let mut var = [0.0f64; N_TNF_KERNEL];
    for i in 0..n_contigs {
        let row = &out[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
        for r in 0..N_TNF_KERNEL {
            let d = row[r] as f64 - mean[r];
            var[r] += d * d;
        }
    }
    // Regularized z-scoring of the 103 projected columns across contigs.
    // The variance floor prevents within-genome sampling noise from being
    // amplified to unit variance on low-diversity (1-2 genome) assemblies.
    const TNF_VAR_FLOOR: f64 = 0.04;
    let mut mean_f = [0.0f32; N_TNF_KERNEL];
    let mut inv_std = [0.0f32; N_TNF_KERNEL];
    for r in 0..N_TNF_KERNEL {
        mean_f[r] = mean[r] as f32;
        let v = var[r] * inv_n;
        inv_std[r] = (1.0 / (v + TNF_VAR_FLOOR).sqrt()) as f32;
    }

    for i in 0..n_contigs {
        let row = &mut out[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
        for r in 0..N_TNF_KERNEL {
            row[r] = (row[r] - mean_f[r]) * inv_std[r];
        }
    }

    out
}
