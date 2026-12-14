//! VAMB-style feature construction: 103-dim z-scored canonical-TNF projection
//! plus multi/single-sample library-size and abundance normalization.

use crate::io::{ContigRecord, DepthTable, PrecomputedTable};
use crate::tnf::{
    build_canon4_lut, build_tnf_kernel_103, count_canon4_freqs, project_and_zscore_tnf,
    N_CANON_4MERS, N_TNF_KERNEL,
};

pub struct FeatureDataset {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub n_contigs: usize,
    pub n_samples: usize,
    /// Row-major `(n_contigs, 103)` z-scored projected TNF.
    pub tnf: Vec<f32>,
    /// Multi-sample (`n_samples > 1`): row-major `(n_contigs, n_samples)` L1-normalized
    /// co-abundance profiles summing to 1 per contig.
    /// Single-sample (`n_samples == 1`): length `n_contigs` z-scored `ln(depth + 0.1)`.
    pub abundance: Vec<f32>,
    /// Length `n_contigs` z-scored `log10(total_depth + 1.0)` scalar (used in multi-sample mode).
    pub log_total_depth: Vec<f32>,
    /// Number of FASTA contigs missing from the depth/abundance table.
    #[allow(dead_code)]
    pub missing_depths: usize,
}

impl FeatureDataset {
    /// Total input dimension fed to the encoder.
    pub fn input_dim(&self) -> usize {
        if self.n_samples > 1 {
            N_TNF_KERNEL + self.n_samples + 1
        } else {
            N_TNF_KERNEL + 1
        }
    }

    /// Build a contiguous row-major `(n_contigs, input_dim)` matrix for training/inference.
    pub fn build_input_matrix(&self) -> Vec<f32> {
        let d = self.input_dim();
        let mut x = vec![0.0f32; self.n_contigs * d];
        for i in 0..self.n_contigs {
            let dst = &mut x[i * d..(i + 1) * d];
            dst[..N_TNF_KERNEL].copy_from_slice(&self.tnf[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL]);
            if self.n_samples > 1 {
                dst[N_TNF_KERNEL..N_TNF_KERNEL + self.n_samples]
                    .copy_from_slice(&self.abundance[i * self.n_samples..(i + 1) * self.n_samples]);
                dst[N_TNF_KERNEL + self.n_samples] = self.log_total_depth[i];
            } else {
                dst[N_TNF_KERNEL] = self.abundance[i];
            }
        }
        x
    }
}

/// Normalize raw per-contig depths into VAMB abundance targets and log10 total depth.
/// In multi-sample mode, scales each non-zero sample column to `1e6` total abundance
/// (library-size normalization) before row-L1 co-abundance normalization.
pub fn normalize_abundances(
    raw_depths: &[f32],
    n_contigs: usize,
    n_samples: usize,
) -> (Vec<f32>, Vec<f32>) {
    if n_contigs == 0 {
        return (Vec::new(), Vec::new());
    }
    if n_samples > 1 {
        let mut col_sums = vec![0.0f64; n_samples];
        for i in 0..n_contigs {
            let src = &raw_depths[i * n_samples..(i + 1) * n_samples];
            for s in 0..n_samples {
                let vc = if src[s].is_finite() && src[s] > 0.0 {
                    src[s] as f64
                } else {
                    0.0
                };
                col_sums[s] += vc;
            }
        }
        let mut col_scales = vec![0.0f64; n_samples];
        let mut zero_cols = 0usize;
        for s in 0..n_samples {
            if col_sums[s] > 1e-12 {
                col_scales[s] = 1_000_000.0 / col_sums[s];
            } else {
                zero_cols += 1;
            }
        }
        if zero_cols > 0 {
            eprintln!(
                "[vamb-rs] WARNING: {}/{} sample column(s) have zero total abundance",
                zero_cols, n_samples
            );
        }

        let mut coab = vec![0.0f32; n_contigs * n_samples];
        let mut log_tot = vec![0.0f32; n_contigs];
        let uniform = 1.0f32 / (n_samples as f32);
        let mut sum_lt = 0.0f64;

        for i in 0..n_contigs {
            let src = &raw_depths[i * n_samples..(i + 1) * n_samples];
            let dst = &mut coab[i * n_samples..(i + 1) * n_samples];
            let mut tot = 0.0f64;
            for s in 0..n_samples {
                let vc = if src[s].is_finite() && src[s] > 0.0 {
                    (src[s] as f64) * col_scales[s]
                } else {
                    0.0
                };
                tot += vc;
            }
            if tot > 1e-12 {
                let inv = 1.0 / tot;
                for s in 0..n_samples {
                    let vc = if src[s].is_finite() && src[s] > 0.0 {
                        (src[s] as f64) * col_scales[s]
                    } else {
                        0.0
                    };
                    dst[s] = (vc * inv) as f32;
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

        // Z-score log10(total_depth + 1).
        let mean = sum_lt / (n_contigs as f64);
        let var: f64 = log_tot
            .iter()
            .map(|&v| {
                let d = v as f64 - mean;
                d * d
            })
            .sum::<f64>()
            / (n_contigs as f64);
        let inv_std = if var > 1e-12 { (1.0 / var.sqrt()) as f32 } else { 0.0 };
        let mean_f = mean as f32;
        for v in &mut log_tot {
            *v = (*v - mean_f) * inv_std;
        }
        (coab, log_tot)
    } else {
        // Single-sample mode: z-scored ln(depth + 0.1).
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
        let inv_std = if var > 1e-12 { (1.0 / var.sqrt()) as f32 } else { 0.0 };
        let mean_f = mean as f32;
        for v in &mut ab {
            *v = (*v - mean_f) * inv_std;
        }
        let log_tot = ab.clone();
        (ab, log_tot)
    }
}

/// Build features from FASTA contigs and a depth/abundance table.
pub fn build_features_from_fasta(
    contigs: &[ContigRecord],
    depth_table: &DepthTable,
    threads: usize,
) -> Result<FeatureDataset, String> {
    let n_contigs = contigs.len();
    if n_contigs == 0 {
        return Err("No contigs passed minimum length filter".to_string());
    }
    let n_samples = depth_table.n_samples.max(1);
    let lut4 = build_canon4_lut();
    let kernel_103 = build_tnf_kernel_103();

    // Parallel canonical 4-mer counting across contigs.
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
                    count_canon4_freqs(&rec.seq, lut_ref, &mut buf);
                    out_chunk[i * N_CANON_4MERS..(i + 1) * N_CANON_4MERS].copy_from_slice(&buf);
                }
            });
        }
    });

    let tnf = project_and_zscore_tnf(&tnf_136, n_contigs, false, &kernel_103, threads);

    let mut raw_depths = vec![0.0f32; n_contigs * n_samples];
    let mut names = Vec::with_capacity(n_contigs);
    let mut lengths = Vec::with_capacity(n_contigs);
    let mut missing_depths = 0usize;
    for (i, rec) in contigs.iter().enumerate() {
        names.push(rec.name.clone());
        lengths.push(rec.seq.len());
        if let Some(vals) = depth_table.depths.get(&rec.name) {
            let copy_len = vals.len().min(n_samples);
            raw_depths[i * n_samples..i * n_samples + copy_len].copy_from_slice(&vals[..copy_len]);
        } else {
            missing_depths += 1;
        }
    }
    if missing_depths == n_contigs {
        return Err(format!(
            "Depth/abundance table matched 0 of {} contigs; check contig IDs between FASTA and depth table",
            n_contigs
        ));
    }
    if missing_depths > 0 {
        eprintln!(
            "[vamb-rs] WARNING: {}/{} contigs are missing from depth/abundance table; treating missing coverages as 0.0",
            missing_depths, n_contigs
        );
    }

    let (abundance, log_total_depth) = normalize_abundances(&raw_depths, n_contigs, n_samples);

    Ok(FeatureDataset {
        names,
        lengths,
        n_contigs,
        n_samples,
        tnf,
        abundance,
        log_total_depth,
        missing_depths,
    })
}

/// Build features from a precomputed features TSV (136 canonical 4-mers + depth columns).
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
        !table.tnf_is_raw_freq,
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
        missing_depths: 0,
    })
}
