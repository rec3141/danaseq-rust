use crate::io::{Contig, DepthTable, PrecomputedFeatures};
use crate::rng::Rng;
use std::thread;

pub const TNF_DIM: usize = 136;
const MAX_TRAIN_CONTIGS: usize = 48_000;
const W_COV_SINGLE: f32 = 0.55;
const W_COV_SINGLE_CV: f32 = 0.15;
const W_COV_MULTI: f32 = 1.40;

/// Dataset containing standardized full-contig features, raw depth/TNF stats for graph construction,
/// and multi-view augmented feature vectors for contrastive InfoNCE training.
pub struct FeatureDataset {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub n_contigs: usize,
    pub n_samples: usize,
    pub has_var: bool,
    pub feat_dim: usize,
    /// Full-contig input features `[n_contigs * feat_dim]`.
    pub features: Vec<f32>,
    /// Standardized 136-dim TNF (`z = clamp((clr - mean) / std, -5, 5)`) `[n_contigs * TNF_DIM]`.
    pub tnf_z: Vec<f32>,
    /// Raw per-sample depths `[n_contigs * n_samples]`.
    pub depth_mean: Vec<f32>,
    /// Raw per-sample depth variances `[n_contigs * n_samples]`.
    pub depth_var: Vec<f32>,
    /// Per-sample log2(depth + 0.25) `[n_contigs * n_samples]`.
    pub log_depth: Vec<f32>,
    /// Per-contig Hellinger depth profiles `[n_contigs * n_samples]` (empty when n_samples <= 1).
    pub depth_hellinger: Vec<f32>,
    /// Indices of contigs selected for multi-view contrastive training.
    pub train_indices: Vec<usize>,
    /// Number of augmented views per training contig (`>= 2`).
    pub n_views: usize,
    /// Multi-view augmented feature tensor `[train_indices.len() * n_views * feat_dim]`.
    pub views: Vec<f32>,
}

struct NormStats {
    tnf_mean: [f32; TNF_DIM],
    tnf_std: [f32; TNF_DIM],
    n_samples: usize,
    has_var: bool,
    log_d_mean: f32,
    log_d_std: f32,
    log_cv_mean: f32,
    log_cv_std: f32,
}

impl NormStats {
    fn cov_dim(&self) -> usize {
        if self.n_samples == 0 {
            0
        } else if self.n_samples == 1 {
            if self.has_var { 2 } else { 1 }
        } else {
            2 * self.n_samples + 1
        }
    }

    fn feat_dim(&self) -> usize {
        TNF_DIM + self.cov_dim()
    }

    /// Standardizes CLR-TNF (with constant RMS scaling so mid-GC contigs retain Euclidean geometry)
    /// and encodes coverage features into `out_feat[..feat_dim]` and raw z-TNF into `out_tnf_z`.
    fn encode_into(
        &self,
        clr: &[f32; TNF_DIM],
        depths: &[f32],
        vars: &[f32],
        out_feat: &mut [f32],
        mut out_tnf_z: Option<&mut [f32]>,
    ) {
        let rms_scale = (TNF_DIM as f32).sqrt().recip();
        for k in 0..TNF_DIM {
            let z = ((clr[k] - self.tnf_mean[k]) / self.tnf_std[k]).clamp(-5.0, 5.0);
            out_feat[k] = z * rms_scale;
            if let Some(ref mut tz) = out_tnf_z {
                tz[k] = z;
            }
        }

        if self.n_samples == 0 {
            return;
        }

        let cov = &mut out_feat[TNF_DIM..];
        if self.n_samples == 1 {
            let d0 = depths[0].max(0.0);
            let ld = (d0 + 0.5).ln();
            cov[0] = ((ld - self.log_d_mean) / self.log_d_std).clamp(-5.0, 5.0) * W_COV_SINGLE;
            if self.has_var {
                let v0 = vars[0].max(0.0);
                let lcv = ((v0.sqrt() / (d0 + 0.5)) + 0.1).ln();
                cov[1] =
                    ((lcv - self.log_cv_mean) / self.log_cv_std).clamp(-4.0, 4.0) * W_COV_SINGLE_CV;
            }
        } else {
            let ns = self.n_samples;
            // Block 1: per-contig centered log-depth profile, L2-normalized.
            let mut l_sum = 0.0f32;
            for s in 0..ns {
                let lv = (depths[s].max(0.0) + 0.25).ln();
                cov[s] = lv;
                l_sum += lv;
            }
            let l_mean = l_sum / (ns as f32);
            let mut c_sq = 0.0f32;
            for s in 0..ns {
                cov[s] -= l_mean;
                c_sq += cov[s] * cov[s];
            }
            let c_inv = if c_sq > 1e-12 { c_sq.sqrt().recip() } else { 0.0 };
            for s in 0..ns {
                cov[s] *= c_inv;
            }

            // Block 2: Hellinger relative abundance profile (unit L2 norm).
            let mut d_sum = 0.0f32;
            for s in 0..ns {
                d_sum += depths[s].max(0.0) + 1e-4;
            }
            let inv_d_sum = d_sum.recip();
            for s in 0..ns {
                cov[ns + s] = ((depths[s].max(0.0) + 1e-4) * inv_d_sum).sqrt();
            }

            // Block 3: standardized log mean depth.
            let mean_d = (d_sum - 1e-4 * (ns as f32)).max(0.0) / (ns as f32);
            let z_tot =
                (((mean_d + 0.25).ln() - self.log_d_mean) / self.log_d_std).clamp(-5.0, 5.0) * 0.40;
            cov[2 * ns] = z_tot;

            // L2-normalize the combined coverage block and apply multi-sample weight.
            let mut block_sq = 0.0f32;
            for v in cov.iter() {
                block_sq += v * v;
            }
            let b_inv = if block_sq > 1e-12 {
                W_COV_MULTI * block_sq.sqrt().recip()
            } else {
                0.0
            };
            for v in cov.iter_mut() {
                *v *= b_inv;
            }
        }
    }
}

/// Builds the 256 -> 136 canonical 4-mer lookup table.
pub fn build_canon_table() -> [u8; 256] {
    let mut table = [0u8; 256];
    let mut canon_id = [255u8; 256];
    let mut next_id = 0u8;
    for k in 0..256usize {
        let b0 = (k >> 6) & 3;
        let b1 = (k >> 4) & 3;
        let b2 = (k >> 2) & 3;
        let b3 = k & 3;
        let rc = ((3 - b3) << 6) | ((3 - b2) << 4) | ((3 - b1) << 2) | (3 - b0);
        let rep = k.min(rc);
        if canon_id[rep] == 255 {
            canon_id[rep] = next_id;
            next_id += 1;
        }
        table[k] = canon_id[rep];
    }
    debug_assert_eq!(next_id as usize, TNF_DIM);
    table
}

#[inline]
fn base_to_2bit(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Computes Laplace-smoothed (+1) centered log-ratio (CLR) canonical 4-mer profile of `seq`.
pub fn compute_clr_tnf(seq: &[u8], canon_table: &[u8; 256]) -> [f32; TNF_DIM] {
    let mut counts = [1.0f32; TNF_DIM];
    let mut kmer = 0usize;
    let mut valid_run = 0usize;

    for &b in seq {
        let code = base_to_2bit(b);
        if code < 4 {
            kmer = ((kmer << 2) | (code as usize)) & 0xFF;
            valid_run += 1;
            if valid_run >= 4 {
                counts[canon_table[kmer] as usize] += 1.0;
            }
        } else {
            valid_run = 0;
            kmer = 0;
        }
    }

    let mut out = [0.0f32; TNF_DIM];
    let mut sum_ln = 0.0f32;
    for k in 0..TNF_DIM {
        let lv = counts[k].ln();
        out[k] = lv;
        sum_ln += lv;
    }
    let mean_ln = sum_ln / (TNF_DIM as f32);
    for k in 0..TNF_DIM {
        out[k] -= mean_ln;
    }
    out
}

fn fit_norm_stats(
    clr_all: &[f32],
    depth_mean: &[f32],
    depth_var: &[f32],
    n_contigs: usize,
    n_samples: usize,
    has_var: bool,
) -> NormStats {
    let mut tnf_sum = [0.0f64; TNF_DIM];
    let mut tnf_sq = [0.0f64; TNF_DIM];
    let inv_n = 1.0 / (n_contigs.max(1) as f64);

    for i in 0..n_contigs {
        let row = &clr_all[i * TNF_DIM..(i + 1) * TNF_DIM];
        for k in 0..TNF_DIM {
            let v = row[k] as f64;
            tnf_sum[k] += v;
            tnf_sq[k] += v * v;
        }
    }

    let mut tnf_mean = [0.0f32; TNF_DIM];
    let mut tnf_std = [1.0f32; TNF_DIM];
    for k in 0..TNF_DIM {
        let m = tnf_sum[k] * inv_n;
        let var = (tnf_sq[k] * inv_n - m * m).max(0.0);
        tnf_mean[k] = m as f32;
        tnf_std[k] = (var.sqrt() as f32).max(1e-4);
    }

    let mut ld_sum = 0.0f64;
    let mut ld_sq = 0.0f64;
    let mut lcv_sum = 0.0f64;
    let mut lcv_sq = 0.0f64;

    if n_samples == 1 {
        for i in 0..n_contigs {
            let d0 = depth_mean[i].max(0.0);
            let ld = ((d0 + 0.5).ln()) as f64;
            ld_sum += ld;
            ld_sq += ld * ld;
            if has_var {
                let v0 = depth_var[i].max(0.0);
                let lcv = (((v0.sqrt() / (d0 + 0.5)) + 0.1).ln()) as f64;
                lcv_sum += lcv;
                lcv_sq += lcv * lcv;
            }
        }
    } else if n_samples > 1 {
        let inv_s = 1.0 / (n_samples as f64);
        for i in 0..n_contigs {
            let row = &depth_mean[i * n_samples..(i + 1) * n_samples];
            let mean_d = row.iter().map(|&x| x.max(0.0) as f64).sum::<f64>() * inv_s;
            let ld = (mean_d + 0.25).ln();
            ld_sum += ld;
            ld_sq += ld * ld;
        }
    }

    let log_d_mean = (ld_sum * inv_n) as f32;
    let log_d_std = ((ld_sq * inv_n - (ld_sum * inv_n).powi(2)).max(0.0).sqrt() as f32).max(1e-3);
    let log_cv_mean = (lcv_sum * inv_n) as f32;
    let log_cv_std =
        ((lcv_sq * inv_n - (lcv_sum * inv_n).powi(2)).max(0.0).sqrt() as f32).max(1e-3);

    NormStats {
        tnf_mean,
        tnf_std,
        n_samples,
        has_var,
        log_d_mean,
        log_d_std,
        log_cv_mean,
        log_cv_std,
    }
}

/// Deterministically selects training contigs, prioritizing contigs >= 2000 bp when abundant.
fn select_train_indices(lengths: &[usize], seed: u64) -> Vec<usize> {
    let n = lengths.len();
    let long_idx: Vec<usize> = (0..n).filter(|&i| lengths[i] >= 2000).collect();
    let mut pool = if long_idx.len() >= n.min(2000) {
        long_idx
    } else {
        (0..n).collect()
    };

    if pool.len() <= MAX_TRAIN_CONTIGS {
        return pool;
    }

    // Keep the top half longest contigs plus a deterministic uniform sample of the remainder.
    pool.sort_unstable_by(|&a, &b| lengths[b].cmp(&lengths[a]).then_with(|| a.cmp(&b)));
    let half = MAX_TRAIN_CONTIGS / 2;
    let mut chosen = Vec::with_capacity(MAX_TRAIN_CONTIGS);
    chosen.extend_from_slice(&pool[..half]);
    let mut rest = pool[half..].to_vec();
    let mut rng = Rng::from_seed(seed ^ 0x517c_c1b7_2722_0a95);
    rng.shuffle(&mut rest);
    chosen.extend_from_slice(&rest[..MAX_TRAIN_CONTIGS - half]);
    chosen.sort_unstable();
    chosen
}

fn jitter_depths(
    depths: &[f32],
    vars: &[f32],
    has_var: bool,
    crop_len: f32,
    rng: &mut Rng,
    out: &mut [f32],
) {
    let n_eff = (crop_len / 150.0).max(4.0);
    for s in 0..depths.len() {
        let d = depths[s].max(0.0);
        // Zero coverage remains zero under physical subsequence cropping (Poisson(0) == 0).
        if d <= 1e-6 {
            out[s] = 0.0;
            continue;
        }
        let mult = (0.07 * rng.next_normal_f32()).exp();
        let sigma = if has_var {
            (vars[s].max(0.0) / n_eff).sqrt() * 1.2
        } else {
            (d / n_eff).sqrt() * 1.2
        };
        let noise = sigma * rng.next_normal_f32();
        out[s] = (d * mult + noise).max(0.0);
    }
}

fn compute_aux_depth_arrays(
    depth_mean: &[f32],
    n_contigs: usize,
    n_samples: usize,
) -> (Vec<f32>, Vec<f32>) {
    let mut log_depth = vec![0.0f32; n_contigs * n_samples];
    for i in 0..(n_contigs * n_samples) {
        log_depth[i] = (depth_mean[i].max(0.0) + 0.25).log2();
    }
    let mut depth_hellinger = Vec::new();
    if n_samples > 1 {
        depth_hellinger.resize(n_contigs * n_samples, 0.0);
        for i in 0..n_contigs {
            let off = i * n_samples;
            let mut sum = 0.0f32;
            for s in 0..n_samples {
                sum += depth_mean[off + s].max(0.0) + 1e-4;
            }
            let inv = sum.recip();
            for s in 0..n_samples {
                depth_hellinger[off + s] = ((depth_mean[off + s].max(0.0) + 1e-4) * inv).sqrt();
            }
        }
    }
    (log_depth, depth_hellinger)
}

/// Builds a `FeatureDataset` from FASTA contigs + depth table, generating physical
/// subsequence crop views (50%-85% contiguous slices) and variance/Poisson jittered depths.
pub fn build_from_fasta(
    contigs: &[Contig],
    depths: Option<&DepthTable>,
    n_views: usize,
    seed: u64,
    threads: usize,
) -> FeatureDataset {
    let n_contigs = contigs.len();
    let n_views = n_views.max(2);
    let canon_table = build_canon_table();

    let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
    let lengths: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();

    let (n_samples, has_var) = match depths {
        Some(dt) => (dt.n_samples, dt.has_var),
        None => (0, false),
    };

    let mut depth_mean = vec![0.0f32; n_contigs * n_samples];
    let mut depth_var = vec![0.0f32; n_contigs * n_samples];
    if let Some(dt) = depths {
        for (i, c) in contigs.iter().enumerate() {
            if let Some((m, v)) = dt.map.get(&c.name) {
                let off = i * n_samples;
                depth_mean[off..off + n_samples].copy_from_slice(&m[..n_samples]);
                depth_var[off..off + n_samples].copy_from_slice(&v[..n_samples]);
            }
        }
    }

    // Parallel canonical 136-dim CLR-TNF extraction for full contigs.
    let mut clr_all = vec![0.0f32; n_contigs * TNF_DIM];
    let n_threads = threads.max(1).min(n_contigs.max(1));
    let chunk = (n_contigs + n_threads - 1) / n_threads;

    thread::scope(|sc| {
        let mut rem = clr_all.as_mut_slice();
        let ct = &canon_table;
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n_contigs {
                break;
            }
            let end = (start + chunk).min(n_contigs);
            let (sl, rest) = rem.split_at_mut((end - start) * TNF_DIM);
            rem = rest;
            sc.spawn(move || {
                for (li, i) in (start..end).enumerate() {
                    let clr = compute_clr_tnf(&contigs[i].seq, ct);
                    sl[li * TNF_DIM..(li + 1) * TNF_DIM].copy_from_slice(&clr);
                }
            });
        }
    });

    let stats = fit_norm_stats(
        &clr_all,
        &depth_mean,
        &depth_var,
        n_contigs,
        n_samples,
        has_var,
    );
    let feat_dim = stats.feat_dim();

    let mut features = vec![0.0f32; n_contigs * feat_dim];
    let mut tnf_z = vec![0.0f32; n_contigs * TNF_DIM];
    for i in 0..n_contigs {
        let mut clr = [0.0f32; TNF_DIM];
        clr.copy_from_slice(&clr_all[i * TNF_DIM..(i + 1) * TNF_DIM]);
        let dm = if n_samples > 0 {
            &depth_mean[i * n_samples..(i + 1) * n_samples]
        } else {
            &[]
        };
        let dv = if n_samples > 0 {
            &depth_var[i * n_samples..(i + 1) * n_samples]
        } else {
            &[]
        };
        stats.encode_into(
            &clr,
            dm,
            dv,
            &mut features[i * feat_dim..(i + 1) * feat_dim],
            Some(&mut tnf_z[i * TNF_DIM..(i + 1) * TNF_DIM]),
        );
    }

    // Parallel multi-view physical subsequence cropping + depth jitter.
    let train_indices = select_train_indices(&lengths, seed);
    let n_train = train_indices.len();
    let mut views = vec![0.0f32; n_train * n_views * feat_dim];
    let t_threads = threads.max(1).min(n_train.max(1));
    let t_chunk = (n_train + t_threads - 1) / t_threads;

    thread::scope(|sc| {
        let mut rem = views.as_mut_slice();
        let ct = &canon_table;
        let stats_ref = &stats;
        let ti_ref = &train_indices;
        let dm_ref = &depth_mean;
        let dv_ref = &depth_var;
        for t in 0..t_threads {
            let start = t * t_chunk;
            if start >= n_train {
                break;
            }
            let end = (start + t_chunk).min(n_train);
            let (sl, rest) = rem.split_at_mut((end - start) * n_views * feat_dim);
            rem = rest;
            sc.spawn(move || {
                let mut d_buf = vec![0.0f32; n_samples];
                for (li, &cidx) in ti_ref[start..end].iter().enumerate() {
                    let mut rng = Rng::from_seed(
                        seed ^ (cidx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15),
                    );
                    let seq = &contigs[cidx].seq;
                    let slen = seq.len();
                    let dm = if n_samples > 0 {
                        &dm_ref[cidx * n_samples..(cidx + 1) * n_samples]
                    } else {
                        &[]
                    };
                    let dv = if n_samples > 0 {
                        &dv_ref[cidx * n_samples..(cidx + 1) * n_samples]
                    } else {
                        &[]
                    };

                    for v in 0..n_views {
                        let frac = 0.50 + 0.35 * rng.next_f32();
                        let crop_len = ((slen as f32 * frac).round() as usize)
                            .clamp(500.min(slen), slen);
                        let offset = rng.gen_range_usize(slen - crop_len + 1);
                        let clr = compute_clr_tnf(&seq[offset..offset + crop_len], ct);
                        if n_samples > 0 {
                            jitter_depths(dm, dv, has_var, crop_len as f32, &mut rng, &mut d_buf);
                        }
                        let dst_off = (li * n_views + v) * feat_dim;
                        stats_ref.encode_into(
                            &clr,
                            &d_buf,
                            dv,
                            &mut sl[dst_off..dst_off + feat_dim],
                            None,
                        );
                    }
                }
            });
        }
    });

    let (log_depth, depth_hellinger) = compute_aux_depth_arrays(&depth_mean, n_contigs, n_samples);

    FeatureDataset {
        names,
        lengths,
        n_contigs,
        n_samples,
        has_var,
        feat_dim,
        features,
        tnf_z,
        depth_mean,
        depth_var,
        log_depth,
        depth_hellinger,
        train_indices,
        n_views,
        views,
    }
}

/// Builds a `FeatureDataset` from precomputed CLR-TNF + depth TSV, simulating subsequence
/// crop variation via length-scaled multinomial CLR perturbation and depth jitter.
pub fn build_from_precomputed(
    pre: PrecomputedFeatures,
    n_views: usize,
    seed: u64,
    threads: usize,
) -> FeatureDataset {
    let n_contigs = pre.names.len();
    let n_views = n_views.max(2);
    let n_samples = pre.n_samples;
    let has_var = pre.has_var;

    let stats = fit_norm_stats(
        &pre.clr_tnf,
        &pre.depth_mean,
        &pre.depth_var,
        n_contigs,
        n_samples,
        has_var,
    );
    let feat_dim = stats.feat_dim();

    let mut features = vec![0.0f32; n_contigs * feat_dim];
    let mut tnf_z = vec![0.0f32; n_contigs * TNF_DIM];
    for i in 0..n_contigs {
        let mut clr = [0.0f32; TNF_DIM];
        clr.copy_from_slice(&pre.clr_tnf[i * TNF_DIM..(i + 1) * TNF_DIM]);
        let dm = if n_samples > 0 {
            &pre.depth_mean[i * n_samples..(i + 1) * n_samples]
        } else {
            &[]
        };
        let dv = if n_samples > 0 {
            &pre.depth_var[i * n_samples..(i + 1) * n_samples]
        } else {
            &[]
        };
        stats.encode_into(
            &clr,
            dm,
            dv,
            &mut features[i * feat_dim..(i + 1) * feat_dim],
            Some(&mut tnf_z[i * TNF_DIM..(i + 1) * TNF_DIM]),
        );
    }

    let train_indices = select_train_indices(&pre.lengths, seed);
    let n_train = train_indices.len();
    let mut views = vec![0.0f32; n_train * n_views * feat_dim];
    let t_threads = threads.max(1).min(n_train.max(1));
    let t_chunk = (n_train + t_threads - 1) / t_threads;

    thread::scope(|sc| {
        let mut rem = views.as_mut_slice();
        let stats_ref = &stats;
        let ti_ref = &train_indices;
        let clr_ref = &pre.clr_tnf;
        let len_ref = &pre.lengths;
        let dm_ref = &pre.depth_mean;
        let dv_ref = &pre.depth_var;
        for t in 0..t_threads {
            let start = t * t_chunk;
            if start >= n_train {
                break;
            }
            let end = (start + t_chunk).min(n_train);
            let (sl, rest) = rem.split_at_mut((end - start) * n_views * feat_dim);
            rem = rest;
            sc.spawn(move || {
                let mut d_buf = vec![0.0f32; n_samples];
                let mut probs = [0.0f32; TNF_DIM];
                let mut aug_clr = [0.0f32; TNF_DIM];
                for (li, &cidx) in ti_ref[start..end].iter().enumerate() {
                    let mut rng = Rng::from_seed(
                        seed ^ (cidx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15),
                    );
                    let base_clr = &clr_ref[cidx * TNF_DIM..(cidx + 1) * TNF_DIM];
                    // Recover canonical 4-mer probabilities p = softmax(clr).
                    let max_c = base_clr.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                    let mut sum_exp = 0.0f32;
                    for k in 0..TNF_DIM {
                        let e = (base_clr[k] - max_c).exp();
                        probs[k] = e;
                        sum_exp += e;
                    }
                    let inv_exp = sum_exp.recip();
                    for k in 0..TNF_DIM {
                        probs[k] *= inv_exp;
                    }

                    let slen = len_ref[cidx] as f32;
                    let dm = if n_samples > 0 {
                        &dm_ref[cidx * n_samples..(cidx + 1) * n_samples]
                    } else {
                        &[]
                    };
                    let dv = if n_samples > 0 {
                        &dv_ref[cidx * n_samples..(cidx + 1) * n_samples]
                    } else {
                        &[]
                    };

                    for v in 0..n_views {
                        let frac = 0.50 + 0.35 * rng.next_f32();
                        let crop_len = (slen * frac).max(500.0);
                        let mut mean_c = 0.0f32;
                        for k in 0..TNF_DIM {
                            let sigma = (1.6 / (crop_len * probs[k] + 1.0)).sqrt();
                            let val = base_clr[k] + sigma * rng.next_normal_f32();
                            aug_clr[k] = val;
                            mean_c += val;
                        }
                        mean_c /= TNF_DIM as f32;
                        for k in 0..TNF_DIM {
                            aug_clr[k] -= mean_c;
                        }
                        if n_samples > 0 {
                            jitter_depths(dm, dv, has_var, crop_len, &mut rng, &mut d_buf);
                        }
                        let dst_off = (li * n_views + v) * feat_dim;
                        stats_ref.encode_into(
                            &aug_clr,
                            &d_buf,
                            dv,
                            &mut sl[dst_off..dst_off + feat_dim],
                            None,
                        );
                    }
                }
            });
        }
    });

    let (log_depth, depth_hellinger) =
        compute_aux_depth_arrays(&pre.depth_mean, n_contigs, n_samples);

    FeatureDataset {
        names: pre.names,
        lengths: pre.lengths,
        n_contigs,
        n_samples,
        has_var,
        feat_dim,
        features,
        tnf_z,
        depth_mean: pre.depth_mean,
        depth_var: pre.depth_var,
        log_depth,
        depth_hellinger,
        train_indices,
        n_views,
        views,
    }
}
