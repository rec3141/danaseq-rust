use crate::io::{Contig, DepthTable};
use std::thread;

pub const TNF_DIM: usize = 136;

/// Maps each 4-mer (0..256) in ACGT 2-bit encoding to its canonical index (0..136).
pub struct KmerLut {
    pub canon: [u8; 256],
    pub base: [u8; 256],
}

impl KmerLut {
    pub fn new() -> Self {
        let mut base = [255u8; 256];
        base[b'A' as usize] = 0;
        base[b'a' as usize] = 0;
        base[b'C' as usize] = 1;
        base[b'c' as usize] = 1;
        base[b'G' as usize] = 2;
        base[b'g' as usize] = 2;
        base[b'T' as usize] = 3;
        base[b't' as usize] = 3;

        let mut canon = [0u8; 256];
        let mut map = [255u8; 256];
        let mut next_idx = 0u8;
        for k in 0..256usize {
            let b0 = (k >> 6) & 3;
            let b1 = (k >> 4) & 3;
            let b2 = (k >> 2) & 3;
            let b3 = k & 3;
            let rc = ((3 - b3) << 6) | ((3 - b2) << 4) | ((3 - b1) << 2) | (3 - b0);
            let rep = k.min(rc);
            if map[rep] == 255 {
                map[rep] = next_idx;
                next_idx += 1;
            }
            canon[k] = map[rep];
        }
        debug_assert_eq!(next_idx as usize, TNF_DIM);
        Self { canon, base }
    }

    /// Computes CLR-transformed canonical 4-mer frequencies with Laplace +1 smoothing.
    #[inline]
    pub fn compute_clr_tnf(&self, seq: &[u8], out: &mut [f32]) {
        let mut counts = [1u32; TNF_DIM];
        let mut kmer = 0usize;
        let mut run = 0usize;
        for &ch in seq {
            let b = self.base[ch as usize];
            if b < 4 {
                kmer = ((kmer << 2) | (b as usize)) & 0xFF;
                run += 1;
                if run >= 4 {
                    counts[self.canon[kmer] as usize] += 1;
                }
            } else {
                run = 0;
            }
        }
        let mut logs = [0.0f32; TNF_DIM];
        let mut sum_log = 0.0f32;
        for i in 0..TNF_DIM {
            let v = (counts[i] as f32).ln();
            logs[i] = v;
            sum_log += v;
        }
        let mean_log = sum_log / (TNF_DIM as f32);
        for i in 0..TNF_DIM {
            out[i] = logs[i] - mean_log;
        }
    }
}

pub struct FeatureDataset {
    pub n_contigs: usize,
    pub feat_dim: usize,
    pub depth_start: usize,
    pub n_samples: usize,
    pub has_var: bool,
    /// Raw CLR-TNF [N * 136] for serialization.
    pub raw_tnf: Vec<f32>,
    /// Standardized L2-normalized TNF [N * 136].
    pub tnf_norm: Vec<f32>,
    /// Full encoder input features [N * feat_dim] = [tnf_norm, depth_feats].
    pub x: Vec<f32>,
    /// Per-contig per-sample depth mean [N * S] and variance [N * S].
    pub depth_mean: Vec<f32>,
    pub depth_var: Vec<f32>,
    /// Per-contig L2 norm of depth_mean across samples [N] (empty when n_samples <= 1).
    pub depth_l2: Vec<f32>,
    /// Per-contig sum of depth_mean across samples [N] (empty when n_samples <= 1).
    pub depth_sum: Vec<f32>,
    /// Per-contig log2(depth + eps) [N * S] (eps=0.25 for 1-sample, 0.5 for multi-sample).
    pub log_depth: Vec<f32>,
    /// Number of contigs missing from the supplied depth table (0 when no depth table is supplied).
    #[allow(dead_code)]
    pub missing_depths: usize,
    /// Must-link split pairs: left & right encoder input vectors, plus parent contig index.
    pub ml_left: Vec<f32>,
    pub ml_right: Vec<f32>,
    pub ml_parent: Vec<usize>,
}

/// Computes canonical TNF, depth features, and must-link split pairs in parallel across `threads`.
/// Errors if a non-empty depth table matches zero contigs; warns on partial missing rows.
pub fn build_features_from_contigs(
    contigs: &[Contig],
    depths: &DepthTable,
    ml_min_len: usize,
    threads: usize,
) -> Result<FeatureDataset, String> {
    let n = contigs.len();
    let lut = KmerLut::new();
    let mut raw_tnf = vec![0.0f32; n * TNF_DIM];

    // Stage 1a: parallel canonical 4-mer CLR extraction on full contigs.
    let n_threads = threads.max(1).min(n.max(1));
    let chunk = (n + n_threads - 1) / n_threads;
    thread::scope(|s| {
        let mut remaining = raw_tnf.as_mut_slice();
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n {
                break;
            }
            let end = (start + chunk).min(n);
            let len = (end - start) * TNF_DIM;
            let (slice, rest) = remaining.split_at_mut(len);
            remaining = rest;
            let lut_ref = &lut;
            s.spawn(move || {
                for (local_i, ci) in (start..end).enumerate() {
                    lut_ref.compute_clr_tnf(
                        &contigs[ci].seq,
                        &mut slice[local_i * TNF_DIM..(local_i + 1) * TNF_DIM],
                    );
                }
            });
        }
    });

    // Align depths to contig order.
    let n_samples = depths.n_samples;
    let has_var = depths.has_var;
    let mut depth_mean = vec![0.0f32; n * n_samples];
    let mut depth_var = vec![0.0f32; n * n_samples];
    let mut missing_depths = 0usize;
    if n_samples > 0 {
        for (i, c) in contigs.iter().enumerate() {
            if let Some((means, vars)) = depths.map.get(&c.name) {
                for s in 0..n_samples {
                    depth_mean[i * n_samples + s] = means[s];
                    depth_var[i * n_samples + s] = vars[s];
                }
            } else {
                missing_depths += 1;
            }
        }
        if n > 0 && missing_depths == n {
            return Err(format!(
                "Depth table matched 0 of {} contigs; check contig IDs between FASTA and --depths",
                n
            ));
        }
        if missing_depths > 0 {
            eprintln!(
                "[semibin-rs] WARNING: {}/{} contigs are missing from depth table; treating missing coverages as 0.0",
                missing_depths, n
            );
        }
    }

    let (tnf_mean, tnf_inv_std, tnf_norm) = standardize_and_l2_tnf(&raw_tnf, n);
    let (depth_feats, depth_dim, log_depth) =
        build_depth_features(&depth_mean, &depth_var, n, n_samples, has_var);

    let feat_dim = TNF_DIM + depth_dim;
    let mut x = vec![0.0f32; n * feat_dim];
    for i in 0..n {
        let dst = &mut x[i * feat_dim..(i + 1) * feat_dim];
        dst[..TNF_DIM].copy_from_slice(&tnf_norm[i * TNF_DIM..(i + 1) * TNF_DIM]);
        if depth_dim > 0 {
            dst[TNF_DIM..].copy_from_slice(&depth_feats[i * depth_dim..(i + 1) * depth_dim]);
        }
    }

    // Stage 1b: must-link split pairs from long contigs (>= ml_min_len, fallback to 2500 if scarce).
    let mut eff_ml_min = ml_min_len;
    let long_count = contigs.iter().filter(|c| c.seq.len() >= eff_ml_min).count();
    if long_count < 64 {
        eff_ml_min = 2500.min(ml_min_len);
    }

    // Collect split specifications: (contig_idx, start_a, end_a, start_b, end_b).
    let mut split_specs: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
    for (i, c) in contigs.iter().enumerate() {
        let l = c.seq.len();
        if l >= eff_ml_min && l / 2 >= 1000 {
            let mid = l / 2;
            split_specs.push((i, 0, mid, mid, l));
            // Add a second distinct split for very long contigs (>= 16 kb) to enrich positive diversity.
            if l >= 16000 {
                let q = l / 3;
                split_specs.push((i, 0, q, 2 * q, l));
            }
        }
    }

    let n_ml = split_specs.len();
    let mut ml_left = vec![0.0f32; n_ml * feat_dim];
    let mut ml_right = vec![0.0f32; n_ml * feat_dim];
    let ml_parent: Vec<usize> = split_specs.iter().map(|s| s.0).collect();

    if n_ml > 0 {
        let t_ml = threads.max(1).min(n_ml);
        let ml_chunk = (n_ml + t_ml - 1) / t_ml;
        thread::scope(|s| {
            let mut rem_l = ml_left.as_mut_slice();
            let mut rem_r = ml_right.as_mut_slice();
            for t in 0..t_ml {
                let start = t * ml_chunk;
                if start >= n_ml {
                    break;
                }
                let end = (start + ml_chunk).min(n_ml);
                let span = (end - start) * feat_dim;
                let (sl, rl) = rem_l.split_at_mut(span);
                let (sr, rr) = rem_r.split_at_mut(span);
                rem_l = rl;
                rem_r = rr;
                let lut_ref = &lut;
                let specs_ref = &split_specs[start..end];
                let tnf_m = &tnf_mean;
                let tnf_is = &tnf_inv_std;
                let df_ref = &depth_feats;
                s.spawn(move || {
                    let mut tmp = [0.0f32; TNF_DIM];
                    for (local_i, &(ci, a0, a1, b0, b1)) in specs_ref.iter().enumerate() {
                        let seq = &contigs[ci].seq;
                        let dst_l = &mut sl[local_i * feat_dim..(local_i + 1) * feat_dim];
                        lut_ref.compute_clr_tnf(&seq[a0..a1], &mut tmp);
                        apply_tnf_norm(&tmp, tnf_m, tnf_is, &mut dst_l[..TNF_DIM]);
                        if depth_dim > 0 {
                            dst_l[TNF_DIM..]
                                .copy_from_slice(&df_ref[ci * depth_dim..(ci + 1) * depth_dim]);
                        }

                        let dst_r = &mut sr[local_i * feat_dim..(local_i + 1) * feat_dim];
                        lut_ref.compute_clr_tnf(&seq[b0..b1], &mut tmp);
                        apply_tnf_norm(&tmp, tnf_m, tnf_is, &mut dst_r[..TNF_DIM]);
                        if depth_dim > 0 {
                            dst_r[TNF_DIM..]
                                .copy_from_slice(&df_ref[ci * depth_dim..(ci + 1) * depth_dim]);
                        }
                    }
                });
            }
        });
    }

    let (depth_l2, depth_sum) = compute_depth_norms(&depth_mean, n, n_samples);

    Ok(FeatureDataset {
        n_contigs: n,
        feat_dim,
        depth_start: TNF_DIM,
        n_samples,
        has_var,
        raw_tnf,
        tnf_norm,
        x,
        depth_mean,
        depth_var,
        depth_l2,
        depth_sum,
        log_depth,
        missing_depths,
        ml_left,
        ml_right,
        ml_parent,
    })
}

/// Builds a FeatureDataset from precomputed raw CLR-TNF and depths (no sequence splitting available;
/// generates synthetic noisy must-link augmentations on long contigs).
pub fn build_features_from_precomputed(
    raw_tnf: Vec<f32>,
    lengths: &[usize],
    n_samples: usize,
    has_var: bool,
    depth_mean: Vec<f32>,
    depth_var: Vec<f32>,
    ml_min_len: usize,
    seed: u64,
) -> FeatureDataset {
    let n = lengths.len();
    let (_tnf_mean, _tnf_inv_std, tnf_norm) = standardize_and_l2_tnf(&raw_tnf, n);
    let (depth_feats, depth_dim, log_depth) =
        build_depth_features(&depth_mean, &depth_var, n, n_samples, has_var);
    let feat_dim = TNF_DIM + depth_dim;
    let mut x = vec![0.0f32; n * feat_dim];
    for i in 0..n {
        let dst = &mut x[i * feat_dim..(i + 1) * feat_dim];
        dst[..TNF_DIM].copy_from_slice(&tnf_norm[i * TNF_DIM..(i + 1) * TNF_DIM]);
        if depth_dim > 0 {
            dst[TNF_DIM..].copy_from_slice(&depth_feats[i * depth_dim..(i + 1) * depth_dim]);
        }
    }

    // Without raw sequence, create jittered must-link views from long contigs.
    let mut ml_parent = Vec::new();
    for (i, &l) in lengths.iter().enumerate() {
        if l >= ml_min_len {
            ml_parent.push(i);
        }
    }
    if ml_parent.len() < 64 {
        ml_parent = (0..n).collect();
    }
    let n_ml = ml_parent.len();
    let mut ml_left = vec![0.0f32; n_ml * feat_dim];
    let mut ml_right = vec![0.0f32; n_ml * feat_dim];
    let mut st = seed ^ 0x9E37_79B9_7F4A_7C15;
    let mut next_u = || -> f32 {
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        let u = ((st >> 40) as f32) / 16777216.0;
        (u - 0.5) * 0.08
    };
    for (p, &ci) in ml_parent.iter().enumerate() {
        let src = &x[ci * feat_dim..(ci + 1) * feat_dim];
        let dl = &mut ml_left[p * feat_dim..(p + 1) * feat_dim];
        let dr = &mut ml_right[p * feat_dim..(p + 1) * feat_dim];
        for d in 0..feat_dim {
            dl[d] = src[d] + next_u();
            dr[d] = src[d] + next_u();
        }
    }

    let (depth_l2, depth_sum) = compute_depth_norms(&depth_mean, n, n_samples);

    FeatureDataset {
        n_contigs: n,
        feat_dim,
        depth_start: TNF_DIM,
        n_samples,
        has_var,
        raw_tnf,
        tnf_norm,
        x,
        depth_mean,
        depth_var,
        depth_l2,
        depth_sum,
        log_depth,
        missing_depths: 0,
        ml_left,
        ml_right,
        ml_parent,
    }
}

fn standardize_and_l2_tnf(raw_tnf: &[f32], n: usize) -> ([f32; TNF_DIM], [f32; TNF_DIM], Vec<f32>) {
    let mut mean = [0.0f64; TNF_DIM];
    if n > 0 {
        for i in 0..n {
            let row = &raw_tnf[i * TNF_DIM..(i + 1) * TNF_DIM];
            for k in 0..TNF_DIM {
                mean[k] += row[k] as f64;
            }
        }
        let inv_n = 1.0 / (n as f64);
        for k in 0..TNF_DIM {
            mean[k] *= inv_n;
        }
    }

    let mut mean_f = [0.0f32; TNF_DIM];
    let inv_std_f = [1.0f32; TNF_DIM];
    for k in 0..TNF_DIM {
        mean_f[k] = mean[k] as f32;
    }

    let mut norm = vec![0.0f32; n * TNF_DIM];
    for i in 0..n {
        apply_tnf_norm(
            &raw_tnf[i * TNF_DIM..(i + 1) * TNF_DIM],
            &mean_f,
            &inv_std_f,
            &mut norm[i * TNF_DIM..(i + 1) * TNF_DIM],
        );
    }
    (mean_f, inv_std_f, norm)
}

#[inline]
fn apply_tnf_norm(raw: &[f32], mean: &[f32; TNF_DIM], inv_std: &[f32; TNF_DIM], out: &mut [f32]) {
    let mut n2 = 0.0f32;
    for k in 0..TNF_DIM {
        let z = (raw[k] - mean[k]) * inv_std[k];
        out[k] = z;
        n2 += z * z;
    }
    let inv = 1.0 / (n2.sqrt() + 1e-8);
    for k in 0..TNF_DIM {
        out[k] *= inv;
    }
}

fn build_depth_features(
    depth_mean: &[f32],
    depth_var: &[f32],
    n: usize,
    n_samples: usize,
    has_var: bool,
) -> (Vec<f32>, usize, Vec<f32>) {
    if n_samples == 0 || n == 0 {
        return (Vec::new(), 0, Vec::new());
    }

    let pseudo = if n_samples > 1 { 0.5f32 } else { 0.25f32 };
    let mut log_depth = vec![0.0f32; n * n_samples];
    for i in 0..n {
        for s in 0..n_samples {
            log_depth[i * n_samples + s] = (depth_mean[i * n_samples + s].max(0.0) + pseudo).log2();
        }
    }

    // Standardize log_depth per sample.
    let mut ld_mean = vec![0.0f64; n_samples];
    let mut ld_std = vec![0.0f64; n_samples];
    for i in 0..n {
        for s in 0..n_samples {
            let v = log_depth[i * n_samples + s] as f64;
            ld_mean[s] += v;
            ld_std[s] += v * v;
        }
    }
    let inv_n = 1.0 / (n as f64);
    for s in 0..n_samples {
        ld_mean[s] *= inv_n;
        ld_std[s] = (ld_std[s] * inv_n - ld_mean[s] * ld_mean[s])
            .max(1e-6)
            .sqrt();
    }

    if n_samples == 1 {
        // Single-sample mode: standardized log2(d + 0.25) plus optional log coefficient-of-variation.
        let d_dim = if has_var { 2 } else { 1 };
        let mut feats = vec![0.0f32; n * d_dim];
        let mut cv_vals = vec![0.0f32; n];
        if has_var {
            let mut cv_m = 0.0f64;
            let mut cv_s = 0.0f64;
            for i in 0..n {
                let cv = (depth_var[i].max(0.0).sqrt() / (depth_mean[i].max(0.0) + 1.0) + 0.25).log2();
                cv_vals[i] = cv;
                cv_m += cv as f64;
                cv_s += (cv as f64) * (cv as f64);
            }
            cv_m *= inv_n;
            cv_s = (cv_s * inv_n - cv_m * cv_m).max(1e-6).sqrt();
            for i in 0..n {
                let z_ld = ((log_depth[i] as f64 - ld_mean[0]) / ld_std[0]) as f32;
                let z_cv = ((cv_vals[i] as f64 - cv_m) / cv_s) as f32;
                feats[i * 2] = 0.45 * z_ld.clamp(-4.0, 4.0);
                feats[i * 2 + 1] = 0.12 * z_cv.clamp(-4.0, 4.0);
            }
        } else {
            for i in 0..n {
                let z_ld = ((log_depth[i] as f64 - ld_mean[0]) / ld_std[0]) as f32;
                feats[i] = 0.45 * z_ld.clamp(-4.0, 4.0);
            }
        }
        (feats, d_dim, log_depth)
    } else {
        // Multi-sample mode: globally-scaled standardized log-depths (preserving absolute
        // magnitude), L2-normalized relative abundance profile, and standardized log total depth.
        let d_dim = 2 * n_samples + 1;
        let mut feats = vec![0.0f32; n * d_dim];
        let mut tot_ld = vec![0.0f32; n];
        let mut tot_m = 0.0f64;
        let mut tot_s = 0.0f64;
        for i in 0..n {
            let mut sum_d = 0.0f32;
            for s in 0..n_samples {
                sum_d += depth_mean[i * n_samples + s].max(0.0);
            }
            let tld = (sum_d + 0.25).log2();
            tot_ld[i] = tld;
            tot_m += tld as f64;
            tot_s += (tld as f64) * (tld as f64);
        }
        tot_m *= inv_n;
        tot_s = (tot_s * inv_n - tot_m * tot_m).max(1e-6).sqrt();
        let inv_sqrt_s = 0.75 / (n_samples as f32).sqrt();

        for i in 0..n {
            let row = &mut feats[i * d_dim..(i + 1) * d_dim];
            for s in 0..n_samples {
                let z = ((log_depth[i * n_samples + s] as f64 - ld_mean[s]) / ld_std[s]) as f32;
                row[s] = z.clamp(-4.5, 4.5) * inv_sqrt_s;
            }

            let mut sum_d = 0.0f32;
            for s in 0..n_samples {
                sum_d += depth_mean[i * n_samples + s].max(0.0);
            }
            let inv_sum = 1.0 / (sum_d + 1e-6);
            let mut p2 = 0.0f32;
            for s in 0..n_samples {
                let p = depth_mean[i * n_samples + s].max(0.0) * inv_sum;
                row[n_samples + s] = p;
                p2 += p * p;
            }
            let inv_p = 0.85 / (p2.sqrt() + 1e-8);
            for s in 0..n_samples {
                row[n_samples + s] *= inv_p;
            }

            let z_tot = ((tot_ld[i] as f64 - tot_m) / tot_s) as f32;
            row[2 * n_samples] = 0.35 * z_tot.clamp(-4.0, 4.0);
        }
        (feats, d_dim, log_depth)
    }
}

fn compute_depth_norms(depth_mean: &[f32], n: usize, n_samples: usize) -> (Vec<f32>, Vec<f32>) {
    if n_samples <= 1 || n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut l2 = vec![0.0f32; n];
    let mut sum = vec![0.0f32; n];
    for i in 0..n {
        let mut s2 = 0.0f32;
        let mut s1 = 0.0f32;
        let off = i * n_samples;
        for s in 0..n_samples {
            let v = depth_mean[off + s].max(0.0);
            s2 += v * v;
            s1 += v;
        }
        l2[i] = s2.sqrt();
        sum[i] = s1;
    }
    (l2, sum)
}
