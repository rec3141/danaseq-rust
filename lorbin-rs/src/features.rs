//! Adaptive-length canonical 4-mer (136-d) + 5-mer (512-d) CLR composition extraction,
//! length-stabilized Aitchison similarity, single/multi-sample coverage normalization,
//! and fast 64-d fused IVF projection.

use crate::io::{Contig, DepthTable, PrecomputedFeatures};
use crate::rng::Rng;
use std::collections::HashSet;
use std::thread;

pub const TNF4_DIM: usize = 136;
pub const TNF5_DIM: usize = 512;
pub const IVF_DIM: usize = 64;

/// Precomputed lookup tables mapping 4-mers (0..256) and 5-mers (0..1024) to canonical dense indices.
pub struct KmerMaps {
    pub map4: [u8; 256],
    pub map5: [u16; 1024],
}

impl KmerMaps {
    pub fn build() -> Self {
        let mut map4 = [0u8; 256];
        let mut idx4 = [u8::MAX; 256];
        let mut next4 = 0u8;
        for k in 0usize..256 {
            let rc = revcomp_kmer(k, 4);
            let canon = k.min(rc);
            if idx4[canon] == u8::MAX {
                idx4[canon] = next4;
                next4 += 1;
            }
            map4[k] = idx4[canon];
        }
        debug_assert_eq!(next4 as usize, TNF4_DIM);

        let mut map5 = [0u16; 1024];
        let mut idx5 = [u16::MAX; 1024];
        let mut next5 = 0u16;
        for k in 0usize..1024 {
            let rc = revcomp_kmer(k, 5);
            let canon = k.min(rc);
            if idx5[canon] == u16::MAX {
                idx5[canon] = next5;
                next5 += 1;
            }
            map5[k] = idx5[canon];
        }
        debug_assert_eq!(next5 as usize, TNF5_DIM);

        Self { map4, map5 }
    }
}

#[inline]
fn revcomp_kmer(mut k: usize, len: usize) -> usize {
    let mut rc = 0usize;
    for _ in 0..len {
        let base = k & 3;
        rc = (rc << 2) | (3 - base);
        k >>= 2;
    }
    rc
}

#[inline]
fn base_to_bits(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Complete feature representation for all retained contigs.
pub struct FeatureDataset {
    pub n_contigs: usize,
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub is_circular: Vec<bool>,
    /// True if contig has valid k-mer information (`>= 1` valid 4-mer and `<= 50%` ambiguous bases).
    pub valid_kmer: Vec<bool>,
    /// Raw zero-centered canonical 4-mer CLR vectors (`[N * 136]`).
    pub clr4: Vec<f32>,
    /// Squared L2 norms of `clr4` rows for O(D) exact Aitchison MSD.
    pub norm2_4: Vec<f32>,
    /// Expected 4-mer sampling variance per contig: `136 / (len + 136)`.
    pub noise4: Vec<f32>,
    /// Raw zero-centered canonical 5-mer CLR vectors (`[N * 512]`, empty in `--features` mode).
    pub clr5: Vec<f32>,
    /// Squared L2 norms of `clr5` rows.
    pub norm2_5: Vec<f32>,
    /// Expected 5-mer sampling variance per contig: `512 / (len + 512)`.
    pub noise5: Vec<f32>,
    /// Per-contig adaptive 5-mer blending weight `w5(L) in [0, 1]`.
    pub w5: Vec<f32>,
    pub has_5mer: bool,
    pub n_samples: usize,
    pub has_var: bool,
    pub has_depth_signal: bool,
    /// Raw per-sample depths (`[N * S]`).
    pub depth_mean: Vec<f32>,
    /// Raw per-sample depth variances (`[N * S]`).
    pub depth_var: Vec<f32>,
    /// Log-transformed per-sample depths (`[N * S]`).
    pub log_depth: Vec<f32>,
    /// Per-contig L2-normalized Hellinger relative abundance profile (`[N * S]`, used when `S >= 2`).
    pub depth_hellinger: Vec<f32>,
    /// Per-contig total log-depth `ln(sum_s depth + 0.5)`.
    pub total_log_depth: Vec<f32>,
    /// Compact 64-d unit-norm fused index vector (`[N * 64]`) for fast spherical IVF kNN search.
    pub ivf_vec: Vec<f32>,
}

/// Computes canonical 4-mer and 5-mer CLR vectors in a single streaming pass over `seq`.
/// Returns `true` when `seq` contains at least one valid 4-mer and at most 50% ambiguous bases.
pub fn extract_kmer_clr_single(
    seq: &[u8],
    maps: &KmerMaps,
    out4: &mut [f32],
    out5: &mut [f32],
) -> bool {
    let mut c4 = [0u32; TNF4_DIM];
    let mut c5 = [0u32; TNF5_DIM];
    let mut rolling = 0usize;
    let mut valid = 0usize;
    let mut valid_bases = 0usize;
    let mut valid_4mers = 0usize;

    for &b in seq {
        let code = base_to_bits(b);
        if code < 4 {
            valid_bases += 1;
            rolling = ((rolling << 2) | (code as usize)) & 0x3FF;
            valid += 1;
            if valid >= 4 {
                c4[maps.map4[rolling & 0xFF] as usize] += 1;
                valid_4mers += 1;
                if valid >= 5 {
                    c5[maps.map5[rolling] as usize] += 1;
                }
            }
        } else {
            rolling = 0;
            valid = 0;
        }
    }

    let mut mean4 = 0.0f64;
    for i in 0..TNF4_DIM {
        let v = ((c4[i] as f64) + 1.0).ln();
        out4[i] = v as f32;
        mean4 += v;
    }
    mean4 /= TNF4_DIM as f64;
    for v in out4.iter_mut() {
        *v -= mean4 as f32;
    }

    let mut mean5 = 0.0f64;
    for i in 0..TNF5_DIM {
        let v = ((c5[i] as f64) + 0.5).ln();
        out5[i] = v as f32;
        mean5 += v;
    }
    mean5 /= TNF5_DIM as f64;
    for v in out5.iter_mut() {
        *v -= mean5 as f32;
    }

    valid_4mers > 0 && valid_bases * 2 >= seq.len()
}

/// Adaptive 5-mer blend factor: 0 below 4 kb, rising smoothly to 1 at >= 20 kb.
#[inline]
pub fn length_w5(len: usize) -> f32 {
    if len <= 4_000 {
        0.0
    } else if len >= 20_000 {
        1.0
    } else {
        (((len - 4_000) as f32) / 16_000.0).sqrt()
    }
}

/// Builds `FeatureDataset` directly from FASTA contigs + optional depth table & circular flags.
pub fn build_from_fasta(
    contigs: &[Contig],
    depths: Option<&DepthTable>,
    extra_circular: &HashSet<String>,
    threads: usize,
    seed: u64,
) -> FeatureDataset {
    let n = contigs.len();
    let names: Vec<String> = contigs.iter().map(|c| c.name.clone()).collect();
    let lengths: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
    let w5: Vec<f32> = lengths.iter().map(|&l| length_w5(l)).collect();

    let mut is_circular = vec![false; n];
    for (i, name) in names.iter().enumerate() {
        let circ_d = depths.map_or(false, |dt| dt.circular.contains(name));
        is_circular[i] = circ_d || extra_circular.contains(name);
    }

    let maps = KmerMaps::build();
    let mut clr4 = vec![0.0f32; n * TNF4_DIM];
    let mut clr5 = vec![0.0f32; n * TNF5_DIM];
    let mut valid_kmer = vec![false; n];

    let n_threads = threads.max(1).min(n.max(1));
    let chunk = (n + n_threads - 1) / n_threads;

    thread::scope(|sc| {
        let mut rem4 = clr4.as_mut_slice();
        let mut rem5 = clr5.as_mut_slice();
        let mut rem_vk = valid_kmer.as_mut_slice();
        let maps_ref = &maps;
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n {
                break;
            }
            let end = (start + chunk).min(n);
            let count = end - start;
            let (sl4, r4) = rem4.split_at_mut(count * TNF4_DIM);
            let (sl5, r5) = rem5.split_at_mut(count * TNF5_DIM);
            let (sl_vk, r_vk) = rem_vk.split_at_mut(count);
            rem4 = r4;
            rem5 = r5;
            rem_vk = r_vk;
            sc.spawn(move || {
                for li in 0..count {
                    sl_vk[li] = extract_kmer_clr_single(
                        &contigs[start + li].seq,
                        maps_ref,
                        &mut sl4[li * TNF4_DIM..(li + 1) * TNF4_DIM],
                        &mut sl5[li * TNF5_DIM..(li + 1) * TNF5_DIM],
                    );
                }
            });
        }
    });

    let (n_samples, has_var, depth_mean, depth_var) = if let Some(dt) = depths {
        let ns = dt.n_samples;
        let mut dm = vec![0.0f32; n * ns];
        let mut dv = vec![0.0f32; n * ns];
        for (i, name) in names.iter().enumerate() {
            if let Some((m, v)) = dt.map.get(name) {
                dm[i * ns..(i + 1) * ns].copy_from_slice(&m[..ns]);
                dv[i * ns..(i + 1) * ns].copy_from_slice(&v[..ns]);
            }
        }
        (ns, dt.has_var, dm, dv)
    } else {
        (0, false, Vec::new(), Vec::new())
    };

    finalize_dataset(
        names,
        lengths,
        is_circular,
        valid_kmer,
        clr4,
        clr5,
        w5,
        true,
        n_samples,
        has_var,
        depth_mean,
        depth_var,
        seed,
    )
}

/// Builds `FeatureDataset` from precomputed 4-mer CLR + depth TSV (`--features`).
pub fn build_from_precomputed(
    pf: PrecomputedFeatures,
    extra_circular: &HashSet<String>,
    seed: u64,
) -> FeatureDataset {
    let n = pf.names.len();
    let is_circular: Vec<bool> = pf
        .names
        .iter()
        .map(|nm| extra_circular.contains(nm))
        .collect();
    let valid_kmer = vec![true; n];
    let w5 = vec![0.0f32; n];
    finalize_dataset(
        pf.names,
        pf.lengths,
        is_circular,
        valid_kmer,
        pf.clr_tnf4,
        Vec::new(),
        w5,
        false,
        pf.n_samples,
        pf.has_var,
        pf.depth_mean,
        pf.depth_var,
        seed,
    )
}

#[allow(clippy::too_many_arguments)]
fn finalize_dataset(
    names: Vec<String>,
    lengths: Vec<usize>,
    is_circular: Vec<bool>,
    valid_kmer: Vec<bool>,
    clr4: Vec<f32>,
    clr5: Vec<f32>,
    w5: Vec<f32>,
    has_5mer: bool,
    n_samples: usize,
    has_var: bool,
    depth_mean: Vec<f32>,
    depth_var: Vec<f32>,
    seed: u64,
) -> FeatureDataset {
    let n = names.len();

    let mut norm2_4 = vec![0.0f32; n];
    let mut noise4 = vec![0.0f32; n];
    for i in 0..n {
        let row = &clr4[i * TNF4_DIM..(i + 1) * TNF4_DIM];
        norm2_4[i] = dot_slice(row, row);
        noise4[i] = (TNF4_DIM as f32) / ((lengths[i] as f32) + (TNF4_DIM as f32));
    }

    let mut norm2_5 = if has_5mer {
        vec![0.0f32; n]
    } else {
        Vec::new()
    };
    let mut noise5 = if has_5mer {
        vec![0.0f32; n]
    } else {
        Vec::new()
    };
    if has_5mer {
        for i in 0..n {
            let row = &clr5[i * TNF5_DIM..(i + 1) * TNF5_DIM];
            norm2_5[i] = dot_slice(row, row);
            noise5[i] = (TNF5_DIM as f32) / ((lengths[i] as f32) + (TNF5_DIM as f32));
        }
    }

    let mut log_depth = vec![0.0f32; n * n_samples];
    let mut depth_hellinger = vec![0.0f32; n * n_samples];
    let mut total_log_depth = vec![0.0f32; n];

    let mut min_d = f32::INFINITY;
    let mut max_d = f32::NEG_INFINITY;
    if n_samples > 0 {
        let eps = if n_samples > 1 { 0.1f32 } else { 0.5f32 };
        for i in 0..n {
            let off = i * n_samples;
            let mut sum = 0.0f32;
            for s in 0..n_samples {
                let d = depth_mean[off + s].max(0.0);
                if valid_kmer[i] {
                    if d < min_d {
                        min_d = d;
                    }
                    if d > max_d {
                        max_d = d;
                    }
                }
                sum += d;
                log_depth[off + s] = (d + eps).ln();
            }
            total_log_depth[i] = (sum + 0.5).ln();
            if n_samples > 1 && sum > 1e-9 {
                let inv_s = 1.0 / sum;
                for s in 0..n_samples {
                    depth_hellinger[off + s] = (depth_mean[off + s].max(0.0) * inv_s).sqrt();
                }
            }
        }
    }
    let has_depth_signal = n_samples > 0 && (max_d - min_d) > 1e-4;

    let ivf_vec = build_ivf_vectors(
        n,
        &clr4,
        &clr5,
        &w5,
        has_5mer,
        n_samples,
        has_depth_signal,
        &log_depth,
        &depth_hellinger,
        &total_log_depth,
        seed,
    );

    FeatureDataset {
        n_contigs: n,
        names,
        lengths,
        is_circular,
        valid_kmer,
        clr4,
        norm2_4,
        noise4,
        clr5,
        norm2_5,
        noise5,
        w5,
        has_5mer,
        n_samples,
        has_var,
        has_depth_signal,
        depth_mean,
        depth_var,
        log_depth,
        depth_hellinger,
        total_log_depth,
        ivf_vec,
    }
}

#[allow(clippy::too_many_arguments)]
fn build_ivf_vectors(
    n: usize,
    clr4: &[f32],
    clr5: &[f32],
    w5: &[f32],
    has_5mer: bool,
    n_samples: usize,
    has_depth_signal: bool,
    log_depth: &[f32],
    depth_hellinger: &[f32],
    total_log_depth: &[f32],
    seed: u64,
) -> Vec<f32> {
    let mut out = vec![0.0f32; n * IVF_DIM];
    if n == 0 {
        return out;
    }

    let mut rng = Rng::from_seed(seed ^ 0x517c_c1b7_2722_0a95);

    let (comp_dims, hell_dims, ld_dims) = if !has_depth_signal {
        (64usize, 0usize, 0usize)
    } else if n_samples == 1 {
        (56usize, 0usize, 8usize)
    } else if n_samples <= 24 {
        (32usize, n_samples, 32 - n_samples)
    } else {
        (28usize, 24usize, 12usize)
    };

    let mut proj4 = vec![0.0f32; comp_dims * TNF4_DIM];
    let s4 = (comp_dims as f32).sqrt().recip();
    for v in &mut proj4 {
        *v = rng.next_f32_normal() * s4;
    }

    let proj5 = if has_5mer {
        let mut m = vec![0.0f32; comp_dims * TNF5_DIM];
        for v in &mut m {
            *v = rng.next_f32_normal() * s4;
        }
        m
    } else {
        Vec::new()
    };

    let proj_h = if hell_dims > 0 && n_samples > 24 {
        let mut m = vec![0.0f32; hell_dims * n_samples];
        let sh = (hell_dims as f32).sqrt().recip();
        for v in &mut m {
            *v = rng.next_f32_normal() * sh;
        }
        m
    } else {
        Vec::new()
    };

    let proj_ld = if ld_dims > 0 && n_samples > 1 {
        let mut m = vec![0.0f32; ld_dims * n_samples];
        let sl = (ld_dims as f32).sqrt().recip();
        for v in &mut m {
            *v = rng.next_f32_normal() * sl;
        }
        m
    } else {
        Vec::new()
    };

    let mut ld_mean = vec![0.0f32; n_samples];
    let mut ld_inv_std = vec![1.0f32; n_samples];
    if has_depth_signal {
        for s in 0..n_samples {
            let mut sum = 0.0f64;
            for i in 0..n {
                sum += log_depth[i * n_samples + s] as f64;
            }
            let m = sum / (n as f64);
            let mut v = 0.0f64;
            for i in 0..n {
                let d = (log_depth[i * n_samples + s] as f64) - m;
                v += d * d;
            }
            ld_mean[s] = m as f32;
            ld_inv_std[s] = ((v / (n as f64)) as f32 + 0.1).sqrt().recip();
        }
    }

    let mut tld_mean = 0.0f32;
    let mut tld_inv_std = 1.0f32;
    if has_depth_signal {
        let mut sum = 0.0f64;
        for &v in total_log_depth {
            sum += v as f64;
        }
        let m = sum / (n as f64);
        let mut var = 0.0f64;
        for &v in total_log_depth {
            let d = (v as f64) - m;
            var += d * d;
        }
        tld_mean = m as f32;
        tld_inv_std = ((var / (n as f64)) as f32 + 0.1).sqrt().recip();
    }

    let mut z_ld_buf = vec![0.0f32; n_samples];
    for i in 0..n {
        let dst = &mut out[i * IVF_DIM..(i + 1) * IVF_DIM];
        let row4 = &clr4[i * TNF4_DIM..(i + 1) * TNF4_DIM];
        let a5 = if has_5mer { 0.35 * w5[i] } else { 0.0 };
        let w_comp = if has_depth_signal && n_samples > 1 {
            0.70f32
        } else if has_depth_signal {
            0.85f32
        } else {
            1.0f32
        };

        let mut comp_sq = 0.0f32;
        for d in 0..comp_dims {
            let p4 = &proj4[d * TNF4_DIM..(d + 1) * TNF4_DIM];
            let mut acc = dot_slice(row4, p4);
            if a5 > 0.0 {
                let row5 = &clr5[i * TNF5_DIM..(i + 1) * TNF5_DIM];
                let p5 = &proj5[d * TNF5_DIM..(d + 1) * TNF5_DIM];
                acc = (1.0 - a5) * acc + a5 * dot_slice(row5, p5);
            }
            dst[d] = acc;
            comp_sq += acc * acc;
        }
        // Soft-normalized projection avoids amplifying sampling noise when CLR norm is near 0.
        let s = w_comp * (comp_sq + 0.5).sqrt().recip();
        for d in 0..comp_dims {
            dst[d] *= s;
        }

        if has_depth_signal {
            if n_samples == 1 {
                let z = ((total_log_depth[i] - tld_mean) * tld_inv_std).clamp(-4.0, 4.0) * 0.25;
                let base = comp_dims;
                let freqs = [0.25f32, 0.5, 1.0, 1.8];
                let w_cov = 0.55f32 / (freqs.len() as f32).sqrt();
                for (fi, &f) in freqs.iter().enumerate() {
                    let ang = z * f;
                    dst[base + 2 * fi] = ang.cos() * w_cov;
                    dst[base + 2 * fi + 1] = ang.sin() * w_cov;
                }
            } else {
                let h_off = i * n_samples;
                let h_row = &depth_hellinger[h_off..h_off + n_samples];
                let w_hell = 0.85f32;
                if n_samples <= 24 {
                    for s in 0..n_samples {
                        dst[comp_dims + s] = h_row[s] * w_hell;
                    }
                } else {
                    let mut h_sq = 0.0f32;
                    for d in 0..hell_dims {
                        let ph = &proj_h[d * n_samples..(d + 1) * n_samples];
                        let v = dot_slice(h_row, ph);
                        dst[comp_dims + d] = v;
                        h_sq += v * v;
                    }
                    if h_sq > 1e-12 {
                        let s = w_hell * h_sq.sqrt().recip();
                        for d in 0..hell_dims {
                            dst[comp_dims + d] *= s;
                        }
                    }
                }

                for s in 0..n_samples {
                    z_ld_buf[s] =
                        ((log_depth[h_off + s] - ld_mean[s]) * ld_inv_std[s]).clamp(-4.0, 4.0);
                }
                let ld_base = comp_dims + hell_dims;
                let mut ld_sq = 0.0f32;
                for d in 0..ld_dims {
                    let pl = &proj_ld[d * n_samples..(d + 1) * n_samples];
                    let v = dot_slice(&z_ld_buf, pl);
                    dst[ld_base + d] = v;
                    ld_sq += v * v;
                }
                if ld_sq > 1e-12 {
                    let s = 0.55f32 * ld_sq.sqrt().recip();
                    for d in 0..ld_dims {
                        dst[ld_base + d] *= s;
                    }
                }
            }
        }

        let mut tot_sq = 0.0f32;
        for &v in dst.iter() {
            tot_sq += v * v;
        }
        if tot_sq > 1e-12 {
            let inv = tot_sq.sqrt().recip();
            for v in dst.iter_mut() {
                *v *= inv;
            }
        }
    }

    out
}

#[inline]
pub fn dot_slice(a: &[f32], b: &[f32]) -> f32 {
    let n = a.len();
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0usize;
    let lim = n & !3;
    while i < lim {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
        i += 4;
    }
    let mut sum = (s0 + s1) + (s2 + s3);
    while i < n {
        sum += a[i] * b[i];
        i += 1;
    }
    sum
}

#[inline]
pub fn dot64(a: &[f32], b: &[f32]) -> f32 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0usize;
    while i < IVF_DIM {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
        i += 4;
    }
    (s0 + s1) + (s2 + s3)
}

impl FeatureDataset {
    /// Length-stabilized Aitchison multi-kmer (4-mer + adaptive 5-mer) similarity in `(0, 1]`.
    #[inline]
    pub fn comp_similarity(&self, i: usize, j: usize) -> f32 {
        let a4 = &self.clr4[i * TNF4_DIM..(i + 1) * TNF4_DIM];
        let b4 = &self.clr4[j * TNF4_DIM..(j + 1) * TNF4_DIM];
        let d2_4 = (self.norm2_4[i] + self.norm2_4[j] - 2.0 * dot_slice(a4, b4)).max(0.0);
        let msd4 = d2_4 * (1.0 / (TNF4_DIM as f32));
        let var4 = 0.5 * (self.norm2_4[i] + self.norm2_4[j]) * (1.0 / (TNF4_DIM as f32));
        let tau4 = 0.055 + 0.85 * (self.noise4[i] + self.noise4[j]) + 0.45 * var4;
        let sim4 = (-msd4 / tau4).exp();

        if self.has_5mer {
            let w = self.w5[i].min(self.w5[j]);
            if w > 0.0 {
                let a5 = &self.clr5[i * TNF5_DIM..(i + 1) * TNF5_DIM];
                let b5 = &self.clr5[j * TNF5_DIM..(j + 1) * TNF5_DIM];
                let d2_5 =
                    (self.norm2_5[i] + self.norm2_5[j] - 2.0 * dot_slice(a5, b5)).max(0.0);
                let msd5 = d2_5 * (1.0 / (TNF5_DIM as f32));
                let var5 = 0.5 * (self.norm2_5[i] + self.norm2_5[j]) * (1.0 / (TNF5_DIM as f32));
                let tau5 = 0.090 + 0.85 * (self.noise5[i] + self.noise5[j]) + 0.45 * var5;
                let sim5 = (-msd5 / tau5).exp();
                let alpha = 0.45 * w;
                return (1.0 - alpha) * sim4 + alpha * sim5;
            }
        }
        sim4
    }

    /// Length-stabilized Aitchison similarity between contig `i` and a bin centroid.
    #[inline]
    pub fn comp_similarity_centroid(
        &self,
        i: usize,
        c4: &[f32],
        c4_norm2: f32,
        c4_noise: f32,
        c5: Option<&[f32]>,
        c5_norm2: f32,
        c5_noise: f32,
        w5_c: f32,
    ) -> f32 {
        let a4 = &self.clr4[i * TNF4_DIM..(i + 1) * TNF4_DIM];
        let d2_4 = (self.norm2_4[i] + c4_norm2 - 2.0 * dot_slice(a4, c4)).max(0.0);
        let msd4 = d2_4 * (1.0 / (TNF4_DIM as f32));
        let var4 = 0.5 * (self.norm2_4[i] + c4_norm2) * (1.0 / (TNF4_DIM as f32));
        let tau4 = 0.055 + 0.85 * (self.noise4[i] + c4_noise) + 0.45 * var4;
        let sim4 = (-msd4 / tau4).exp();

        if self.has_5mer {
            if let Some(c5_vec) = c5 {
                let w = self.w5[i].min(w5_c);
                if w > 0.0 {
                    let a5 = &self.clr5[i * TNF5_DIM..(i + 1) * TNF5_DIM];
                    let d2_5 = (self.norm2_5[i] + c5_norm2 - 2.0 * dot_slice(a5, c5_vec)).max(0.0);
                    let msd5 = d2_5 * (1.0 / (TNF5_DIM as f32));
                    let var5 = 0.5 * (self.norm2_5[i] + c5_norm2) * (1.0 / (TNF5_DIM as f32));
                    let tau5 = 0.090 + 0.85 * (self.noise5[i] + c5_noise) + 0.45 * var5;
                    let sim5 = (-msd5 / tau5).exp();
                    let alpha = 0.45 * w;
                    return (1.0 - alpha) * sim4 + alpha * sim5;
                }
            }
        }
        sim4
    }

    /// Pairwise coverage affinity in `(0, 1]`.
    #[inline]
    pub fn depth_affinity(&self, i: usize, j: usize) -> f32 {
        if !self.has_depth_signal || self.n_samples == 0 {
            return 1.0;
        }
        let ns = self.n_samples;
        let oi = i * ns;
        let oj = j * ns;

        if ns == 1 {
            let dl = (self.log_depth[oi] - self.log_depth[oj]).abs();
            let log_sim = (-0.5 * (dl / 0.50) * (dl / 0.50)).exp();
            if self.has_var {
                let mi = self.depth_mean[oi].max(0.1);
                let mj = self.depth_mean[oj].max(0.1);
                let vi = self.depth_var[oi].max(0.5 * mi + 1.0);
                let vj = self.depth_var[oj].max(0.5 * mj + 1.0);
                let dm2 = (mi - mj) * (mi - mj);
                let kl_ij = 0.5 * ((vi + dm2) / vj - 1.0 + (vj / vi).ln());
                let kl_ji = 0.5 * ((vj + dm2) / vi - 1.0 + (vi / vj).ln());
                let sym_kl = (0.5 * (kl_ij + kl_ji)).clamp(0.0, 4.0);
                let kl_sim = (-0.45 * sym_kl).exp();
                return 0.65 * log_sim + 0.35 * kl_sim;
            }
            return log_sim;
        }

        let mut h_dot = 0.0f32;
        let mut sq_sum = 0.0f32;
        let mut n_active = 0usize;
        for s in 0..ns {
            let di = self.depth_mean[oi + s];
            let dj = self.depth_mean[oj + s];
            h_dot += self.depth_hellinger[oi + s] * self.depth_hellinger[oj + s];
            if di > 0.05 || dj > 0.05 {
                let d = self.log_depth[oi + s] - self.log_depth[oj + s];
                sq_sum += d * d;
                n_active += 1;
            }
        }
        let h_cos = h_dot.clamp(0.0, 1.0);
        let active_msd = sq_sum / (n_active.max(1) as f32);
        let level_sim = (-0.5 * active_msd / (0.42 * 0.42)).exp();
        let tot_dl = self.total_log_depth[i] - self.total_log_depth[j];
        let tot_sim = (-0.5 * (tot_dl / 0.75) * (tot_dl / 0.75)).exp();
        let h_pow = h_cos * h_cos * h_cos;
        h_pow * (0.70 * level_sim + 0.30 * tot_sim)
    }

    /// Coverage affinity between contig `i` and a bin's depth centroid.
    #[inline]
    pub fn depth_affinity_centroid(
        &self,
        i: usize,
        c_depth_mean: &[f32],
        c_log_depth: &[f32],
        c_hellinger: &[f32],
        c_tot_log_depth: f32,
    ) -> f32 {
        if !self.has_depth_signal || self.n_samples == 0 {
            return 1.0;
        }
        let ns = self.n_samples;
        let oi = i * ns;
        if ns == 1 {
            let dl = (self.log_depth[oi] - c_log_depth[0]).abs();
            return (-0.5 * (dl / 0.50) * (dl / 0.50)).exp();
        }
        let tot_dl = self.total_log_depth[i] - c_tot_log_depth;
        if tot_dl.abs() > 2.5 {
            return 0.0;
        }
        let mut h_dot = 0.0f32;
        let mut sq_sum = 0.0f32;
        let mut n_active = 0usize;
        for s in 0..ns {
            let di = self.depth_mean[oi + s];
            let dc = c_depth_mean[s];
            h_dot += self.depth_hellinger[oi + s] * c_hellinger[s];
            if di > 0.05 || dc > 0.05 {
                let d = self.log_depth[oi + s] - c_log_depth[s];
                sq_sum += d * d;
                n_active += 1;
            }
        }
        let h_cos = h_dot.clamp(0.0, 1.0);
        let active_msd = sq_sum / (n_active.max(1) as f32);
        let level_sim = (-0.5 * active_msd / (0.42 * 0.42)).exp();
        let tot_sim = (-0.5 * (tot_dl / 0.75) * (tot_dl / 0.75)).exp();
        (h_cos * h_cos * h_cos) * (0.70 * level_sim + 0.30 * tot_sim)
    }
}
