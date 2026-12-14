//! Channel 4: Multi-sample copy-number-invariant co-abundance (with `MGE >= 0.8 * host`
//! presence-conditioned copy-number floor) and CLR-TNF + 5-mer Markov host amelioration.

use std::collections::{HashMap, HashSet};

use crate::fasta::Contig;
use crate::inputs::DepthMatrix;

pub const N_CANON_4MER: usize = 136;
pub const N_MARKOV_5MER: usize = 1024;

/// Lookup table mapping each 4-mer `0..256` to its canonical index `0..136`.
pub struct TnfTables {
    pub canon4: [u8; 256],
}

impl TnfTables {
    pub fn new() -> Self {
        let mut canon4 = [0u8; 256];
        let mut map = [u8::MAX; 256];
        let mut next_idx = 0u8;
        for k in 0..256usize {
            let rc = revcomp_4mer(k);
            let c = k.min(rc);
            if map[c] == u8::MAX {
                map[c] = next_idx;
                next_idx += 1;
            }
            canon4[k] = map[c];
        }
        debug_assert_eq!(next_idx as usize, N_CANON_4MER);
        Self { canon4 }
    }
}

#[inline]
fn revcomp_4mer(k: usize) -> usize {
    let b0 = 3 - ((k >> 6) & 3);
    let b1 = 3 - ((k >> 4) & 3);
    let b2 = 3 - ((k >> 2) & 3);
    let b3 = 3 - (k & 3);
    (b3 << 6) | (b2 << 4) | (b1 << 2) | b0
}

#[inline]
fn revcomp_5mer(k: usize) -> usize {
    let b0 = 3 - ((k >> 8) & 3);
    let b1 = 3 - ((k >> 6) & 3);
    let b2 = 3 - ((k >> 4) & 3);
    let b3 = 3 - ((k >> 2) & 3);
    let b4 = 3 - (k & 3);
    (b4 << 8) | (b3 << 6) | (b2 << 4) | (b1 << 2) | b0
}

/// Compositional and coverage profile of one host MAG (computed from non-MGE contigs).
#[derive(Clone, Debug)]
pub struct HostMagProfile {
    pub mag_idx: usize,
    pub mag_name: String,
    pub n_contigs: usize,
    pub total_bp: usize,
    pub tnf_unit: [f32; N_CANON_4MER],
    pub markov5_logp: [f32; N_MARKOV_5MER],
    /// Length-weighted mean depth per sample (empty if no depth table was provided).
    pub depths: Vec<f32>,
    pub mean_total_depth: f32,
}

/// Compositional and coverage signature of one candidate MGE contig.
#[derive(Clone, Debug)]
pub struct MgeProfile {
    pub mge_idx: usize,
    pub tnf_unit: [f32; N_CANON_4MER],
    pub markov5_freq: [f32; N_MARKOV_5MER],
    pub depths: Vec<f32>,
    pub mean_total_depth: f32,
}

/// Pairwise co-abundance and compositional amelioration metrics for `(mge, host_mag)`.
#[derive(Clone, Copy, Debug)]
pub struct CoabundTnfMetrics {
    pub tnf_cos: f64,
    pub tnf_z: f64,
    pub tnf_margin: f64,
    pub markov5_ll: f64,
    pub markov5_z: f64,
    pub markov5_margin: f64,
    pub coabund_r: f64,
    pub coabund_cos: f64,
    pub n_mge_present: usize,
    pub n_host_present: usize,
    pub n_both_present: usize,
    pub median_copy_ratio: f64,
    pub frac_ge_08: f64,
    pub mge_mass_in_host: f64,
    pub coabund_r_margin: f64,
}

impl Default for CoabundTnfMetrics {
    fn default() -> Self {
        Self {
            tnf_cos: 0.0,
            tnf_z: 0.0,
            tnf_margin: 0.0,
            markov5_ll: -1.386,
            markov5_z: 0.0,
            markov5_margin: 0.0,
            coabund_r: f64::NAN,
            coabund_cos: f64::NAN,
            n_mge_present: 0,
            n_host_present: 0,
            n_both_present: 0,
            median_copy_ratio: f64::NAN,
            frac_ge_08: 0.0,
            mge_mass_in_host: 0.0,
            coabund_r_margin: 0.0,
        }
    }
}

/// Accumulates canonical 4-mer and both-strand 5-mer counts from a 2-bit contig sequence.
pub fn accumulate_kmers(
    seq: &[u8],
    tables: &TnfTables,
    c4: &mut [u64; N_CANON_4MER],
    c5: &mut [u64; N_MARKOV_5MER],
) {
    let mut k4 = 0usize;
    let mut k5 = 0usize;
    let mut valid = 0usize;
    for &b in seq {
        if b >= 4 {
            valid = 0;
            k4 = 0;
            k5 = 0;
            continue;
        }
        k4 = ((k4 << 2) | (b as usize)) & 0xFF;
        k5 = ((k5 << 2) | (b as usize)) & 0x3FF;
        valid += 1;
        if valid >= 4 {
            c4[tables.canon4[k4] as usize] += 1;
        }
        if valid >= 5 {
            c5[k5] += 1;
            c5[revcomp_5mer(k5)] += 1;
        }
    }
}

/// Converts raw canonical 4-mer counts to an L2-normalized CLR-TNF vector.
pub fn counts_to_clr_unit(c4: &[u64; N_CANON_4MER]) -> [f32; N_CANON_4MER] {
    let mut logs = [0.0f64; N_CANON_4MER];
    let mut sum = 0.0f64;
    for i in 0..N_CANON_4MER {
        let v = (c4[i] as f64 + 1.0).ln();
        logs[i] = v;
        sum += v;
    }
    let mean = sum / (N_CANON_4MER as f64);
    let mut norm2 = 0.0f64;
    for i in 0..N_CANON_4MER {
        logs[i] -= mean;
        norm2 += logs[i] * logs[i];
    }
    let inv = if norm2 > 1e-12 {
        1.0 / norm2.sqrt()
    } else {
        0.0
    };
    let mut out = [0.0f32; N_CANON_4MER];
    for i in 0..N_CANON_4MER {
        out[i] = (logs[i] * inv) as f32;
    }
    out
}

/// Converts raw both-strand 5-mer counts into homogeneous 4th-order Markov log-transition probabilities.
pub fn counts_to_markov5_logp(c5: &[u64; N_MARKOV_5MER]) -> [f32; N_MARKOV_5MER] {
    let mut logp = [0.0f32; N_MARKOV_5MER];
    for prefix in 0..256usize {
        let base = prefix * 4;
        let row_sum = (c5[base] + c5[base + 1] + c5[base + 2] + c5[base + 3]) as f64 + 4.0;
        for b in 0..4usize {
            let p = (c5[base + b] as f64 + 1.0) / row_sum;
            logp[base + b] = p.ln() as f32;
        }
    }
    logp
}

/// Converts raw both-strand 5-mer counts into normalized frequencies summing to `1.0`.
pub fn counts_to_markov5_freq(c5: &[u64; N_MARKOV_5MER]) -> [f32; N_MARKOV_5MER] {
    let total: u64 = c5.iter().sum();
    let inv = if total > 0 { 1.0 / (total as f64) } else { 0.0 };
    let mut out = [0.0f32; N_MARKOV_5MER];
    for i in 0..N_MARKOV_5MER {
        out[i] = (c5[i] as f64 * inv) as f32;
    }
    out
}

/// Builds compositional (CLR-TNF + 5-mer Markov) and length-weighted depth profiles
/// for every host MAG, excluding candidate MGE contigs so MGEs never bias their host's baseline.
pub fn build_host_profiles(
    mag_names: &[String],
    host_contigs: &[&Contig],
    contig_to_mag: &HashMap<String, usize>,
    mge_ids: &HashSet<String>,
    depths: Option<&DepthMatrix>,
    tables: &TnfTables,
) -> Vec<HostMagProfile> {
    let n_mags = mag_names.len();
    let n_samples = depths.map_or(0, |d| d.n_samples());

    let mut c4_non_mge = vec![[0u64; N_CANON_4MER]; n_mags];
    let mut c5_non_mge = vec![[0u64; N_MARKOV_5MER]; n_mags];
    let mut c4_all = vec![[0u64; N_CANON_4MER]; n_mags];
    let mut c5_all = vec![[0u64; N_MARKOV_5MER]; n_mags];

    let mut bp_non_mge = vec![0usize; n_mags];
    let mut bp_all = vec![0usize; n_mags];
    let mut n_contigs_all = vec![0usize; n_mags];

    let mut depth_sum_non_mge = vec![vec![0.0f64; n_samples]; n_mags];
    let mut depth_bp_non_mge = vec![0.0f64; n_mags];
    let mut depth_sum_all = vec![vec![0.0f64; n_samples]; n_mags];
    let mut depth_bp_all = vec![0.0f64; n_mags];

    for c in host_contigs {
        let Some(&m) = contig_to_mag.get(&c.id) else {
            continue;
        };
        let is_mge = mge_ids.contains(&c.id);
        let len = c.len();
        n_contigs_all[m] += 1;
        bp_all[m] += len;
        accumulate_kmers(&c.seq, tables, &mut c4_all[m], &mut c5_all[m]);
        if !is_mge {
            bp_non_mge[m] += len;
            accumulate_kmers(&c.seq, tables, &mut c4_non_mge[m], &mut c5_non_mge[m]);
        }

        if let Some(dm) = depths {
            if let Some(dv) = dm.depths.get(&c.id) {
                let w = len as f64;
                depth_bp_all[m] += w;
                for s in 0..n_samples {
                    depth_sum_all[m][s] += (dv[s] as f64) * w;
                }
                if !is_mge {
                    depth_bp_non_mge[m] += w;
                    for s in 0..n_samples {
                        depth_sum_non_mge[m][s] += (dv[s] as f64) * w;
                    }
                }
            }
        }
    }

    let mut profiles = Vec::with_capacity(n_mags);
    for m in 0..n_mags {
        let use_non_mge = bp_non_mge[m] >= 500;
        let tnf_unit = if use_non_mge {
            counts_to_clr_unit(&c4_non_mge[m])
        } else {
            counts_to_clr_unit(&c4_all[m])
        };
        let markov5_logp = if use_non_mge {
            counts_to_markov5_logp(&c5_non_mge[m])
        } else {
            counts_to_markov5_logp(&c5_all[m])
        };

        let mut mag_depths = Vec::new();
        let mut mean_tot = 0.0f32;
        if n_samples > 0 {
            let (dsum, dbp) = if depth_bp_non_mge[m] > 0.0 {
                (&depth_sum_non_mge[m], depth_bp_non_mge[m])
            } else {
                (&depth_sum_all[m], depth_bp_all[m])
            };
            mag_depths = vec![0.0f32; n_samples];
            if dbp > 0.0 {
                let mut tot = 0.0f64;
                for s in 0..n_samples {
                    let v = dsum[s] / dbp;
                    mag_depths[s] = v as f32;
                    tot += v;
                }
                mean_tot = (tot / n_samples as f64) as f32;
            }
        }

        profiles.push(HostMagProfile {
            mag_idx: m,
            mag_name: mag_names[m].clone(),
            n_contigs: n_contigs_all[m],
            total_bp: bp_all[m],
            tnf_unit,
            markov5_logp,
            depths: mag_depths,
            mean_total_depth: mean_tot,
        });
    }

    profiles
}

/// Builds compositional and depth profiles for all candidate MGE contigs.
pub fn build_mge_profiles(
    mges: &[&Contig],
    depths: Option<&DepthMatrix>,
    tables: &TnfTables,
    threads: usize,
) -> Vec<MgeProfile> {
    let n_samples = depths.map_or(0, |d| d.n_samples());
    let n_threads = threads.max(1);
    let chunk_size = (mges.len() + n_threads - 1) / n_threads.max(1);
    let mut parts: Vec<Vec<MgeProfile>> = vec![Vec::new(); n_threads];

    if mges.is_empty() {
        return Vec::new();
    }

    std::thread::scope(|s| {
        for (ci, (chunk, slot)) in mges
            .chunks(chunk_size.max(1))
            .zip(parts.iter_mut())
            .enumerate()
        {
            let base = ci * chunk_size.max(1);
            s.spawn(move || {
                let mut out = Vec::with_capacity(chunk.len());
                for (li, c) in chunk.iter().enumerate() {
                    let mut c4 = [0u64; N_CANON_4MER];
                    let mut c5 = [0u64; N_MARKOV_5MER];
                    accumulate_kmers(&c.seq, tables, &mut c4, &mut c5);
                    let tnf_unit = counts_to_clr_unit(&c4);
                    let markov5_freq = counts_to_markov5_freq(&c5);

                    let mut dv = Vec::new();
                    let mut mean_tot = 0.0f32;
                    if let Some(dm) = depths {
                        if let Some(v) = dm.depths.get(&c.id) {
                            dv = v.clone();
                            let sum: f32 = dv.iter().sum();
                            mean_tot = sum / (n_samples.max(1) as f32);
                        } else {
                            dv = vec![0.0f32; n_samples];
                        }
                    }

                    out.push(MgeProfile {
                        mge_idx: base + li,
                        tnf_unit,
                        markov5_freq,
                        depths: dv,
                        mean_total_depth: mean_tot,
                    });
                }
                *slot = out;
            });
        }
    });

    let mut all = Vec::with_capacity(mges.len());
    for p in parts {
        all.extend(p);
    }
    all
}

/// Computes co-abundance and compositional metrics for one MGE against all host MAGs.
pub fn score_mge_against_hosts(
    mge: &MgeProfile,
    hosts: &[HostMagProfile],
) -> Vec<CoabundTnfMetrics> {
    let n_hosts = hosts.len();
    if n_hosts == 0 {
        return Vec::new();
    }

    let mut tnf_vals = vec![0.0f64; n_hosts];
    let mut mk5_vals = vec![0.0f64; n_hosts];
    for (i, h) in hosts.iter().enumerate() {
        tnf_vals[i] = dot_f32(&mge.tnf_unit, &h.tnf_unit);
        mk5_vals[i] = dot_f32(&mge.markov5_freq, &h.markov5_logp);
    }

    let (tnf_mean, tnf_std) = mean_std(&tnf_vals);
    let (mk5_mean, mk5_std) = mean_std(&mk5_vals);

    let (tnf_best1, tnf_best2) = top2(&tnf_vals);
    let (mk5_best1, mk5_best2) = top2(&mk5_vals);

    let n_samples = mge.depths.len();
    let mut results = Vec::with_capacity(n_hosts);
    let mut valid_coabund_rs: Vec<(usize, f64)> = Vec::new();

    for (i, h) in hosts.iter().enumerate() {
        let tnf_cos = tnf_vals[i];
        let mk5_ll = mk5_vals[i];
        let tnf_z = if tnf_std > 1e-9 {
            (tnf_cos - tnf_mean) / tnf_std
        } else {
            0.0
        };
        let mk5_z = if mk5_std > 1e-9 {
            (mk5_ll - mk5_mean) / mk5_std
        } else {
            0.0
        };
        let tnf_margin = if i == tnf_best1.0 {
            tnf_cos - tnf_best2.1
        } else {
            tnf_cos - tnf_best1.1
        };
        let mk5_margin = if i == mk5_best1.0 {
            mk5_ll - mk5_best2.1
        } else {
            mk5_ll - mk5_best1.1
        };

        let mut m = CoabundTnfMetrics {
            tnf_cos,
            tnf_z,
            tnf_margin,
            markov5_ll: mk5_ll,
            markov5_z: mk5_z,
            markov5_margin: mk5_margin,
            ..Default::default()
        };

        if n_samples >= 1 && h.depths.len() == n_samples {
            compute_coabundance(&mge.depths, &h.depths, &mut m);
            if n_samples >= 2
                && m.coabund_r.is_finite()
                && m.n_both_present >= 2
                && m.median_copy_ratio.is_finite()
                && m.median_copy_ratio >= 0.75
            {
                valid_coabund_rs.push((i, m.coabund_r));
            }
        }

        results.push(m);
    }

    // Compute co-abundance Pearson r margin relative to the second-best copy-number-valid host MAG.
    if valid_coabund_rs.len() >= 2 {
        valid_coabund_rs.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let top1 = valid_coabund_rs[0];
        let top2_val = valid_coabund_rs[1].1;
        for &(idx, rval) in &valid_coabund_rs {
            results[idx].coabund_r_margin = if idx == top1.0 {
                rval - top2_val
            } else {
                rval - top1.1
            };
        }
    } else if valid_coabund_rs.len() == 1 {
        let (idx, rval) = valid_coabund_rs[0];
        results[idx].coabund_r_margin = rval.max(0.0);
    }

    results
}

fn compute_coabundance(mge_d: &[f32], host_d: &[f32], out: &mut CoabundTnfMetrics) {
    let s = mge_d.len();
    if s == 0 {
        return;
    }

    let mut mge_max = 0.0f32;
    let mut host_max = 0.0f32;
    let mut mge_sum = 0.0f64;
    for i in 0..s {
        if mge_d[i] > mge_max {
            mge_max = mge_d[i];
        }
        if host_d[i] > host_max {
            host_max = host_d[i];
        }
        mge_sum += mge_d[i] as f64;
    }

    if mge_max < 0.05 || host_max < 0.05 {
        return;
    }

    let mge_thr = (0.1 * mge_max).min(0.5).max(0.05);
    let host_thr = (0.1 * host_max).min(0.5).max(0.05);

    let mut n_mge = 0usize;
    let mut n_host = 0usize;
    let mut n_both = 0usize;
    let mut n_ge_08 = 0usize;
    let mut mge_mass_host = 0.0f64;
    let mut ratios: Vec<f64> = Vec::with_capacity(s);

    for i in 0..s {
        let mp = mge_d[i] >= mge_thr;
        let hp = host_d[i] >= host_thr;
        if mp {
            n_mge += 1;
        }
        if hp {
            n_host += 1;
            mge_mass_host += mge_d[i] as f64;
        }
        if mp && hp {
            n_both += 1;
            let r = (mge_d[i] as f64) / (host_d[i] as f64);
            ratios.push(r);
            if mge_d[i] as f64 >= 0.8 * (host_d[i] as f64) {
                n_ge_08 += 1;
            }
        }
    }

    out.n_mge_present = n_mge;
    out.n_host_present = n_host;
    out.n_both_present = n_both;
    out.mge_mass_in_host = if mge_sum > 1e-12 {
        mge_mass_host / mge_sum
    } else {
        0.0
    };

    if !ratios.is_empty() {
        ratios.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let mid = ratios.len() / 2;
        out.median_copy_ratio = if ratios.len() % 2 == 1 {
            ratios[mid]
        } else {
            0.5 * (ratios[mid - 1] + ratios[mid])
        };
        out.frac_ge_08 = (n_ge_08 as f64) / (n_both as f64);
    }

    if s < 2 {
        out.coabund_r = f64::NAN;
        out.coabund_cos = f64::NAN;
        return;
    }

    // Copy-number-invariant Pearson correlation and cosine similarity across all samples.
    let sf = s as f64;
    let mut sum_x = 0.0f64;
    let mut sum_y = 0.0f64;
    let mut dot = 0.0f64;
    let mut nx2 = 0.0f64;
    let mut ny2 = 0.0f64;
    for i in 0..s {
        let x = mge_d[i] as f64;
        let y = host_d[i] as f64;
        sum_x += x;
        sum_y += y;
        dot += x * y;
        nx2 += x * x;
        ny2 += y * y;
    }
    let cos = if nx2 > 1e-12 && ny2 > 1e-12 {
        dot / (nx2.sqrt() * ny2.sqrt())
    } else {
        0.0
    };
    let mean_x = sum_x / sf;
    let mean_y = sum_y / sf;
    let mut cov = 0.0f64;
    let mut vx = 0.0f64;
    let mut vy = 0.0f64;
    for i in 0..s {
        let dx = mge_d[i] as f64 - mean_x;
        let dy = host_d[i] as f64 - mean_y;
        cov += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let r = if vx > 1e-12 && vy > 1e-12 {
        (cov / (vx.sqrt() * vy.sqrt())).clamp(-1.0, 1.0)
    } else {
        0.0
    };

    out.coabund_r = r;
    out.coabund_cos = cos.clamp(0.0, 1.0);
}

#[inline]
fn dot_f32(a: &[f32], b: &[f32]) -> f64 {
    let mut acc = 0.0f64;
    for (&x, &y) in a.iter().zip(b.iter()) {
        acc += (x as f64) * (y as f64);
    }
    acc
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / n;
    (mean, var.sqrt())
}

fn top2(vals: &[f64]) -> ((usize, f64), (usize, f64)) {
    let mut best1 = (0usize, f64::NEG_INFINITY);
    let mut best2 = (0usize, f64::NEG_INFINITY);
    for (i, &v) in vals.iter().enumerate() {
        if v > best1.1 {
            best2 = best1;
            best1 = (i, v);
        } else if v > best2.1 {
            best2 = (i, v);
        }
    }
    if best2.1 == f64::NEG_INFINITY {
        best2 = best1;
    }
    (best1, best2)
}
