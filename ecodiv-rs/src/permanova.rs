//! Exact Anderson (2001) `adonis2` PERMANOVA with parallel stratified permutations
//! and Anderson (2006) `betadisper` multivariate homogeneity of group dispersions.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::Path;
use std::thread;

use crate::io::{json_escape, json_f64, open_writer, DistanceMatrix};
use crate::math::{f_sf, symmetric_eigen, Rng};
use crate::pcoa::double_center_neg_half_d2;

/// Center estimator for `betadisper` (spatial median matches `vegan::betadisper(type="median")`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BetadisperCenter {
    SpatialMedian,
    Centroid,
}

impl BetadisperCenter {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "median" | "spatial-median" | "spatial_median" => Some(Self::SpatialMedian),
            "centroid" | "mean" => Some(Self::Centroid),
            _ => None,
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::SpatialMedian => "spatial_median",
            Self::Centroid => "centroid",
        }
    }
}

/// Per-group dispersion summary from `betadisper`.
#[derive(Clone, Debug)]
pub struct GroupDispersion {
    pub group: String,
    pub n: usize,
    pub mean_distance: f64,
    pub median_distance: f64,
    pub sd_distance: f64,
}

/// Complete PERMANOVA + `betadisper` result.
#[derive(Clone, Debug)]
pub struct PermanovaResult {
    pub n_samples: usize,
    pub n_groups: usize,
    pub n_strata: usize,
    pub n_perms: usize,
    pub seed: u64,
    pub df_between: usize,
    pub df_within: usize,
    pub df_total: usize,
    pub ss_between: f64,
    pub ss_within: f64,
    pub ss_total: f64,
    pub ms_between: f64,
    pub ms_within: f64,
    pub r_squared: f64,
    pub pseudo_f: f64,
    pub n_perm_ge_obs: usize,
    pub p_value: f64,
    // betadisper
    pub betadisper_center: BetadisperCenter,
    pub betadisper_f: f64,
    pub betadisper_p_anova: f64,
    pub betadisper_p_perm: f64,
    pub betadisper_groups: Vec<GroupDispersion>,
    pub sample_dispersions: Vec<(String, String, f64)>,
    pub diagnostic: String,
}

/// Compute `SS_within` from precomputed `d2` (`n x n`) and contiguous group buckets `idx[offsets[g]..offsets[g+1]]`.
#[inline]
fn ss_within_from_buckets(d2: &[f64], n: usize, idx: &[usize], offsets: &[usize]) -> f64 {
    let mut ss_w = 0.0_f64;
    let n_groups = offsets.len() - 1;
    for g in 0..n_groups {
        let start = offsets[g];
        let end = offsets[g + 1];
        let ng = end - start;
        if ng <= 1 {
            continue;
        }
        let slice = &idx[start..end];
        let mut sum = 0.0_f64;
        for a in 0..ng {
            let row = slice[a] * n;
            for b in (a + 1)..ng {
                sum += d2[row + slice[b]];
            }
        }
        ss_w += sum / (ng as f64);
    }
    ss_w
}

/// Compute one-way ANOVA F-statistic on a scalar vector `z` partitioned by `group_ids` (`0..n_groups`).
#[inline]
fn anova_f_scalar(z: &[f64], group_ids: &[usize], group_counts: &[usize], n_groups: usize) -> f64 {
    let n = z.len();
    if n_groups < 2 || n <= n_groups {
        return 0.0;
    }
    let nf = n as f64;
    let grand_mean = z.iter().sum::<f64>() / nf;
    let mut g_sums = vec![0.0_f64; n_groups];
    for i in 0..n {
        g_sums[group_ids[i]] += z[i];
    }
    let mut ss_between = 0.0_f64;
    let mut ss_within = 0.0_f64;
    let mut g_means = vec![0.0_f64; n_groups];
    for g in 0..n_groups {
        let ng = group_counts[g] as f64;
        if ng > 0.0 {
            let m = g_sums[g] / ng;
            g_means[g] = m;
            let diff = m - grand_mean;
            ss_between += ng * diff * diff;
        }
    }
    for i in 0..n {
        let diff = z[i] - g_means[group_ids[i]];
        ss_within += diff * diff;
    }
    let z_scale_sq: f64 = z.iter().map(|&v| v * v).sum();
    let ss_total = ss_between + ss_within;
    if ss_total == 0.0 || ss_total <= 1e-24 * z_scale_sq || ss_between <= 1e-12 * ss_total {
        return 0.0;
    }
    if ss_within <= 1e-12 * ss_total {
        return f64::INFINITY;
    }
    let df1 = (n_groups - 1) as f64;
    let df2 = (n - n_groups) as f64;
    (ss_between / df1) / (ss_within / df2)
}

/// Compute L1 geometric (spatial) median of a set of points `pts[k]` (each length `dim`) via
/// Vardi & Zhang (2000) modified Weiszfeld iteration.
fn spatial_median(pts: &[&[f64]], dim: usize) -> Vec<f64> {
    let m = pts.len();
    if dim == 0 || m == 0 {
        return Vec::new();
    }
    // Initialize with arithmetic centroid.
    let mut y = vec![0.0_f64; dim];
    for p in pts {
        for d in 0..dim {
            y[d] += p[d];
        }
    }
    let inv_m = 1.0 / (m as f64);
    for v in &mut y {
        *v *= inv_m;
    }
    if m <= 2 {
        return y;
    }

    let mut rad_sq = 0.0_f64;
    for p in pts {
        for d in 0..dim {
            let diff = p[d] - y[d];
            rad_sq += diff * diff;
        }
    }
    let scale = (rad_sq / (m as f64)).sqrt();
    if scale == 0.0 {
        return y;
    }

    let mut y_next = vec![0.0_f64; dim];
    let mut r_vec = vec![0.0_f64; dim];
    let eps = 1e-12_f64 * scale;

    for _ in 0..200 {
        y_next.fill(0.0);
        r_vec.fill(0.0);
        let mut weight_sum = 0.0_f64;
        let mut n_zero = 0usize;

        for p in pts {
            let mut sq = 0.0_f64;
            for d in 0..dim {
                let diff = p[d] - y[d];
                sq += diff * diff;
            }
            let dist = sq.sqrt();
            if dist < eps {
                n_zero += 1;
            } else {
                let w = 1.0 / dist;
                weight_sum += w;
                for d in 0..dim {
                    y_next[d] += p[d] * w;
                    r_vec[d] += (p[d] - y[d]) * w;
                }
            }
        }

        if weight_sum <= 0.0 {
            break;
        }
        let inv_w = 1.0 / weight_sum;
        for d in 0..dim {
            y_next[d] *= inv_w;
        }

        if n_zero > 0 {
            let r_norm = r_vec.iter().map(|&v| v * v).sum::<f64>().sqrt();
            if r_norm <= n_zero as f64 {
                // `y` is an exact spatial median at a data point.
                break;
            }
            let gamma = ((n_zero as f64) / r_norm).min(1.0);
            for d in 0..dim {
                y_next[d] = (1.0 - gamma) * y_next[d] + gamma * y[d];
            }
        }

        let mut step_sq = 0.0_f64;
        for d in 0..dim {
            let diff = y_next[d] - y[d];
            step_sq += diff * diff;
            y[d] = y_next[d];
        }
        if step_sq.sqrt() <= 1e-10 * scale {
            break;
        }
    }
    y
}

fn centroid(pts: &[&[f64]], dim: usize) -> Vec<f64> {
    let mut y = vec![0.0_f64; dim];
    if pts.is_empty() || dim == 0 {
        return y;
    }
    for p in pts {
        for d in 0..dim {
            y[d] += p[d];
        }
    }
    let inv = 1.0 / (pts.len() as f64);
    for v in &mut y {
        *v *= inv;
    }
    y
}

/// Run exact Anderson (2001) PERMANOVA and Anderson (2006) `betadisper`.
pub fn run_permanova(
    dist: &DistanceMatrix,
    group_labels: &[String],
    strata_labels: Option<&[String]>,
    n_perms: usize,
    seed: u64,
    betadisper_center: BetadisperCenter,
    threads: usize,
) -> io::Result<PermanovaResult> {
    let n = dist.n();
    if group_labels.len() != n {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "group label count does not match distance matrix sample count",
        ));
    }
    if let Some(st) = strata_labels {
        if st.len() != n {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "strata label count does not match distance matrix sample count",
            ));
        }
    }

    // Encode groups deterministically in sorted lexical order.
    let mut group_map: BTreeMap<String, usize> = BTreeMap::new();
    for g in group_labels {
        group_map.entry(g.clone()).or_insert(0);
    }
    let group_names: Vec<String> = group_map.keys().cloned().collect();
    for (idx, name) in group_names.iter().enumerate() {
        group_map.insert(name.clone(), idx);
    }
    let n_groups = group_names.len();
    if n_groups < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "PERMANOVA requires at least 2 distinct groups",
        ));
    }
    if n <= n_groups {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "PERMANOVA requires more samples than groups (df_within >= 1)",
        ));
    }

    let group_ids: Vec<usize> = group_labels.iter().map(|g| group_map[g]).collect();
    let mut group_counts = vec![0usize; n_groups];
    for &g in &group_ids {
        group_counts[g] += 1;
    }

    // Group bucket offsets for contiguous index slicing.
    let mut offsets = vec![0usize; n_groups + 1];
    for g in 0..n_groups {
        offsets[g + 1] = offsets[g] + group_counts[g];
    }

    // Build observed sample buckets.
    let mut obs_idx = vec![0usize; n];
    let mut cursor = offsets[..n_groups].to_vec();
    for (s, &g) in group_ids.iter().enumerate() {
        obs_idx[cursor[g]] = s;
        cursor[g] += 1;
    }

    // Encode optional strata blocks.
    let strata_blocks: Vec<Vec<usize>> = if let Some(st) = strata_labels {
        let mut smap: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        for (i, s) in st.iter().enumerate() {
            smap.entry(s.clone()).or_default().push(i);
        }
        smap.into_values().collect()
    } else {
        vec![(0..n).collect()]
    };
    let n_strata = strata_blocks.len();
    let has_strata = strata_labels.is_some() && n_strata > 1;

    // Validate finite non-negative distances and precompute squared distance matrix `d2` (flat n x n).
    let mut d2 = vec![0.0_f64; n * n];
    let mut sum_upper_d2 = 0.0_f64;
    for i in 0..n {
        if !dist.get(i, i).is_finite() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("non-finite diagonal distance at sample '{}'", dist.samples[i]),
            ));
        }
        for j in (i + 1)..n {
            let v = dist.get(i, j);
            if !v.is_finite() || v < 0.0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "non-finite or negative distance ({v}) between '{}' and '{}'",
                        dist.samples[i], dist.samples[j]
                    ),
                ));
            }
            let sq = v * v;
            d2[i * n + j] = sq;
            d2[j * n + i] = sq;
            sum_upper_d2 += sq;
        }
    }

    let ss_total = sum_upper_d2 / (n as f64);
    let ss_within = ss_within_from_buckets(&d2, n, &obs_idx, &offsets);
    let ss_between = (ss_total - ss_within).max(0.0);
    let df_between = n_groups - 1;
    let df_within = n - n_groups;
    let df_total = n - 1;
    let ms_between = ss_between / (df_between as f64);
    let ms_within = ss_within / (df_within as f64);
    let r_squared = if ss_total > 0.0 {
        (ss_between / ss_total).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let pseudo_f = if ss_within > 1e-12 * ss_total {
        ms_between / ms_within
    } else if ss_between > 1e-12 * ss_total {
        f64::INFINITY
    } else {
        0.0
    };

    // Parallel deterministic PERMANOVA permutations with scale-relative tolerance.
    let ss_w_tol = ss_within + 1e-12 * ss_total;
    let n_threads = threads.max(1).min(n_perms.max(1));

    let run_perm_range = |start_p: usize, end_p: usize| -> usize {
        let mut ge_count = 0usize;
        if !has_strata {
            let mut perm_idx: Vec<usize> = (0..n).collect();
            for p in start_p..end_p {
                for i in 0..n {
                    perm_idx[i] = i;
                }
                let mut rng = Rng::derive(seed, p as u64);
                rng.shuffle(&mut perm_idx);
                let ssw = ss_within_from_buckets(&d2, n, &perm_idx, &offsets);
                if ssw <= ss_w_tol {
                    ge_count += 1;
                }
            }
        } else {
            let mut perm_labels = vec![0usize; n];
            let mut perm_idx = vec![0usize; n];
            let mut cur = vec![0usize; n_groups];
            let mut blk_labels = Vec::new();
            for p in start_p..end_p {
                let mut rng = Rng::derive(seed, p as u64);
                for blk in &strata_blocks {
                    blk_labels.clear();
                    for &i in blk {
                        blk_labels.push(group_ids[i]);
                    }
                    rng.shuffle(&mut blk_labels);
                    for (k, &i) in blk.iter().enumerate() {
                        perm_labels[i] = blk_labels[k];
                    }
                }
                cur.copy_from_slice(&offsets[..n_groups]);
                for (s, &g) in perm_labels.iter().enumerate() {
                    perm_idx[cur[g]] = s;
                    cur[g] += 1;
                }
                let ssw = ss_within_from_buckets(&d2, n, &perm_idx, &offsets);
                if ssw <= ss_w_tol {
                    ge_count += 1;
                }
            }
        }
        ge_count
    };

    let n_perm_ge_obs: usize = if n_perms == 0 {
        0
    } else if n_threads <= 1 || n_perms < 64 {
        run_perm_range(0, n_perms)
    } else {
        let chunk = (n_perms + n_threads - 1) / n_threads;
        thread::scope(|scope| {
            let mut handles = Vec::new();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n_perms {
                    break;
                }
                let end = (start + chunk).min(n_perms);
                let runner = &run_perm_range;
                handles.push(scope.spawn(move || runner(start, end)));
            }
            handles
                .into_iter()
                .map(|h| h.join().expect("permanova worker panicked"))
                .sum()
        })
    };

    let p_value = ((1 + n_perm_ge_obs) as f64) / ((1 + n_perms) as f64);

    // Stage 2: Anderson (2006) `betadisper` multivariate homogeneity of group dispersions.
    let b_mat = double_center_neg_half_d2(dist);
    let eig = symmetric_eigen(&b_mat, n);
    let max_abs_lam = eig
        .values
        .iter()
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    let eps = 1e-10_f64 * max_abs_lam;
    let pos_axes: Vec<usize> = eig
        .values
        .iter()
        .enumerate()
        .filter_map(|(idx, &lam)| if lam > eps { Some(idx) } else { None })
        .collect();
    let neg_axes: Vec<usize> = eig
        .values
        .iter()
        .enumerate()
        .filter_map(|(idx, &lam)| if lam < -eps { Some(idx) } else { None })
        .collect();

    let n_pos = pos_axes.len();
    let n_neg = neg_axes.len();
    let mut x_pos = vec![0.0_f64; n * n_pos];
    for (col_out, &col_eig) in pos_axes.iter().enumerate() {
        let sc = eig.values[col_eig].sqrt();
        for i in 0..n {
            x_pos[i * n_pos + col_out] = eig.vectors[i * n + col_eig] * sc;
        }
    }
    let mut x_neg = vec![0.0_f64; n * n_neg];
    for (col_out, &col_eig) in neg_axes.iter().enumerate() {
        let sc = (-eig.values[col_eig]).sqrt();
        for i in 0..n {
            x_neg[i * n_neg + col_out] = eig.vectors[i * n + col_eig] * sc;
        }
    }

    // Per-group spatial medians (or centroids) in positive and negative spaces.
    let mut centers_pos: Vec<Vec<f64>> = Vec::with_capacity(n_groups);
    let mut centers_neg: Vec<Vec<f64>> = Vec::with_capacity(n_groups);
    for g in 0..n_groups {
        let members = &obs_idx[offsets[g]..offsets[g + 1]];
        let pts_p: Vec<&[f64]> = members
            .iter()
            .map(|&i| &x_pos[i * n_pos..(i + 1) * n_pos])
            .collect();
        let pts_n: Vec<&[f64]> = members
            .iter()
            .map(|&i| &x_neg[i * n_neg..(i + 1) * n_neg])
            .collect();
        let cp = match betadisper_center {
            BetadisperCenter::SpatialMedian => spatial_median(&pts_p, n_pos),
            BetadisperCenter::Centroid => centroid(&pts_p, n_pos),
        };
        let cn = match betadisper_center {
            BetadisperCenter::SpatialMedian => spatial_median(&pts_n, n_neg),
            BetadisperCenter::Centroid => centroid(&pts_n, n_neg),
        };
        centers_pos.push(cp);
        centers_neg.push(cn);
    }

    // Distance `z_i` of each sample to its group center (with complex-space negative-axis correction).
    let mut z_dist = vec![0.0_f64; n];
    for i in 0..n {
        let g = group_ids[i];
        let mut d2_pos = 0.0_f64;
        if n_pos > 0 {
            let p = &x_pos[i * n_pos..(i + 1) * n_pos];
            let c = &centers_pos[g];
            for k in 0..n_pos {
                let diff = p[k] - c[k];
                d2_pos += diff * diff;
            }
        }
        let mut d2_neg = 0.0_f64;
        if n_neg > 0 {
            let p = &x_neg[i * n_neg..(i + 1) * n_neg];
            let c = &centers_neg[g];
            for k in 0..n_neg {
                let diff = p[k] - c[k];
                d2_neg += diff * diff;
            }
        }
        z_dist[i] = (d2_pos - d2_neg).max(0.0).sqrt();
    }

    let betadisper_f = anova_f_scalar(&z_dist, &group_ids, &group_counts, n_groups);
    let betadisper_p_anova = f_sf(betadisper_f, df_between as f64, df_within as f64);

    // Parallel deterministic permutation test for `betadisper` (seed domain offset for independence).
    let bd_seed = seed ^ 0x55aa_55aa_55aa_55aa;
    let f_tol = if betadisper_f.is_finite() {
        betadisper_f - 1e-12 * betadisper_f.abs().max(1.0)
    } else {
        f64::INFINITY
    };
    let run_bd_range = |start_p: usize, end_p: usize| -> usize {
        let mut ge = 0usize;
        let mut perm_g = group_ids.clone();
        let mut blk_g = Vec::new();
        for p in start_p..end_p {
            let mut rng = Rng::derive(bd_seed, p as u64);
            if !has_strata {
                perm_g.copy_from_slice(&group_ids);
                rng.shuffle(&mut perm_g);
            } else {
                for blk in &strata_blocks {
                    blk_g.clear();
                    for &i in blk {
                        blk_g.push(group_ids[i]);
                    }
                    rng.shuffle(&mut blk_g);
                    for (k, &i) in blk.iter().enumerate() {
                        perm_g[i] = blk_g[k];
                    }
                }
            }
            let fp = anova_f_scalar(&z_dist, &perm_g, &group_counts, n_groups);
            let is_ge = if betadisper_f.is_infinite() {
                fp.is_infinite() && fp.is_sign_positive()
            } else {
                fp >= f_tol
            };
            if is_ge {
                ge += 1;
            }
        }
        ge
    };

    let bd_ge: usize = if n_perms == 0 {
        0
    } else if n_threads <= 1 || n_perms < 64 {
        run_bd_range(0, n_perms)
    } else {
        let chunk = (n_perms + n_threads - 1) / n_threads;
        thread::scope(|scope| {
            let mut handles = Vec::new();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n_perms {
                    break;
                }
                let end = (start + chunk).min(n_perms);
                let runner = &run_bd_range;
                handles.push(scope.spawn(move || runner(start, end)));
            }
            handles
                .into_iter()
                .map(|h| h.join().expect("betadisper worker panicked"))
                .sum()
        })
    };
    let betadisper_p_perm = ((1 + bd_ge) as f64) / ((1 + n_perms) as f64);

    // Per-group dispersion summaries.
    let mut betadisper_groups = Vec::with_capacity(n_groups);
    for g in 0..n_groups {
        let members = &obs_idx[offsets[g]..offsets[g + 1]];
        let mut vals: Vec<f64> = members.iter().map(|&i| z_dist[i]).collect();
        vals.sort_by(|a, b| a.total_cmp(b));
        let ng = vals.len();
        let mean = vals.iter().sum::<f64>() / (ng as f64);
        let median = if ng % 2 == 1 {
            vals[ng / 2]
        } else {
            0.5 * (vals[ng / 2 - 1] + vals[ng / 2])
        };
        let var = if ng > 1 {
            vals.iter().map(|&x| (x - mean) * (x - mean)).sum::<f64>() / ((ng - 1) as f64)
        } else {
            0.0
        };
        betadisper_groups.push(GroupDispersion {
            group: group_names[g].clone(),
            n: ng,
            mean_distance: mean,
            median_distance: median,
            sd_distance: var.sqrt(),
        });
    }

    let sample_dispersions: Vec<(String, String, f64)> = (0..n)
        .map(|i| (dist.samples[i].clone(), group_labels[i].clone(), z_dist[i]))
        .collect();

    let diagnostic = match (p_value < 0.05, betadisper_p_perm < 0.05) {
        (true, false) => "location_shift",
        (true, true) => "dispersion_or_mixed_shift",
        (false, true) => "dispersion_only_difference",
        (false, false) => "no_significant_difference",
    }
    .to_string();

    Ok(PermanovaResult {
        n_samples: n,
        n_groups,
        n_strata,
        n_perms,
        seed,
        df_between,
        df_within,
        df_total,
        ss_between,
        ss_within,
        ss_total,
        ms_between,
        ms_within,
        r_squared,
        pseudo_f,
        n_perm_ge_obs,
        p_value,
        betadisper_center,
        betadisper_f,
        betadisper_p_anova,
        betadisper_p_perm,
        betadisper_groups,
        sample_dispersions,
        diagnostic,
    })
}

/// Write PERMANOVA + `betadisper` ANOVA summary table to TSV.
pub fn write_permanova_tsv<P: AsRef<Path>>(path: P, r: &PermanovaResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "test\tterm\tdf\tsum_of_sqs\tmean_sq\tr2\tf_stat\tp_value\tp_anova\tperms\tdiagnostic")?;
    writeln!(
        w,
        "permanova\tgroup\t{}\t{:.8}\t{:.8}\t{:.6}\t{:.6}\t{:.6}\tNA\t{}\t{}",
        r.df_between,
        r.ss_between,
        r.ms_between,
        r.r_squared,
        r.pseudo_f,
        r.p_value,
        r.n_perms,
        r.diagnostic
    )?;
    writeln!(
        w,
        "permanova\tresidual\t{}\t{:.8}\t{:.8}\t{:.6}\tNA\tNA\tNA\t{}\t{}",
        r.df_within,
        r.ss_within,
        r.ms_within,
        1.0 - r.r_squared,
        r.n_perms,
        r.diagnostic
    )?;
    writeln!(
        w,
        "permanova\ttotal\t{}\t{:.8}\tNA\t1.000000\tNA\tNA\tNA\t{}\t{}",
        r.df_total,
        r.ss_total,
        r.n_perms,
        r.diagnostic
    )?;
    writeln!(
        w,
        "betadisper\tgroup_dispersion\t{}\tNA\tNA\tNA\t{:.6}\t{:.6}\t{:.6}\t{}\t{}",
        r.df_between,
        r.betadisper_f,
        r.betadisper_p_perm,
        r.betadisper_p_anova,
        r.n_perms,
        r.diagnostic
    )?;
    w.flush()
}

/// Write PERMANOVA + `betadisper` structured JSON report.
pub fn write_permanova_json<P: AsRef<Path>>(path: P, r: &PermanovaResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "{{")?;
    writeln!(w, "  \"n_samples\": {},", r.n_samples)?;
    writeln!(w, "  \"n_groups\": {},", r.n_groups)?;
    writeln!(w, "  \"n_strata\": {},", r.n_strata)?;
    writeln!(w, "  \"n_perms\": {},", r.n_perms)?;
    writeln!(w, "  \"seed\": {},", r.seed)?;
    writeln!(w, "  \"diagnostic\": {},", json_escape(&r.diagnostic))?;
    writeln!(w, "  \"permanova\": {{")?;
    writeln!(w, "    \"df_between\": {},", r.df_between)?;
    writeln!(w, "    \"df_within\": {},", r.df_within)?;
    writeln!(w, "    \"df_total\": {},", r.df_total)?;
    writeln!(w, "    \"ss_between\": {},", json_f64(r.ss_between))?;
    writeln!(w, "    \"ss_within\": {},", json_f64(r.ss_within))?;
    writeln!(w, "    \"ss_total\": {},", json_f64(r.ss_total))?;
    writeln!(w, "    \"ms_between\": {},", json_f64(r.ms_between))?;
    writeln!(w, "    \"ms_within\": {},", json_f64(r.ms_within))?;
    writeln!(w, "    \"r2\": {},", json_f64(r.r_squared))?;
    writeln!(w, "    \"pseudo_f\": {},", json_f64(r.pseudo_f))?;
    writeln!(w, "    \"n_perm_ge_obs\": {},", r.n_perm_ge_obs)?;
    writeln!(w, "    \"p_value\": {}", json_f64(r.p_value))?;
    writeln!(w, "  }},")?;
    writeln!(w, "  \"betadisper\": {{")?;
    writeln!(
        w,
        "    \"center\": {},",
        json_escape(r.betadisper_center.as_str())
    )?;
    writeln!(w, "    \"f_stat\": {},", json_f64(r.betadisper_f))?;
    writeln!(w, "    \"p_anova\": {},", json_f64(r.betadisper_p_anova))?;
    writeln!(w, "    \"p_perm\": {},", json_f64(r.betadisper_p_perm))?;
    writeln!(w, "    \"groups\": [")?;
    for (i, g) in r.betadisper_groups.iter().enumerate() {
        let comma = if i + 1 < r.betadisper_groups.len() {
            ","
        } else {
            ""
        };
        writeln!(
            w,
            "      {{\"group\": {}, \"n\": {}, \"mean_distance\": {}, \"median_distance\": {}, \"sd_distance\": {}}}{}",
            json_escape(&g.group),
            g.n,
            json_f64(g.mean_distance),
            json_f64(g.median_distance),
            json_f64(g.sd_distance),
            comma
        )?;
    }
    writeln!(w, "    ]")?;
    writeln!(w, "  }}")?;
    writeln!(w, "}}")?;
    w.flush()
}
