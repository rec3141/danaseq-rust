//! Stage 3 & 4a: Roary tier classification, Heaps' law openness & Tettelin core-decay fitting,
//! core-genome star-MSA concatenation, and Roary-compatible CSV / Rtab / summary / JSON writers.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::thread;

use crate::align::align_family_star;
use crate::cluster::GeneCluster;
use crate::io::{Gene, Genome};

/// Roary pangenome frequency tier.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PanTier {
    Core,
    SoftCore,
    Shell,
    Cloud,
}

impl PanTier {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Core => "core",
            Self::SoftCore => "soft_core",
            Self::Shell => "shell",
            Self::Cloud => "cloud",
        }
    }
}

/// Per-tier gene cluster counts.
#[derive(Clone, Copy, Debug, Default)]
pub struct TierCounts {
    pub core: usize,
    pub soft_core: usize,
    pub shell: usize,
    pub cloud: usize,
    pub total: usize,
}

/// Rarefaction summary statistics at a given number of sampled genomes `n`.
#[derive(Clone, Copy, Debug)]
pub struct RarefactionPoint {
    pub n: usize,
    pub pan_min: usize,
    pub pan_median: f64,
    pub pan_mean: f64,
    pub pan_max: usize,
    pub core_min: usize,
    pub core_median: f64,
    pub core_mean: f64,
    pub core_max: usize,
    pub new_genes_mean: f64,
}

/// Heaps' law (`N_pan(n) = kappa * n^gamma`) and Tettelin core-decay (`omega + theta * exp(-n/tau)`).
#[derive(Clone, Debug)]
pub struct OpennessFit {
    pub permutations: usize,
    pub seed: u64,
    pub heaps_kappa: f64,
    pub heaps_gamma: f64,
    pub heaps_alpha: f64,
    pub heaps_r2: f64,
    pub status: &'static str, // "open" or "closed"
    pub tettelin_omega: f64,
    pub tettelin_theta: f64,
    pub tettelin_tau: f64,
    pub tettelin_r2: f64,
    pub curve: Vec<RarefactionPoint>,
}

/// Core-genome concatenated alignment result.
#[derive(Clone, Debug)]
pub struct CoreAlignmentStats {
    pub core_genes_aligned: usize,
    pub alignment_length_aa: usize,
    pub variable_sites: usize,
}

/// Annotated cluster record prepared for reporting, CSV/Rtab export, and SVG plotting.
#[derive(Clone, Debug)]
pub struct ClusterReportRow {
    pub cluster_idx: usize,
    pub name: String,
    pub annotation: String,
    pub tier: PanTier,
    pub n_isolates: usize,
    pub n_sequences: usize,
    pub avg_seq_per_isolate: f64,
    pub min_nuc: usize,
    pub max_nuc: usize,
    pub avg_nuc: usize,
    pub single_copy: bool,
    /// Per-genome list of global gene IDs in this cluster.
    pub per_genome: Vec<Vec<usize>>,
}

/// Classifies a cluster into Roary tiers (`Core >= 99%`, `Soft-core [core_thresh, 99%)`,
/// `Shell [15%, core_thresh)`, `Cloud < 15%` or singleton for `3 <= G <= 6`).
pub fn classify_tier(n_isolates: usize, n_genomes: usize, core_thresh: f64) -> PanTier {
    if n_genomes == 0 {
        return PanTier::Cloud;
    }
    let frac = n_isolates as f64 / n_genomes as f64;
    let eps = 1e-9;
    let soft_lo = core_thresh.clamp(0.15, 0.99);
    if frac + eps >= 0.99 {
        PanTier::Core
    } else if frac + eps >= soft_lo && soft_lo < 0.99 - eps {
        PanTier::SoftCore
    } else if (n_genomes >= 3 && n_isolates == 1) || frac + eps < 0.15 {
        PanTier::Cloud
    } else {
        PanTier::Shell
    }
}

/// Builds annotated cluster report rows and tier counts sorted by `(n_isolates desc, n_sequences desc, name asc)`.
pub fn build_cluster_rows(
    genomes: &[Genome],
    genes: &[Gene],
    clusters: &[GeneCluster],
    core_thresh: f64,
) -> (Vec<ClusterReportRow>, TierCounts) {
    let n_genomes = genomes.len();
    let mut rows = Vec::with_capacity(clusters.len());
    let mut counts = TierCounts::default();

    for (idx, cl) in clusters.iter().enumerate() {
        let mut per_genome: Vec<Vec<usize>> = vec![Vec::new(); n_genomes];
        let mut min_aa = usize::MAX;
        let mut max_aa = 0usize;
        let mut sum_aa = 0usize;

        for &gid in &cl.members {
            let g = &genes[gid];
            per_genome[g.genome_id].push(gid);
            let l = g.aa.len();
            if l < min_aa {
                min_aa = l;
            }
            if l > max_aa {
                max_aa = l;
            }
            sum_aa += l;
        }
        if min_aa == usize::MAX {
            min_aa = 0;
        }
        let n_sequences = cl.members.len();
        let n_isolates = per_genome.iter().filter(|v| !v.is_empty()).count();
        let single_copy = per_genome.iter().all(|v| v.len() <= 1);
        let avg_seq_per_isolate = if n_isolates > 0 {
            n_sequences as f64 / n_isolates as f64
        } else {
            0.0
        };
        let avg_aa = if n_sequences > 0 {
            (sum_aa + n_sequences / 2) / n_sequences
        } else {
            0
        };

        let tier = classify_tier(n_isolates, n_genomes, core_thresh);
        match tier {
            PanTier::Core => counts.core += 1,
            PanTier::SoftCore => counts.soft_core += 1,
            PanTier::Shell => counts.shell += 1,
            PanTier::Cloud => counts.cloud += 1,
        }
        counts.total += 1;

        rows.push(ClusterReportRow {
            cluster_idx: idx,
            name: cl.name.clone(),
            annotation: cl.annotation.clone(),
            tier,
            n_isolates,
            n_sequences,
            avg_seq_per_isolate,
            min_nuc: min_aa * 3,
            max_nuc: max_aa * 3,
            avg_nuc: avg_aa * 3,
            single_copy,
            per_genome,
        });
    }

    rows.sort_by(|a, b| {
        b.n_isolates
            .cmp(&a.n_isolates)
            .then_with(|| b.n_sequences.cmp(&a.n_sequences))
            .then_with(|| a.name.cmp(&b.name))
    });

    (rows, counts)
}

/// Deterministic Xoshiro256** PRNG seeded via SplitMix64.
struct Rng {
    s: [u64; 4],
}

impl Rng {
    fn from_seed(mut seed: u64) -> Self {
        let mut next_sm = || {
            seed = seed.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        };
        Self {
            s: [next_sm(), next_sm(), next_sm(), next_sm()],
        }
    }

    fn next_u64(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    fn shuffle(&mut self, slice: &mut [usize]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

/// Computes rarefaction curves across `n_perms` deterministic genome permutations and fits
/// Heaps' law (`N_pan(n) = kappa * n^gamma`) and Tettelin core-decay (`omega + theta * exp(-n/tau)`).
pub fn compute_rarefaction_and_openness(
    n_genomes: usize,
    rows: &[ClusterReportRow],
    n_perms: usize,
    seed: u64,
) -> OpennessFit {
    let perms = n_perms.max(1);
    let n_clusters = rows.len();

    // Per-genome list of unique cluster indices present in each genome.
    let mut genome_clusters: Vec<Vec<usize>> = vec![Vec::new(); n_genomes];
    for (r_idx, row) in rows.iter().enumerate() {
        for (g, gids) in row.per_genome.iter().enumerate() {
            if !gids.is_empty() {
                genome_clusters[g].push(r_idx);
            }
        }
    }

    let mut pan_samples: Vec<Vec<usize>> = vec![Vec::with_capacity(perms); n_genomes];
    let mut core_samples: Vec<Vec<usize>> = vec![Vec::with_capacity(perms); n_genomes];
    let mut new_sums: Vec<f64> = vec![0.0; n_genomes];

    let mut rng = Rng::from_seed(seed);
    let mut order: Vec<usize> = (0..n_genomes).collect();
    let mut seen_count: Vec<u32> = vec![0; n_clusters];
    let mut current_core: Vec<usize> = Vec::new();

    for _ in 0..perms {
        rng.shuffle(&mut order);
        seen_count.fill(0);
        current_core.clear();

        let mut pan = 0usize;
        for (step, &g) in order.iter().enumerate() {
            let k = (step + 1) as u32;
            let prev_pan = pan;
            if step == 0 {
                for &cid in &genome_clusters[g] {
                    seen_count[cid] = 1;
                    current_core.push(cid);
                }
                pan = genome_clusters[g].len();
            } else {
                for &cid in &genome_clusters[g] {
                    if seen_count[cid] == 0 {
                        pan += 1;
                    }
                    seen_count[cid] += 1;
                }
                current_core.retain(|&cid| seen_count[cid] == k);
            }
            pan_samples[step].push(pan);
            core_samples[step].push(current_core.len());
            new_sums[step] += (pan - prev_pan) as f64;
        }
    }

    let mut curve = Vec::with_capacity(n_genomes);
    for step in 0..n_genomes {
        let ps = &mut pan_samples[step];
        let cs = &mut core_samples[step];
        ps.sort_unstable();
        cs.sort_unstable();

        let pan_min = *ps.first().unwrap_or(&0);
        let pan_max = *ps.last().unwrap_or(&0);
        let pan_median = median_sorted(ps);
        let pan_mean = ps.iter().sum::<usize>() as f64 / ps.len().max(1) as f64;

        let core_min = *cs.first().unwrap_or(&0);
        let core_max = *cs.last().unwrap_or(&0);
        let core_median = median_sorted(cs);
        let core_mean = cs.iter().sum::<usize>() as f64 / cs.len().max(1) as f64;

        curve.push(RarefactionPoint {
            n: step + 1,
            pan_min,
            pan_median,
            pan_mean,
            pan_max,
            core_min,
            core_median,
            core_mean,
            core_max,
            new_genes_mean: new_sums[step] / perms as f64,
        });
    }

    let (heaps_kappa, heaps_gamma, heaps_r2) = fit_heaps_law(&curve);
    let (heaps_alpha, is_open) = fit_heaps_alpha(&curve, heaps_gamma);
    let status = if is_open { "open" } else { "closed" };
    let (tettelin_omega, tettelin_theta, tettelin_tau, tettelin_r2) = fit_tettelin_core(&curve);

    OpennessFit {
        permutations: perms,
        seed,
        heaps_kappa,
        heaps_gamma,
        heaps_alpha,
        heaps_r2,
        status,
        tettelin_omega,
        tettelin_theta,
        tettelin_tau,
        tettelin_r2,
        curve,
    }
}

fn median_sorted(sorted: &[usize]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        sorted[n / 2] as f64
    } else {
        0.5 * (sorted[n / 2 - 1] as f64 + sorted[n / 2] as f64)
    }
}

/// Ordinary least squares fit of Heaps' law `ln(N_pan(n)) = ln(kappa) + gamma * ln(n)`.
fn fit_heaps_law(curve: &[RarefactionPoint]) -> (f64, f64, f64) {
    let pts: Vec<(f64, f64)> = curve
        .iter()
        .filter(|p| p.n >= 1 && p.pan_mean > 0.0)
        .map(|p| ((p.n as f64).ln(), p.pan_mean.ln()))
        .collect();

    if pts.len() < 2 {
        let kappa = curve.first().map(|p| p.pan_mean).unwrap_or(0.0);
        return (kappa, 0.0, 1.0);
    }

    let n = pts.len() as f64;
    let mean_x = pts.iter().map(|p| p.0).sum::<f64>() / n;
    let mean_y = pts.iter().map(|p| p.1).sum::<f64>() / n;

    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for &(x, y) in &pts {
        let dx = x - mean_x;
        let dy = y - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }

    if sxx <= 1e-15 {
        return (mean_y.exp(), 0.0, 1.0);
    }
    let gamma = (sxy / sxx).max(0.0);
    let intercept = mean_y - gamma * mean_x;
    let kappa = intercept.exp();

    let r2 = if syy <= 1e-15 {
        1.0
    } else {
        let ss_res: f64 = pts
            .iter()
            .map(|&(x, y)| {
                let pred = intercept + gamma * x;
                (y - pred) * (y - pred)
            })
            .sum();
        (1.0 - ss_res / syy).clamp(0.0, 1.0)
    };

    (kappa, gamma, r2)
}

/// Fits Tettelin (2008) / `micropan` incremental Heaps' law `new_genes_mean(n) = k * n^(-alpha)`
/// over `n = 2..=N` via profile nonlinear least squares.
/// Returns `(alpha, is_open)` where `alpha <= 1.0` with positive new-gene discovery is open and
/// `alpha > 1.0` (or zero new genes discovered for `n >= 2`) is closed.
fn fit_heaps_alpha(curve: &[RarefactionPoint], fallback_gamma: f64) -> (f64, bool) {
    if curve.len() < 2 {
        return (1.0 - fallback_gamma, false);
    }
    let ns: Vec<f64> = curve.iter().skip(1).map(|p| p.n as f64).collect();
    let ys: Vec<f64> = curve.iter().skip(1).map(|p| p.new_genes_mean).collect();

    if ys.iter().all(|&y| y <= 1e-12) {
        return (10.0, false);
    }
    if ns.len() < 2 {
        let alpha = (1.0 - fallback_gamma).max(0.0);
        return (alpha, alpha <= 1.0 && ys[0] > 1e-12);
    }

    let eval_sse = |alpha: f64| -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for (&n, &y) in ns.iter().zip(ys.iter()) {
            let f = n.powf(-alpha);
            num += f * y;
            den += f * f;
        }
        let k = if den > 1e-30 { (num / den).max(0.0) } else { 0.0 };
        let mut sse = 0.0;
        for (&n, &y) in ns.iter().zip(ys.iter()) {
            let err = y - k * n.powf(-alpha);
            sse += err * err;
        }
        sse
    };

    // Coarse grid search over alpha in [0.0, 10.0], followed by golden-section refinement.
    let mut best_alpha = 0.0_f64;
    let mut best_sse = f64::INFINITY;
    for step in 0..=200 {
        let a = (step as f64) * 0.05;
        let sse = eval_sse(a);
        if sse < best_sse {
            best_sse = sse;
            best_alpha = a;
        }
    }

    let mut lo = (best_alpha - 0.1).max(0.0);
    let mut hi = (best_alpha + 0.1).min(10.0);
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..50 {
        let m1 = hi - phi * (hi - lo);
        let m2 = lo + phi * (hi - lo);
        if eval_sse(m1) < eval_sse(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let alpha = 0.5 * (lo + hi);
    (alpha, alpha <= 1.0)
}

/// Fits Tettelin core-genome decay `N_core(n) = omega + theta * exp(-n / tau)` via profile least squares.
fn fit_tettelin_core(curve: &[RarefactionPoint]) -> (f64, f64, f64, f64) {
    if curve.is_empty() {
        return (0.0, 0.0, 1.0, 1.0);
    }
    let ys: Vec<f64> = curve.iter().map(|p| p.core_mean).collect();
    let ns: Vec<f64> = curve.iter().map(|p| p.n as f64).collect();
    let mean_y = ys.iter().sum::<f64>() / ys.len() as f64;
    let ss_tot: f64 = ys.iter().map(|&y| (y - mean_y) * (y - mean_y)).sum();

    if curve.len() < 2 || ss_tot <= 1e-12 {
        return (mean_y, 0.0, 1.0, 1.0);
    }

    let solve_for_tau = |tau: f64| -> (f64, f64, f64) {
        let xs: Vec<f64> = ns.iter().map(|&n| (-n / tau).exp()).collect();
        let mx = xs.iter().sum::<f64>() / xs.len() as f64;
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            sxx += (x - mx) * (x - mx);
            sxy += (x - mx) * (y - mean_y);
        }
        let mut theta = if sxx > 1e-15 { sxy / sxx } else { 0.0 };
        if theta < 0.0 {
            theta = 0.0;
        }
        let mut omega = mean_y - theta * mx;
        if omega < 0.0 {
            omega = 0.0;
            let num: f64 = xs.iter().zip(ys.iter()).map(|(&x, &y)| x * y).sum();
            let den: f64 = xs.iter().map(|&x| x * x).sum();
            theta = if den > 1e-15 { (num / den).max(0.0) } else { 0.0 };
        }
        let sse: f64 = xs
            .iter()
            .zip(ys.iter())
            .map(|(&x, &y)| {
                let diff = y - (omega + theta * x);
                diff * diff
            })
            .sum();
        (omega, theta, sse)
    };

    // Coarse log-spaced grid search over `tau in [0.15, 50.0]`.
    let mut best_tau = 1.0;
    let mut best_omega = *ys.last().unwrap_or(&0.0);
    let mut best_theta = 0.0;
    let mut best_sse = f64::INFINITY;

    let steps = 200;
    let log_lo = 0.15f64.ln();
    let log_hi = 50.0f64.ln();
    for i in 0..=steps {
        let tau = (log_lo + (log_hi - log_lo) * (i as f64 / steps as f64)).exp();
        let (omega, theta, sse) = solve_for_tau(tau);
        if sse < best_sse {
            best_sse = sse;
            best_tau = tau;
            best_omega = omega;
            best_theta = theta;
        }
    }

    // Fine local refinement around best_tau.
    let fine_lo = (best_tau * 0.75).max(0.05);
    let fine_hi = best_tau * 1.33;
    for i in 0..=100 {
        let tau = fine_lo + (fine_hi - fine_lo) * (i as f64 / 100.0);
        let (omega, theta, sse) = solve_for_tau(tau);
        if sse < best_sse {
            best_sse = sse;
            best_tau = tau;
            best_omega = omega;
            best_theta = theta;
        }
    }

    let r2 = (1.0 - best_sse / ss_tot).clamp(0.0, 1.0);
    (best_omega, best_theta, best_tau, r2)
}

/// Writes Roary-format `summary_statistics.txt`.
pub fn write_summary_statistics(
    path: &Path,
    counts: &TierCounts,
    core_thresh: f64,
) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    let soft_pct = (core_thresh * 100.0).round() as usize;
    writeln!(w, "Core genes\t(99% <= strains <= 100%)\t{}", counts.core)?;
    writeln!(
        w,
        "Soft core genes\t({}% <= strains < 99%)\t{}",
        soft_pct, counts.soft_core
    )?;
    writeln!(
        w,
        "Shell genes\t(15% <= strains < {}%)\t{}",
        soft_pct, counts.shell
    )?;
    writeln!(w, "Cloud genes\t(0% <= strains < 15%)\t{}", counts.cloud)?;
    writeln!(w, "Total genes\t(0% <= strains <= 100%)\t{}", counts.total)?;
    w.flush()
}

/// Writes Roary-format `gene_presence_absence.Rtab` (`0/1` tab-separated matrix).
pub fn write_rtab(
    path: &Path,
    genomes: &[Genome],
    rows: &[ClusterReportRow],
) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    write!(w, "Gene")?;
    for g in genomes {
        write!(w, "\t{}", g.name)?;
    }
    writeln!(w)?;
    for row in rows {
        write!(w, "{}", row.name)?;
        for gids in &row.per_genome {
            write!(w, "\t{}", if gids.is_empty() { 0 } else { 1 })?;
        }
        writeln!(w)?;
    }
    w.flush()
}

/// Writes Roary-format 14-column metadata + per-genome `gene_presence_absence.csv`.
pub fn write_presence_absence_csv(
    path: &Path,
    genomes: &[Genome],
    genes: &[Gene],
    rows: &[ClusterReportRow],
) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    let fixed_headers = [
        "Gene",
        "Non-unique Gene name",
        "Annotation",
        "No. isolates",
        "No. sequences",
        "Avg sequences per isolate",
        "Genome Fragment",
        "Order within Fragment",
        "Accessory Fragment",
        "Accessory Order with Fragment",
        "QC",
        "Min group size nuc",
        "Max group size nuc",
        "Avg group size nuc",
    ];
    for (i, h) in fixed_headers.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        write_csv_field(&mut w, h)?;
    }
    for g in genomes {
        write!(w, ",")?;
        write_csv_field(&mut w, &g.name)?;
    }
    writeln!(w)?;

    let mut acc_order = 0usize;
    for (order_idx, row) in rows.iter().enumerate() {
        let is_accessory = !matches!(row.tier, PanTier::Core);
        if is_accessory {
            acc_order += 1;
        }
        let qc = if row.single_copy {
            ""
        } else {
            "Multi-copy paralog"
        };

        write_csv_field(&mut w, &row.name)?;
        write!(w, ",")?;
        write_csv_field(&mut w, "")?;
        write!(w, ",")?;
        write_csv_field(&mut w, &row.annotation)?;
        write!(w, ",")?;
        write_csv_field(&mut w, &row.n_isolates.to_string())?;
        write!(w, ",")?;
        write_csv_field(&mut w, &row.n_sequences.to_string())?;
        write!(w, ",")?;
        write_csv_field(&mut w, &format!("{:.2}", row.avg_seq_per_isolate))?;
        write!(w, ",")?;
        write_csv_field(&mut w, "1")?;
        write!(w, ",")?;
        write_csv_field(&mut w, &(order_idx + 1).to_string())?;
        write!(w, ",")?;
        write_csv_field(&mut w, if is_accessory { "1" } else { "" })?;
        write!(w, ",")?;
        write_csv_field(
            &mut w,
            &if is_accessory {
                acc_order.to_string()
            } else {
                String::new()
            },
        )?;
        write!(w, ",")?;
        write_csv_field(&mut w, qc)?;
        write!(w, ",")?;
        write_csv_field(&mut w, &row.min_nuc.to_string())?;
        write!(w, ",")?;
        write_csv_field(&mut w, &row.max_nuc.to_string())?;
        write!(w, ",")?;
        write_csv_field(&mut w, &row.avg_nuc.to_string())?;

        for gids in &row.per_genome {
            write!(w, ",")?;
            if gids.is_empty() {
                write_csv_field(&mut w, "")?;
            } else if gids.len() == 1 {
                write_csv_field(&mut w, &genes[gids[0]].locus_tag)?;
            } else {
                let joined: Vec<&str> = gids.iter().map(|&id| genes[id].locus_tag.as_str()).collect();
                write_csv_field(&mut w, &joined.join("\t"))?;
            }
        }
        writeln!(w)?;
    }
    w.flush()
}

fn write_csv_field<W: Write>(w: &mut W, s: &str) -> io::Result<()> {
    write!(w, "\"")?;
    for ch in s.chars() {
        if ch == '"' {
            write!(w, "\"\"")?;
        } else if ch == '\n' || ch == '\r' {
            write!(w, " ")?;
        } else {
            write!(w, "{}", ch)?;
        }
    }
    write!(w, "\"")
}

/// Builds and writes concatenated single-copy core-genome alignment (`core_gene_alignment.aln`)
/// ready to pipe into `phylotree-rs from-msa`.
pub fn write_core_gene_alignment(
    path: &Path,
    genomes: &[Genome],
    genes: &[Gene],
    rows: &[ClusterReportRow],
    core_thresh: f64,
    max_core_genes: usize,
    threads: usize,
) -> io::Result<CoreAlignmentStats> {
    let n_genomes = genomes.len();
    let eps = 1e-9;

    // Select single-copy families meeting `core_thresh`.
    let mut selected: Vec<&ClusterReportRow> = rows
        .iter()
        .filter(|r| {
            r.single_copy && (r.n_isolates as f64 / n_genomes.max(1) as f64) + eps >= core_thresh
        })
        .collect();
    if max_core_genes > 0 && selected.len() > max_core_genes {
        selected.truncate(max_core_genes);
    }

    let n_sel = selected.len();
    if n_sel == 0 {
        // Write valid empty FASTA headers so downstream tools see all genome names cleanly.
        let mut w = BufWriter::new(File::create(path)?);
        for g in genomes {
            writeln!(w, ">{}", g.name)?;
        }
        w.flush()?;
        return Ok(CoreAlignmentStats {
            core_genes_aligned: 0,
            alignment_length_aa: 0,
            variable_sites: 0,
        });
    }

    // Align selected core gene families in parallel with deterministic slot indexing.
    let n_threads = threads.max(1).min(n_sel);
    let mut blocks: Vec<(Vec<Vec<u8>>, usize)> = vec![(Vec::new(), 0); n_sel];

    if n_threads == 1 {
        for (i, row) in selected.iter().enumerate() {
            let seqs: Vec<Option<&[u8]>> = row
                .per_genome
                .iter()
                .map(|gids| gids.first().map(|&id| genes[id].aa.as_slice()))
                .collect();
            blocks[i] = align_family_star(&seqs);
        }
    } else {
        let chunk_size = (n_sel + n_threads - 1) / n_threads;
        thread::scope(|s| {
            let mut handles = Vec::with_capacity(n_threads);
            for (tid, out_slice) in blocks.chunks_mut(chunk_size).enumerate() {
                let start = tid * chunk_size;
                let end = (start + out_slice.len()).min(n_sel);
                let in_slice = &selected[start..end];
                handles.push(s.spawn(move || {
                    for (local_i, row) in in_slice.iter().enumerate() {
                        let seqs: Vec<Option<&[u8]>> = row
                            .per_genome
                            .iter()
                            .map(|gids| gids.first().map(|&id| genes[id].aa.as_slice()))
                            .collect();
                        out_slice[local_i] = align_family_star(&seqs);
                    }
                }));
            }
            for h in handles {
                h.join().expect("worker thread panicked during core MSA alignment");
            }
        });
    }

    let total_len: usize = blocks.iter().map(|(_, l)| *l).sum();
    let mut concat: Vec<Vec<u8>> = (0..n_genomes)
        .map(|_| Vec::with_capacity(total_len))
        .collect();
    for (aln_rows, _) in blocks {
        for (g, seq) in aln_rows.into_iter().enumerate() {
            concat[g].extend_from_slice(&seq);
        }
    }

    // Count variable informative columns (at least 2 distinct non-gap amino acids).
    let mut variable_sites = 0usize;
    for col in 0..total_len {
        let mut first_aa: Option<u8> = None;
        for row in &concat {
            let b = row[col];
            if b != b'-' && b != b'X' {
                if let Some(f) = first_aa {
                    if f != b {
                        variable_sites += 1;
                        break;
                    }
                } else {
                    first_aa = Some(b);
                }
            }
        }
    }

    let mut w = BufWriter::new(File::create(path)?);
    for (g, seq) in genomes.iter().zip(concat.iter()) {
        writeln!(w, ">{}", g.name)?;
        for chunk in seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()?;

    Ok(CoreAlignmentStats {
        core_genes_aligned: n_sel,
        alignment_length_aa: total_len,
        variable_sites,
    })
}

/// Escapes a string for JSON output.
pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Parameters bundled for writing `pangenome_summary.json`.
pub struct SummaryJsonParams<'a> {
    pub genomes: &'a [Genome],
    pub total_genes: usize,
    pub unique_proteins: usize,
    pub ident_thresh: f64,
    pub cov_thresh: f64,
    pub core_thresh: f64,
    pub split_paralogs: bool,
    pub paralog_clusters_detected: usize,
    pub paralog_clusters_split: usize,
    pub paralog_subclusters_created: usize,
    pub tiers: &'a TierCounts,
    pub openness: &'a OpennessFit,
    pub core_aln: &'a CoreAlignmentStats,
    pub elapsed_s: f64,
    pub threads: usize,
}

/// Writes structured `pangenome_summary.json`.
pub fn write_summary_json(path: &Path, p: &SummaryJsonParams<'_>) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"tool\": \"pangenome-rs\",")?;
    writeln!(w, "  \"version\": \"{}\",", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "  \"n_genomes\": {},", p.genomes.len())?;
    writeln!(w, "  \"total_input_genes\": {},", p.total_genes)?;
    writeln!(w, "  \"unique_proteins\": {},", p.unique_proteins)?;
    writeln!(w, "  \"parameters\": {{")?;
    writeln!(w, "    \"ident\": {:.4},", p.ident_thresh)?;
    writeln!(w, "    \"cov\": {:.4},", p.cov_thresh)?;
    writeln!(w, "    \"core_thresh\": {:.4},", p.core_thresh)?;
    writeln!(w, "    \"split_paralogs\": {},", p.split_paralogs)?;
    writeln!(w, "    \"threads\": {}", p.threads)?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"tiers\": {{")?;
    writeln!(w, "    \"core\": {},", p.tiers.core)?;
    writeln!(w, "    \"soft_core\": {},", p.tiers.soft_core)?;
    writeln!(w, "    \"shell\": {},", p.tiers.shell)?;
    writeln!(w, "    \"cloud\": {},", p.tiers.cloud)?;
    writeln!(w, "    \"total\": {}", p.tiers.total)?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"paralogs\": {{")?;
    writeln!(w, "    \"split_enabled\": {},", p.split_paralogs)?;
    writeln!(w, "    \"paralog_clusters_detected\": {},", p.paralog_clusters_detected)?;
    writeln!(w, "    \"paralog_clusters_split\": {},", p.paralog_clusters_split)?;
    writeln!(w, "    \"subclusters_created\": {}", p.paralog_subclusters_created)?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"heaps_law\": {{")?;
    writeln!(w, "    \"kappa\": {:.4},", p.openness.heaps_kappa)?;
    writeln!(w, "    \"gamma\": {:.6},", p.openness.heaps_gamma)?;
    writeln!(w, "    \"alpha\": {:.6},", p.openness.heaps_alpha)?;
    writeln!(w, "    \"r2\": {:.6},", p.openness.heaps_r2)?;
    writeln!(w, "    \"status\": {},", json_escape(p.openness.status))?;
    writeln!(w, "    \"permutations\": {},", p.openness.permutations)?;
    writeln!(w, "    \"seed\": {}", p.openness.seed)?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"tettelin_core_decay\": {{")?;
    writeln!(w, "    \"omega\": {:.4},", p.openness.tettelin_omega)?;
    writeln!(w, "    \"theta\": {:.4},", p.openness.tettelin_theta)?;
    writeln!(w, "    \"tau\": {:.4},", p.openness.tettelin_tau)?;
    writeln!(w, "    \"r2\": {:.6}", p.openness.tettelin_r2)?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"core_alignment\": {{")?;
    writeln!(w, "    \"core_genes_aligned\": {},", p.core_aln.core_genes_aligned)?;
    writeln!(w, "    \"alignment_length_aa\": {},", p.core_aln.alignment_length_aa)?;
    writeln!(w, "    \"variable_sites\": {},", p.core_aln.variable_sites)?;
    writeln!(w, "    \"alphabet\": \"aa\"")?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"rarefaction\": [")?;
    for (i, pt) in p.openness.curve.iter().enumerate() {
        let comma = if i + 1 < p.openness.curve.len() { "," } else { "" };
        writeln!(
            w,
            "    {{\"n\": {}, \"pan_min\": {}, \"pan_median\": {:.2}, \"pan_mean\": {:.2}, \"pan_max\": {}, \"core_min\": {}, \"core_median\": {:.2}, \"core_mean\": {:.2}, \"core_max\": {}, \"new_genes_mean\": {:.2}}}{}",
            pt.n, pt.pan_min, pt.pan_median, pt.pan_mean, pt.pan_max,
            pt.core_min, pt.core_median, pt.core_mean, pt.core_max,
            pt.new_genes_mean, comma
        )?;
    }
    writeln!(w, "  ],")?;

    writeln!(w, "  \"genomes\": [")?;
    for (i, g) in p.genomes.iter().enumerate() {
        let comma = if i + 1 < p.genomes.len() { "," } else { "" };
        writeln!(
            w,
            "    {{\"name\": {}, \"genes\": {}, \"contigs\": {}}}{}",
            json_escape(&g.name),
            g.genes.len(),
            g.contigs.len(),
            comma
        )?;
    }
    writeln!(w, "  ],")?;

    writeln!(w, "  \"elapsed_s\": {:.4}", p.elapsed_s)?;
    writeln!(w, "}}")?;
    w.flush()
}

/// Computes Jaccard gene-content distance matrix across genomes for UPGMA ordering.
pub fn jaccard_genome_distances(n_genomes: usize, rows: &[ClusterReportRow]) -> Vec<Vec<f64>> {
    let mut dist = vec![vec![0.0f64; n_genomes]; n_genomes];
    let mut present_sets: Vec<HashSet<usize>> = vec![HashSet::new(); n_genomes];
    for (idx, r) in rows.iter().enumerate() {
        for (g, gids) in r.per_genome.iter().enumerate() {
            if !gids.is_empty() {
                present_sets[g].insert(idx);
            }
        }
    }
    for i in 0..n_genomes {
        for j in (i + 1)..n_genomes {
            let inter = present_sets[i].intersection(&present_sets[j]).count();
            let union = present_sets[i].len() + present_sets[j].len() - inter;
            let d = if union == 0 {
                0.0
            } else {
                1.0 - (inter as f64 / union as f64)
            };
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }
    dist
}
