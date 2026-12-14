//! Exact analytical Hurlbert (1971) rarefaction curves and deterministic multi-threaded
//! hypergeometric / multinomial subsampling.

use std::io::{self, Write};
use std::path::Path;
use std::thread;

use crate::io::{json_escape, json_f64, open_writer, CountTable};
use crate::math::{ln_factorial, sample_binomial, sample_hypergeometric, Rng};

/// Rarefaction target depth specification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DepthSpec {
    Min,
    Fixed(u64),
}

/// Subsampling draw model for rarefied count tables.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SubsampleMethod {
    Hypergeometric,
    Multinomial,
}

/// Exact Hurlbert (1971) rarefaction curve for one sample.
#[derive(Clone, Debug)]
pub struct RarefactionCurve {
    pub sample: String,
    pub total_counts: u64,
    pub observed_richness: usize,
    pub points: Vec<(u64, f64)>,
}

/// Full rarefaction run output.
#[derive(Clone, Debug)]
pub struct RarefyResult {
    pub curves: Vec<RarefactionCurve>,
    pub rarefied_table: Option<CountTable>,
    pub resolved_depth: Option<u64>,
    pub dropped_samples: Vec<String>,
}

/// Exact analytical Hurlbert (1971) expected richness `E[S_n]` for a sample with positive
/// integer counts `pos_counts` summing to `total`.
pub fn hurlbert_expected_richness(pos_counts: &[u64], total: u64, n: u64) -> f64 {
    if n == 0 || total == 0 || pos_counts.is_empty() {
        return 0.0;
    }
    if n >= total {
        return pos_counts.len() as f64;
    }
    let ln_denom = ln_factorial(total) - ln_factorial(total - n);
    let mut expected = 0.0_f64;
    for &ni in pos_counts {
        if ni == 0 {
            continue;
        }
        let rem = total - ni;
        if rem < n {
            expected += 1.0;
        } else {
            let ln_prob_absent = ln_factorial(rem) - ln_factorial(rem - n) - ln_denom;
            let p_absent = ln_prob_absent.exp().clamp(0.0, 1.0);
            expected += 1.0 - p_absent;
        }
    }
    expected
}

/// Build an ascending grid of `steps` depth points on `[1, total]`, optionally including `extra_depth`.
fn build_depth_grid(total: u64, steps: usize, extra_depth: Option<u64>) -> Vec<u64> {
    if total == 0 {
        return Vec::new();
    }
    let k = steps.max(2);
    let mut depths = Vec::with_capacity(k + 2);
    depths.push(0);
    if total <= (k as u64) {
        for d in 1..=total {
            depths.push(d);
        }
    } else {
        for i in 1..=k {
            let d = ((i as f64) * (total as f64) / (k as f64)).round() as u64;
            let clamped = d.clamp(1, total);
            depths.push(clamped);
        }
        depths.push(total);
    }
    if let Some(ed) = extra_depth {
        if ed >= 1 && ed <= total {
            depths.push(ed);
        }
    }
    depths.sort_unstable();
    depths.dedup();
    depths
}

/// Exact deterministic subsampling of one sample's integer count vector to `depth`.
pub fn subsample_counts(
    counts: &[u64],
    total: u64,
    depth: u64,
    method: SubsampleMethod,
    rng: &mut Rng,
) -> Vec<u64> {
    let mut out = vec![0u64; counts.len()];
    if depth == 0 || total == 0 {
        return out;
    }
    if depth >= total && method == SubsampleMethod::Hypergeometric {
        out.copy_from_slice(counts);
        return out;
    }

    match method {
        SubsampleMethod::Hypergeometric => {
            let mut rem_pop = total;
            let mut rem_draws = depth;
            for (i, &c) in counts.iter().enumerate() {
                if c == 0 || rem_draws == 0 {
                    continue;
                }
                if c >= rem_pop {
                    out[i] = rem_draws;
                    break;
                }
                let drawn = sample_hypergeometric(rng, rem_pop, c, rem_draws);
                out[i] = drawn;
                rem_draws -= drawn;
                rem_pop -= c;
            }
        }
        SubsampleMethod::Multinomial => {
            let mut rem_pop = total as f64;
            let mut rem_draws = depth;
            for (i, &c) in counts.iter().enumerate() {
                if c == 0 || rem_draws == 0 {
                    continue;
                }
                let cf = c as f64;
                if cf >= rem_pop {
                    out[i] = rem_draws;
                    break;
                }
                let p = (cf / rem_pop).clamp(0.0, 1.0);
                let drawn = sample_binomial(rng, rem_draws, p);
                out[i] = drawn;
                rem_draws -= drawn;
                rem_pop -= cf;
            }
        }
    }
    out
}

/// Run analytical Hurlbert rarefaction curves and optional deterministic subsampling.
pub fn run_rarefy(
    table: &CountTable,
    steps: usize,
    depth_spec: Option<DepthSpec>,
    method: SubsampleMethod,
    seed: u64,
    count_scale: f64,
    keep_below_depth: bool,
    threads: usize,
) -> RarefyResult {
    let n_samples = table.n_samples();
    let n_taxa = table.n_taxa();
    let scale = if count_scale > 0.0 && count_scale.is_finite() {
        count_scale
    } else {
        1.0
    };

    // Convert each sample to integer counts and compute sample totals.
    let mut int_samples: Vec<Vec<u64>> = Vec::with_capacity(n_samples);
    let mut totals: Vec<u64> = Vec::with_capacity(n_samples);
    for s in 0..n_samples {
        let slice = table.sample_slice(s);
        let mut v = Vec::with_capacity(n_taxa);
        let mut tot = 0u64;
        for &x in slice {
            let c = if x > 0.0 && x.is_finite() {
                (x * scale).round() as u64
            } else {
                0
            };
            tot = tot.saturating_add(c);
            v.push(c);
        }
        int_samples.push(v);
        totals.push(tot);
    }

    let resolved_depth = depth_spec.map(|spec| match spec {
        DepthSpec::Fixed(d) => d,
        DepthSpec::Min => totals
            .iter()
            .copied()
            .filter(|&t| t > 0)
            .min()
            .unwrap_or(0),
    });

    // Compute curves and subsampled vectors in parallel with per-sample deterministic seeds.
    let n_threads = threads.max(1).min(n_samples.max(1));
    let mut curves: Vec<Option<RarefactionCurve>> = vec![None; n_samples];
    let mut subsampled: Vec<Option<Vec<u64>>> = vec![None; n_samples];

    let process_sample = |s: usize| -> (RarefactionCurve, Option<Vec<u64>>) {
        let counts = &int_samples[s];
        let total = totals[s];
        let pos: Vec<u64> = counts.iter().copied().filter(|&c| c > 0).collect();
        let grid = build_depth_grid(total, steps, resolved_depth);
        let mut points = Vec::with_capacity(grid.len());
        for d in grid {
            let e = hurlbert_expected_richness(&pos, total, d);
            points.push((d, e));
        }
        let curve = RarefactionCurve {
            sample: table.samples[s].clone(),
            total_counts: total,
            observed_richness: pos.len(),
            points,
        };
        let sub = if let Some(target) = resolved_depth {
            if total >= target && target > 0 {
                let mut rng = Rng::derive(seed, s as u64);
                Some(subsample_counts(counts, total, target, method, &mut rng))
            } else if keep_below_depth {
                Some(counts.clone())
            } else {
                None
            }
        } else {
            None
        };
        (curve, sub)
    };

    if n_threads <= 1 || n_samples <= 2 {
        for s in 0..n_samples {
            let (c, sub) = process_sample(s);
            curves[s] = Some(c);
            subsampled[s] = sub;
        }
    } else {
        let chunk = (n_samples + n_threads - 1) / n_threads;
        thread::scope(|scope| {
            let mut handles = Vec::new();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n_samples {
                    break;
                }
                let end = (start + chunk).min(n_samples);
                let proc_ref = &process_sample;
                handles.push(scope.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for s in start..end {
                        out.push((s, proc_ref(s)));
                    }
                    out
                }));
            }
            for h in handles {
                for (s, (c, sub)) in h.join().expect("rarefy worker panicked") {
                    curves[s] = Some(c);
                    subsampled[s] = sub;
                }
            }
        });
    }

    let final_curves: Vec<RarefactionCurve> = curves.into_iter().map(|c| c.unwrap()).collect();

    let mut dropped_samples = Vec::new();
    let rarefied_table = if resolved_depth.is_some() {
        let mut kept_samples = Vec::new();
        let mut data = Vec::new();
        for (s, maybe_vec) in subsampled.into_iter().enumerate() {
            if let Some(vec_u64) = maybe_vec {
                kept_samples.push(table.samples[s].clone());
                for c in vec_u64 {
                    data.push(c as f64);
                }
            } else {
                dropped_samples.push(table.samples[s].clone());
            }
        }
        Some(CountTable {
            taxa: table.taxa.clone(),
            samples: kept_samples,
            data,
        })
    } else {
        None
    };

    RarefyResult {
        curves: final_curves,
        rarefied_table,
        resolved_depth,
        dropped_samples,
    }
}

/// Write Hurlbert rarefaction curves to TSV (`sample\tdepth\texpected_richness`).
pub fn write_rarefaction_curves_tsv<P: AsRef<Path>>(
    path: P,
    curves: &[RarefactionCurve],
) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "sample\tdepth\texpected_richness")?;
    for c in curves {
        for &(d, e) in &c.points {
            writeln!(w, "{}\t{}\t{:.6}", c.sample, d, e)?;
        }
    }
    w.flush()
}

/// Write rarefaction summary JSON.
pub fn write_rarefy_json<P: AsRef<Path>>(path: P, res: &RarefyResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "{{")?;
    writeln!(w, "  \"n_samples\": {},", res.curves.len())?;
    match res.resolved_depth {
        Some(d) => writeln!(w, "  \"rarefaction_depth\": {d},")?,
        None => writeln!(w, "  \"rarefaction_depth\": null,")?,
    }
    writeln!(w, "  \"n_dropped_samples\": {},", res.dropped_samples.len())?;
    writeln!(w, "  \"samples\": [")?;
    for (i, c) in res.curves.iter().enumerate() {
        let comma = if i + 1 < res.curves.len() { "," } else { "" };
        let at_depth = res.resolved_depth.and_then(|target| {
            c.points
                .iter()
                .find(|&&(d, _)| d == target)
                .map(|&(_, e)| e)
        });
        writeln!(
            w,
            "    {{\"sample\": {}, \"total_counts\": {}, \"observed_richness\": {}, \"n_curve_points\": {}, \"expected_richness_at_depth\": {}}}{}",
            json_escape(&c.sample),
            c.total_counts,
            c.observed_richness,
            c.points.len(),
            at_depth.map(json_f64).unwrap_or_else(|| "null".to_string()),
            comma
        )?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}
