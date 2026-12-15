//! Sample alpha-diversity suite: richness, Shannon, Simpson, Pielou, Chao1 (variance & 95% CI),
//! ACE, Fisher's alpha, Berger-Parker dominance, and Good's coverage.

use std::io::{self, Write};
use std::path::Path;
use std::thread;

use crate::io::{json_escape, json_f64, open_writer, tsv_opt_f64, CountTable};

/// Alpha-diversity summary for a single sample.
#[derive(Clone, Debug)]
pub struct AlphaSampleResult {
    pub sample: String,
    pub observed_richness: usize,
    pub total_counts: f64,
    pub shannon_ln: f64,
    pub shannon_log2: f64,
    pub effective_species: f64,
    pub simpson_1_minus_d: f64,
    pub inv_simpson: f64,
    pub pielou_evenness: Option<f64>,
    pub chao1: Option<f64>,
    pub chao1_var: Option<f64>,
    pub chao1_ci_low: Option<f64>,
    pub chao1_ci_high: Option<f64>,
    pub ace: Option<f64>,
    pub fisher_alpha: Option<f64>,
    pub berger_parker: f64,
    pub goods_coverage: Option<f64>,
    pub singletons_f1: usize,
    pub doubletons_f2: usize,
    pub is_integer_counts: bool,
}

/// Compute all alpha-diversity metrics for a single abundance vector.
/// Count-only estimators (`chao1`, `ace`, `fisher_alpha`, `goods_coverage`) are computed only when
/// all positive values are integer-valued within `1e-6`, and returned as `None` otherwise.
pub fn compute_alpha_sample(sample_name: &str, counts: &[f64]) -> AlphaSampleResult {
    let mut s_obs = 0usize;
    let mut n_total = 0.0_f64;
    let mut max_val = 0.0_f64;
    let mut is_integer_counts = true;

    // Frequency-of-frequencies up to k = 10 for Chao1, ACE, and Good's coverage.
    let mut freq = [0usize; 11];
    let mut s_abund = 0usize;

    for &raw in counts {
        if raw > 0.0 && raw.is_finite() {
            s_obs += 1;
            n_total += raw;
            if raw > max_val {
                max_val = raw;
            }
            let r = raw.round();
            if (raw - r).abs() > 1e-6 {
                is_integer_counts = false;
            } else {
                let rounded = r as u64;
                if (1..=10).contains(&rounded) {
                    freq[rounded as usize] += 1;
                } else if rounded > 10 {
                    s_abund += 1;
                }
            }
        }
    }

    if s_obs == 0 || n_total <= 0.0 {
        return AlphaSampleResult {
            sample: sample_name.to_string(),
            observed_richness: 0,
            total_counts: 0.0,
            shannon_ln: 0.0,
            shannon_log2: 0.0,
            effective_species: 0.0,
            simpson_1_minus_d: 0.0,
            inv_simpson: 0.0,
            pielou_evenness: None,
            chao1: Some(0.0),
            chao1_var: Some(0.0),
            chao1_ci_low: Some(0.0),
            chao1_ci_high: Some(0.0),
            ace: Some(0.0),
            fisher_alpha: None,
            berger_parker: 0.0,
            goods_coverage: None,
            singletons_f1: 0,
            doubletons_f2: 0,
            is_integer_counts: true,
        };
    }

    let inv_n = 1.0 / n_total;
    let mut shannon_ln = 0.0_f64;
    let mut sum_p2 = 0.0_f64;

    for &raw in counts {
        if raw > 0.0 && raw.is_finite() {
            let p = raw * inv_n;
            shannon_ln -= p * p.ln();
            sum_p2 += p * p;
        }
    }
    if shannon_ln < 0.0 && shannon_ln > -1e-15 {
        shannon_ln = 0.0;
    }

    let shannon_log2 = shannon_ln / std::f64::consts::LN_2;
    let effective_species = shannon_ln.exp();
    let simpson_1_minus_d = (1.0 - sum_p2).clamp(0.0, 1.0);
    let inv_simpson = if sum_p2 > 0.0 { 1.0 / sum_p2 } else { 0.0 };
    let pielou_evenness = if s_obs > 1 {
        Some(shannon_ln / (s_obs as f64).ln())
    } else {
        None
    };

    let berger_parker = max_val * inv_n;
    let (chao1, chao1_var, chao1_ci_low, chao1_ci_high, ace, fisher_alpha, goods_coverage, f1, f2) =
        if is_integer_counts {
            let f1 = freq[1];
            let f2 = freq[2];
            let (c1, c1_var, c1_lo, c1_hi) = compute_chao1(s_obs, f1, f2);
            let ace_v = compute_ace(s_obs, s_abund, &freq, c1);
            let fa = solve_fisher_alpha(s_obs as f64, n_total);
            let gc = Some((1.0 - (f1 as f64) * inv_n).clamp(0.0, 1.0));
            (
                Some(c1),
                Some(c1_var),
                Some(c1_lo),
                Some(c1_hi),
                Some(ace_v),
                fa,
                gc,
                f1,
                f2,
            )
        } else {
            (None, None, None, None, None, None, None, 0, 0)
        };

    AlphaSampleResult {
        sample: sample_name.to_string(),
        observed_richness: s_obs,
        total_counts: n_total,
        shannon_ln,
        shannon_log2,
        effective_species,
        simpson_1_minus_d,
        inv_simpson,
        pielou_evenness,
        chao1,
        chao1_var,
        chao1_ci_low,
        chao1_ci_high,
        ace,
        fisher_alpha,
        berger_parker,
        goods_coverage,
        singletons_f1: f1,
        doubletons_f2: f2,
        is_integer_counts,
    }
}

/// Bias-corrected Chao1 estimator, Chao (1987) variance, and log-normal 95% confidence interval.
fn compute_chao1(s_obs: usize, f1: usize, f2: usize) -> (f64, f64, f64, f64) {
    let sf = s_obs as f64;
    let f1f = f1 as f64;
    let f2f = f2 as f64;

    let chao1 = if f1 <= 1 {
        sf
    } else {
        sf + (f1f * (f1f - 1.0)) / (2.0 * (f2f + 1.0))
    };

    let var = if f1 == 0 {
        0.0
    } else if f2 > 0 {
        let d = f2f + 1.0;
        let t1 = (f1f * (f1f - 1.0)) / (2.0 * d);
        let t2 = (f1f * (2.0 * f1f - 1.0).powi(2)) / (4.0 * d * d);
        let t3 = (f1f * f1f * f2f * (f1f - 1.0).powi(2)) / (4.0 * d.powi(4));
        (t1 + t2 + t3).max(0.0)
    } else {
        let t1 = 0.5 * f1f * (f1f - 1.0);
        let t2 = 0.25 * f1f * (2.0 * f1f - 1.0).powi(2);
        let t3 = if chao1 > 0.0 {
            0.25 * f1f.powi(4) / chao1
        } else {
            0.0
        };
        (t1 + t2 - t3).max(0.0)
    };

    let t = chao1 - sf;
    let z = 1.959963984540054_f64;
    let (ci_low, ci_high) = if t > 0.0 && var > 0.0 {
        let c = (z * (1.0 + var / (t * t)).ln().sqrt()).exp();
        (sf + t / c, sf + t * c)
    } else if var > 0.0 {
        (sf, sf + z * var.sqrt())
    } else {
        (sf, sf)
    };

    (chao1, var, ci_low, ci_high)
}

/// Abundance-based Coverage Estimator (Chao & Lee 1992) with rare threshold `k = 10`.
fn compute_ace(s_obs: usize, s_abund: usize, freq: &[usize; 11], chao1_fallback: f64) -> f64 {
    let mut s_rare = 0usize;
    let mut n_rare = 0usize;
    let mut sum_k_km1_fk = 0.0_f64;
    for k in 1..=10 {
        let fk = freq[k];
        s_rare += fk;
        n_rare += k * fk;
        sum_k_km1_fk += ((k * (k - 1)) as f64) * (fk as f64);
    }
    if s_rare == 0 || n_rare == 0 {
        return s_obs as f64;
    }
    let f1 = freq[1] as f64;
    let c_ace = 1.0 - f1 / (n_rare as f64);
    if c_ace <= 0.0 {
        return chao1_fallback;
    }
    let s_rare_f = s_rare as f64;
    let n_rare_f = n_rare as f64;
    let gamma2 = if n_rare > 1 {
        ((s_rare_f / c_ace) * (sum_k_km1_fk / (n_rare_f * (n_rare_f - 1.0))) - 1.0).max(0.0)
    } else {
        0.0
    };
    (s_abund as f64) + (s_rare_f / c_ace) + (f1 / c_ace) * gamma2
}

/// Solve `S = alpha * ln(1 + N / alpha)` for Fisher's alpha (`alpha > 0`) when `0 < S < N`.
pub fn solve_fisher_alpha(s: f64, n: f64) -> Option<f64> {
    if !s.is_finite() || !n.is_finite() || s <= 0.0 || n <= s {
        return None;
    }
    let f = |a: f64| -> f64 { a * (1.0 + n / a).ln() - s };

    // Find bracket `[lo, hi]` with `f(lo) < 0 < f(hi)`.
    let mut lo = 1e-12_f64;
    while f(lo) >= 0.0 && lo > 1e-300 {
        lo *= 0.1;
    }
    let mut hi = s.max(1.0);
    while f(hi) <= 0.0 && hi < 1e300 {
        hi *= 2.0;
    }
    if f(lo) >= 0.0 || f(hi) <= 0.0 {
        return None;
    }

    // Safeguarded Newton-Raphson with bisection fallback.
    let mut a = 0.5 * (lo + hi);
    for _ in 0..100 {
        let ratio = n / a;
        let ln_term = (1.0 + ratio).ln();
        let val = a * ln_term - s;
        if val.abs() <= 1e-12 * s.max(1.0) {
            return Some(a);
        }
        if val < 0.0 {
            lo = a;
        } else {
            hi = a;
        }
        let deriv = ln_term - ratio / (1.0 + ratio);
        let next = if deriv.abs() > 1e-18 {
            a - val / deriv
        } else {
            0.5 * (lo + hi)
        };
        if next > lo && next < hi {
            a = next;
        } else {
            a = 0.5 * (lo + hi);
        }
        if (hi - lo) <= 1e-12 * a.max(1.0) {
            return Some(a);
        }
    }
    Some(0.5 * (lo + hi))
}

/// Compute alpha diversity across all samples using up to `threads` worker threads.
pub fn compute_alpha_table(table: &CountTable, threads: usize) -> Vec<AlphaSampleResult> {
    let n_samples = table.n_samples();
    let n_threads = threads.max(1).min(n_samples.max(1));
    if n_threads <= 1 || n_samples <= 4 {
        return (0..n_samples)
            .map(|s| compute_alpha_sample(&table.samples[s], table.sample_slice(s)))
            .collect();
    }

    let chunk = (n_samples + n_threads - 1) / n_threads;
    let mut results: Vec<Option<AlphaSampleResult>> = vec![None; n_samples];

    thread::scope(|scope| {
        let mut handles = Vec::new();
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n_samples {
                break;
            }
            let end = (start + chunk).min(n_samples);
            handles.push(scope.spawn(move || {
                let mut local = Vec::with_capacity(end - start);
                for s in start..end {
                    local.push((
                        s,
                        compute_alpha_sample(&table.samples[s], table.sample_slice(s)),
                    ));
                }
                local
            }));
        }
        for h in handles {
            for (s, res) in h.join().expect("alpha worker panicked") {
                results[s] = Some(res);
            }
        }
    });

    results.into_iter().map(|r| r.unwrap()).collect()
}

/// Write alpha-diversity table to TSV.
pub fn write_alpha_tsv<P: AsRef<Path>>(path: P, results: &[AlphaSampleResult]) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(
        w,
        "sample\tobserved_richness\ttotal_counts\tshannon_ln\tshannon_log2\teffective_species\tsimpson_1_minus_d\tinv_simpson\tpielou_evenness\tchao1\tchao1_var\tchao1_ci_low\tchao1_ci_high\tace\tfisher_alpha\tberger_parker\tgoods_coverage\tf1\tf2"
    )?;
    for r in results {
        writeln!(
            w,
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}",
            r.sample,
            r.observed_richness,
            r.total_counts,
            r.shannon_ln,
            r.shannon_log2,
            r.effective_species,
            r.simpson_1_minus_d,
            r.inv_simpson,
            tsv_opt_f64(r.pielou_evenness),
            tsv_opt_f64(r.chao1),
            tsv_opt_f64(r.chao1_var),
            tsv_opt_f64(r.chao1_ci_low),
            tsv_opt_f64(r.chao1_ci_high),
            tsv_opt_f64(r.ace),
            tsv_opt_f64(r.fisher_alpha),
            r.berger_parker,
            tsv_opt_f64(r.goods_coverage),
            r.singletons_f1,
            r.doubletons_f2
        )?;
    }
    w.flush()
}

/// Write alpha-diversity summary JSON.
pub fn write_alpha_json<P: AsRef<Path>>(
    path: P,
    results: &[AlphaSampleResult],
    n_taxa: usize,
) -> io::Result<()> {
    let mut w = open_writer(path)?;
    let n = results.len();
    let mean_s = if n > 0 {
        results.iter().map(|r| r.observed_richness as f64).sum::<f64>() / (n as f64)
    } else {
        0.0
    };
    let mean_h = if n > 0 {
        results.iter().map(|r| r.shannon_ln).sum::<f64>() / (n as f64)
    } else {
        0.0
    };
    let mean_simp = if n > 0 {
        results.iter().map(|r| r.simpson_1_minus_d).sum::<f64>() / (n as f64)
    } else {
        0.0
    };
    writeln!(w, "{{")?;
    writeln!(w, "  \"n_samples\": {n},")?;
    writeln!(w, "  \"n_taxa\": {n_taxa},")?;
    writeln!(w, "  \"mean_observed_richness\": {},", json_f64(mean_s))?;
    writeln!(w, "  \"mean_shannon_ln\": {},", json_f64(mean_h))?;
    writeln!(w, "  \"mean_simpson_1_minus_d\": {},", json_f64(mean_simp))?;
    writeln!(w, "  \"samples\": [")?;
    for (i, r) in results.iter().enumerate() {
        let comma = if i + 1 < n { "," } else { "" };
        writeln!(
            w,
            "    {{\"sample\": {}, \"observed_richness\": {}, \"total_counts\": {}, \"shannon_ln\": {}, \"shannon_log2\": {}, \"effective_species\": {}, \"simpson_1_minus_d\": {}, \"inv_simpson\": {}, \"pielou_evenness\": {}, \"chao1\": {}, \"chao1_var\": {}, \"chao1_ci_low\": {}, \"chao1_ci_high\": {}, \"ace\": {}, \"fisher_alpha\": {}, \"berger_parker\": {}, \"goods_coverage\": {}, \"f1\": {}, \"f2\": {}}}{}",
            json_escape(&r.sample),
            r.observed_richness,
            json_f64(r.total_counts),
            json_f64(r.shannon_ln),
            json_f64(r.shannon_log2),
            json_f64(r.effective_species),
            json_f64(r.simpson_1_minus_d),
            json_f64(r.inv_simpson),
            r.pielou_evenness.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.chao1.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.chao1_var.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.chao1_ci_low.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.chao1_ci_high.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.ace.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.fisher_alpha.map(json_f64).unwrap_or_else(|| "null".to_string()),
            json_f64(r.berger_parker),
            r.goods_coverage.map(json_f64).unwrap_or_else(|| "null".to_string()),
            r.singletons_f1,
            r.doubletons_f2,
            comma
        )?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}
