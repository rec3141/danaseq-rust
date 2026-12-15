//! Pairwise beta-diversity distance matrices (Bray-Curtis, Jaccard, Ruzicka, Aitchison/CLR,
//! Jensen-Shannon, Hellinger, Cosine, Morisita-Horn, Euclidean) with parallel triangle computation.

use std::io::{self, Write};
use std::path::Path;
use std::thread;

use crate::io::{json_escape, json_f64, open_writer, CountTable, DistanceMatrix};

/// Supported beta-diversity distance/dissimilarity metrics.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BetaMetric {
    BrayCurtis,
    Jaccard,
    Ruzicka,
    Aitchison,
    Jsd,
    JsDiv,
    Hellinger,
    Cosine,
    MorisitaHorn,
    Euclidean,
}

impl BetaMetric {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "bray" | "bray-curtis" | "bray_curtis" | "bc" => Some(Self::BrayCurtis),
            "jaccard" | "jaccard-pa" | "jaccard_pa" => Some(Self::Jaccard),
            "ruzicka" | "jaccard-quant" | "jaccard_quant" | "quant-jaccard" => Some(Self::Ruzicka),
            "aitchison" | "clr" => Some(Self::Aitchison),
            "jsd" | "jensen-shannon" | "jensen_shannon" => Some(Self::Jsd),
            "js-div" | "js_div" | "jsdiv" | "jensen-shannon-div" => Some(Self::JsDiv),
            "hellinger" => Some(Self::Hellinger),
            "cosine" => Some(Self::Cosine),
            "morisita-horn" | "morisita_horn" | "horn" | "mh" => Some(Self::MorisitaHorn),
            "euclidean" | "euclid" => Some(Self::Euclidean),
            _ => None,
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::BrayCurtis => "bray-curtis",
            Self::Jaccard => "jaccard",
            Self::Ruzicka => "ruzicka",
            Self::Aitchison => "aitchison",
            Self::Jsd => "jsd",
            Self::JsDiv => "js-div",
            Self::Hellinger => "hellinger",
            Self::Cosine => "cosine",
            Self::MorisitaHorn => "morisita-horn",
            Self::Euclidean => "euclidean",
        }
    }
}

/// Zero-handling strategy for compositional CLR / Aitchison transforms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZeroMethod {
    Pseudocount,
    Multiplicative,
}

impl ZeroMethod {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "pseudocount" | "pseudo" | "add" => Some(Self::Pseudocount),
            "multiplicative" | "mult" | "multrepl" => Some(Self::Multiplicative),
            _ => None,
        }
    }
}

/// Options for computing beta-diversity distances.
#[derive(Clone, Debug)]
pub struct BetaConfig {
    pub metric: BetaMetric,
    pub pseudocount: f64,
    pub zero_method: ZeroMethod,
    pub threads: usize,
}

impl Default for BetaConfig {
    fn default() -> Self {
        Self {
            metric: BetaMetric::BrayCurtis,
            // 0.0 selects the zero-method default (0.5 count pseudocount or 1/D^2 multiplicative delta).
            pseudocount: 0.0,
            zero_method: ZeroMethod::Pseudocount,
            threads: 1,
        }
    }
}

/// Summary statistics over all upper-triangle pairwise distances.
#[derive(Clone, Debug)]
pub struct BetaSummary {
    pub metric: String,
    pub n_samples: usize,
    pub n_taxa: usize,
    pub n_pairs: usize,
    pub min: f64,
    pub max: f64,
    pub mean: f64,
    pub median: f64,
    pub std_dev: f64,
    pub p05: f64,
    pub p95: f64,
}

/// Compute centered log-ratio (CLR) sample-major matrix (`n_samples * n_taxa`).
pub fn compute_clr_matrix(
    table: &CountTable,
    pseudocount: f64,
    zero_method: ZeroMethod,
) -> Vec<f64> {
    let ns = table.n_samples();
    let nt = table.n_taxa();
    let mut clr = vec![0.0_f64; ns * nt];
    if nt == 0 || ns == 0 {
        return clr;
    }
    let explicit_pc = if pseudocount > 0.0 && pseudocount.is_finite() {
        Some(pseudocount)
    } else {
        None
    };
    let inv_nt = 1.0 / (nt as f64);

    for s in 0..ns {
        let src = table.sample_slice(s);
        let dst = &mut clr[s * nt..(s + 1) * nt];
        match zero_method {
            ZeroMethod::Pseudocount => {
                let pc = explicit_pc.unwrap_or(0.5);
                let mut mean_ln = 0.0_f64;
                for t in 0..nt {
                    let lv = (src[t].max(0.0) + pc).ln();
                    dst[t] = lv;
                    mean_ln += lv;
                }
                mean_ln *= inv_nt;
                for v in dst.iter_mut() {
                    *v -= mean_ln;
                }
            }
            ZeroMethod::Multiplicative => {
                let sum: f64 = src.iter().map(|&x| x.max(0.0)).sum();
                if sum <= 0.0 {
                    // Uniform fallback yields all-zero CLR vector.
                    continue;
                }
                let inv_sum = 1.0 / sum;
                let mut n_zeros = 0usize;
                for &x in src {
                    if x <= 0.0 {
                        n_zeros += 1;
                    }
                }
                if n_zeros == 0 {
                    let mut mean_ln = 0.0_f64;
                    for t in 0..nt {
                        let lv = (src[t] * inv_sum).ln();
                        dst[t] = lv;
                        mean_ln += lv;
                    }
                    mean_ln *= inv_nt;
                    for v in dst.iter_mut() {
                        *v -= mean_ln;
                    }
                } else if n_zeros == nt {
                    continue;
                } else {
                    // Martin-Fernandez (2003) multiplicative zero replacement on proportions.
                    // Defaults to delta = 1 / D^2 (matching scikit-bio) unless a positive proportion delta is given.
                    let default_delta = 1.0 / ((nt as f64) * (nt as f64));
                    let raw_delta = explicit_pc.unwrap_or(default_delta);
                    let max_delta = 0.5 / (n_zeros as f64);
                    let delta = raw_delta.min(max_delta).max(1e-12);
                    let scale = 1.0 - (n_zeros as f64) * delta;
                    let ln_delta = delta.ln();
                    let mut mean_ln = 0.0_f64;
                    for t in 0..nt {
                        let lv = if src[t] <= 0.0 {
                            ln_delta
                        } else {
                            (src[t] * inv_sum * scale).ln()
                        };
                        dst[t] = lv;
                        mean_ln += lv;
                    }
                    mean_ln *= inv_nt;
                    for v in dst.iter_mut() {
                        *v -= mean_ln;
                    }
                }
            }
        }
    }
    clr
}

/// Precomputed per-sample representation tailored to each beta-diversity metric.
enum PreparedSamples {
    BrayOrRuzicka {
        data: Vec<f64>,
        sums: Vec<f64>,
        nt: usize,
    },
    JaccardBits {
        bits: Vec<u64>,
        popcounts: Vec<u32>,
        words_per_sample: usize,
    },
    DenseEuclidean {
        data: Vec<f64>,
        nt: usize,
    },
    JsdProps {
        props: Vec<f64>,
        entropies: Vec<f64>,
        sums_zero: Vec<bool>,
        nt: usize,
    },
    UnitDot {
        unit: Vec<f64>,
        norms_zero: Vec<bool>,
        nt: usize,
    },
    Morisita {
        props: Vec<f64>,
        simpson_d: Vec<f64>,
        sums_zero: Vec<bool>,
        nt: usize,
    },
}

fn prepare_samples(table: &CountTable, cfg: &BetaConfig) -> PreparedSamples {
    let ns = table.n_samples();
    let nt = table.n_taxa();
    match cfg.metric {
        BetaMetric::BrayCurtis | BetaMetric::Ruzicka => {
            let mut sums = vec![0.0_f64; ns];
            for s in 0..ns {
                sums[s] = table.sample_slice(s).iter().copied().sum();
            }
            PreparedSamples::BrayOrRuzicka {
                data: table.data.clone(),
                sums,
                nt,
            }
        }
        BetaMetric::Jaccard => {
            let words = (nt + 63) / 64;
            let mut bits = vec![0u64; ns * words];
            let mut popcounts = vec![0u32; ns];
            for s in 0..ns {
                let slice = table.sample_slice(s);
                let base = s * words;
                let mut pc = 0u32;
                for (t, &v) in slice.iter().enumerate() {
                    if v > 0.0 {
                        bits[base + (t >> 6)] |= 1u64 << (t & 63);
                        pc += 1;
                    }
                }
                popcounts[s] = pc;
            }
            PreparedSamples::JaccardBits {
                bits,
                popcounts,
                words_per_sample: words,
            }
        }
        BetaMetric::Aitchison => {
            let clr = compute_clr_matrix(table, cfg.pseudocount, cfg.zero_method);
            PreparedSamples::DenseEuclidean { data: clr, nt }
        }
        BetaMetric::Euclidean => PreparedSamples::DenseEuclidean {
            data: table.data.clone(),
            nt,
        },
        BetaMetric::Hellinger => {
            let mut data = vec![0.0_f64; ns * nt];
            for s in 0..ns {
                let src = table.sample_slice(s);
                let sum: f64 = src.iter().copied().sum();
                if sum > 0.0 {
                    let inv = 1.0 / sum;
                    let dst = &mut data[s * nt..(s + 1) * nt];
                    for t in 0..nt {
                        dst[t] = (src[t] * inv).max(0.0).sqrt();
                    }
                }
            }
            PreparedSamples::DenseEuclidean { data, nt }
        }
        BetaMetric::Jsd | BetaMetric::JsDiv => {
            let mut props = vec![0.0_f64; ns * nt];
            let mut entropies = vec![0.0_f64; ns];
            let mut sums_zero = vec![false; ns];
            for s in 0..ns {
                let src = table.sample_slice(s);
                let sum: f64 = src.iter().copied().sum();
                if sum <= 0.0 {
                    sums_zero[s] = true;
                    continue;
                }
                let inv = 1.0 / sum;
                let dst = &mut props[s * nt..(s + 1) * nt];
                let mut h = 0.0_f64;
                for t in 0..nt {
                    let p = src[t] * inv;
                    dst[t] = p;
                    if p > 0.0 {
                        h -= p * p.ln();
                    }
                }
                entropies[s] = h;
            }
            PreparedSamples::JsdProps {
                props,
                entropies,
                sums_zero,
                nt,
            }
        }
        BetaMetric::Cosine => {
            let mut unit = vec![0.0_f64; ns * nt];
            let mut norms_zero = vec![false; ns];
            for s in 0..ns {
                let src = table.sample_slice(s);
                let norm_sq: f64 = src.iter().map(|&x| x * x).sum();
                if norm_sq <= 0.0 {
                    norms_zero[s] = true;
                    continue;
                }
                let inv_norm = 1.0 / norm_sq.sqrt();
                let dst = &mut unit[s * nt..(s + 1) * nt];
                for t in 0..nt {
                    dst[t] = src[t] * inv_norm;
                }
            }
            PreparedSamples::UnitDot {
                unit,
                norms_zero,
                nt,
            }
        }
        BetaMetric::MorisitaHorn => {
            let mut props = vec![0.0_f64; ns * nt];
            let mut simpson_d = vec![0.0_f64; ns];
            let mut sums_zero = vec![false; ns];
            for s in 0..ns {
                let src = table.sample_slice(s);
                let sum: f64 = src.iter().copied().sum();
                if sum <= 0.0 {
                    sums_zero[s] = true;
                    continue;
                }
                let inv = 1.0 / sum;
                let dst = &mut props[s * nt..(s + 1) * nt];
                let mut d_acc = 0.0_f64;
                for t in 0..nt {
                    let p = src[t] * inv;
                    dst[t] = p;
                    d_acc += p * p;
                }
                simpson_d[s] = d_acc;
            }
            PreparedSamples::Morisita {
                props,
                simpson_d,
                sums_zero,
                nt,
            }
        }
    }
}

#[inline]
fn pair_distance(prep: &PreparedSamples, metric: BetaMetric, i: usize, j: usize) -> f64 {
    match prep {
        PreparedSamples::BrayOrRuzicka { data, sums, nt } => {
            let denom = sums[i] + sums[j];
            if denom <= 0.0 {
                return 0.0;
            }
            let a = &data[i * nt..(i + 1) * nt];
            let b = &data[j * nt..(j + 1) * nt];
            let mut sum_min = 0.0_f64;
            for k in 0..*nt {
                let av = a[k];
                let bv = b[k];
                sum_min += if av < bv { av } else { bv };
            }
            match metric {
                BetaMetric::BrayCurtis => (1.0 - (2.0 * sum_min) / denom).clamp(0.0, 1.0),
                BetaMetric::Ruzicka => {
                    let sum_max = denom - sum_min;
                    if sum_max <= 0.0 {
                        0.0
                    } else {
                        (1.0 - sum_min / sum_max).clamp(0.0, 1.0)
                    }
                }
                _ => unreachable!(),
            }
        }
        PreparedSamples::JaccardBits {
            bits,
            popcounts,
            words_per_sample,
        } => {
            let w = *words_per_sample;
            let a = &bits[i * w..(i + 1) * w];
            let b = &bits[j * w..(j + 1) * w];
            let mut inter = 0u32;
            for k in 0..w {
                inter += (a[k] & b[k]).count_ones();
            }
            let union = popcounts[i] + popcounts[j] - inter;
            if union == 0 {
                0.0
            } else {
                1.0 - (inter as f64) / (union as f64)
            }
        }
        PreparedSamples::DenseEuclidean { data, nt } => {
            let a = &data[i * nt..(i + 1) * nt];
            let b = &data[j * nt..(j + 1) * nt];
            let mut acc = 0.0_f64;
            for k in 0..*nt {
                let d = a[k] - b[k];
                acc += d * d;
            }
            acc.sqrt()
        }
        PreparedSamples::JsdProps {
            props,
            entropies,
            sums_zero,
            nt,
        } => {
            if sums_zero[i] && sums_zero[j] {
                return 0.0;
            }
            if sums_zero[i] || sums_zero[j] {
                let div = std::f64::consts::LN_2;
                return if metric == BetaMetric::Jsd {
                    div.sqrt()
                } else {
                    div
                };
            }
            let a = &props[i * nt..(i + 1) * nt];
            let b = &props[j * nt..(j + 1) * nt];
            let mut hm = 0.0_f64;
            for k in 0..*nt {
                let m = 0.5 * (a[k] + b[k]);
                if m > 0.0 {
                    hm -= m * m.ln();
                }
            }
            let div = (hm - 0.5 * (entropies[i] + entropies[j])).max(0.0);
            if metric == BetaMetric::Jsd {
                div.sqrt()
            } else {
                div
            }
        }
        PreparedSamples::UnitDot {
            unit,
            norms_zero,
            nt,
        } => {
            if norms_zero[i] && norms_zero[j] {
                return 0.0;
            }
            if norms_zero[i] || norms_zero[j] {
                return 1.0;
            }
            let a = &unit[i * nt..(i + 1) * nt];
            let b = &unit[j * nt..(j + 1) * nt];
            let mut dot = 0.0_f64;
            for k in 0..*nt {
                dot += a[k] * b[k];
            }
            (1.0 - dot).clamp(0.0, 2.0)
        }
        PreparedSamples::Morisita {
            props,
            simpson_d,
            sums_zero,
            nt,
        } => {
            if sums_zero[i] && sums_zero[j] {
                return 0.0;
            }
            if sums_zero[i] || sums_zero[j] {
                return 1.0;
            }
            let denom = simpson_d[i] + simpson_d[j];
            if denom <= 0.0 {
                return 0.0;
            }
            let a = &props[i * nt..(i + 1) * nt];
            let b = &props[j * nt..(j + 1) * nt];
            let mut dot = 0.0_f64;
            for k in 0..*nt {
                dot += a[k] * b[k];
            }
            (1.0 - (2.0 * dot) / denom).clamp(0.0, 1.0)
        }
    }
}

/// Compute exact symmetric pairwise beta-diversity distance matrix across all samples.
pub fn compute_beta_matrix(table: &CountTable, cfg: &BetaConfig) -> DistanceMatrix {
    let ns = table.n_samples();
    let mut values = vec![0.0_f64; ns * ns];
    if ns <= 1 {
        return DistanceMatrix {
            samples: table.samples.clone(),
            values,
        };
    }

    let prep = prepare_samples(table, cfg);
    let n_threads = cfg.threads.max(1).min(ns);
    let metric = cfg.metric;

    if n_threads <= 1 || ns < 8 {
        for i in 0..ns {
            for j in (i + 1)..ns {
                let d = pair_distance(&prep, metric, i, j);
                values[i * ns + j] = d;
                values[j * ns + i] = d;
            }
        }
    } else {
        // Row-strided upper-triangle partitioning balances pair counts across threads.
        let prep_ref = &prep;
        let parts: Vec<Vec<(usize, usize, f64)>> = thread::scope(|scope| {
            let mut handles = Vec::with_capacity(n_threads);
            for tid in 0..n_threads {
                handles.push(scope.spawn(move || {
                    let mut local = Vec::new();
                    let mut i = tid;
                    while i < ns {
                        for j in (i + 1)..ns {
                            let d = pair_distance(prep_ref, metric, i, j);
                            local.push((i, j, d));
                        }
                        i += n_threads;
                    }
                    local
                }));
            }
            handles
                .into_iter()
                .map(|h| h.join().expect("beta worker panicked"))
                .collect()
        });

        for chunk in parts {
            for (i, j, d) in chunk {
                values[i * ns + j] = d;
                values[j * ns + i] = d;
            }
        }
    }

    DistanceMatrix {
        samples: table.samples.clone(),
        values,
    }
}

/// Summarize upper-triangle pairwise distances.
pub fn summarize_beta(
    dist: &DistanceMatrix,
    metric: BetaMetric,
    n_taxa: usize,
) -> BetaSummary {
    let n = dist.n();
    let mut pairs = Vec::with_capacity(n * n.saturating_sub(1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push(dist.get(i, j));
        }
    }
    let n_pairs = pairs.len();
    if n_pairs == 0 {
        return BetaSummary {
            metric: metric.as_str().to_string(),
            n_samples: n,
            n_taxa,
            n_pairs: 0,
            min: 0.0,
            max: 0.0,
            mean: 0.0,
            median: 0.0,
            std_dev: 0.0,
            p05: 0.0,
            p95: 0.0,
        };
    }
    pairs.sort_by(|a, b| a.total_cmp(b));
    let mean = pairs.iter().sum::<f64>() / (n_pairs as f64);
    let var = pairs.iter().map(|&x| (x - mean) * (x - mean)).sum::<f64>() / (n_pairs as f64);
    let quant = |q: f64| -> f64 {
        let pos = q * ((n_pairs - 1) as f64);
        let lo = pos.floor() as usize;
        let hi = pos.ceil() as usize;
        let frac = pos - (lo as f64);
        pairs[lo] * (1.0 - frac) + pairs[hi] * frac
    };
    BetaSummary {
        metric: metric.as_str().to_string(),
        n_samples: n,
        n_taxa,
        n_pairs,
        min: pairs[0],
        max: pairs[n_pairs - 1],
        mean,
        median: quant(0.5),
        std_dev: var.sqrt(),
        p05: quant(0.05),
        p95: quant(0.95),
    }
}

/// Write beta-diversity summary JSON.
pub fn write_beta_json<P: AsRef<Path>>(path: P, s: &BetaSummary) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(w, "{{")?;
    writeln!(w, "  \"metric\": {},", json_escape(&s.metric))?;
    writeln!(w, "  \"n_samples\": {},", s.n_samples)?;
    writeln!(w, "  \"n_taxa\": {},", s.n_taxa)?;
    writeln!(w, "  \"n_pairs\": {},", s.n_pairs)?;
    writeln!(w, "  \"min\": {},", json_f64(s.min))?;
    writeln!(w, "  \"max\": {},", json_f64(s.max))?;
    writeln!(w, "  \"mean\": {},", json_f64(s.mean))?;
    writeln!(w, "  \"median\": {},", json_f64(s.median))?;
    writeln!(w, "  \"std_dev\": {},", json_f64(s.std_dev))?;
    writeln!(w, "  \"p05\": {},", json_f64(s.p05))?;
    writeln!(w, "  \"p95\": {}", json_f64(s.p95))?;
    writeln!(w, "}}")?;
    w.flush()
}
