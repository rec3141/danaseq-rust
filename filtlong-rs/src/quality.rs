//! Exact Phred error-probability scoring, drift-free sliding-window quality,
//! Filtlong composite read scoring, and Nanopore QC statistics.

use std::sync::OnceLock;

/// Fixed-point scaling factor (`1e12`) for exact, drift-free `u64` sliding-window sums.
/// Up to 18 Mbp of Q0 bases fit in a `u64` without overflow.
const ERR_FP_SCALE: f64 = 1_000_000_000_000.0;

/// Half-length constant in Filtlong's hyperbolic length score: `100 * L / (L + 5000)`.
const FILTLONG_HALF_LENGTH: f64 = 5000.0;

/// Mean error rate threshold for Flye `--nano-hq` (5% error = Q13.0103).
pub const NANO_HQ_MAX_ERR: f64 = 0.05;

/// Precomputed Phred+33 lookup table for error probability `10^(-Q/10)`.
pub struct PhredLut {
    /// Fixed-point (`round(10^(-Q/10) * 1e12)`) per-base error probability.
    pub err_fp: [u64; 256],
}

static PHRED_LUT: OnceLock<PhredLut> = OnceLock::new();

#[inline]
pub fn phred_lut() -> &'static PhredLut {
    PHRED_LUT.get_or_init(|| {
        let mut err_fp = [ERR_FP_SCALE as u64; 256];
        for b in 0..256usize {
            let q = if b < 33 { 0 } else { (b - 33).min(93) };
            let p_err = 10.0_f64.powf(-(q as f64) / 10.0);
            err_fp[b] = (p_err * ERR_FP_SCALE).round() as u64;
        }
        PhredLut { err_fp }
    })
}

/// Convert mean per-base error probability to exact Phred Q score (`-10 * log10(p_err)`).
#[inline]
pub fn err_to_phred(mean_err: f64) -> f64 {
    if mean_err <= 5.011_872_336_272_722e-10 {
        93.0
    } else if mean_err >= 1.0 {
        0.0
    } else {
        -10.0 * mean_err.log10()
    }
}

/// Per-read exact quality metrics computed in a single linear pass over the quality string.
#[derive(Debug, Clone, Copy)]
pub struct ReadQualMetrics {
    /// Mean error probability `mean(10^(-Q_i / 10))`.
    pub mean_err: f64,
    /// Exact Phred mean quality `-10 * log10(mean_err)`.
    pub mean_phred_q: f64,
    /// Mean accuracy percentage `(1 - mean_err) * 100`.
    pub mean_acc: f64,
    /// Minimum sliding-window Phred quality `-10 * log10(max_window_err)`.
    pub min_window_phred_q: f64,
    /// Minimum sliding-window accuracy percentage `(1 - max_window_err) * 100`.
    pub min_window_acc: f64,
}

/// Compute exact Phred mean quality and minimum sliding-window quality in `O(L)`.
///
/// Uses fixed-point `u64` accumulation so sliding-window updates over ultra-long
/// Nanopore reads (>100 kbp) suffer zero floating-point cancellation drift.
#[inline]
pub fn compute_read_quality(qual: &[u8], window_size: usize) -> ReadQualMetrics {
    let len = qual.len();
    if len == 0 {
        return ReadQualMetrics {
            mean_err: 1.0,
            mean_phred_q: 0.0,
            mean_acc: 0.0,
            min_window_phred_q: 0.0,
            min_window_acc: 0.0,
        };
    }

    let lut = &phred_lut().err_fp;
    let mut total_fp: u128 = 0;

    let max_win_err = if window_size == 0 || len <= window_size {
        for &b in qual {
            total_fp += lut[b as usize] as u128;
        }
        (total_fp as f64) / ((len as f64) * ERR_FP_SCALE)
    } else {
        let mut wsum: u64 = 0;
        for &b in &qual[..window_size] {
            let v = lut[b as usize];
            wsum += v;
        }
        total_fp = wsum as u128;
        let mut max_wsum = wsum;
        let mut i = window_size;
        while i < len {
            let add = lut[qual[i] as usize];
            let sub = lut[qual[i - window_size] as usize];
            total_fp += add as u128;
            wsum = wsum + add - sub;
            if wsum > max_wsum {
                max_wsum = wsum;
            }
            i += 1;
        }
        (max_wsum as f64) / ((window_size as f64) * ERR_FP_SCALE)
    };

    let mean_err = (total_fp as f64) / ((len as f64) * ERR_FP_SCALE);
    let mean_phred_q = err_to_phred(mean_err);
    let mean_acc = ((1.0 - mean_err) * 100.0).clamp(0.0, 100.0);
    let min_window_phred_q = err_to_phred(max_win_err);
    let min_window_acc = ((1.0 - max_win_err) * 100.0).clamp(0.0, 100.0);

    ReadQualMetrics {
        mean_err,
        mean_phred_q,
        mean_acc,
        min_window_phred_q,
        min_window_acc,
    }
}

/// Compute exact Phred mean quality only (skipping sliding window) for `stats`/`validate`.
#[inline]
pub fn compute_mean_quality_only(qual: &[u8]) -> (f64, f64) {
    let len = qual.len();
    if len == 0 {
        return (1.0, 0.0);
    }
    let lut = &phred_lut().err_fp;
    let mut total_fp: u128 = 0;
    for &b in qual {
        total_fp += lut[b as usize] as u128;
    }
    let mean_err = (total_fp as f64) / ((len as f64) * ERR_FP_SCALE);
    (mean_err, err_to_phred(mean_err))
}

/// Filtlong composite score weights.
#[derive(Debug, Clone, Copy)]
pub struct ScoreWeights {
    pub length_weight: f64,
    pub mean_q_weight: f64,
    pub window_q_weight: f64,
}

impl Default for ScoreWeights {
    fn default() -> Self {
        Self {
            length_weight: 1.0,
            mean_q_weight: 1.0,
            window_q_weight: 1.0,
        }
    }
}

/// Compute Filtlong's length, mean-quality, window-quality, and final composite scores.
///
/// Mirrors Filtlong's normalization:
/// - `length_score = 100 * L / (L + 5000)`
/// - `mean_q_score = 100 * (mean_acc - min_acc) / (max_acc - min_acc)`
/// - `window_q_score = mean_q_score * (window_acc / mean_acc)`
/// - Weighted geometric mean of `(length_score, mean_q_score)` scaled by the
///   weighted window-quality penalty factor.
#[inline]
pub fn filtlong_composite_score(
    len: u32,
    mean_acc: f64,
    window_acc: f64,
    min_mean_acc: f64,
    max_mean_acc: f64,
    w: ScoreWeights,
) -> (f64, f64, f64, f64) {
    let l = len as f64;
    let length_score = 100.0 * l / (l + FILTLONG_HALF_LENGTH);

    let span = max_mean_acc - min_mean_acc;
    let mean_q_score = if span > 1e-12 {
        (100.0 * (mean_acc - min_mean_acc) / span).clamp(0.0, 100.0)
    } else {
        100.0
    };

    let window_ratio = if mean_acc > 1e-12 {
        (window_acc / mean_acc).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let window_q_score = mean_q_score * window_ratio;

    let wl = w.length_weight.max(0.0);
    let wm = w.mean_q_weight.max(0.0);
    let ww = w.window_q_weight.max(0.0);
    let lm_sum = wl + wm;
    let total_w = lm_sum + ww;

    let base_score = if lm_sum <= 0.0 {
        window_q_score
    } else if wl == 0.0 {
        mean_q_score
    } else if wm == 0.0 {
        length_score
    } else if length_score <= 0.0 || mean_q_score <= 0.0 {
        0.0
    } else {
        (length_score.powf(wl) * mean_q_score.powf(wm)).powf(1.0 / lm_sum)
    };

    let final_score = if total_w <= 0.0 || lm_sum <= 0.0 {
        base_score
    } else {
        let win_mult = (lm_sum + ww * window_ratio) / total_w;
        base_score * win_mult
    };

    (length_score, mean_q_score, window_q_score, final_score)
}

/// Standard Nanopore read-length histogram bin edges (bp).
pub const HIST_LABELS: [&str; 8] = [
    "<500",
    "500-999",
    "1k-2k",
    "2k-5k",
    "5k-10k",
    "10k-20k",
    "20k-50k",
    ">=50k",
];

#[inline]
pub fn length_hist_bin(len: usize) -> usize {
    if len < 500 {
        0
    } else if len < 1_000 {
        1
    } else if len < 2_000 {
        2
    } else if len < 5_000 {
        3
    } else if len < 10_000 {
        4
    } else if len < 20_000 {
        5
    } else if len < 50_000 {
        6
    } else {
        7
    }
}

/// Compact accumulator for Nanopore run QC summary statistics (stores only 8 bytes per read).
#[derive(Debug, Default, Clone)]
pub struct QcAccumulator {
    pub reads: u64,
    pub bases: u64,
    pub total_err_bases: f64,
    pub q10_reads: u64,
    pub q15_reads: u64,
    pub q20_reads: u64,
    pub q30_reads: u64,
    pub q10_bases: u64,
    pub q15_bases: u64,
    pub q20_bases: u64,
    pub q30_bases: u64,
    pub hist_reads: [u64; 8],
    pub hist_bases: [u64; 8],
    pub lengths: Vec<u32>,
    /// Per-read exact Phred Q stored scaled by 100 (`u16`, resolution 0.01 Q) for exact median Q.
    pub q_x100: Vec<u16>,
}

impl QcAccumulator {
    #[inline]
    pub fn record(&mut self, len: usize, mean_err: f64, mean_phred_q: f64) {
        self.reads += 1;
        let l64 = len as u64;
        self.bases += l64;
        self.total_err_bases += mean_err * (len as f64);

        if mean_phred_q >= 10.0 {
            self.q10_reads += 1;
            self.q10_bases += l64;
        }
        if mean_phred_q >= 15.0 {
            self.q15_reads += 1;
            self.q15_bases += l64;
        }
        if mean_phred_q >= 20.0 {
            self.q20_reads += 1;
            self.q20_bases += l64;
        }
        if mean_phred_q >= 30.0 {
            self.q30_reads += 1;
            self.q30_bases += l64;
        }

        let b = length_hist_bin(len);
        self.hist_reads[b] += 1;
        self.hist_bases[b] += l64;

        self.lengths.push(len.min(u32::MAX as usize) as u32);
        let q_scaled = (mean_phred_q * 100.0).round().clamp(0.0, 9300.0) as u16;
        self.q_x100.push(q_scaled);
    }

    pub fn finalize(mut self) -> QcSummary {
        if self.reads == 0 {
            return QcSummary::default();
        }

        self.lengths.sort_unstable();
        self.q_x100.sort_unstable();

        let n = self.lengths.len();
        let min_len = self.lengths[0] as u64;
        let max_len = self.lengths[n - 1] as u64;
        let mean_len = self.bases as f64 / self.reads as f64;
        let median_len = if n % 2 == 1 {
            self.lengths[n / 2] as f64
        } else {
            (self.lengths[n / 2 - 1] as f64 + self.lengths[n / 2] as f64) * 0.5
        };

        let half_bases = (self.bases + 1) / 2;
        let p90_bases = ((self.bases as f64) * 0.90).ceil() as u64;
        let mut cum = 0u64;
        let mut n50 = 0u64;
        let mut l50 = 0u64;
        let mut n90 = 0u64;
        for (idx, &l) in self.lengths.iter().rev().enumerate() {
            cum += l as u64;
            if n50 == 0 && cum >= half_bases {
                n50 = l as u64;
                l50 = (idx + 1) as u64;
            }
            if n90 == 0 && cum >= p90_bases {
                n90 = l as u64;
                break;
            }
        }

        // Base-weighted exact Phred mean Q across all bases in the dataset.
        let global_mean_err = if self.bases > 0 {
            self.total_err_bases / (self.bases as f64)
        } else {
            1.0
        };
        let mean_q = err_to_phred(global_mean_err);

        let median_q = if n % 2 == 1 {
            self.q_x100[n / 2] as f64 / 100.0
        } else {
            (self.q_x100[n / 2 - 1] as f64 + self.q_x100[n / 2] as f64) / 200.0
        };

        let r_f = self.reads as f64;
        let b_f = self.bases.max(1) as f64;

        QcSummary {
            reads: self.reads,
            bases: self.bases,
            min_length: min_len,
            max_length: max_len,
            mean_length: mean_len,
            median_length: median_len,
            n50,
            l50,
            n90,
            mean_q,
            median_q,
            q10_read_pct: 100.0 * self.q10_reads as f64 / r_f,
            q15_read_pct: 100.0 * self.q15_reads as f64 / r_f,
            q20_read_pct: 100.0 * self.q20_reads as f64 / r_f,
            q30_read_pct: 100.0 * self.q30_reads as f64 / r_f,
            q10_base_pct: 100.0 * self.q10_bases as f64 / b_f,
            q15_base_pct: 100.0 * self.q15_bases as f64 / b_f,
            q20_base_pct: 100.0 * self.q20_bases as f64 / b_f,
            q30_base_pct: 100.0 * self.q30_bases as f64 / b_f,
            hist_reads: self.hist_reads,
            hist_bases: self.hist_bases,
        }
    }
}

/// Finalized Nanopore run QC summary.
#[derive(Debug, Default, Clone)]
pub struct QcSummary {
    pub reads: u64,
    pub bases: u64,
    pub min_length: u64,
    pub max_length: u64,
    pub mean_length: f64,
    pub median_length: f64,
    pub n50: u64,
    pub l50: u64,
    pub n90: u64,
    pub mean_q: f64,
    pub median_q: f64,
    pub q10_read_pct: f64,
    pub q15_read_pct: f64,
    pub q20_read_pct: f64,
    pub q30_read_pct: f64,
    pub q10_base_pct: f64,
    pub q15_base_pct: f64,
    pub q20_base_pct: f64,
    pub q30_base_pct: f64,
    pub hist_reads: [u64; 8],
    pub hist_bases: [u64; 8],
}

impl QcSummary {
    pub fn to_json(&self, extra_valid: Option<bool>) -> String {
        let mut s = String::with_capacity(1024);
        s.push_str("{\n");
        if let Some(v) = extra_valid {
            s.push_str(&format!("  \"valid\": {},\n", v));
        }
        s.push_str(&format!("  \"reads\": {},\n", self.reads));
        s.push_str(&format!("  \"bases\": {},\n", self.bases));
        s.push_str(&format!("  \"min_length\": {},\n", self.min_length));
        s.push_str(&format!("  \"max_length\": {},\n", self.max_length));
        s.push_str(&format!("  \"mean_length\": {:.2},\n", self.mean_length));
        s.push_str(&format!("  \"median_length\": {:.1},\n", self.median_length));
        s.push_str(&format!("  \"n50\": {},\n", self.n50));
        s.push_str(&format!("  \"l50\": {},\n", self.l50));
        s.push_str(&format!("  \"n90\": {},\n", self.n90));
        s.push_str(&format!("  \"mean_q\": {:.3},\n", self.mean_q));
        s.push_str(&format!("  \"median_q\": {:.2},\n", self.median_q));
        s.push_str(&format!("  \"q10_read_pct\": {:.3},\n", self.q10_read_pct));
        s.push_str(&format!("  \"q15_read_pct\": {:.3},\n", self.q15_read_pct));
        s.push_str(&format!("  \"q20_read_pct\": {:.3},\n", self.q20_read_pct));
        s.push_str(&format!("  \"q30_read_pct\": {:.3},\n", self.q30_read_pct));
        s.push_str(&format!("  \"q10_base_pct\": {:.3},\n", self.q10_base_pct));
        s.push_str(&format!("  \"q15_base_pct\": {:.3},\n", self.q15_base_pct));
        s.push_str(&format!("  \"q20_base_pct\": {:.3},\n", self.q20_base_pct));
        s.push_str(&format!("  \"q30_base_pct\": {:.3},\n", self.q30_base_pct));
        s.push_str("  \"length_histogram\": {\n");
        for i in 0..8 {
            let comma = if i + 1 < 8 { "," } else { "" };
            s.push_str(&format!(
                "    \"{}\": {{\"reads\": {}, \"bases\": {}}}{}\n",
                HIST_LABELS[i], self.hist_reads[i], self.hist_bases[i], comma
            ));
        }
        s.push_str("  }\n");
        s.push('}');
        s
    }
}

/// Parse an integer count with optional metric suffixes (`k`, `kb`, `m`, `mb`, `g`, `gb`).
pub fn parse_bp_arg(raw: &str) -> Result<u64, String> {
    let s = raw.trim().to_ascii_lowercase();
    if s.is_empty() {
        return Err("empty numeric argument".to_string());
    }
    let (num_str, mult): (&str, f64) = if let Some(p) = s.strip_suffix("gb") {
        (p, 1e9)
    } else if let Some(p) = s.strip_suffix('g') {
        (p, 1e9)
    } else if let Some(p) = s.strip_suffix("mb") {
        (p, 1e6)
    } else if let Some(p) = s.strip_suffix('m') {
        (p, 1e6)
    } else if let Some(p) = s.strip_suffix("kb") {
        (p, 1e3)
    } else if let Some(p) = s.strip_suffix('k') {
        (p, 1e3)
    } else {
        (s.as_str(), 1.0)
    };
    if mult == 1.0 {
        num_str
            .parse::<u64>()
            .map_err(|_| format!("invalid integer bp value: '{raw}'"))
    } else {
        let v = num_str
            .parse::<f64>()
            .map_err(|_| format!("invalid bp value: '{raw}'"))?;
        if !v.is_finite() || v < 0.0 {
            return Err(format!("invalid negative/non-finite bp value: '{raw}'"));
        }
        Ok((v * mult).round() as u64)
    }
}
