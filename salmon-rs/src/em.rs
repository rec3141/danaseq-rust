//! Equivalence-class Expectation-Maximization (EM) and Variational Bayes EM (VBEM),
//! empirical FLD effective-length computation, and fragment GC-bias adjustment.

pub const MAX_FRAG_LEN: usize = 1500;
pub const GC_BINS: usize = 25;
pub const DEFAULT_FLD_MEAN: f64 = 250.0;
pub const DEFAULT_FLD_SD: f64 = 25.0;

/// Configuration for the EM/VBEM quantification solver.
#[derive(Clone, Debug)]
pub struct EmConfig {
    pub max_iters: usize,
    pub tol: f64,
    pub vbem: bool,
    pub vb_prior: f64,
    /// When false (default, matching Salmon), `vb_prior` is multiplied by transcript effective length.
    pub per_transcript_prior: bool,
    pub gc_bias: bool,
    /// Prior mean fragment length used for single-end libraries and low-count PE fallback (Salmon `--fldMean`).
    pub fld_mean_prior: f64,
    /// Prior fragment length SD used for single-end libraries and low-count PE fallback (Salmon `--fldSD`).
    pub fld_sd_prior: f64,
}

impl Default for EmConfig {
    fn default() -> Self {
        Self {
            max_iters: 200,
            tol: 1e-6,
            vbem: false,
            vb_prior: 0.01,
            per_transcript_prior: false,
            gc_bias: false,
            fld_mean_prior: DEFAULT_FLD_MEAN,
            fld_sd_prior: DEFAULT_FLD_SD,
        }
    }
}

/// Output of the EM/VBEM solver.
pub struct EmResult {
    pub eff_lengths: Vec<f64>,
    pub num_reads: Vec<f64>,
    pub tpm: Vec<f64>,
    pub iters: usize,
    pub converged: bool,
    pub final_delta: f64,
    pub gc_weights: [f64; GC_BINS],
}

/// Maps a GC fraction in `[0.0, 1.0]` to a bin index in `0..GC_BINS`.
#[inline]
pub fn gc_to_bin(gc: f32) -> usize {
    let clamped = gc.clamp(0.0, 1.0);
    let idx = (clamped * GC_BINS as f32).floor() as usize;
    idx.min(GC_BINS - 1)
}

/// Computes the digamma function `psi(x)` for `x > 0` to `< 1e-13` relative accuracy.
#[inline]
pub fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 8.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result
        + x.ln()
        - 0.5 * inv
        - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 / 240.0)))
}

/// Computes empirical FLD summary `(mean, sd)` from a fragment-length histogram.
pub fn fld_mean_sd(fld_hist: &[u64], fallback_mean: f64, fallback_sd: f64) -> (f64, f64, u64) {
    let mut n = 0u64;
    let mut sum = 0.0f64;
    for (len, &cnt) in fld_hist.iter().enumerate() {
        if cnt > 0 {
            n += cnt;
            sum += (len as f64) * (cnt as f64);
        }
    }
    if n < 10 {
        return (fallback_mean, fallback_sd, n);
    }
    let mean = sum / (n as f64);
    let mut var_sum = 0.0f64;
    for (len, &cnt) in fld_hist.iter().enumerate() {
        if cnt > 0 {
            let d = (len as f64) - mean;
            var_sum += d * d * (cnt as f64);
        }
    }
    let sd = (var_sum / (n as f64)).sqrt();
    (mean, sd, n)
}

/// Computes per-transcript effective lengths from transcript lengths and either the empirical FLD
/// or Salmon's truncated Gaussian prior `(mean_fld, sd_fld)` when `< 10` paired fragments are observed.
pub fn compute_effective_lengths(
    tx_lengths: &[u32],
    fld_hist: &[u64],
    mean_fld: f64,
    sd_fld: f64,
) -> Vec<f64> {
    let max_l = fld_hist.len().saturating_sub(1);
    let mut cum_n = vec![0u64; max_l + 1];
    let mut cum_sum = vec![0.0f64; max_l + 1];
    let mut running_n = 0u64;
    let mut running_s = 0.0f64;
    for l in 0..=max_l {
        running_n += fld_hist[l];
        running_s += (l as f64) * (fld_hist[l] as f64);
        cum_n[l] = running_n;
        cum_sum[l] = running_s;
    }

    // Precompute truncated discrete Gaussian FLD prior when empirical FLD has < 10 observations.
    let prior_max_l = ((mean_fld + 5.0 * sd_fld.max(0.0)).ceil() as usize).min(MAX_FRAG_LEN);
    let (prior_cum_w, prior_cum_ws) = if running_n < 10 && sd_fld > 0.0 && prior_max_l >= 1 {
        let mut cw = vec![0.0f64; prior_max_l + 1];
        let mut cws = vec![0.0f64; prior_max_l + 1];
        let inv_2s2 = 0.5 / (sd_fld * sd_fld);
        let mut rw = 0.0f64;
        let mut rws = 0.0f64;
        for l in 1..=prior_max_l {
            let d = (l as f64) - mean_fld;
            let w = (-d * d * inv_2s2).exp();
            rw += w;
            rws += (l as f64) * w;
            cw[l] = rw;
            cws[l] = rws;
        }
        (cw, cws)
    } else {
        (Vec::new(), Vec::new())
    };
    let prior_total_w = prior_cum_w.last().copied().unwrap_or(0.0);

    let mut eff = Vec::with_capacity(tx_lengths.len());
    for &len_u32 in tx_lengths {
        let len = len_u32 as f64;
        let val = if running_n >= 10 {
            let l_idx = len_u32 as usize;
            if l_idx > max_l {
                (len - mean_fld + 1.0).max(1.0)
            } else {
                let c = cum_n[l_idx];
                let frac = (c as f64) / (running_n as f64);
                if frac > 1e-3 && c > 0 {
                    let trunc_mean = cum_sum[l_idx] / (c as f64);
                    (len - trunc_mean + 1.0).max(1.0)
                } else {
                    len.max(1.0)
                }
            }
        } else if prior_total_w > 0.0 {
            let l_idx = len_u32 as usize;
            if l_idx > prior_max_l {
                (len - mean_fld + 1.0).max(1.0)
            } else {
                let w = prior_cum_w[l_idx];
                let frac = w / prior_total_w;
                if frac > 1e-3 && w > 0.0 {
                    let trunc_mean = prior_cum_ws[l_idx] / w;
                    (len - trunc_mean + 1.0).max(1.0)
                } else {
                    len.max(1.0)
                }
            }
        } else if len >= mean_fld {
            (len - mean_fld + 1.0).max(1.0)
        } else {
            len.max(1.0)
        };
        eff.push(val);
    }
    eff
}

/// Estimates per-GC-bin fragment bias multipliers from observed fragment GC vs expressed target GC.
fn compute_gc_weights(
    tx_gc: &[f32],
    base_eff: &[f64],
    expressed: &[bool],
    obs_gc: &[u64; GC_BINS],
) -> [f64; GC_BINS] {
    let total_obs: u64 = obs_gc.iter().sum();
    if total_obs < 100 {
        return [1.0; GC_BINS];
    }

    let mut exp_bin = [0.0f64; GC_BINS];
    let mut exp_total = 0.0f64;
    for i in 0..tx_gc.len() {
        if expressed[i] {
            let b = gc_to_bin(tx_gc[i]);
            exp_bin[b] += base_eff[i];
            exp_total += base_eff[i];
        }
    }
    if exp_total <= 0.0 {
        for i in 0..tx_gc.len() {
            let b = gc_to_bin(tx_gc[i]);
            exp_bin[b] += base_eff[i];
            exp_total += base_eff[i];
        }
    }
    if exp_total <= 0.0 {
        return [1.0; GC_BINS];
    }

    let prior_strength = 25.0f64;
    let mut weights = [1.0f64; GC_BINS];
    let mut norm_num = 0.0f64;
    for b in 0..GC_BINS {
        let e_frac = exp_bin[b] / exp_total;
        if e_frac > 1e-6 {
            let o_smooth = (obs_gc[b] as f64 + prior_strength * e_frac)
                / (total_obs as f64 + prior_strength);
            let ratio = (o_smooth / e_frac).clamp(0.2, 5.0);
            weights[b] = ratio;
            norm_num += e_frac * ratio;
        }
    }
    if norm_num > 0.0 {
        for w in &mut weights {
            *w /= norm_num;
        }
    }
    weights
}

/// Runs equivalence-class EM or VBEM and computes `NumReads` and `TPM` with exact mass conservation.
pub fn run_em(
    tx_lengths: &[u32],
    tx_gc: &[f32],
    eq_classes: &[(Vec<u32>, u64)],
    fld_hist: &[u64],
    mean_fld: f64,
    sd_fld: f64,
    obs_gc: &[u64; GC_BINS],
    cfg: &EmConfig,
) -> EmResult {
    let n_tx = tx_lengths.len();
    let base_eff = compute_effective_lengths(tx_lengths, fld_hist, mean_fld, sd_fld);

    // Initialize transcript counts by uniform fractional split over each equivalence class.
    let mut alpha = vec![0.0f64; n_tx];
    let mut expressed = vec![false; n_tx];
    let mut total_frags = 0u64;

    for (txs, count) in eq_classes {
        if txs.is_empty() || *count == 0 {
            continue;
        }
        total_frags += *count;
        let share = (*count as f64) / (txs.len() as f64);
        for &tid in txs {
            let idx = tid as usize;
            alpha[idx] += share;
            expressed[idx] = true;
        }
    }

    let gc_weights = if cfg.gc_bias {
        compute_gc_weights(tx_gc, &base_eff, &expressed, obs_gc)
    } else {
        [1.0; GC_BINS]
    };

    let mut eff_lengths = Vec::with_capacity(n_tx);
    for i in 0..n_tx {
        let w = if cfg.gc_bias {
            gc_weights[gc_to_bin(tx_gc[i])]
        } else {
            1.0
        };
        eff_lengths.push((base_eff[i] * w).max(1.0));
    }

    if total_frags == 0 || eq_classes.is_empty() {
        return EmResult {
            eff_lengths,
            num_reads: vec![0.0; n_tx],
            tpm: vec![0.0; n_tx],
            iters: 0,
            converged: true,
            final_delta: 0.0,
            gc_weights,
        };
    }

    let mut inv_eff = Vec::with_capacity(n_tx);
    for &el in &eff_lengths {
        inv_eff.push(1.0 / el);
    }

    let mut theta = vec![0.0f64; n_tx];
    let mut next_alpha = vec![0.0f64; n_tx];

    let max_iters = cfg.max_iters.max(1);
    let mut iters_run = 0usize;
    let mut converged = false;
    let mut final_delta = 0.0f64;

    // Pre-collect indices of active transcripts so each iteration touches only expressed targets.
    let active_ids: Vec<usize> = (0..n_tx).filter(|&i| expressed[i]).collect();

    for iter in 1..=max_iters {
        iters_run = iter;

        if cfg.vbem {
            let base_prior = cfg.vb_prior.max(1e-6);
            for &i in &active_ids {
                let prior = if cfg.per_transcript_prior {
                    base_prior
                } else {
                    (base_prior * eff_lengths[i]).max(1e-6)
                };
                let a = alpha[i] + prior;
                theta[i] = digamma(a).exp() * inv_eff[i];
            }
        } else {
            for &i in &active_ids {
                theta[i] = alpha[i] * inv_eff[i];
            }
        }

        for &i in &active_ids {
            next_alpha[i] = 0.0;
        }

        for (txs, count) in eq_classes {
            if txs.is_empty() || *count == 0 {
                continue;
            }
            let c = *count as f64;
            if txs.len() == 1 {
                next_alpha[txs[0] as usize] += c;
                continue;
            }
            let mut denom = 0.0f64;
            for &tid in txs {
                denom += theta[tid as usize];
            }
            if denom > 0.0 {
                let scale = c / denom;
                for &tid in txs {
                    let idx = tid as usize;
                    next_alpha[idx] += theta[idx] * scale;
                }
            } else {
                let share = c / (txs.len() as f64);
                for &tid in txs {
                    next_alpha[tid as usize] += share;
                }
            }
        }

        let mut max_delta = 0.0f64;
        for &i in &active_ids {
            let diff = (next_alpha[i] - alpha[i]).abs();
            let rel = diff / next_alpha[i].max(1.0);
            if rel > max_delta {
                max_delta = rel;
            }
            alpha[i] = next_alpha[i];
        }

        final_delta = max_delta;
        if max_delta < cfg.tol {
            converged = true;
            break;
        }
    }

    // Compute exact TPM normalized to 1,000,000.0 over effective lengths.
    let mut tpm = vec![0.0f64; n_tx];
    let mut total_rate = 0.0f64;
    for &i in &active_ids {
        total_rate += alpha[i] * inv_eff[i];
    }
    if total_rate > 0.0 {
        let scale = 1_000_000.0 / total_rate;
        for &i in &active_ids {
            tpm[i] = alpha[i] * inv_eff[i] * scale;
        }
    }

    EmResult {
        eff_lengths,
        num_reads: alpha,
        tpm,
        iters: iters_run,
        converged,
        final_delta,
        gc_weights,
    }
}
