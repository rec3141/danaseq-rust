//! Mathematical primitives: Lanczos `lgamma`, exact Negative Binomial (1-sample) and
//! diagonal `log1p` Gaussian/Mahalanobis (multi-sample) abundance likelihoods, and deterministic PRNG.

const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;

/// Lanczos approximation to `ln(Gamma(x))` for `x > 0` (double-precision accuracy).
#[inline]
pub fn lgamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = x.max(1e-12);
    if z < 0.5 {
        let s = (std::f64::consts::PI * z).sin().abs().max(1e-300);
        return std::f64::consts::PI.ln() - s.ln() - lgamma(1.0 - z);
    }
    let zm1 = z - 1.0;
    let mut sum = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        sum += c / (zm1 + i as f64);
    }
    let t = zm1 + 7.5;
    HALF_LN_2PI + (zm1 + 0.5) * t.ln() - t + sum.ln()
}

/// Exact Negative Binomial log-PMF (continuous extension via `lgamma`) for 1-sample depth `d >= 0`
/// given bin mean `mu > 0` and dispersion `r > 0` (variance = `mu + mu^2 / r`).
#[inline]
pub fn negbin_log_pmf(d: f64, mu: f64, r: f64) -> f64 {
    let d_c = d.max(0.0);
    let mu_c = mu.max(0.05);
    let r_c = r.max(1.0);
    let denom = r_c + mu_c;
    lgamma(d_c + r_c) - lgamma(r_c) - lgamma(d_c + 1.0)
        + r_c * (r_c / denom).ln()
        + d_c * (mu_c / denom).ln()
}

/// Computes an overdispersed Negative Binomial dispersion parameter `r` from a bin's
/// empirical depth mean and variance, clamped to a stable biological range.
#[inline]
pub fn estimate_nb_dispersion(mean: f64, emp_var: f64) -> f64 {
    let mu = mean.max(0.05);
    // Floor overdispersion at ~22% CV (alpha >= 0.05) so high-coverage genomes tolerate
    // assembly/GC coverage fluctuations without fragmenting.
    let excess_var = (emp_var - mu).max(0.05 * mu * mu + 0.25);
    (mu * mu / excess_var).clamp(2.0, 30.0)
}

/// Background 1-sample abundance log-likelihood representing an out-of-bin contig
/// ~3.2 standard deviations away from any bin's depth distribution.
#[inline]
pub fn negbin_background_ll(d: f64) -> f64 {
    let mu = d.max(0.5);
    let r = 12.0;
    negbin_log_pmf(d, mu, r) - 5.2
}

/// Prior variance and clamping bounds for multi-sample `log1p(depth)` diagonal Gaussian likelihood.
pub const MULTI_VAR_PRIOR: f64 = 0.14;
pub const MULTI_VAR_MIN: f64 = 0.08;
pub const MULTI_VAR_MAX: f64 = 0.55;
pub const MULTI_VAR_PRIOR_WEIGHT: f64 = 50_000.0;

/// Dimensionality scaling factor for multi-sample log-likelihoods so TNF and multi-sample
/// coverage remain well-balanced even for large sample counts (`S > 20`).
#[inline]
pub fn multi_sample_ll_scale(n_samples: usize) -> f64 {
    if n_samples <= 20 {
        1.0
    } else {
        (20.0 / (n_samples as f64)).sqrt()
    }
}

/// Multi-sample `log1p(depth)` diagonal Mahalanobis/Gaussian log-likelihood.
#[inline]
pub fn multi_sample_log_likelihood(
    log_depths: &[f32],
    bin_means: &[f32],
    bin_inv_2var: &[f32],
    bin_log_norm: f64,
    ll_scale: f64,
) -> f64 {
    let mut quad = 0.0f32;
    for s in 0..log_depths.len() {
        let d = log_depths[s] - bin_means[s];
        quad += d * d * bin_inv_2var[s];
    }
    ll_scale * (bin_log_norm - (quad as f64))
}

/// Background multi-sample abundance log-likelihood calibrated to the upper chi-square tail
/// (~99.5% quantile via Wilson-Hilferty approximation) under the prior variance.
#[inline]
pub fn multi_sample_background_ll(n_samples: usize) -> f64 {
    let s = n_samples.max(1) as f64;
    let ll_scale = multi_sample_ll_scale(n_samples);
    let log_norm = -0.5 * s * (2.0 * std::f64::consts::PI * MULTI_VAR_PRIOR).ln();
    let chi2_bg = s + 2.58 * (2.0 * s).sqrt() + 2.5;
    ll_scale * (log_norm - 0.5 * chi2_bg)
}

/// Computes `log(1 + max(0, d))` for a depth vector.
#[inline]
pub fn log1p_depth(d: f32) -> f32 {
    if d.is_finite() && d > 0.0 {
        (1.0 + d as f64).ln() as f32
    } else {
        0.0
    }
}

/// Computes cosine similarity and RMS L2 distance between two multi-sample `log1p(depth)` vectors.
pub fn depth_profile_similarity(a: &[f32], b: &[f32]) -> (f64, f64) {
    if a.is_empty() {
        return (1.0, 0.0);
    }
    let mut dot = 0.0f64;
    let mut na = 0.0f64;
    let mut nb = 0.0f64;
    let mut diff_sq = 0.0f64;
    for i in 0..a.len() {
        let va = a[i] as f64;
        let vb = b[i] as f64;
        dot += va * vb;
        na += va * va;
        nb += vb * vb;
        let d = va - vb;
        diff_sq += d * d;
    }
    let rms = (diff_sq / (a.len() as f64)).sqrt();
    let denom = (na * nb).sqrt();
    let cos = if denom > 1e-12 {
        (dot / denom).clamp(-1.0, 1.0)
    } else if na < 1e-12 && nb < 1e-12 {
        1.0
    } else {
        0.0
    };
    (cos, rms)
}

/// Deterministic SplitMix64 pseudo-random number generator.
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lgamma_and_negbin_peak() {
        // Gamma(6) = 120 -> ln(120) = 4.787491742782046
        assert!((lgamma(6.0) - 120.0f64.ln()).abs() < 1e-10);
        // Gamma(0.5) = sqrt(pi)
        assert!((lgamma(0.5) - 0.5 * std::f64::consts::PI.ln()).abs() < 1e-10);

        let ll_match = negbin_log_pmf(50.0, 50.0, 15.0);
        let ll_far = negbin_log_pmf(50.0, 10.0, 15.0);
        assert!(ll_match > ll_far + 5.0);
        assert!(ll_match > negbin_background_ll(50.0));
    }
}
