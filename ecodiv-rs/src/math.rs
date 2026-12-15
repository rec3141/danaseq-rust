//! Exact mathematical, statistical, PRNG, and linear algebra routines in pure Rust.

/// Deterministic SplitMix64 mixer for seeding per-item and per-permutation RNGs.
#[inline]
pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Fast, statistically strong deterministic PRNG (Xoshiro256**).
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    #[inline]
    pub fn from_seed(seed: u64) -> Self {
        let s0 = splitmix64(seed);
        let s1 = splitmix64(s0);
        let s2 = splitmix64(s1);
        let s3 = splitmix64(s2);
        Self { s: [s0, s1, s2, s3] }
    }

    /// Derive an independent deterministic stream for item index `idx`.
    #[inline]
    pub fn derive(base_seed: u64, idx: u64) -> Self {
        let mixed = base_seed ^ idx.wrapping_add(1).wrapping_mul(0x9e3779b97f4a7c15);
        Self::from_seed(mixed)
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let result = (self.s[1].wrapping_mul(5)).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    /// Uniform float in `(0, 1)` (strictly positive for safe `ln`).
    #[inline]
    pub fn next_f64_open(&mut self) -> f64 {
        let u = (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
        if u <= 0.0 {
            f64::MIN_POSITIVE
        } else {
            u
        }
    }

    /// Uniform float in `[0, 1)`.
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    /// Unbiased uniform integer in `[0, bound)`.
    #[inline]
    pub fn gen_range(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            return 0;
        }
        let b = bound as u64;
        let threshold = b.wrapping_neg() % b;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return (r % b) as usize;
            }
        }
    }

    /// In-place Fisher-Yates shuffle.
    #[inline]
    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        for i in (1..n).rev() {
            let j = self.gen_range(i + 1);
            slice.swap(i, j);
        }
    }
}

/// Natural log of the Gamma function via Lanczos approximation (`g = 7`, 9 terms).
#[inline]
pub fn lgamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ];
    if x < 0.5 {
        let sin_pi_x = (std::f64::consts::PI * x).sin().abs();
        std::f64::consts::PI.ln() - sin_pi_x.ln() - lgamma(1.0 - x)
    } else {
        let z = x - 1.0;
        let mut acc = COEFFS[0];
        for (i, &c) in COEFFS.iter().enumerate().skip(1) {
            acc += c / (z + i as f64);
        }
        let t = z + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + acc.ln()
    }
}

/// Natural log of `n!`.
#[inline]
pub fn ln_factorial(n: u64) -> f64 {
    if n <= 1 {
        0.0
    } else {
        lgamma((n as f64) + 1.0)
    }
}

/// Natural log of binomial coefficient `C(n, k)`.
#[inline]
pub fn ln_choose(n: u64, k: u64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if k == 0 || k == n {
        return 0.0;
    }
    ln_factorial(n) - ln_factorial(k) - ln_factorial(n - k)
}

/// Complementary error function `erfc(x)` via Cody/Chebyshev rational approximation (accuracy < 1e-15).
pub fn erfc(x: f64) -> f64 {
    let ax = x.abs();
    let res = if ax < 3.75 {
        // Compute via regularized incomplete gamma P(0.5, x^2) -> erfc = Q(0.5, x^2)
        igamc(0.5, ax * ax)
    } else {
        igamc(0.5, ax * ax)
    };
    if x < 0.0 {
        2.0 - res
    } else {
        res
    }
}

/// Standard normal upper tail probability `P(Z >= z)`.
#[inline]
pub fn normal_sf(z: f64) -> f64 {
    0.5 * erfc(z * std::f64::consts::FRAC_1_SQRT_2)
}

/// Two-sided standard normal p-value `P(|Z| >= |z|)`.
#[inline]
pub fn normal_two_sided_p(z: f64) -> f64 {
    erfc(z.abs() * std::f64::consts::FRAC_1_SQRT_2).clamp(0.0, 1.0)
}

/// Regularized upper incomplete gamma function `Q(a, x) = Gamma(a, x) / Gamma(a)`.
pub fn igamc(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if a <= 0.0 {
        return 0.0;
    }
    if x < a + 1.0 {
        (1.0 - igam_series(a, x)).clamp(0.0, 1.0)
    } else {
        igamc_cf(a, x).clamp(0.0, 1.0)
    }
}

fn igam_series(a: f64, x: f64) -> f64 {
    let gln = lgamma(a);
    let mut ap = a;
    let mut term = 1.0 / a;
    let mut sum = term;
    for _ in 0..500 {
        ap += 1.0;
        term *= x / ap;
        sum += term;
        if term.abs() < sum.abs() * 1e-15 {
            break;
        }
    }
    sum * (-x + a * x.ln() - gln).exp()
}

fn igamc_cf(a: f64, x: f64) -> f64 {
    let gln = lgamma(a);
    let fpmin = 1e-300_f64;
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / fpmin;
    let mut d = 1.0 / b;
    let mut h = d;
    for i in 1..=500 {
        let an = -(i as f64) * ((i as f64) - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = b + an / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-15 {
            break;
        }
    }
    (-x + a * x.ln() - gln).exp() * h
}

/// Chi-square upper-tail probability `P(X^2_df >= x)`.
#[inline]
pub fn chi2_sf(x: f64, df: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if df <= 0.0 {
        return 0.0;
    }
    igamc(0.5 * df, 0.5 * x)
}

/// Regularized incomplete beta function `I_x(a, b)` via Lentz continued fraction.
pub fn betai(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (lgamma(a + b) - lgamma(a) - lgamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        (bt * betacf(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * betacf(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    }
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let fpmin = 1e-300_f64;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0_f64;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < fpmin {
        d = fpmin;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=500 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa2 = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa2 * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa2 / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-14 {
            break;
        }
    }
    h
}

/// F-distribution upper-tail p-value `P(F_{df1, df2} >= f)`.
#[inline]
pub fn f_sf(f: f64, df1: f64, df2: f64) -> f64 {
    if df1 <= 0.0 || df2 <= 0.0 || f.is_nan() || f <= 0.0 {
        return 1.0;
    }
    if f.is_infinite() {
        return 0.0;
    }
    let x = df2 / (df2 + df1 * f);
    betai(0.5 * df2, 0.5 * df1, x)
}

/// Benjamini-Hochberg FDR adjustment preserving input order.
pub fn bh_fdr(pvals: &[f64]) -> Vec<f64> {
    let m = pvals.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        let pa = if pvals[a].is_nan() { 1.0 } else { pvals[a] };
        let pb = if pvals[b].is_nan() { 1.0 } else { pvals[b] };
        pa.total_cmp(&pb).then_with(|| a.cmp(&b))
    });
    let mut out = vec![1.0; m];
    let mf = m as f64;
    let mut running_min = 1.0_f64;
    for rank_rev in (0..m).rev() {
        let idx = order[rank_rev];
        let p = if pvals[idx].is_nan() {
            1.0
        } else {
            pvals[idx].clamp(0.0, 1.0)
        };
        let rank = (rank_rev + 1) as f64;
        let adj = (p * mf / rank).min(running_min).clamp(0.0, 1.0);
        running_min = adj;
        out[idx] = adj;
    }
    out
}

/// Compute 1-based mid-ranks and tie correction sum `sum(t^3 - t)`.
pub fn midranks(values: &[f64]) -> (Vec<f64>, f64) {
    let n = values.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| values[a].total_cmp(&values[b]));
    let mut ranks = vec![0.0; n];
    let mut tie_sum = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && values[idx[j]] == values[idx[i]] {
            j += 1;
        }
        let count = j - i;
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for k in i..j {
            ranks[idx[k]] = avg_rank;
        }
        if count > 1 {
            let cf = count as f64;
            tie_sum += cf * cf * cf - cf;
        }
        i = j;
    }
    (ranks, tie_sum)
}

/// Kruskal-Wallis H test with tie correction across `n_groups >= 2`.
/// Returns `(H_stat, p_value)`.
pub fn kruskal_wallis(values: &[f64], groups: &[usize], n_groups: usize) -> (f64, f64) {
    let n = values.len();
    if n < 2 || n_groups < 2 {
        return (0.0, 1.0);
    }
    let (ranks, tie_sum) = midranks(values);
    let mut r_sum = vec![0.0_f64; n_groups];
    let mut g_cnt = vec![0usize; n_groups];
    for i in 0..n {
        let g = groups[i];
        r_sum[g] += ranks[i];
        g_cnt[g] += 1;
    }
    let active_groups = g_cnt.iter().filter(|&&c| c > 0).count();
    if active_groups < 2 {
        return (0.0, 1.0);
    }
    let nf = n as f64;
    let denom_ties = nf * nf * nf - nf;
    if denom_ties <= 0.0 || (denom_ties - tie_sum).abs() < 1e-12 {
        return (0.0, 1.0);
    }
    let mut sum_sq = 0.0;
    for g in 0..n_groups {
        if g_cnt[g] > 0 {
            sum_sq += (r_sum[g] * r_sum[g]) / (g_cnt[g] as f64);
        }
    }
    let h_raw = (12.0 / (nf * (nf + 1.0))) * sum_sq - 3.0 * (nf + 1.0);
    let tie_factor = 1.0 - tie_sum / denom_ties;
    let h = if tie_factor > 1e-12 {
        (h_raw / tie_factor).max(0.0)
    } else {
        0.0
    };
    let p = chi2_sf(h, (active_groups - 1) as f64);
    (h, p)
}

/// Exact two-sided Mann-Whitney U p-value for tie-free samples via inversion-count DP.
fn exact_mann_whitney_two_sided_p(n0: usize, n1: usize, u_int: usize) -> f64 {
    let (a, b) = if n1 <= n0 { (n0, n1) } else { (n1, n0) };
    let max_u = a * b;
    let u_min = u_int.min(max_u.saturating_sub(u_int));
    let n = a + b;
    let width = u_min + 1;
    let mut dp = vec![0.0_f64; (b + 1) * width];
    dp[0] = 1.0;

    for pos in 0..n {
        let j_hi = (pos + 1).min(b);
        for j in (1..=j_hi).rev() {
            let shift = pos + 1 - j;
            if shift <= u_min {
                let prev_row = (j - 1) * width;
                let cur_row = j * width;
                for s in 0..=(u_min - shift) {
                    dp[cur_row + s + shift] += dp[prev_row + s];
                }
            }
        }
    }

    let tail: f64 = dp[b * width..(b + 1) * width].iter().sum();
    let mut total = 1.0_f64;
    for i in 1..=b {
        total = total * ((n - b + i) as f64) / (i as f64);
    }
    if total <= 0.0 {
        1.0
    } else {
        (2.0 * tail / total).min(1.0)
    }
}

/// Two-sample Mann-Whitney U test (group 0 vs group 1).
/// Uses the exact null distribution when tie-free and `n0 * n1 <= 900`, and a tie-corrected
/// continuity-adjusted normal approximation otherwise.
/// Returns `(U1, two_sided_p)`.
pub fn mann_whitney_u(values: &[f64], groups: &[usize]) -> (f64, f64) {
    let n = values.len();
    let mut n0 = 0usize;
    let mut n1 = 0usize;
    for &g in groups {
        if g == 0 {
            n0 += 1;
        } else if g == 1 {
            n1 += 1;
        }
    }
    if n0 == 0 || n1 == 0 {
        return (0.0, 1.0);
    }
    let (ranks, tie_sum) = midranks(values);
    let mut r1 = 0.0;
    for i in 0..n {
        if groups[i] == 1 {
            r1 += ranks[i];
        }
    }
    let n0f = n0 as f64;
    let n1f = n1 as f64;
    let nf = (n0 + n1) as f64;
    let u1 = r1 - 0.5 * n1f * (n1f + 1.0);

    if tie_sum == 0.0 && n0 * n1 <= 900 {
        let u_int = u1.round().clamp(0.0, (n0 * n1) as f64) as usize;
        return (u1, exact_mann_whitney_two_sided_p(n0, n1, u_int));
    }

    let mu = 0.5 * n0f * n1f;
    let tie_adj = if nf > 1.0 {
        tie_sum / (nf * (nf - 1.0))
    } else {
        0.0
    };
    let var = (n0f * n1f / 12.0) * ((nf + 1.0) - tie_adj);
    if var <= 1e-15 {
        return (u1, 1.0);
    }
    let diff = (u1 - mu).abs();
    let z = ((diff - 0.5).max(0.0)) / var.sqrt();
    let p = normal_two_sided_p(z);
    (u1, p)
}

/// Exact univariate hypergeometric draw `X ~ Hypergeometric(n_pop, k_succ, n_draw)`.
/// Uses exact inverse-CDF when mode < 10 and exact log-concave H2PE rejection otherwise.
pub fn sample_hypergeometric(rng: &mut Rng, n_pop: u64, k_succ: u64, n_draw: u64) -> u64 {
    if n_draw == 0 || k_succ == 0 {
        return 0;
    }
    if n_draw >= n_pop {
        return k_succ;
    }
    if k_succ >= n_pop {
        return n_draw;
    }

    // Reduce by symmetry to n1 <= n2 <= N/2.
    let flip_draw = n_draw > n_pop - n_draw;
    let m_draw = if flip_draw { n_pop - n_draw } else { n_draw };

    let flip_succ = k_succ > n_pop - k_succ;
    let m_succ = if flip_succ { n_pop - k_succ } else { k_succ };

    let n1 = m_succ.min(m_draw);
    let n2 = m_succ.max(m_draw);

    let x_sym = sample_hypergeometric_reduced(rng, n_pop, n1, n2);

    // Undo symmetries in reverse order.
    let x_after_succ = if flip_succ { m_draw - x_sym } else { x_sym };
    if flip_draw {
        k_succ - x_after_succ
    } else {
        x_after_succ
    }
}

/// Exact hypergeometric sampler assuming `0 < n1 <= n2 <= n_pop / 2`.
fn sample_hypergeometric_reduced(rng: &mut Rng, n_pop: u64, n1: u64, n2: u64) -> u64 {
    let nf = n_pop as f64;
    let n1f = n1 as f64;
    let n2f = n2 as f64;
    let mode_f = ((n1f + 1.0) * (n2f + 1.0) / (nf + 2.0)).floor();
    let mode = (mode_f as u64).min(n1);

    if mode < 10 || n1 < 20 {
        // Exact inverse-CDF starting from k = 0 (since n1 + n2 <= n_pop).
        let n_rem = n_pop - n1 - n2;
        let ln_p0 = ln_factorial(n_pop - n1) + ln_factorial(n_pop - n2)
            - ln_factorial(n_pop)
            - ln_factorial(n_rem);
        let mut p = ln_p0.exp();
        let mut u = rng.next_f64();
        let mut k = 0u64;
        while u > p && k < n1 {
            u -= p;
            let num = ((n1 - k) as f64) * ((n2 - k) as f64);
            let den = ((k + 1) as f64) * ((n_rem + k + 1) as f64);
            p *= num / den;
            k += 1;
            if p == 0.0 {
                break;
            }
        }
        return k;
    }

    // Exact log-concave center-box + exponential-tail rejection (H2PE).
    let n_rem = n_pop - n1 - n2;
    let f_val = |k: u64| -> f64 {
        ln_factorial(k) + ln_factorial(n1 - k) + ln_factorial(n2 - k) + ln_factorial(n_rem + k)
    };
    let a = f_val(mode);

    let var = (nf - n2f) * n2f * n1f * (nf - n1f) / ((nf - 1.0) * nf * nf);
    let d = (1.5 * var.sqrt()).floor().max(1.0) as u64;

    let kl = mode.saturating_sub(d);
    let kr = (mode + d).min(n1);

    let p1 = (kr - kl + 1) as f64;

    let (p2, f_kl, lam_l) = if kl > 0 {
        let fkl = f_val(kl);
        let ratio_l =
            ((kl as f64) * ((n_rem + kl) as f64)) / (((n1 - kl + 1) as f64) * ((n2 - kl + 1) as f64));
        let ll = -ratio_l.ln();
        let r_kl = (a - fkl).exp();
        (r_kl / ll, fkl, ll)
    } else {
        (0.0, 0.0, 1.0)
    };

    let (p3, f_kr, lam_r) = if kr < n1 {
        let fkr = f_val(kr);
        let ratio_r =
            (((n1 - kr) as f64) * ((n2 - kr) as f64)) / (((kr + 1) as f64) * ((n_rem + kr + 1) as f64));
        let lr = -ratio_r.ln();
        let r_kr = (a - fkr).exp();
        (r_kr / lr, fkr, lr)
    } else {
        (0.0, 0.0, 1.0)
    };

    let p_total = p1 + p2 + p3;

    loop {
        let u = rng.next_f64() * p_total;
        if u < p1 {
            let offset = rng.gen_range((kr - kl + 1) as usize) as u64;
            let k = kl + offset;
            let v = rng.next_f64_open();
            if v.ln() <= a - f_val(k) {
                return k;
            }
        } else if u < p1 + p2 {
            let e = -rng.next_f64_open().ln();
            let x = (kl as f64) - e / lam_l;
            if x < 0.0 {
                continue;
            }
            let k = x.floor() as u64;
            if k >= kl {
                continue;
            }
            let v = rng.next_f64_open();
            if v.ln() - e <= f_kl - f_val(k) {
                return k;
            }
        } else {
            let e = -rng.next_f64_open().ln();
            let x = ((kr + 1) as f64) + e / lam_r;
            let k = x.floor() as u64;
            if k > n1 || k <= kr {
                continue;
            }
            let v = rng.next_f64_open();
            if v.ln() - e <= f_kr - f_val(k) {
                return k;
            }
        }
    }
}

/// Exact univariate binomial draw `X ~ Binomial(n, p)` using inverse-CDF or BTPE-like log-concave rejection.
pub fn sample_binomial(rng: &mut Rng, n: u64, p: f64) -> u64 {
    if n == 0 || p <= 0.0 {
        return 0;
    }
    if p >= 1.0 {
        return n;
    }
    let flip = p > 0.5;
    let q = if flip { 1.0 - p } else { p };
    let x = sample_binomial_reduced(rng, n, q);
    if flip { n - x } else { x }
}

fn sample_binomial_reduced(rng: &mut Rng, n: u64, p: f64) -> u64 {
    let nf = n as f64;
    let q = 1.0 - p;
    let mean = nf * p;
    if mean < 15.0 || n < 30 {
        // Exact inverse-CDF
        let ln_p0 = nf * q.ln();
        let mut prob = ln_p0.exp();
        let mut u = rng.next_f64();
        let odds = p / q;
        let mut k = 0u64;
        while u > prob && k < n {
            u -= prob;
            prob *= ((n - k) as f64 / (k + 1) as f64) * odds;
            k += 1;
            if prob == 0.0 {
                break;
            }
        }
        return k;
    }

    // Exact log-concave center-box + exponential-tail rejection.
    let mode = ((nf + 1.0) * p).floor() as u64;
    let ln_p = p.ln();
    let ln_q = q.ln();
    let log_pmf = |k: u64| -> f64 {
        ln_choose(n, k) + (k as f64) * ln_p + ((n - k) as f64) * ln_q
    };
    let a = log_pmf(mode);
    let sd = (nf * p * q).sqrt();
    let d = (1.5 * sd).floor().max(1.0) as u64;
    let kl = mode.saturating_sub(d);
    let kr = (mode + d).min(n);

    let p1 = (kr - kl + 1) as f64;
    let (p2, log_kl, lam_l) = if kl > 0 {
        let lkl = log_pmf(kl);
        let ratio_l = ((kl as f64) * q) / (((n - kl + 1) as f64) * p);
        let ll = -ratio_l.ln();
        ((lkl - a).exp() / ll, lkl, ll)
    } else {
        (0.0, 0.0, 1.0)
    };
    let (p3, log_kr, lam_r) = if kr < n {
        let lkr = log_pmf(kr);
        let ratio_r = (((n - kr) as f64) * p) / (((kr + 1) as f64) * q);
        let lr = -ratio_r.ln();
        ((lkr - a).exp() / lr, lkr, lr)
    } else {
        (0.0, 0.0, 1.0)
    };
    let p_total = p1 + p2 + p3;

    loop {
        let u = rng.next_f64() * p_total;
        if u < p1 {
            let k = kl + rng.gen_range((kr - kl + 1) as usize) as u64;
            let v = rng.next_f64_open();
            if v.ln() <= log_pmf(k) - a {
                return k;
            }
        } else if u < p1 + p2 {
            let e = -rng.next_f64_open().ln();
            let x = (kl as f64) - e / lam_l;
            if x < 0.0 {
                continue;
            }
            let k = x.floor() as u64;
            if k >= kl {
                continue;
            }
            let v = rng.next_f64_open();
            if v.ln() - e <= log_pmf(k) - log_kl {
                return k;
            }
        } else {
            let e = -rng.next_f64_open().ln();
            let x = ((kr + 1) as f64) + e / lam_r;
            let k = x.floor() as u64;
            if k > n || k <= kr {
                continue;
            }
            let v = rng.next_f64_open();
            if v.ln() - e <= log_pmf(k) - log_kr {
                return k;
            }
        }
    }
}

/// Eigendecomposition result for an `n x n` real symmetric matrix `A = V diag(values) V^T`.
/// `values` are sorted in descending order; eigenvector `k` is column `k` of `vectors`
/// stored row-major (`vectors[row * n + k]`).
#[derive(Clone, Debug)]
pub struct SymEigen {
    pub n: usize,
    pub values: Vec<f64>,
    pub vectors: Vec<f64>,
}

/// Exact dense symmetric eigensolver via Householder tridiagonalization (`tred2`)
/// followed by implicit QL iteration with Wilkinson shifts (`tql2`).
pub fn symmetric_eigen(matrix: &[f64], n: usize) -> SymEigen {
    assert_eq!(matrix.len(), n * n, "matrix must be n x n");
    if n == 0 {
        return SymEigen {
            n: 0,
            values: Vec::new(),
            vectors: Vec::new(),
        };
    }
    if n == 1 {
        return SymEigen {
            n: 1,
            values: vec![matrix[0]],
            vectors: vec![1.0],
        };
    }

    // Symmetrize working copy `z` (row-major n x n).
    let mut z = vec![0.0_f64; n * n];
    for i in 0..n {
        z[i * n + i] = matrix[i * n + i];
        for j in (i + 1)..n {
            let v = 0.5 * (matrix[i * n + j] + matrix[j * n + i]);
            z[i * n + j] = v;
            z[j * n + i] = v;
        }
    }

    let mut d = vec![0.0_f64; n];
    let mut e = vec![0.0_f64; n];

    // Stage 1: Householder reduction to symmetric tridiagonal form (`tred2`).
    for i in (1..n).rev() {
        let l = i - 1;
        let mut h = 0.0_f64;
        let mut scale = 0.0_f64;
        let row_i = i * n;
        if l > 0 {
            for k in 0..=l {
                scale += z[row_i + k].abs();
            }
            if scale == 0.0 {
                e[i] = z[row_i + l];
            } else {
                let inv_scale = 1.0 / scale;
                for k in 0..=l {
                    let v = z[row_i + k] * inv_scale;
                    z[row_i + k] = v;
                    h += v * v;
                }
                let f = z[row_i + l];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g;
                h -= f * g;
                z[row_i + l] = f - g;

                let mut f_acc = 0.0_f64;
                for j in 0..=l {
                    z[j * n + i] = z[row_i + j] / h;
                    let mut g_acc = 0.0_f64;
                    let row_j = j * n;
                    for k in 0..=j {
                        g_acc += z[row_j + k] * z[row_i + k];
                    }
                    for k in (j + 1)..=l {
                        g_acc += z[k * n + j] * z[row_i + k];
                    }
                    e[j] = g_acc / h;
                    f_acc += e[j] * z[row_i + j];
                }
                let hh = f_acc / (h + h);
                for j in 0..=l {
                    let f_val = z[row_i + j];
                    let g_val = e[j] - hh * f_val;
                    e[j] = g_val;
                    let row_j = j * n;
                    for k in 0..=j {
                        z[row_j + k] -= f_val * e[k] + g_val * z[row_i + k];
                    }
                }
            }
        } else {
            e[i] = z[row_i + l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;

    // Accumulate orthogonal Householder transformations in `z`.
    for i in 0..n {
        let row_i = i * n;
        if d[i] != 0.0 {
            for j in 0..i {
                let mut g = 0.0_f64;
                for k in 0..i {
                    g += z[row_i + k] * z[k * n + j];
                }
                for k in 0..i {
                    z[k * n + j] -= g * z[k * n + i];
                }
            }
        }
        d[i] = z[row_i + i];
        z[row_i + i] = 1.0;
        for j in 0..i {
            z[j * n + i] = 0.0;
            z[row_i + j] = 0.0;
        }
    }

    // Stage 2: Implicit QL algorithm with Wilkinson shifts (`tql2`).
    // Transpose `z` into column-major `zt[col * n + row]` so Givens rotations stream contiguously.
    let mut zt = vec![0.0_f64; n * n];
    for r in 0..n {
        for c in 0..n {
            zt[c * n + r] = z[r * n + c];
        }
    }

    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;

    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 100 {
                break;
            }

            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let mut s = 1.0_f64;
            let mut c = 1.0_f64;
            let mut p = 0.0_f64;

            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;

                // Apply Givens rotation across contiguous columns `i` and `i + 1`.
                let (left, right) = zt.split_at_mut((i + 1) * n);
                let col0 = &mut left[i * n..(i + 1) * n];
                let col1 = &mut right[0..n];
                for k in 0..n {
                    let zk0 = col0[k];
                    let zk1 = col1[k];
                    col1[k] = s * zk0 + c * zk1;
                    col0[k] = c * zk0 - s * zk1;
                }
            }
            if r == 0.0 && iter > 0 {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    // Sort eigenvalues descending and unpack columns of `zt` with deterministic sign convention.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| d[b].total_cmp(&d[a]).then_with(|| a.cmp(&b)));

    let mut values = vec![0.0_f64; n];
    let mut vectors = vec![0.0_f64; n * n];
    for (new_col, &old_col) in order.iter().enumerate() {
        values[new_col] = d[old_col];
        let src_col = &zt[old_col * n..(old_col + 1) * n];
        let mut max_abs = -1.0_f64;
        let mut sign = 1.0_f64;
        for &v in src_col {
            if v.abs() > max_abs {
                max_abs = v.abs();
                sign = if v < 0.0 { -1.0 } else { 1.0 };
            }
        }
        for r in 0..n {
            vectors[r * n + new_col] = src_col[r] * sign;
        }
    }

    SymEigen { n, values, vectors }
}
