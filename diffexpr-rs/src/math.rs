//! Pure-Rust special functions, exact hypergeometric/F/t/chi-square p-values,
//! Benjamini-Hochberg FDR adjustment, and small dense Cholesky linear algebra.

use std::f64::consts::{LN_2, PI};

/// Lanczos coefficients for `g = 7`, `n = 9`.
const LANCZOS_COEFFS: [f64; 9] = [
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

/// Computes `ln(Gamma(x))` for `x > 0` using the Lanczos approximation.
#[inline]
pub fn ln_gamma(x: f64) -> f64 {
    if x == 1.0 || x == 2.0 {
        return 0.0;
    }
    if x < 0.5 {
        return PI.ln() - (PI * x).sin().abs().ln() - ln_gamma(1.0 - x);
    }
    let z = x - 1.0;
    let mut acc = LANCZOS_COEFFS[0];
    for (i, &c) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        acc += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * PI).ln() + (z + 0.5) * t.ln() - t + acc.ln()
}

/// Computes `ln(C(n, k))` for `0 <= k <= n`.
#[inline]
pub fn ln_choose(n: usize, k: usize) -> f64 {
    if k == 0 || k == n {
        return 0.0;
    }
    if k > n {
        return f64::NEG_INFINITY;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

/// Computes the digamma function `psi(x) = d/dx ln(Gamma(x))` for `x > 0`.
pub fn digamma(mut x: f64) -> f64 {
    let mut acc = 0.0;
    while x < 8.0 {
        acc -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    acc + x.ln()
        - 0.5 * inv
        - inv2
            * (1.0 / 12.0
                - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 * (1.0 / 240.0 - inv2 / 132.0))))
}

/// Computes the trigamma function `psi_1(x) = d^2/dx^2 ln(Gamma(x))` for `x > 0`.
pub fn trigamma(mut x: f64) -> f64 {
    let mut acc = 0.0;
    while x < 8.0 {
        acc += 1.0 / (x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    acc + inv
        + 0.5 * inv2
        + inv
            * inv2
            * (1.0 / 6.0
                - inv2
                    * (1.0 / 30.0
                        - inv2 * (1.0 / 42.0 - inv2 * (1.0 / 30.0 - inv2 * (5.0 / 66.0)))))
}

/// Computes the tetragamma function `psi_2(x) = d/dx psi_1(x)` for `x > 0`.
pub fn tetragamma(mut x: f64) -> f64 {
    let mut acc = 0.0;
    while x < 8.0 {
        acc -= 2.0 / (x * x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    acc - inv2
        - inv * inv2
        - inv2
            * inv2
            * (0.5
                - inv2
                    * (1.0 / 6.0
                        - inv2 * (1.0 / 6.0 - inv2 * (0.3 - inv2 * (5.0 / 6.0)))))
}

/// Solves `trigamma(x) = y` for `x > 0` via Newton iteration on `1 / trigamma(x)`.
pub fn inv_trigamma(y: f64) -> f64 {
    if !y.is_finite() || y <= 0.0 {
        return f64::INFINITY;
    }
    if y > 1e7 {
        return 1.0 / y.sqrt();
    }
    if y < 1e-6 {
        return 1.0 / y;
    }
    let mut x = 0.5 + 1.0 / y;
    for _ in 0..32 {
        let tri = trigamma(x);
        let diff = tri * (1.0 - tri / y) / tetragamma(x);
        x += diff;
        if x <= 0.0 {
            x = 1e-8;
        }
        if (diff / x).abs() < 1e-12 {
            break;
        }
    }
    x
}

/// Regularized upper incomplete gamma function `Q(a, x) = Gamma(a, x) / Gamma(a)` for `a > 0, x >= 0`.
pub fn reg_gamma_q(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if !x.is_finite() {
        return 0.0;
    }
    if x < a + 1.0 {
        // Series representation for P(a, x), then Q = 1 - P.
        let mut ap = a;
        let mut sum = 1.0 / a;
        let mut del = sum;
        for _ in 0..300 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-15 {
                break;
            }
        }
        let p = sum * (-x + a * x.ln() - ln_gamma(a)).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Lentz's continued fraction for Q(a, x).
        const FPMIN: f64 = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=300 {
            let an = -(i as f64) * ((i as f64) - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        ((-x + a * x.ln() - ln_gamma(a)).exp() * h).clamp(0.0, 1.0)
    }
}

/// Upper-tail chi-square probability `P(Chi2_df >= x)`.
#[inline]
pub fn chi2_survival(x: f64, df: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    reg_gamma_q(0.5 * df, 0.5 * x)
}

/// Two-sided standard normal p-value `P(|Z| >= |z|)`.
#[inline]
pub fn normal_two_sided_p(z: f64) -> f64 {
    if !z.is_finite() {
        return 0.0;
    }
    reg_gamma_q(0.5, 0.5 * z * z)
}

/// Continued fraction core for regularized incomplete beta `I_x(a, b)`.
fn betacf(x: f64, a: f64, b: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    const EPS: f64 = 3e-15;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=400 {
        let m_f = m as f64;
        let m2 = 2.0 * m_f;
        let aa = m_f * (b - m_f) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;

        let aa = -(a + m_f) * (qab + m_f) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

/// Regularized incomplete beta function `I_x(a, b)` for `0 <= x <= 1`, `a > 0`, `b > 0`.
pub fn reg_incomplete_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let log_bt =
        ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln();
    let bt = if log_bt < -740.0 { 0.0 } else { log_bt.exp() };
    if x < (a + 1.0) / (a + b + 2.0) {
        (bt * betacf(x, a, b) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * betacf(1.0 - x, b, a) / b).clamp(0.0, 1.0)
    }
}

/// Upper-tail F-distribution probability `P(F_{df1, df2} >= f)`.
pub fn f_survival(f_stat: f64, df1: f64, df2: f64) -> f64 {
    if f_stat <= 0.0 {
        return 1.0;
    }
    if !f_stat.is_finite() {
        return 0.0;
    }
    if !df2.is_finite() || df2 > 1e8 {
        return chi2_survival(df1 * f_stat, df1);
    }
    let x = df2 / (df2 + df1 * f_stat);
    reg_incomplete_beta(x, 0.5 * df2, 0.5 * df1)
}

/// Exact two-sided Student's t-test p-value `P(|T_df| >= |t|)`.
#[inline]
pub fn t_two_sided_p(t_stat: f64, df: f64) -> f64 {
    if !t_stat.is_finite() {
        return 0.0;
    }
    f_survival(t_stat * t_stat, 1.0, df)
}

/// Exact one-sided over-representation hypergeometric / Fisher's exact p-value `P(X >= k)`.
///
/// Parameters:
/// - `k`: overlap count (DE genes in term)
/// - `n`: query set size (total DE genes in universe)
/// - `big_k`: term size (total genes annotated to term in universe)
/// - `big_n`: universe size (total background genes)
pub fn fisher_exact_greater(k: usize, n: usize, big_k: usize, big_n: usize) -> f64 {
    if k == 0 {
        return 1.0;
    }
    let max_x = n.min(big_k);
    if k > max_x || big_n == 0 || n > big_n || big_k > big_n {
        return 0.0;
    }
    let min_x = (n + big_k).saturating_sub(big_n);
    if k <= min_x {
        return 1.0;
    }

    let log_denom = ln_choose(big_n, n);
    let log_pmf = |x: usize| -> f64 {
        ln_choose(big_k, x) + ln_choose(big_n - big_k, n - x) - log_denom
    };

    // Anchor log-sum-exp at the maximum log probability in [k, max_x].
    let mut max_lp = f64::NEG_INFINITY;
    let mut lps = Vec::with_capacity(max_x - k + 1);
    for x in k..=max_x {
        let lp = log_pmf(x);
        if lp > max_lp {
            max_lp = lp;
        }
        lps.push(lp);
    }
    let mut sum_scaled = 0.0;
    for lp in lps {
        let diff = lp - max_lp;
        if diff > -745.0 {
            sum_scaled += diff.exp();
        }
    }
    let log_p = max_lp + sum_scaled.ln();
    if log_p >= 0.0 {
        1.0
    } else if log_p < -745.0 {
        0.0
    } else {
        log_p.exp().clamp(0.0, 1.0)
    }
}

/// Benjamini-Hochberg FDR adjustment preserving `None` slots and exact monotonicity.
pub fn bh_adjust(pvalues: &[Option<f64>]) -> Vec<Option<f64>> {
    let mut out = vec![None; pvalues.len()];
    let mut valid: Vec<(usize, f64)> = pvalues
        .iter()
        .enumerate()
        .filter_map(|(i, p)| p.filter(|v| v.is_finite()).map(|v| (i, v.clamp(0.0, 1.0))))
        .collect();
    let m = valid.len();
    if m == 0 {
        return out;
    }
    valid.sort_unstable_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));

    let m_f = m as f64;
    let mut running_min = 1.0_f64;
    for rank_0 in (0..m).rev() {
        let (idx, p) = valid[rank_0];
        let rank_1 = (rank_0 + 1) as f64;
        let q = (p * m_f / rank_1).min(1.0);
        if q < running_min {
            running_min = q;
        }
        out[idx] = Some(running_min);
    }
    out
}

/// Computes the median of a slice in place. Returns `NaN` on empty input.
pub fn median_in_place(vals: &mut [f64]) -> f64 {
    let n = vals.len();
    if n == 0 {
        return f64::NAN;
    }
    let mid = n / 2;
    vals.select_nth_unstable_by(mid, |a, b| a.total_cmp(b));
    if n % 2 == 1 {
        vals[mid]
    } else {
        let upper = vals[mid];
        let lower = vals[..mid]
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        0.5 * (lower + upper)
    }
}

/// Computes `(median, consistent_mad)` where `consistent_mad = 1.482602218505602 * median(|x - med|)`.
pub fn median_and_mad(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    let mut buf = vals.to_vec();
    let med = median_in_place(&mut buf);
    for v in &mut buf {
        *v = (*v - med).abs();
    }
    let raw_mad = median_in_place(&mut buf);
    (med, raw_mad * 1.482602218505602)
}

/// In-place Cholesky decomposition `A = L L^T` for a row-major `p x p` SPD matrix.
/// Writes lower-triangular `L` into `a` (upper triangle ignored). Returns `false` if not SPD.
pub fn cholesky_decompose(a: &mut [f64], p: usize) -> bool {
    for i in 0..p {
        for j in 0..=i {
            let mut sum = a[i * p + j];
            for k in 0..j {
                sum -= a[i * p + k] * a[j * p + k];
            }
            if i == j {
                if !sum.is_finite() || sum <= 0.0 {
                    return false;
                }
                a[i * p + j] = sum.sqrt();
            } else {
                a[i * p + j] = sum / a[j * p + j];
            }
        }
    }
    true
}

/// Solves `(L L^T) x = b` given lower-triangular `L` of size `p x p`, writing `x` into `b`.
pub fn cholesky_solve_in_place(l: &[f64], p: usize, b: &mut [f64]) {
    // Forward substitution: L y = b.
    for i in 0..p {
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[i * p + k] * b[k];
        }
        b[i] = sum / l[i * p + i];
    }
    // Backward substitution: L^T x = y.
    for i in (0..p).rev() {
        let mut sum = b[i];
        for k in (i + 1)..p {
            sum -= l[k * p + i] * b[k];
        }
        b[i] = sum / l[i * p + i];
    }
}

/// Computes `ln(det(A)) = 2 * sum_i ln(L_ii)` from Cholesky factor `L`.
#[inline]
pub fn cholesky_logdet(l: &[f64], p: usize) -> f64 {
    let mut s = 0.0;
    for i in 0..p {
        s += l[i * p + i].ln();
    }
    2.0 * s
}

/// Computes `c^T (L L^T)^{-1} c = ||L^{-1} c||_2^2` without mutating `c`.
pub fn cholesky_quad_inv(l: &[f64], p: usize, c: &[f64], scratch: &mut [f64]) -> f64 {
    for i in 0..p {
        let mut sum = c[i];
        for k in 0..i {
            sum -= l[i * p + k] * scratch[k];
        }
        scratch[i] = sum / l[i * p + i];
    }
    scratch[..p].iter().map(|v| v * v).sum()
}

/// Constant `1 / ln(2)` for converting natural log fold changes to `log2`.
pub const INV_LN2: f64 = 1.0 / LN_2;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_special_functions_accuracy() {
        // Gamma(1) = 1, Gamma(2) = 1, Gamma(5) = 24, Gamma(0.5) = sqrt(pi).
        assert!((ln_gamma(1.0) - 0.0).abs() < 1e-14);
        assert!((ln_gamma(5.0) - 24.0_f64.ln()).abs() < 1e-13);
        assert!((ln_gamma(0.5) - 0.5 * PI.ln()).abs() < 1e-13);

        // Digamma(1) = -gamma_EM, Digamma(2) = 1 - gamma_EM.
        let em = 0.5772156649015329_f64;
        assert!((digamma(1.0) + em).abs() < 1e-12);
        assert!((digamma(2.0) - (1.0 - em)).abs() < 1e-12);

        // Trigamma(1) = pi^2 / 6, Trigamma(0.5) = pi^2 / 2.
        assert!((trigamma(1.0) - PI * PI / 6.0).abs() < 1e-12);
        assert!((trigamma(0.5) - PI * PI / 2.0).abs() < 1e-12);

        // Inverse trigamma round-trip across wide dynamic range.
        for &x in &[0.05, 0.5, 1.0, 2.5, 10.0, 100.0] {
            let y = trigamma(x);
            let x_rec = inv_trigamma(y);
            assert!(
                (x_rec - x).abs() / x < 1e-10,
                "inv_trigamma failed for x={x}: got {x_rec}"
            );
        }
    }

    #[test]
    fn test_f_and_t_pvalues() {
        // t_df=4 critical value at two-sided alpha=0.05 is 2.7764451051977987.
        let p_t4 = t_two_sided_p(2.7764451051977987, 4.0);
        assert!((p_t4 - 0.05).abs() < 1e-10, "p_t4={p_t4}");

        // t_df=10 critical value at two-sided alpha=0.01 is 3.16927267261742.
        let p_t10 = t_two_sided_p(3.16927267261742, 10.0);
        assert!((p_t10 - 0.01).abs() < 1e-10, "p_t10={p_t10}");

        // Standard normal z = 1.959963984540054 -> two-sided p = 0.05.
        let p_z = normal_two_sided_p(1.959963984540054);
        assert!((p_z - 0.05).abs() < 1e-10, "p_z={p_z}");

        // F(1, inf) = chi2(1): 3.841458820694124 -> p = 0.05.
        let p_finf = f_survival(3.841458820694124, 1.0, f64::INFINITY);
        assert!((p_finf - 0.05).abs() < 1e-10, "p_finf={p_finf}");
    }

    #[test]
    fn test_fisher_exact_analytical() {
        // Classic Lady Tasting Tea: N=8, K=4, n=4, k=4 -> P = 1 / C(8,4) = 1/70.
        let p1 = fisher_exact_greater(4, 4, 4, 8);
        assert!((p1 - 1.0 / 70.0).abs() < 1e-14, "p1={p1}");

        // N=8, K=4, n=4, k=3 -> P = (C(4,3)*C(4,1) + C(4,4)*C(4,0)) / 70 = 17/70.
        let p2 = fisher_exact_greater(3, 4, 4, 8);
        assert!((p2 - 17.0 / 70.0).abs() < 1e-14, "p2={p2}");

        // N=20, K=5, n=6, k=4 -> (C(5,4)*C(15,2) + C(5,5)*C(15,1)) / C(20,6) = (5*105 + 15) / 38760 = 540/38760.
        let p3 = fisher_exact_greater(4, 6, 5, 20);
        let expected3 = 540.0 / 38760.0;
        assert!((p3 - expected3).abs() < 1e-14, "p3={p3} expected={expected3}");

        // Extreme large N=128085, K=200, n=500, k=50 must not overflow or underflow to NaN.
        let p_big = fisher_exact_greater(50, 500, 200, 128_085);
        assert!(p_big.is_finite() && p_big > 0.0 && p_big < 1e-50, "p_big={p_big}");
    }

    #[test]
    fn test_bh_fdr_exactness_and_monotonicity() {
        // Exact analytical check on m=5 p-values with non-monotone raw p*m/r.
        let ps = vec![
            Some(0.001),
            Some(0.04),
            Some(0.03),
            None,
            Some(0.035),
            Some(0.5),
        ];
        let qs = bh_adjust(&ps);
        // Sorted valid (m=5):
        // rank 1: 0.001 * 5/1 = 0.005
        // rank 2: 0.03  * 5/2 = 0.075 -> clamped by min(0.075, 0.0583333..., 0.05) = 0.05
        // rank 3: 0.035 * 5/3 = 0.058333... -> clamped by 0.05
        // rank 4: 0.04  * 5/4 = 0.05
        // rank 5: 0.5   * 5/5 = 0.5
        assert!((qs[0].unwrap() - 0.005).abs() < 1e-14);
        assert!((qs[2].unwrap() - 0.05).abs() < 1e-14);
        assert!((qs[4].unwrap() - 0.05).abs() < 1e-14);
        assert!((qs[1].unwrap() - 0.05).abs() < 1e-14);
        assert!(qs[3].is_none());
        assert!((qs[5].unwrap() - 0.5).abs() < 1e-14);

        // Verify strict monotonicity with respect to input p-value order.
        let mut pairs: Vec<(f64, f64)> = ps
            .iter()
            .zip(qs.iter())
            .filter_map(|(p, q)| Some(((*p)?, (*q)?)))
            .collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in pairs.windows(2) {
            assert!(w[0].1 <= w[1].1 + 1e-15);
        }
    }
}
