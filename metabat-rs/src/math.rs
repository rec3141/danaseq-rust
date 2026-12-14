//! Deterministic PRNG, special functions, Normal/Poisson abundance overlap, and symmetric eigensolver.

use std::f64::consts::FRAC_1_SQRT_2;

/// Deterministic Xoshiro256** PRNG seeded via SplitMix64.
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut x = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut next_sm = || {
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        Self {
            s: [next_sm(), next_sm(), next_sm(), next_sm()],
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let result = self.s[1]
            .wrapping_mul(5)
            .rotate_left(7)
            .wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    #[cfg(test)]
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    #[cfg(test)]
    #[inline]
    pub fn next_f32(&mut self) -> f32 {
        self.next_f64() as f32
    }

    #[inline]
    pub fn gen_range(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % bound
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range(i + 1);
            slice.swap(i, j);
        }
    }
}

/// Error function erf(x) via Abramowitz & Stegun 7.1.26 (max absolute error < 1.5e-7).
#[inline]
pub fn erf(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.3275911 * ax);
    let poly = t
        * (0.254829592
            + t * (-0.284496736
                + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    let y = 1.0 - poly * (-ax * ax).exp();
    sign * y
}

/// Standard normal CDF Phi(x).
#[inline]
pub fn normal_cdf(x: f64) -> f64 {
    0.5 * (1.0 + erf(x * FRAC_1_SQRT_2))
}

/// Exact overlap area (1 - total variation distance) between N(mu1, s1^2) and N(mu2, s2^2)
/// using precomputed standard deviations `s1, s2` and their natural logs `ls1, ls2`.
#[inline]
pub fn normal_overlap_precomp(
    mu1: f64,
    v1: f64,
    s1: f64,
    ls1: f64,
    mu2: f64,
    v2: f64,
    s2: f64,
    ls2: f64,
) -> f64 {
    let diff = (mu2 - mu1).abs();
    // Tail shortcut: beyond 4.2 combined standard deviations, overlap is below 1e-4.
    if diff > 4.2 * (s1 + s2) {
        return 0.0;
    }

    if (s1 - s2).abs() <= 1e-6 * s1.max(s2) {
        let z = diff / (2.0 * s1);
        return (1.0 - erf(z * FRAC_1_SQRT_2)).clamp(0.0, 1.0);
    }

    // Orient so s_lo < s_hi so N(m_lo, s_lo^2) is taller inside (x1, x2) and lower outside.
    let (m_lo, v_lo, s_lo, ls_lo, m_hi, v_hi, s_hi, ls_hi) = if s1 < s2 {
        (mu1, v1, s1, ls1, mu2, v2, s2, ls2)
    } else {
        (mu2, v2, s2, ls2, mu1, v1, s1, ls1)
    };

    let dv = v_hi - v_lo;
    let dm = m_lo - m_hi;
    let log_ratio = ls_hi - ls_lo;
    let disc = (dm * dm + 2.0 * dv * log_ratio).max(0.0).sqrt();
    let center = m_lo * v_hi - m_hi * v_lo;
    let half = s_lo * s_hi * disc;
    let inv_dv = 1.0 / dv;
    let x1 = (center - half) * inv_dv;
    let x2 = (center + half) * inv_dv;

    let inv_s_lo = 1.0 / s_lo;
    let inv_s_hi = 1.0 / s_hi;
    let ov = normal_cdf((x1 - m_lo) * inv_s_lo)
        + (1.0 - normal_cdf((x2 - m_lo) * inv_s_lo))
        + (normal_cdf((x2 - m_hi) * inv_s_hi) - normal_cdf((x1 - m_hi) * inv_s_hi));
    ov.clamp(0.0, 1.0)
}

/// Exact overlap area between N(mu1, var1) and N(mu2, var2).
#[cfg(test)]
#[inline]
pub fn normal_overlap(mu1: f64, var1: f64, mu2: f64, var2: f64) -> f64 {
    let v1 = var1.max(1e-6);
    let v2 = var2.max(1e-6);
    let s1 = v1.sqrt();
    let s2 = v2.sqrt();
    normal_overlap_precomp(mu1, v1, s1, s1.ln(), mu2, v2, s2, s2.ln())
}

/// Computes effective depth variance for Normal/Poisson overlap.
/// Uses observed JGI variance when available (bounded against underdispersion and repeat spikes),
/// or falls back to a Poisson + 10% high-depth CV floor when variance is absent or zero.
#[inline]
pub fn effective_depth_var(mu: f32, raw_var: f32, has_var: bool) -> f64 {
    let m = (mu as f64).max(0.0);
    if has_var && raw_var.is_finite() && raw_var > 0.0 {
        let floor = m.max(1.0);
        let cap = (m * m).max(4.0);
        (raw_var as f64).clamp(floor, cap)
    } else {
        // Poisson variance at low depth with 10% CV floor at high depth.
        (m + 0.01 * m * m).max(1.0)
    }
}

/// Fast multi-sample abundance similarity s_abd = 1 - p_abd in [0, 1] using precomputed
/// effective variances, standard deviations, and log-standard-deviations.
/// Aborts early whenever it becomes mathematically impossible to reach `min_s_abd`.
#[inline]
pub fn abundance_similarity_precomp(
    mu1: &[f32],
    v1: &[f32],
    s1: &[f32],
    ls1: &[f32],
    mu2: &[f32],
    v2: &[f32],
    s2: &[f32],
    ls2: &[f32],
    min_cv: f32,
    min_s_abd: f64,
) -> f64 {
    let m = mu1.len();
    if m == 0 {
        return 1.0;
    }
    if m == 1 {
        let a = mu1[0];
        let b = mu2[0];
        if a < min_cv && b < min_cv {
            return 0.0;
        }
        return normal_overlap_precomp(
            a as f64,
            v1[0] as f64,
            s1[0] as f64,
            ls1[0] as f64,
            b as f64,
            v2[0] as f64,
            s2[0] as f64,
            ls2[0] as f64,
        );
    }

    let log_min = min_s_abd.max(1e-6).ln();
    let mut log_sum = 0.0f64;
    let mut active = 0usize;

    for k in 0..m {
        let a = mu1[k];
        let b = mu2[k];
        if a < min_cv && b < min_cv {
            continue;
        }
        let ov = normal_overlap_precomp(
            a as f64,
            v1[k] as f64,
            s1[k] as f64,
            ls1[k] as f64,
            b as f64,
            v2[k] as f64,
            s2[k] as f64,
            ls2[k] as f64,
        );
        log_sum += if ov <= 1e-4 {
            -9.210340371976182 // ln(1e-4)
        } else {
            ov.ln()
        };
        active += 1;
        // Upper bound check: even if every remaining sample had overlap 1.0 (ln = 0),
        // the geometric mean cannot exceed exp(log_sum / (active + remaining)).
        let max_active = active + (m - 1 - k);
        if log_sum < (max_active as f64) * log_min {
            return 0.0;
        }
    }

    if active == 0 {
        return 0.0;
    }

    (log_sum / active as f64).exp().clamp(0.0, 1.0)
}

/// Computes top-k orthonormal eigenvectors of a symmetric `dim x dim` matrix via cyclic Jacobi rotations.
/// Returns `k` eigenvectors in descending eigenvalue order, each of length `dim`.
pub fn jacobi_top_eigenvectors(sym_mat: &[f64], dim: usize, k: usize) -> Vec<Vec<f64>> {
    let k = k.min(dim);
    let mut a = sym_mat.to_vec();
    let mut v = vec![0.0f64; dim * dim];
    for i in 0..dim {
        v[i * dim + i] = 1.0;
    }

    let max_sweeps = 20;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0f64;
        for p in 0..dim {
            for q in (p + 1)..dim {
                let apq = a[p * dim + q];
                let abs_apq = apq.abs();
                if abs_apq > max_off {
                    max_off = abs_apq;
                }
                if abs_apq < 1e-12 {
                    continue;
                }
                let app = a[p * dim + p];
                let aqq = a[q * dim + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * dim + p] = app - t * apq;
                a[q * dim + q] = aqq + t * apq;
                a[p * dim + q] = 0.0;
                a[q * dim + p] = 0.0;

                for r in 0..dim {
                    if r != p && r != q {
                        let arp = a[r * dim + p];
                        let arq = a[r * dim + q];
                        let np = c * arp - s * arq;
                        let nq = s * arp + c * arq;
                        a[r * dim + p] = np;
                        a[p * dim + r] = np;
                        a[r * dim + q] = nq;
                        a[q * dim + r] = nq;
                    }
                    let vrp = v[r * dim + p];
                    let vrq = v[r * dim + q];
                    v[r * dim + p] = c * vrp - s * vrq;
                    v[r * dim + q] = s * vrp + c * vrq;
                }
            }
        }
        if max_off < 1e-10 {
            break;
        }
    }

    let mut order: Vec<usize> = (0..dim).collect();
    order.sort_by(|&i, &j| {
        a[j * dim + j]
            .partial_cmp(&a[i * dim + i])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut basis = Vec::with_capacity(k);
    for &col in order.iter().take(k) {
        let mut vec_k = Vec::with_capacity(dim);
        for row in 0..dim {
            vec_k.push(v[row * dim + col]);
        }
        basis.push(vec_k);
    }
    basis
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_erf_and_normal_cdf() {
        assert!(erf(0.0).abs() < 1e-7);
        assert!((erf(1.0) - 0.84270079).abs() < 1e-6);
        assert!((erf(-1.0) + 0.84270079).abs() < 1e-6);
        assert!((normal_cdf(0.0) - 0.5).abs() < 1e-7);
        assert!((normal_cdf(1.959964) - 0.975).abs() < 1e-4);
    }

    #[test]
    fn test_normal_overlap_properties() {
        assert!((normal_overlap(10.0, 25.0, 10.0, 25.0) - 1.0).abs() < 1e-6);
        let a = normal_overlap(10.0, 16.0, 15.0, 49.0);
        let b = normal_overlap(15.0, 49.0, 10.0, 16.0);
        assert!((a - b).abs() < 1e-6);
        assert!(normal_overlap(5.0, 4.0, 50.0, 9.0) < 1e-4);
        let ov = normal_overlap(0.0, 1.0, 0.0, 4.0);
        assert!(ov > 0.65 && ov < 0.78);
    }

    #[test]
    fn test_abundance_similarity_precomp_multisample() {
        let make_stats = |mu: &[f32]| -> (Vec<f32>, Vec<f32>, Vec<f32>) {
            let v: Vec<f32> = mu.iter().map(|&m| effective_depth_var(m, 0.0, false) as f32).collect();
            let s: Vec<f32> = v.iter().map(|&x| x.sqrt()).collect();
            let ls: Vec<f32> = s.iter().map(|&x| x.ln()).collect();
            (v, s, ls)
        };
        let m1 = [10.0f32, 0.0, 20.0, 0.0];
        let m2 = [11.0f32, 0.0, 19.0, 0.0];
        let m3 = [0.0f32, 10.0, 0.0, 20.0];
        let (v1, s1, ls1) = make_stats(&m1);
        let (v2, s2, ls2) = make_stats(&m2);
        let (v3, s3, ls3) = make_stats(&m3);
        let sim_same = abundance_similarity_precomp(&m1, &v1, &s1, &ls1, &m2, &v2, &s2, &ls2, 1.0, 0.3);
        let sim_diff = abundance_similarity_precomp(&m1, &v1, &s1, &ls1, &m3, &v3, &s3, &ls3, 1.0, 0.3);
        assert!(sim_same > 0.85, "expected high similarity, got {}", sim_same);
        assert!(sim_diff < 0.05, "expected low similarity, got {}", sim_diff);
    }

    #[test]
    fn test_abundance_similarity_zero_or_below_min_cv_returns_zero() {
        let make_stats = |mu: &[f32]| -> (Vec<f32>, Vec<f32>, Vec<f32>) {
            let v: Vec<f32> = mu.iter().map(|&m| effective_depth_var(m, 0.0, false) as f32).collect();
            let s: Vec<f32> = v.iter().map(|&x| x.sqrt()).collect();
            let ls: Vec<f32> = s.iter().map(|&x| x.ln()).collect();
            (v, s, ls)
        };

        // Single-sample: both zero or both below min_cv must return 0.0.
        let z1 = [0.0f32];
        let low1 = [0.4f32];
        let (vz1, sz1, lsz1) = make_stats(&z1);
        let (vl1, sl1, lsl1) = make_stats(&low1);
        assert_eq!(
            abundance_similarity_precomp(&z1, &vz1, &sz1, &lsz1, &z1, &vz1, &sz1, &lsz1, 1.0, 0.3),
            0.0
        );
        assert_eq!(
            abundance_similarity_precomp(&low1, &vl1, &sl1, &lsl1, &low1, &vl1, &sl1, &lsl1, 1.0, 0.3),
            0.0
        );

        // Multi-sample: active == 0 (all samples below min_cv) must return 0.0.
        let z4 = [0.0f32, 0.0, 0.0, 0.0];
        let low4 = [0.2f32, 0.5, 0.0, 0.9];
        let (vz4, sz4, lsz4) = make_stats(&z4);
        let (vl4, sl4, lsl4) = make_stats(&low4);
        assert_eq!(
            abundance_similarity_precomp(&z4, &vz4, &sz4, &lsz4, &z4, &vz4, &sz4, &lsz4, 1.0, 0.3),
            0.0
        );
        assert_eq!(
            abundance_similarity_precomp(&low4, &vl4, &sl4, &lsl4, &low4, &vl4, &sl4, &lsl4, 1.0, 0.3),
            0.0
        );
    }

    #[test]
    fn test_jacobi_eigenvectors() {
        let mat = [
            5.0, 1.0, 0.0,
            1.0, 3.0, 0.0,
            0.0, 0.0, 1.0,
        ];
        let vecs = jacobi_top_eigenvectors(&mat, 3, 2);
        assert_eq!(vecs.len(), 2);
        let dot00: f64 = vecs[0].iter().map(|x| x * x).sum();
        let dot01: f64 = vecs[0].iter().zip(&vecs[1]).map(|(a, b)| a * b).sum();
        assert!((dot00 - 1.0).abs() < 1e-9);
        assert!(dot01.abs() < 1e-9);
    }
}
