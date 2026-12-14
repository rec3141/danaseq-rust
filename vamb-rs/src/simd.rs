//! Pure-Rust SIMD compute kernels with runtime AVX2+FMA dispatch and portable
//! scalar fallbacks:
//! - Register-blocked 6x16 SGEMM (`C = init + A * B`) with L1-packed B panels
//! - AVX2 8x8 in-register matrix transpose
//! - Branchless AVX2 LeakyReLU, dropout, and elementwise multiply/accumulate
//! - Vectorized Adam parameter updates
//! - 4-way unrolled AVX2+FMA cosine distance sweeps (`dim = 32` fast path and
//!   general 8-padded latent dimensions)

use crate::rng::Rng;
use std::mem::MaybeUninit;
use std::sync::OnceLock;

/// Cached runtime detection of AVX2 + FMA support.
#[inline]
pub fn has_avx2_fma() -> bool {
    static DETECTED: OnceLock<bool> = OnceLock::new();
    *DETECTED.get_or_init(|| {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma")
        }
        #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
        {
            false
        }
    })
}

/// Initialization mode for `sgemm_f32` output matrix `C`.
#[derive(Clone, Copy)]
pub enum SgemmInit<'a> {
    /// Overwrite `C` with `A * B`.
    Zero,
    /// Accumulate `C += A * B`.
    Accumulate,
    /// Overwrite each row of `C` with `bias + (A * B)[row]`.
    Bias(&'a [f32]),
}

/// Portable scalar SGEMM: `C[m, n] = init + A[m, k] * B[k, n]` (all row-major).
pub fn sgemm_scalar(
    a: &[f32],
    b: &[f32],
    c: &mut [f32],
    m: usize,
    k: usize,
    n: usize,
    init: SgemmInit<'_>,
) {
    if m == 0 || n == 0 {
        return;
    }
    match init {
        SgemmInit::Zero => c[..m * n].fill(0.0),
        SgemmInit::Accumulate => {}
        SgemmInit::Bias(bias) => {
            for i in 0..m {
                c[i * n..(i + 1) * n].copy_from_slice(&bias[..n]);
            }
        }
    }
    if k == 0 {
        return;
    }
    for i in 0..m {
        let a_row = &a[i * k..(i + 1) * k];
        let c_row = &mut c[i * n..(i + 1) * n];
        for kk in 0..k {
            let av = a_row[kk];
            let b_row = &b[kk * n..(kk + 1) * n];
            for j in 0..n {
                c_row[j] += av * b_row[j];
            }
        }
    }
}

/// Dispatch SGEMM: `C[m, n] = init + A[m, k] * B[k, n]` (all row-major).
#[inline]
pub fn sgemm_f32(
    a: &[f32],
    b: &[f32],
    c: &mut [f32],
    m: usize,
    k: usize,
    n: usize,
    init: SgemmInit<'_>,
) {
    debug_assert!(a.len() >= m * k);
    debug_assert!(b.len() >= k * n);
    debug_assert!(c.len() >= m * n);
    if m == 0 || n == 0 {
        return;
    }
    if k == 0 {
        match init {
            SgemmInit::Zero => c[..m * n].fill(0.0),
            SgemmInit::Accumulate => {}
            SgemmInit::Bias(bias) => {
                for i in 0..m {
                    c[i * n..(i + 1) * n].copy_from_slice(&bias[..n]);
                }
            }
        }
        return;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                sgemm_avx2(a, b, c, m, k, n, init);
            }
            return;
        }
    }
    sgemm_scalar(a, b, c, m, k, n, init);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
const SGEMM_KC: usize = 256;

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[repr(C, align(32))]
struct PackBuf([f32; SGEMM_KC * 16]);

/// Register-blocked 6x16 AVX2+FMA SGEMM with L1-resident 32-byte-aligned B packing.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
pub unsafe fn sgemm_avx2(
    a: &[f32],
    b: &[f32],
    c: &mut [f32],
    m: usize,
    k: usize,
    n: usize,
    init: SgemmInit<'_>,
) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    // Uninitialized aligned stack panel: every element in [0..kb*16] is written before read.
    let mut pack = MaybeUninit::<PackBuf>::uninit();
    let pb = pack.as_mut_ptr() as *mut f32;
    let a_ptr = a.as_ptr();
    let b_ptr = b.as_ptr();
    let c_ptr = c.as_mut_ptr();

    let n16 = n & !15;
    let mut k0 = 0usize;
    while k0 < k {
        let kb = (k - k0).min(SGEMM_KC);
        let first_k = k0 == 0;

        // 16-column panels with 6x16, 4x16, 2x16, and 1x16 micro-kernels.
        let mut j0 = 0usize;
        while j0 < n16 {
            for kk in 0..kb {
                let src = b_ptr.add((k0 + kk) * n + j0);
                let dst = pb.add(kk * 16);
                _mm256_store_ps(dst, _mm256_loadu_ps(src));
                _mm256_store_ps(dst.add(8), _mm256_loadu_ps(src.add(8)));
            }

            let mut i0 = 0usize;
            while i0 + 6 <= m {
                let cp0 = c_ptr.add(i0 * n + j0);
                let cp1 = c_ptr.add((i0 + 1) * n + j0);
                let cp2 = c_ptr.add((i0 + 2) * n + j0);
                let cp3 = c_ptr.add((i0 + 3) * n + j0);
                let cp4 = c_ptr.add((i0 + 4) * n + j0);
                let cp5 = c_ptr.add((i0 + 5) * n + j0);

                let (mut c00, mut c01, mut c10, mut c11, mut c20, mut c21, mut c30, mut c31, mut c40, mut c41, mut c50, mut c51) =
                    if !first_k || matches!(init, SgemmInit::Accumulate) {
                        (
                            _mm256_loadu_ps(cp0),
                            _mm256_loadu_ps(cp0.add(8)),
                            _mm256_loadu_ps(cp1),
                            _mm256_loadu_ps(cp1.add(8)),
                            _mm256_loadu_ps(cp2),
                            _mm256_loadu_ps(cp2.add(8)),
                            _mm256_loadu_ps(cp3),
                            _mm256_loadu_ps(cp3.add(8)),
                            _mm256_loadu_ps(cp4),
                            _mm256_loadu_ps(cp4.add(8)),
                            _mm256_loadu_ps(cp5),
                            _mm256_loadu_ps(cp5.add(8)),
                        )
                    } else if let SgemmInit::Bias(bias) = init {
                        let b0 = _mm256_loadu_ps(bias.as_ptr().add(j0));
                        let b1 = _mm256_loadu_ps(bias.as_ptr().add(j0 + 8));
                        (b0, b1, b0, b1, b0, b1, b0, b1, b0, b1, b0, b1)
                    } else {
                        let z = _mm256_setzero_ps();
                        (z, z, z, z, z, z, z, z, z, z, z, z)
                    };

                let ap0 = a_ptr.add(i0 * k + k0);
                let ap1 = a_ptr.add((i0 + 1) * k + k0);
                let ap2 = a_ptr.add((i0 + 2) * k + k0);
                let ap3 = a_ptr.add((i0 + 3) * k + k0);
                let ap4 = a_ptr.add((i0 + 4) * k + k0);
                let ap5 = a_ptr.add((i0 + 5) * k + k0);

                let mut kk = 0usize;
                while kk + 2 <= kb {
                    let bp0 = pb.add(kk * 16);
                    let bv0 = _mm256_load_ps(bp0);
                    let bv1 = _mm256_load_ps(bp0.add(8));

                    let a0 = _mm256_broadcast_ss(&*ap0.add(kk));
                    c00 = _mm256_fmadd_ps(a0, bv0, c00);
                    c01 = _mm256_fmadd_ps(a0, bv1, c01);
                    let a1 = _mm256_broadcast_ss(&*ap1.add(kk));
                    c10 = _mm256_fmadd_ps(a1, bv0, c10);
                    c11 = _mm256_fmadd_ps(a1, bv1, c11);
                    let a2 = _mm256_broadcast_ss(&*ap2.add(kk));
                    c20 = _mm256_fmadd_ps(a2, bv0, c20);
                    c21 = _mm256_fmadd_ps(a2, bv1, c21);
                    let a3 = _mm256_broadcast_ss(&*ap3.add(kk));
                    c30 = _mm256_fmadd_ps(a3, bv0, c30);
                    c31 = _mm256_fmadd_ps(a3, bv1, c31);
                    let a4 = _mm256_broadcast_ss(&*ap4.add(kk));
                    c40 = _mm256_fmadd_ps(a4, bv0, c40);
                    c41 = _mm256_fmadd_ps(a4, bv1, c41);
                    let a5 = _mm256_broadcast_ss(&*ap5.add(kk));
                    c50 = _mm256_fmadd_ps(a5, bv0, c50);
                    c51 = _mm256_fmadd_ps(a5, bv1, c51);

                    let bp1 = pb.add((kk + 1) * 16);
                    let bv2 = _mm256_load_ps(bp1);
                    let bv3 = _mm256_load_ps(bp1.add(8));

                    let a0b = _mm256_broadcast_ss(&*ap0.add(kk + 1));
                    c00 = _mm256_fmadd_ps(a0b, bv2, c00);
                    c01 = _mm256_fmadd_ps(a0b, bv3, c01);
                    let a1b = _mm256_broadcast_ss(&*ap1.add(kk + 1));
                    c10 = _mm256_fmadd_ps(a1b, bv2, c10);
                    c11 = _mm256_fmadd_ps(a1b, bv3, c11);
                    let a2b = _mm256_broadcast_ss(&*ap2.add(kk + 1));
                    c20 = _mm256_fmadd_ps(a2b, bv2, c20);
                    c21 = _mm256_fmadd_ps(a2b, bv3, c21);
                    let a3b = _mm256_broadcast_ss(&*ap3.add(kk + 1));
                    c30 = _mm256_fmadd_ps(a3b, bv2, c30);
                    c31 = _mm256_fmadd_ps(a3b, bv3, c31);
                    let a4b = _mm256_broadcast_ss(&*ap4.add(kk + 1));
                    c40 = _mm256_fmadd_ps(a4b, bv2, c40);
                    c41 = _mm256_fmadd_ps(a4b, bv3, c41);
                    let a5b = _mm256_broadcast_ss(&*ap5.add(kk + 1));
                    c50 = _mm256_fmadd_ps(a5b, bv2, c50);
                    c51 = _mm256_fmadd_ps(a5b, bv3, c51);

                    kk += 2;
                }
                while kk < kb {
                    let bp = pb.add(kk * 16);
                    let bv0 = _mm256_load_ps(bp);
                    let bv1 = _mm256_load_ps(bp.add(8));

                    let a0 = _mm256_broadcast_ss(&*ap0.add(kk));
                    c00 = _mm256_fmadd_ps(a0, bv0, c00);
                    c01 = _mm256_fmadd_ps(a0, bv1, c01);
                    let a1 = _mm256_broadcast_ss(&*ap1.add(kk));
                    c10 = _mm256_fmadd_ps(a1, bv0, c10);
                    c11 = _mm256_fmadd_ps(a1, bv1, c11);
                    let a2 = _mm256_broadcast_ss(&*ap2.add(kk));
                    c20 = _mm256_fmadd_ps(a2, bv0, c20);
                    c21 = _mm256_fmadd_ps(a2, bv1, c21);
                    let a3 = _mm256_broadcast_ss(&*ap3.add(kk));
                    c30 = _mm256_fmadd_ps(a3, bv0, c30);
                    c31 = _mm256_fmadd_ps(a3, bv1, c31);
                    let a4 = _mm256_broadcast_ss(&*ap4.add(kk));
                    c40 = _mm256_fmadd_ps(a4, bv0, c40);
                    c41 = _mm256_fmadd_ps(a4, bv1, c41);
                    let a5 = _mm256_broadcast_ss(&*ap5.add(kk));
                    c50 = _mm256_fmadd_ps(a5, bv0, c50);
                    c51 = _mm256_fmadd_ps(a5, bv1, c51);

                    kk += 1;
                }

                _mm256_storeu_ps(cp0, c00);
                _mm256_storeu_ps(cp0.add(8), c01);
                _mm256_storeu_ps(cp1, c10);
                _mm256_storeu_ps(cp1.add(8), c11);
                _mm256_storeu_ps(cp2, c20);
                _mm256_storeu_ps(cp2.add(8), c21);
                _mm256_storeu_ps(cp3, c30);
                _mm256_storeu_ps(cp3.add(8), c31);
                _mm256_storeu_ps(cp4, c40);
                _mm256_storeu_ps(cp4.add(8), c41);
                _mm256_storeu_ps(cp5, c50);
                _mm256_storeu_ps(cp5.add(8), c51);

                i0 += 6;
            }

            if i0 + 4 <= m {
                let cp0 = c_ptr.add(i0 * n + j0);
                let cp1 = c_ptr.add((i0 + 1) * n + j0);
                let cp2 = c_ptr.add((i0 + 2) * n + j0);
                let cp3 = c_ptr.add((i0 + 3) * n + j0);
                let (mut c00, mut c01, mut c10, mut c11, mut c20, mut c21, mut c30, mut c31) =
                    if !first_k || matches!(init, SgemmInit::Accumulate) {
                        (
                            _mm256_loadu_ps(cp0),
                            _mm256_loadu_ps(cp0.add(8)),
                            _mm256_loadu_ps(cp1),
                            _mm256_loadu_ps(cp1.add(8)),
                            _mm256_loadu_ps(cp2),
                            _mm256_loadu_ps(cp2.add(8)),
                            _mm256_loadu_ps(cp3),
                            _mm256_loadu_ps(cp3.add(8)),
                        )
                    } else if let SgemmInit::Bias(bias) = init {
                        let b0 = _mm256_loadu_ps(bias.as_ptr().add(j0));
                        let b1 = _mm256_loadu_ps(bias.as_ptr().add(j0 + 8));
                        (b0, b1, b0, b1, b0, b1, b0, b1)
                    } else {
                        let z = _mm256_setzero_ps();
                        (z, z, z, z, z, z, z, z)
                    };
                let ap0 = a_ptr.add(i0 * k + k0);
                let ap1 = a_ptr.add((i0 + 1) * k + k0);
                let ap2 = a_ptr.add((i0 + 2) * k + k0);
                let ap3 = a_ptr.add((i0 + 3) * k + k0);
                for kk in 0..kb {
                    let bp = pb.add(kk * 16);
                    let bv0 = _mm256_load_ps(bp);
                    let bv1 = _mm256_load_ps(bp.add(8));
                    let a0 = _mm256_broadcast_ss(&*ap0.add(kk));
                    c00 = _mm256_fmadd_ps(a0, bv0, c00);
                    c01 = _mm256_fmadd_ps(a0, bv1, c01);
                    let a1 = _mm256_broadcast_ss(&*ap1.add(kk));
                    c10 = _mm256_fmadd_ps(a1, bv0, c10);
                    c11 = _mm256_fmadd_ps(a1, bv1, c11);
                    let a2 = _mm256_broadcast_ss(&*ap2.add(kk));
                    c20 = _mm256_fmadd_ps(a2, bv0, c20);
                    c21 = _mm256_fmadd_ps(a2, bv1, c21);
                    let a3 = _mm256_broadcast_ss(&*ap3.add(kk));
                    c30 = _mm256_fmadd_ps(a3, bv0, c30);
                    c31 = _mm256_fmadd_ps(a3, bv1, c31);
                }
                _mm256_storeu_ps(cp0, c00);
                _mm256_storeu_ps(cp0.add(8), c01);
                _mm256_storeu_ps(cp1, c10);
                _mm256_storeu_ps(cp1.add(8), c11);
                _mm256_storeu_ps(cp2, c20);
                _mm256_storeu_ps(cp2.add(8), c21);
                _mm256_storeu_ps(cp3, c30);
                _mm256_storeu_ps(cp3.add(8), c31);
                i0 += 4;
            }

            if i0 + 2 <= m {
                let cp0 = c_ptr.add(i0 * n + j0);
                let cp1 = c_ptr.add((i0 + 1) * n + j0);
                let (mut c00, mut c01, mut c10, mut c11) =
                    if !first_k || matches!(init, SgemmInit::Accumulate) {
                        (
                            _mm256_loadu_ps(cp0),
                            _mm256_loadu_ps(cp0.add(8)),
                            _mm256_loadu_ps(cp1),
                            _mm256_loadu_ps(cp1.add(8)),
                        )
                    } else if let SgemmInit::Bias(bias) = init {
                        let b0 = _mm256_loadu_ps(bias.as_ptr().add(j0));
                        let b1 = _mm256_loadu_ps(bias.as_ptr().add(j0 + 8));
                        (b0, b1, b0, b1)
                    } else {
                        let z = _mm256_setzero_ps();
                        (z, z, z, z)
                    };
                let ap0 = a_ptr.add(i0 * k + k0);
                let ap1 = a_ptr.add((i0 + 1) * k + k0);
                for kk in 0..kb {
                    let bp = pb.add(kk * 16);
                    let bv0 = _mm256_load_ps(bp);
                    let bv1 = _mm256_load_ps(bp.add(8));
                    let a0 = _mm256_broadcast_ss(&*ap0.add(kk));
                    c00 = _mm256_fmadd_ps(a0, bv0, c00);
                    c01 = _mm256_fmadd_ps(a0, bv1, c01);
                    let a1 = _mm256_broadcast_ss(&*ap1.add(kk));
                    c10 = _mm256_fmadd_ps(a1, bv0, c10);
                    c11 = _mm256_fmadd_ps(a1, bv1, c11);
                }
                _mm256_storeu_ps(cp0, c00);
                _mm256_storeu_ps(cp0.add(8), c01);
                _mm256_storeu_ps(cp1, c10);
                _mm256_storeu_ps(cp1.add(8), c11);
                i0 += 2;
            }

            while i0 < m {
                let cp = c_ptr.add(i0 * n + j0);
                let (mut c0, mut c1) = if !first_k || matches!(init, SgemmInit::Accumulate) {
                    (_mm256_loadu_ps(cp), _mm256_loadu_ps(cp.add(8)))
                } else if let SgemmInit::Bias(bias) = init {
                    (
                        _mm256_loadu_ps(bias.as_ptr().add(j0)),
                        _mm256_loadu_ps(bias.as_ptr().add(j0 + 8)),
                    )
                } else {
                    (_mm256_setzero_ps(), _mm256_setzero_ps())
                };
                let ap = a_ptr.add(i0 * k + k0);
                for kk in 0..kb {
                    let bp = pb.add(kk * 16);
                    let av = _mm256_broadcast_ss(&*ap.add(kk));
                    c0 = _mm256_fmadd_ps(av, _mm256_load_ps(bp), c0);
                    c1 = _mm256_fmadd_ps(av, _mm256_load_ps(bp.add(8)), c1);
                }
                _mm256_storeu_ps(cp, c0);
                _mm256_storeu_ps(cp.add(8), c1);
                i0 += 1;
            }

            j0 += 16;
        }

        // Optional 8-column tail panel.
        let mut j_rem = n16;
        if j_rem + 8 <= n {
            for kk in 0..kb {
                let src = b_ptr.add((k0 + kk) * n + j_rem);
                _mm256_store_ps(pb.add(kk * 8), _mm256_loadu_ps(src));
            }
            let mut i0 = 0usize;
            while i0 + 6 <= m {
                let cp0 = c_ptr.add(i0 * n + j_rem);
                let cp1 = c_ptr.add((i0 + 1) * n + j_rem);
                let cp2 = c_ptr.add((i0 + 2) * n + j_rem);
                let cp3 = c_ptr.add((i0 + 3) * n + j_rem);
                let cp4 = c_ptr.add((i0 + 4) * n + j_rem);
                let cp5 = c_ptr.add((i0 + 5) * n + j_rem);

                let (mut c0, mut c1, mut c2, mut c3, mut c4, mut c5) =
                    if !first_k || matches!(init, SgemmInit::Accumulate) {
                        (
                            _mm256_loadu_ps(cp0),
                            _mm256_loadu_ps(cp1),
                            _mm256_loadu_ps(cp2),
                            _mm256_loadu_ps(cp3),
                            _mm256_loadu_ps(cp4),
                            _mm256_loadu_ps(cp5),
                        )
                    } else if let SgemmInit::Bias(bias) = init {
                        let b0 = _mm256_loadu_ps(bias.as_ptr().add(j_rem));
                        (b0, b0, b0, b0, b0, b0)
                    } else {
                        let z = _mm256_setzero_ps();
                        (z, z, z, z, z, z)
                    };

                let ap0 = a_ptr.add(i0 * k + k0);
                let ap1 = a_ptr.add((i0 + 1) * k + k0);
                let ap2 = a_ptr.add((i0 + 2) * k + k0);
                let ap3 = a_ptr.add((i0 + 3) * k + k0);
                let ap4 = a_ptr.add((i0 + 4) * k + k0);
                let ap5 = a_ptr.add((i0 + 5) * k + k0);

                for kk in 0..kb {
                    let bv = _mm256_load_ps(pb.add(kk * 8));
                    c0 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap0.add(kk)), bv, c0);
                    c1 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap1.add(kk)), bv, c1);
                    c2 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap2.add(kk)), bv, c2);
                    c3 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap3.add(kk)), bv, c3);
                    c4 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap4.add(kk)), bv, c4);
                    c5 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap5.add(kk)), bv, c5);
                }

                _mm256_storeu_ps(cp0, c0);
                _mm256_storeu_ps(cp1, c1);
                _mm256_storeu_ps(cp2, c2);
                _mm256_storeu_ps(cp3, c3);
                _mm256_storeu_ps(cp4, c4);
                _mm256_storeu_ps(cp5, c5);
                i0 += 6;
            }
            while i0 < m {
                let cp = c_ptr.add(i0 * n + j_rem);
                let mut c0 = if !first_k || matches!(init, SgemmInit::Accumulate) {
                    _mm256_loadu_ps(cp)
                } else if let SgemmInit::Bias(bias) = init {
                    _mm256_loadu_ps(bias.as_ptr().add(j_rem))
                } else {
                    _mm256_setzero_ps()
                };
                let ap = a_ptr.add(i0 * k + k0);
                for kk in 0..kb {
                    let bv = _mm256_load_ps(pb.add(kk * 8));
                    c0 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*ap.add(kk)), bv, c0);
                }
                _mm256_storeu_ps(cp, c0);
                i0 += 1;
            }
            j_rem += 8;
        }

        // Remaining 0..7 scalar columns.
        if j_rem < n {
            for i in 0..m {
                let c_row = &mut c[i * n..(i + 1) * n];
                if first_k {
                    match init {
                        SgemmInit::Zero => {
                            for j in j_rem..n {
                                c_row[j] = 0.0;
                            }
                        }
                        SgemmInit::Bias(bias) => {
                            for j in j_rem..n {
                                c_row[j] = bias[j];
                            }
                        }
                        SgemmInit::Accumulate => {}
                    }
                }
                let a_row = &a[i * k + k0..i * k + k0 + kb];
                for kk in 0..kb {
                    let av = a_row[kk];
                    let b_row = &b[(k0 + kk) * n..(k0 + kk + 1) * n];
                    for j in j_rem..n {
                        c_row[j] += av * b_row[j];
                    }
                }
            }
        }

        k0 += kb;
    }
}

/// Matrix transpose: `src[rows, cols] -> dst[cols, rows]` using AVX2 8x8 in-register
/// blocks when available, with cache-blocked scalar fallback.
pub fn transpose_f32(src: &[f32], rows: usize, cols: usize, dst: &mut [f32]) {
    debug_assert!(src.len() >= rows * cols);
    debug_assert!(dst.len() >= rows * cols);
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() && rows >= 8 && cols >= 8 {
            unsafe {
                transpose_avx2(src, rows, cols, dst);
            }
            return;
        }
    }
    const BLK: usize = 16;
    let mut r0 = 0usize;
    while r0 < rows {
        let r_end = (r0 + BLK).min(rows);
        let mut c0 = 0usize;
        while c0 < cols {
            let c_end = (c0 + BLK).min(cols);
            for r in r0..r_end {
                let src_row = &src[r * cols..];
                for c in c0..c_end {
                    dst[c * rows + r] = src_row[c];
                }
            }
            c0 = c_end;
        }
        r0 = r_end;
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn transpose_avx2(src: &[f32], rows: usize, cols: usize, dst: &mut [f32]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let sp = src.as_ptr();
    let dp = dst.as_mut_ptr();
    let r8 = rows & !7;
    let c8 = cols & !7;

    let mut r = 0usize;
    while r < r8 {
        let mut c = 0usize;
        while c < c8 {
            let row0 = _mm256_loadu_ps(sp.add(r * cols + c));
            let row1 = _mm256_loadu_ps(sp.add((r + 1) * cols + c));
            let row2 = _mm256_loadu_ps(sp.add((r + 2) * cols + c));
            let row3 = _mm256_loadu_ps(sp.add((r + 3) * cols + c));
            let row4 = _mm256_loadu_ps(sp.add((r + 4) * cols + c));
            let row5 = _mm256_loadu_ps(sp.add((r + 5) * cols + c));
            let row6 = _mm256_loadu_ps(sp.add((r + 6) * cols + c));
            let row7 = _mm256_loadu_ps(sp.add((r + 7) * cols + c));

            let t0 = _mm256_unpacklo_ps(row0, row1);
            let t1 = _mm256_unpackhi_ps(row0, row1);
            let t2 = _mm256_unpacklo_ps(row2, row3);
            let t3 = _mm256_unpackhi_ps(row2, row3);
            let t4 = _mm256_unpacklo_ps(row4, row5);
            let t5 = _mm256_unpackhi_ps(row4, row5);
            let t6 = _mm256_unpacklo_ps(row6, row7);
            let t7 = _mm256_unpackhi_ps(row6, row7);

            let s0 = _mm256_shuffle_ps(t0, t2, 0x44);
            let s1 = _mm256_shuffle_ps(t0, t2, 0xEE);
            let s2 = _mm256_shuffle_ps(t1, t3, 0x44);
            let s3 = _mm256_shuffle_ps(t1, t3, 0xEE);
            let s4 = _mm256_shuffle_ps(t4, t6, 0x44);
            let s5 = _mm256_shuffle_ps(t4, t6, 0xEE);
            let s6 = _mm256_shuffle_ps(t5, t7, 0x44);
            let s7 = _mm256_shuffle_ps(t5, t7, 0xEE);

            _mm256_storeu_ps(dp.add(c * rows + r), _mm256_permute2f128_ps(s0, s4, 0x20));
            _mm256_storeu_ps(dp.add((c + 1) * rows + r), _mm256_permute2f128_ps(s1, s5, 0x20));
            _mm256_storeu_ps(dp.add((c + 2) * rows + r), _mm256_permute2f128_ps(s2, s6, 0x20));
            _mm256_storeu_ps(dp.add((c + 3) * rows + r), _mm256_permute2f128_ps(s3, s7, 0x20));
            _mm256_storeu_ps(dp.add((c + 4) * rows + r), _mm256_permute2f128_ps(s0, s4, 0x31));
            _mm256_storeu_ps(dp.add((c + 5) * rows + r), _mm256_permute2f128_ps(s1, s5, 0x31));
            _mm256_storeu_ps(dp.add((c + 6) * rows + r), _mm256_permute2f128_ps(s2, s6, 0x31));
            _mm256_storeu_ps(dp.add((c + 7) * rows + r), _mm256_permute2f128_ps(s3, s7, 0x31));
            c += 8;
        }
        // Right remainder columns for rows r..r+8.
        for rr in r..(r + 8) {
            for cc in c8..cols {
                *dp.add(cc * rows + rr) = *sp.add(rr * cols + cc);
            }
        }
        r += 8;
    }
    // Bottom remainder rows.
    for rr in r8..rows {
        for cc in 0..cols {
            *dp.add(cc * rows + rr) = *sp.add(rr * cols + cc);
        }
    }
}

/// Branchless LeakyReLU forward: `out[i] = if pre[i] > 0 { pre[i] } else { leaky * pre[i] }`.
#[inline]
pub fn leaky_relu_fwd_f32(pre: &[f32], out: &mut [f32], leaky: f32) {
    debug_assert_eq!(pre.len(), out.len());
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                leaky_relu_fwd_avx2(pre, out, leaky);
            }
            return;
        }
    }
    for i in 0..pre.len() {
        let v = pre[i];
        out[i] = if v > 0.0 { v } else { leaky * v };
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn leaky_relu_fwd_avx2(pre: &[f32], out: &mut [f32], leaky: f32) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = pre.len();
    let sp = pre.as_ptr();
    let dp = out.as_mut_ptr();
    let v_zero = _mm256_setzero_ps();
    let v_leaky = _mm256_set1_ps(leaky);

    let mut i = 0usize;
    while i + 8 <= n {
        let v = _mm256_loadu_ps(sp.add(i));
        let pos = _mm256_max_ps(v, v_zero);
        let neg = _mm256_min_ps(v, v_zero);
        let res = _mm256_add_ps(pos, _mm256_mul_ps(neg, v_leaky));
        _mm256_storeu_ps(dp.add(i), res);
        i += 8;
    }
    while i < n {
        let v = *sp.add(i);
        *dp.add(i) = if v > 0.0 { v } else { leaky * v };
        i += 1;
    }
}

/// Branchless LeakyReLU backward in-place: `if pre[i] <= 0 { grad[i] *= leaky }`.
#[inline]
pub fn leaky_relu_bwd_inplace_f32(pre: &[f32], grad: &mut [f32], leaky: f32) {
    debug_assert_eq!(pre.len(), grad.len());
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                leaky_relu_bwd_avx2(pre, grad, leaky);
            }
            return;
        }
    }
    for i in 0..pre.len() {
        if pre[i] <= 0.0 {
            grad[i] *= leaky;
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn leaky_relu_bwd_avx2(pre: &[f32], grad: &mut [f32], leaky: f32) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = pre.len();
    let pp = pre.as_ptr();
    let gp = grad.as_mut_ptr();
    let v_zero = _mm256_setzero_ps();
    let v_leaky = _mm256_set1_ps(leaky);

    let mut i = 0usize;
    while i + 8 <= n {
        let p = _mm256_loadu_ps(pp.add(i));
        let g = _mm256_loadu_ps(gp.add(i));
        let mask_gt = _mm256_cmp_ps(p, v_zero, _CMP_GT_OQ);
        let scaled = _mm256_mul_ps(g, v_leaky);
        let res = _mm256_blendv_ps(scaled, g, mask_gt);
        _mm256_storeu_ps(gp.add(i), res);
        i += 8;
    }
    while i < n {
        if *pp.add(i) <= 0.0 {
            *gp.add(i) *= leaky;
        }
        i += 1;
    }
}

/// Branchless inverted dropout consuming 16 random bits per element (4 elements per `next_u64`).
/// Writes scale (`0.0` or `inv_keep`) into `mask` and scales `x` in place.
#[inline]
pub fn dropout_apply_f32(
    x: &mut [f32],
    mask: &mut [f32],
    dropout: f32,
    inv_keep: f32,
    rng: &mut Rng,
) {
    debug_assert_eq!(x.len(), mask.len());
    let n = x.len();
    if dropout <= 0.0 {
        mask.fill(1.0);
        return;
    }
    let thresh = (dropout * 65536.0) as u32;
    let mut i = 0usize;
    while i + 4 <= n {
        let r = rng.next_u64();
        let m0 = if ((r as u32) & 0xFFFF) >= thresh { inv_keep } else { 0.0 };
        let m1 = if (((r >> 16) as u32) & 0xFFFF) >= thresh { inv_keep } else { 0.0 };
        let m2 = if (((r >> 32) as u32) & 0xFFFF) >= thresh { inv_keep } else { 0.0 };
        let m3 = if (((r >> 48) as u32) & 0xFFFF) >= thresh { inv_keep } else { 0.0 };
        mask[i] = m0;
        mask[i + 1] = m1;
        mask[i + 2] = m2;
        mask[i + 3] = m3;
        x[i] *= m0;
        x[i + 1] *= m1;
        x[i + 2] *= m2;
        x[i + 3] *= m3;
        i += 4;
    }
    if i < n {
        let mut r = rng.next_u64();
        while i < n {
            let m = if ((r as u32) & 0xFFFF) >= thresh { inv_keep } else { 0.0 };
            mask[i] = m;
            x[i] *= m;
            r >>= 16;
            i += 1;
        }
    }
}

/// Elementwise `dst[i] *= src[i]` with AVX2 acceleration.
#[inline]
pub fn mul_inplace_f32(dst: &mut [f32], src: &[f32]) {
    debug_assert_eq!(dst.len(), src.len());
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                mul_inplace_avx2(dst, src);
            }
            return;
        }
    }
    for (a, &b) in dst.iter_mut().zip(src.iter()) {
        *a *= b;
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn mul_inplace_avx2(dst: &mut [f32], src: &[f32]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = dst.len();
    let dp = dst.as_mut_ptr();
    let sp = src.as_ptr();
    let mut i = 0usize;
    while i + 8 <= n {
        let a = _mm256_loadu_ps(dp.add(i));
        let b = _mm256_loadu_ps(sp.add(i));
        _mm256_storeu_ps(dp.add(i), _mm256_mul_ps(a, b));
        i += 8;
    }
    while i < n {
        *dp.add(i) *= *sp.add(i);
        i += 1;
    }
}

/// Accumulate column sums of `mat[rows, cols]` into `acc[cols]` (`acc[j] += sum_r mat[r, j]`).
#[inline]
pub fn sum_rows_add_f32(mat: &[f32], rows: usize, cols: usize, acc: &mut [f32]) {
    debug_assert!(mat.len() >= rows * cols);
    debug_assert!(acc.len() >= cols);
    if rows == 0 || cols == 0 {
        return;
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                sum_rows_add_avx2(mat, rows, cols, acc);
            }
            return;
        }
    }
    for r in 0..rows {
        let row = &mat[r * cols..(r + 1) * cols];
        for j in 0..cols {
            acc[j] += row[j];
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn sum_rows_add_avx2(mat: &[f32], rows: usize, cols: usize, acc: &mut [f32]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let mp = mat.as_ptr();
    let ap = acc.as_mut_ptr();
    let mut j = 0usize;
    while j + 16 <= cols {
        let mut s0 = _mm256_loadu_ps(ap.add(j));
        let mut s1 = _mm256_loadu_ps(ap.add(j + 8));
        for r in 0..rows {
            let rp = mp.add(r * cols + j);
            s0 = _mm256_add_ps(s0, _mm256_loadu_ps(rp));
            s1 = _mm256_add_ps(s1, _mm256_loadu_ps(rp.add(8)));
        }
        _mm256_storeu_ps(ap.add(j), s0);
        _mm256_storeu_ps(ap.add(j + 8), s1);
        j += 16;
    }
    while j + 8 <= cols {
        let mut s0 = _mm256_loadu_ps(ap.add(j));
        for r in 0..rows {
            s0 = _mm256_add_ps(s0, _mm256_loadu_ps(mp.add(r * cols + j)));
        }
        _mm256_storeu_ps(ap.add(j), s0);
        j += 8;
    }
    while j < cols {
        let mut s = *ap.add(j);
        for r in 0..rows {
            s += *mp.add(r * cols + j);
        }
        *ap.add(j) = s;
        j += 1;
    }
}

/// Elementwise `dst[i] += src[i]` with AVX2 acceleration.
#[inline]
pub fn add_assign_f32(dst: &mut [f32], src: &[f32]) {
    debug_assert_eq!(dst.len(), src.len());
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                add_assign_avx2(dst, src);
            }
            return;
        }
    }
    for (a, &b) in dst.iter_mut().zip(src.iter()) {
        *a += b;
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
unsafe fn add_assign_avx2(dst: &mut [f32], src: &[f32]) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let n = dst.len();
    let dp = dst.as_mut_ptr();
    let sp = src.as_ptr();
    let mut i = 0usize;
    while i + 8 <= n {
        let a = _mm256_loadu_ps(dp.add(i));
        let b = _mm256_loadu_ps(sp.add(i));
        _mm256_storeu_ps(dp.add(i), _mm256_add_ps(a, b));
        i += 8;
    }
    while i < n {
        *dp.add(i) += *sp.add(i);
        i += 1;
    }
}

/// Vectorized Adam parameter update (`b1 = 0.9, b2 = 0.999, eps = 1e-8`).
#[inline]
pub fn adam_update_f32(
    w: &mut [f32],
    m: &mut [f32],
    v: &mut [f32],
    g: &[f32],
    step_lr: f32,
    inv_batch: f32,
) {
    debug_assert_eq!(w.len(), m.len());
    debug_assert_eq!(w.len(), v.len());
    debug_assert_eq!(w.len(), g.len());
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() {
            unsafe {
                adam_update_avx2(w, m, v, g, step_lr, inv_batch);
            }
            return;
        }
    }
    const B1: f32 = 0.9;
    const B2: f32 = 0.999;
    const EPS: f32 = 1e-8;
    for i in 0..w.len() {
        let gi = g[i] * inv_batch;
        let mi = B1 * m[i] + (1.0 - B1) * gi;
        let vi = B2 * v[i] + (1.0 - B2) * gi * gi;
        m[i] = mi;
        v[i] = vi;
        w[i] -= step_lr * mi / (vi.sqrt() + EPS);
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn adam_update_avx2(
    w: &mut [f32],
    m: &mut [f32],
    v: &mut [f32],
    g: &[f32],
    step_lr: f32,
    inv_batch: f32,
) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    const B1: f32 = 0.9;
    const B2: f32 = 0.999;
    const EPS: f32 = 1e-8;

    let vb1 = _mm256_set1_ps(B1);
    let v1mb1 = _mm256_set1_ps(1.0 - B1);
    let vb2 = _mm256_set1_ps(B2);
    let v1mb2 = _mm256_set1_ps(1.0 - B2);
    let veps = _mm256_set1_ps(EPS);
    let vlr = _mm256_set1_ps(step_lr);
    let vinv = _mm256_set1_ps(inv_batch);

    let n = w.len();
    let wp = w.as_mut_ptr();
    let mp = m.as_mut_ptr();
    let vp = v.as_mut_ptr();
    let gp = g.as_ptr();

    let mut i = 0usize;
    while i + 8 <= n {
        let gi = _mm256_mul_ps(_mm256_loadu_ps(gp.add(i)), vinv);
        let mi = _mm256_fmadd_ps(v1mb1, gi, _mm256_mul_ps(vb1, _mm256_loadu_ps(mp.add(i))));
        let g2 = _mm256_mul_ps(gi, gi);
        let vi = _mm256_fmadd_ps(v1mb2, g2, _mm256_mul_ps(vb2, _mm256_loadu_ps(vp.add(i))));
        _mm256_storeu_ps(mp.add(i), mi);
        _mm256_storeu_ps(vp.add(i), vi);
        let denom = _mm256_add_ps(_mm256_sqrt_ps(vi), veps);
        let upd = _mm256_div_ps(_mm256_mul_ps(vlr, mi), denom);
        let wi = _mm256_sub_ps(_mm256_loadu_ps(wp.add(i)), upd);
        _mm256_storeu_ps(wp.add(i), wi);
        i += 8;
    }
    while i < n {
        let gi = *gp.add(i) * inv_batch;
        let mi = B1 * *mp.add(i) + (1.0 - B1) * gi;
        let vi = B2 * *vp.add(i) + (1.0 - B2) * gi * gi;
        *mp.add(i) = mi;
        *vp.add(i) = vi;
        *wp.add(i) -= step_lr * mi / (vi.sqrt() + EPS);
        i += 1;
    }
}

/// Portable scalar cosine distance `0.5 * (1.0 - dot(query, v_i))` clamped to `[0, 1]`.
pub fn cosine_dist_batch_scalar(query: &[f32], vecs: &[f32], stride: usize, out: &mut [f32]) {
    let n = out.len();
    for i in 0..n {
        let v = &vecs[i * stride..(i + 1) * stride];
        let mut dot = 0.0f32;
        for j in 0..stride {
            dot += query[j] * v[j];
        }
        out[i] = (0.5 * (1.0 - dot)).clamp(0.0, 1.0);
    }
}

/// Dispatch cosine distance `0.5 * (1.0 - dot(query, v_i))` clamped to `[0, 1]` across `out.len()` rows
/// of `vecs` with row stride `stride` (zero-padded to a multiple of 8 when using AVX2).
#[inline]
pub fn cosine_dist_batch(query: &[f32], vecs: &[f32], stride: usize, out: &mut [f32]) {
    debug_assert!(query.len() >= stride);
    debug_assert!(vecs.len() >= out.len() * stride);
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if has_avx2_fma() && stride > 0 && stride % 8 == 0 {
            unsafe {
                if stride == 32 {
                    cosine_dist_dim32_avx2(query.as_ptr(), vecs.as_ptr(), out.len(), out.as_mut_ptr());
                } else {
                    cosine_dist_padded8_avx2(
                        query.as_ptr(),
                        vecs.as_ptr(),
                        out.len(),
                        stride,
                        out.as_mut_ptr(),
                    );
                }
            }
            return;
        }
    }
    cosine_dist_batch_scalar(query, vecs, stride, out);
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn hsum256_ps(
    #[cfg(target_arch = "x86")] v: std::arch::x86::__m256,
    #[cfg(target_arch = "x86_64")] v: std::arch::x86_64::__m256,
) -> f32 {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;
    let lo = _mm256_castps256_ps128(v);
    let hi = _mm256_extractf128_ps(v, 1);
    let sum128 = _mm_add_ps(lo, hi);
    let shuf = _mm_movehl_ps(sum128, sum128);
    let sum64 = _mm_add_ps(sum128, shuf);
    let shuf2 = _mm_shuffle_ps(sum64, sum64, 0x55);
    _mm_cvtss_f32(_mm_add_ss(sum64, shuf2))
}

/// 4-way unrolled AVX2+FMA cosine distance kernel specialized for 32-dim unit vectors.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
pub unsafe fn cosine_dist_dim32_avx2(query: *const f32, vecs: *const f32, n: usize, out: *mut f32) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let q0 = _mm256_loadu_ps(query);
    let q1 = _mm256_loadu_ps(query.add(8));
    let q2 = _mm256_loadu_ps(query.add(16));
    let q3 = _mm256_loadu_ps(query.add(24));

    let v_zero = _mm_setzero_ps();
    let v_half = _mm_set1_ps(0.5);
    let v_one = _mm_set1_ps(1.0);

    let mut i = 0usize;
    while i + 4 <= n {
        let p0 = vecs.add(i * 32);
        let p1 = vecs.add((i + 1) * 32);
        let p2 = vecs.add((i + 2) * 32);
        let p3 = vecs.add((i + 3) * 32);

        let mut a0 = _mm256_mul_ps(q0, _mm256_loadu_ps(p0));
        let mut a1 = _mm256_mul_ps(q0, _mm256_loadu_ps(p1));
        let mut a2 = _mm256_mul_ps(q0, _mm256_loadu_ps(p2));
        let mut a3 = _mm256_mul_ps(q0, _mm256_loadu_ps(p3));

        a0 = _mm256_fmadd_ps(q1, _mm256_loadu_ps(p0.add(8)), a0);
        a1 = _mm256_fmadd_ps(q1, _mm256_loadu_ps(p1.add(8)), a1);
        a2 = _mm256_fmadd_ps(q1, _mm256_loadu_ps(p2.add(8)), a2);
        a3 = _mm256_fmadd_ps(q1, _mm256_loadu_ps(p3.add(8)), a3);

        a0 = _mm256_fmadd_ps(q2, _mm256_loadu_ps(p0.add(16)), a0);
        a1 = _mm256_fmadd_ps(q2, _mm256_loadu_ps(p1.add(16)), a1);
        a2 = _mm256_fmadd_ps(q2, _mm256_loadu_ps(p2.add(16)), a2);
        a3 = _mm256_fmadd_ps(q2, _mm256_loadu_ps(p3.add(16)), a3);

        a0 = _mm256_fmadd_ps(q3, _mm256_loadu_ps(p0.add(24)), a0);
        a1 = _mm256_fmadd_ps(q3, _mm256_loadu_ps(p1.add(24)), a1);
        a2 = _mm256_fmadd_ps(q3, _mm256_loadu_ps(p2.add(24)), a2);
        a3 = _mm256_fmadd_ps(q3, _mm256_loadu_ps(p3.add(24)), a3);

        let h01 = _mm256_hadd_ps(a0, a1);
        let h23 = _mm256_hadd_ps(a2, a3);
        let h = _mm256_hadd_ps(h01, h23);
        let dots = _mm_add_ps(_mm256_castps256_ps128(h), _mm256_extractf128_ps(h, 1));
        let raw = _mm_mul_ps(v_half, _mm_sub_ps(v_one, dots));
        let dist = _mm_min_ps(_mm_max_ps(raw, v_zero), v_one);
        _mm_storeu_ps(out.add(i), dist);
        i += 4;
    }

    while i < n {
        let p = vecs.add(i * 32);
        let mut acc = _mm256_mul_ps(q0, _mm256_loadu_ps(p));
        acc = _mm256_fmadd_ps(q1, _mm256_loadu_ps(p.add(8)), acc);
        acc = _mm256_fmadd_ps(q2, _mm256_loadu_ps(p.add(16)), acc);
        acc = _mm256_fmadd_ps(q3, _mm256_loadu_ps(p.add(24)), acc);
        let dot = hsum256_ps(acc);
        *out.add(i) = (0.5 * (1.0 - dot)).clamp(0.0, 1.0);
        i += 1;
    }
}

/// General 4-way unrolled AVX2+FMA cosine distance kernel for any 8-padded stride.
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn cosine_dist_padded8_avx2(
    query: *const f32,
    vecs: *const f32,
    n: usize,
    stride: usize,
    out: *mut f32,
) {
    #[cfg(target_arch = "x86")]
    use std::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    let v_zero = _mm_setzero_ps();
    let v_half = _mm_set1_ps(0.5);
    let v_one = _mm_set1_ps(1.0);

    let mut i = 0usize;
    while i + 4 <= n {
        let p0 = vecs.add(i * stride);
        let p1 = vecs.add((i + 1) * stride);
        let p2 = vecs.add((i + 2) * stride);
        let p3 = vecs.add((i + 3) * stride);

        let mut a0 = _mm256_setzero_ps();
        let mut a1 = _mm256_setzero_ps();
        let mut a2 = _mm256_setzero_ps();
        let mut a3 = _mm256_setzero_ps();

        let mut j = 0usize;
        while j < stride {
            let qv = _mm256_loadu_ps(query.add(j));
            a0 = _mm256_fmadd_ps(qv, _mm256_loadu_ps(p0.add(j)), a0);
            a1 = _mm256_fmadd_ps(qv, _mm256_loadu_ps(p1.add(j)), a1);
            a2 = _mm256_fmadd_ps(qv, _mm256_loadu_ps(p2.add(j)), a2);
            a3 = _mm256_fmadd_ps(qv, _mm256_loadu_ps(p3.add(j)), a3);
            j += 8;
        }

        let h01 = _mm256_hadd_ps(a0, a1);
        let h23 = _mm256_hadd_ps(a2, a3);
        let h = _mm256_hadd_ps(h01, h23);
        let dots = _mm_add_ps(_mm256_castps256_ps128(h), _mm256_extractf128_ps(h, 1));
        let raw = _mm_mul_ps(v_half, _mm_sub_ps(v_one, dots));
        let dist = _mm_min_ps(_mm_max_ps(raw, v_zero), v_one);
        _mm_storeu_ps(out.add(i), dist);
        i += 4;
    }

    while i < n {
        let p = vecs.add(i * stride);
        let mut acc = _mm256_setzero_ps();
        let mut j = 0usize;
        while j < stride {
            let qv = _mm256_loadu_ps(query.add(j));
            acc = _mm256_fmadd_ps(qv, _mm256_loadu_ps(p.add(j)), acc);
            j += 8;
        }
        let dot = hsum256_ps(acc);
        *out.add(i) = (0.5 * (1.0 - dot)).clamp(0.0, 1.0);
        i += 1;
    }
}
