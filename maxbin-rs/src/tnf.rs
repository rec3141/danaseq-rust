//! Canonical 136 reverse-complement-merged tetranucleotide frequency (TNF) extraction,
//! Euclidean / CLR distance metrics, and empirical MaxBin2 length-parameterized
//! intra- vs inter-genome TNF Gaussian likelihoods.

pub const TNF_DIM: usize = 136;
const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TnfMetric {
    Euclidean,
    Clr,
}

impl TnfMetric {
    pub fn from_str(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "euclidean" | "euclid" | "raw" => Ok(Self::Euclidean),
            "clr" | "logratio" => Ok(Self::Clr),
            other => Err(format!(
                "Invalid TNF metric '{}' (expected 'euclidean' or 'clr')",
                other
            )),
        }
    }
}

/// Maps each 4-mer integer in `0..256` (MSB-first, A=0, C=1, G=2, T=3) to its canonical
/// index in `0..136`, together with the GC fraction of each canonical 4-mer.
pub struct CanonicalTnfMap {
    pub kmer_to_canon: [u8; 256],
    pub canon_gc: [f32; TNF_DIM],
}

impl CanonicalTnfMap {
    pub fn new() -> Self {
        let mut kmer_to_canon = [0u8; 256];
        let mut canon_id = [u8::MAX; 256];
        let mut canon_gc = [0.5f32; TNF_DIM];
        let mut next_id = 0u8;

        for k in 0..256usize {
            let rc = revcomp_4mer(k);
            let canon = k.min(rc);
            if canon_id[canon] == u8::MAX {
                let id = next_id;
                canon_id[canon] = id;
                canon_gc[id as usize] = kmer_gc_fraction(canon);
                next_id += 1;
            }
            kmer_to_canon[k] = canon_id[canon];
        }
        debug_assert_eq!(next_id as usize, TNF_DIM);
        Self {
            kmer_to_canon,
            canon_gc,
        }
    }

    /// Counts canonical 4-mers on `seq` with Laplace `+1.0` pseudocount and returns
    /// `(simplex_freqs, gc_fraction)`.
    pub fn compute_freqs_and_gc(&self, seq: &[u8]) -> ([f32; TNF_DIM], f32) {
        let mut counts = [0u32; TNF_DIM];
        let mut valid_run = 0usize;
        let mut kmer = 0usize;
        let mut total = 0u64;
        let mut gc_bases = 0u64;
        let mut acgt_bases = 0u64;

        for &b in seq {
            let code = match b {
                b'A' | b'a' => {
                    acgt_bases += 1;
                    0usize
                }
                b'C' | b'c' => {
                    acgt_bases += 1;
                    gc_bases += 1;
                    1usize
                }
                b'G' | b'g' => {
                    acgt_bases += 1;
                    gc_bases += 1;
                    2usize
                }
                b'T' | b't' => {
                    acgt_bases += 1;
                    3usize
                }
                _ => {
                    valid_run = 0;
                    kmer = 0;
                    continue;
                }
            };
            kmer = ((kmer << 2) | code) & 0xFF;
            valid_run += 1;
            if valid_run >= 4 {
                counts[self.kmer_to_canon[kmer] as usize] += 1;
                total += 1;
            }
        }

        let denom = (total as f64) + (TNF_DIM as f64);
        let inv = 1.0 / denom;
        let mut freqs = [0.0f32; TNF_DIM];
        for i in 0..TNF_DIM {
            freqs[i] = ((counts[i] as f64 + 1.0) * inv) as f32;
        }
        let gc = if acgt_bases > 0 {
            (gc_bases as f64 / acgt_bases as f64) as f32
        } else {
            self.estimate_gc_from_freqs(&freqs)
        };
        (freqs, gc)
    }

    /// Estimates contig GC fraction from canonical 136-dim simplex frequencies.
    pub fn estimate_gc_from_freqs(&self, freqs: &[f32; TNF_DIM]) -> f32 {
        let mut gc = 0.0f64;
        let mut sum = 0.0f64;
        for i in 0..TNF_DIM {
            let f = freqs[i].max(0.0) as f64;
            gc += f * (self.canon_gc[i] as f64);
            sum += f;
        }
        if sum > 0.0 {
            (gc / sum).clamp(0.0, 1.0) as f32
        } else {
            0.5
        }
    }
}

#[inline]
pub fn revcomp_4mer(k: usize) -> usize {
    let b0 = (k >> 6) & 3;
    let b1 = (k >> 4) & 3;
    let b2 = (k >> 2) & 3;
    let b3 = k & 3;
    ((3 - b3) << 6) | ((3 - b2) << 4) | ((3 - b1) << 2) | (3 - b0)
}

#[inline]
fn kmer_gc_fraction(k: usize) -> f32 {
    let mut gc = 0u32;
    for shift in [0, 2, 4, 6] {
        let b = (k >> shift) & 3;
        if b == 1 || b == 2 {
            gc += 1;
        }
    }
    (gc as f32) * 0.25
}

/// Converts simplex TNF probabilities to centered log-ratio (CLR) coordinates.
pub fn freqs_to_clr(freqs: &[f32; TNF_DIM]) -> [f32; TNF_DIM] {
    let mut logs = [0.0f64; TNF_DIM];
    let mut sum = 0.0f64;
    for i in 0..TNF_DIM {
        let l = (freqs[i].max(1e-9) as f64).ln();
        logs[i] = l;
        sum += l;
    }
    let mean = sum / (TNF_DIM as f64);
    let mut clr = [0.0f32; TNF_DIM];
    for i in 0..TNF_DIM {
        clr[i] = (logs[i] - mean) as f32;
    }
    clr
}

/// Converts CLR-transformed TNF coordinates back to simplex probabilities via softmax.
pub fn clr_to_freqs(clr: &[f32; TNF_DIM]) -> [f32; TNF_DIM] {
    let max_v = clr.iter().copied().fold(f32::NEG_INFINITY, f32::max) as f64;
    let mut exps = [0.0f64; TNF_DIM];
    let mut sum = 0.0f64;
    for i in 0..TNF_DIM {
        let e = ((clr[i] as f64) - max_v).exp();
        exps[i] = e;
        sum += e;
    }
    let inv = if sum > 0.0 {
        1.0 / sum
    } else {
        1.0 / (TNF_DIM as f64)
    };
    let mut freqs = [0.0f32; TNF_DIM];
    for i in 0..TNF_DIM {
        freqs[i] = (exps[i] * inv) as f32;
    }
    freqs
}

/// Builds the active 136-dim TNF feature vector for the chosen metric.
pub fn freqs_to_feature(freqs: &[f32; TNF_DIM], metric: TnfMetric) -> [f32; TNF_DIM] {
    match metric {
        TnfMetric::Euclidean => *freqs,
        TnfMetric::Clr => {
            let clr = freqs_to_clr(freqs);
            let scale = 1.0 / (TNF_DIM as f32).sqrt();
            let mut out = [0.0f32; TNF_DIM];
            for i in 0..TNF_DIM {
                out[i] = clr[i] * scale;
            }
            out
        }
    }
}

/// 4-way unrolled Euclidean distance between two 136-dim TNF vectors.
#[inline]
pub fn tnf_l2_dist(a: &[f32; TNF_DIM], b: &[f32; TNF_DIM]) -> f64 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0usize;
    while i < TNF_DIM {
        let d0 = a[i] - b[i];
        let d1 = a[i + 1] - b[i + 1];
        let d2 = a[i + 2] - b[i + 2];
        let d3 = a[i + 3] - b[i + 3];
        s0 += d0 * d0;
        s1 += d1 * d1;
        s2 += d2 * d2;
        s3 += d3 * d3;
        i += 4;
    }
    ((s0 + s1 + s2 + s3) as f64).max(0.0).sqrt()
}

/// Precomputed length-specific intra- vs inter-genome TNF distance Gaussian parameters.
#[derive(Clone, Copy, Debug)]
pub struct TnfLengthModel {
    pub mu_intra: f64,
    pub sigma_intra: f64,
    pub inv_2var_intra: f64,
    pub log_norm_intra: f64,
    /// Log-likelihood of the inter-genome background crossover point for this contig length.
    pub bg_ll: f64,
}

impl TnfLengthModel {
    /// Computes analytic length-adjusted intra- and inter-genome TNF distance Gaussian parameters
    /// for a contig of length `len` bp under `metric`.
    pub fn for_length(len: usize, metric: TnfMetric) -> Self {
        let l = (len as f64).max(500.0);
        let (mu_intra, sigma_intra, mu_inter, sigma_inter): (f64, f64, f64, f64) = match metric {
            TnfMetric::Euclidean => {
                // Analytic length-adjusted intra/inter Euclidean distance curves combining
                // biological genome dispersion with multinomial 1/L sampling variance
                // (MaxBin2-inspired analytic model, not Wu et al. 2014 empirical tables).
                let mu_in = (0.0135 * 0.0135 + 0.99 / l).sqrt();
                let sig_in = (0.0032 * 0.0032 + 0.025 / l).sqrt();
                let mu_out = (0.0790 * 0.0790 + 0.99 / l).sqrt();
                let sig_out = 0.0310;
                (mu_in, sig_in, mu_out, sig_out)
            }
            TnfMetric::Clr => {
                // RMS-CLR distance curves combining biological dispersion with 1/(L/136 + 1) variance.
                let samp = 136.0 / (l + 136.0);
                let mu_in = (0.145 * 0.145 + samp).sqrt();
                let sig_in = (0.035 * 0.035 + 0.12 * samp).sqrt();
                let mu_out = (0.620 * 0.620 + samp).sqrt();
                let sig_out = 0.210;
                (mu_in, sig_in, mu_out, sig_out)
            }
        };

        let inv_2var_intra = 0.5 / (sigma_intra * sigma_intra);
        let log_norm_intra = -HALF_LN_2PI - sigma_intra.ln();
        let inv_2var_inter = 0.5 / (sigma_inter * sigma_inter);
        let log_norm_inter = -HALF_LN_2PI - sigma_inter.ln();

        // Find the distance crossover d* > mu_intra where intra and inter Gaussian PDFs meet.
        let mut lo = mu_intra;
        let mut hi = mu_inter.max(mu_intra + 6.0 * sigma_intra);
        for _ in 0..32 {
            let mid = 0.5 * (lo + hi);
            let ll_in = log_norm_intra - (mid - mu_intra) * (mid - mu_intra) * inv_2var_intra;
            let ll_out = log_norm_inter - (mid - mu_inter) * (mid - mu_inter) * inv_2var_inter;
            if ll_in > ll_out {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let d_cross = 0.5 * (lo + hi);
        let bg_ll = log_norm_intra - (d_cross - mu_intra) * (d_cross - mu_intra) * inv_2var_intra;

        Self {
            mu_intra,
            sigma_intra,
            inv_2var_intra,
            log_norm_intra,
            bg_ll,
        }
    }

    /// Maximum achievable intra-genome TNF log-likelihood (attained when `d <= mu_intra`).
    #[inline]
    pub fn max_ll(&self) -> f64 {
        self.log_norm_intra
    }

    /// One-sided intra-genome TNF log-likelihood: distances closer than `mu_intra` are not penalized.
    #[inline]
    pub fn intra_log_likelihood(&self, dist: f64) -> f64 {
        let excess = (dist - self.mu_intra).max(0.0);
        self.log_norm_intra - excess * excess * self.inv_2var_intra
    }

    /// Posterior same-genome TNF probability against the inter-genome crossover baseline.
    #[cfg(test)]
    #[inline]
    pub fn same_genome_prob(&self, dist: f64) -> f64 {
        let ll_in = self.intra_log_likelihood(dist);
        let diff = (self.bg_ll - ll_in).clamp(-60.0, 60.0);
        1.0 / (1.0 + diff.exp())
    }
}

/// Computes an 8-block summary vector (17 dims per block) for exact Cauchy-Schwarz TNF lower bounds.
#[inline]
pub fn tnf_block8_summary(v: &[f32; TNF_DIM]) -> [f32; 8] {
    let mut out = [0.0f32; 8];
    for g in 0..8 {
        let base = g * 17;
        let mut s = 0.0f32;
        for j in 0..17 {
            s += v[base + j];
        }
        out[g] = s;
    }
    out
}

/// Exact Cauchy-Schwarz lower bound on `tnf_l2_dist(a, b)` using 8-block summaries (17 dims/block).
#[inline]
pub fn tnf_l2_lower_bound(a8: &[f32; 8], b8: &[f32; 8]) -> f64 {
    let mut s = 0.0f32;
    for g in 0..8 {
        let d = a8[g] - b8[g];
        s += d * d;
    }
    ((s as f64) / 17.0).max(0.0).sqrt()
}

/// Long-contig intra-genome threshold used for centroid-to-centroid merging checks.
pub fn centroid_merge_tnf_threshold(metric: TnfMetric) -> f64 {
    match metric {
        TnfMetric::Euclidean => 0.020,
        TnfMetric::Clr => 0.21,
    }
}

/// Seed-separation radius in TNF space for unseeded density-peak initialization.
pub fn seed_radius_tnf(len: usize, metric: TnfMetric) -> f64 {
    let m = TnfLengthModel::for_length(len, metric);
    m.mu_intra + 2.2 * m.sigma_intra
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tnf_canonicalization_and_revcomp_invariance() {
        let map = CanonicalTnfMap::new();
        // AAAA (0) and TTTT (255) map to the same canonical index.
        assert_eq!(map.kmer_to_canon[0], map.kmer_to_canon[255]);
        // ACGT (27) is self-reverse-complementary.
        assert_eq!(revcomp_4mer(27), 27);
        let mut seen = [false; TNF_DIM];
        for &c in &map.kmer_to_canon {
            seen[c as usize] = true;
        }
        assert!(seen.iter().all(|&x| x));

        let seq = b"ACGTTGCACTGACTGACCGGTTAACCGGTTAACCGGTTAACTGACTGACGTTGCACTGACTGA".repeat(35);
        let rc: Vec<u8> = seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect();
        let (f1, gc1) = map.compute_freqs_and_gc(&seq);
        let (f2, gc2) = map.compute_freqs_and_gc(&rc);
        assert!(tnf_l2_dist(&f1, &f2) < 1e-6);
        assert!((gc1 - gc2).abs() < 1e-6);

        // CLR round-trip recovers simplex probabilities accurately.
        let clr = freqs_to_clr(&f1);
        let rt = clr_to_freqs(&clr);
        assert!(tnf_l2_dist(&f1, &rt) < 1e-5);

        // Longer contigs have tighter intra-genome TNF Gaussian variance than short contigs.
        let m_short = TnfLengthModel::for_length(1500, TnfMetric::Euclidean);
        let m_long = TnfLengthModel::for_length(50_000, TnfMetric::Euclidean);
        assert!(m_short.mu_intra > m_long.mu_intra);
        assert!(m_short.sigma_intra > m_long.sigma_intra);
        assert!(m_short.same_genome_prob(0.030) > m_long.same_genome_prob(0.030));
    }
}
