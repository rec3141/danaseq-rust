//! Canonical 136 RC-merged tetranucleotide frequency (TNF) extraction and
//! length-adjusted empirical probability model (p_tnf).

pub const TNF_DIM: usize = 136;

/// Maps each 4-mer integer in 0..256 (MSB-first, A=0,C=1,G=2,T=3) to its canonical index in 0..136.
pub struct CanonicalTnfMap {
    pub kmer_to_canon: [u8; 256],
}

impl CanonicalTnfMap {
    pub fn new() -> Self {
        let mut kmer_to_canon = [0u8; 256];
        let mut canon_id = [u8::MAX; 256];
        let mut next_id = 0u8;

        for k in 0..256usize {
            let rc = revcomp_4mer(k);
            let canon = k.min(rc);
            if canon_id[canon] == u8::MAX {
                canon_id[canon] = next_id;
                next_id += 1;
            }
            kmer_to_canon[k] = canon_id[canon];
        }
        debug_assert_eq!(next_id as usize, TNF_DIM);
        Self { kmer_to_canon }
    }

    /// Counts canonical 4-mers on `seq` and returns Laplace-smoothed frequencies summing to 1.0.
    pub fn compute_freqs(&self, seq: &[u8]) -> [f32; TNF_DIM] {
        let mut counts = [0u32; TNF_DIM];
        let mut valid_run = 0usize;
        let mut kmer = 0usize;
        let mut total = 0u64;

        for &b in seq {
            let code = match b {
                b'A' | b'a' => 0usize,
                b'C' | b'c' => 1usize,
                b'G' | b'g' => 2usize,
                b'T' | b't' => 3usize,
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
        freqs
    }
}

#[inline]
fn revcomp_4mer(k: usize) -> usize {
    let b0 = (k >> 6) & 3;
    let b1 = (k >> 4) & 3;
    let b2 = (k >> 2) & 3;
    let b3 = k & 3;
    ((3 - b3) << 6) | ((3 - b2) << 4) | ((3 - b1) << 2) | (3 - b0)
}

/// Converts a 136-dim TNF probability vector to a unit-L2 Hellinger vector h_k = sqrt(f_k).
/// Stabilizes multinomial sampling variance uniformly across all 136 canonical tetranucleotides.
pub fn freqs_to_hellinger(freqs: &[f32; TNF_DIM]) -> [f32; TNF_DIM] {
    let mut h = [0.0f32; TNF_DIM];
    let mut sum_sq = 0.0f64;
    for i in 0..TNF_DIM {
        let v = freqs[i].max(0.0);
        h[i] = v.sqrt();
        sum_sq += v as f64;
    }
    if sum_sq > 0.0 {
        let inv = (1.0 / sum_sq.sqrt()) as f32;
        for v in &mut h {
            *v *= inv;
        }
    }
    h
}

/// Length-adjusted multinomial sampling variance term for squared Hellinger TNF distance.
/// For Laplace-smoothed frequencies (c_k + 1) / (L + 136), the sum of variances across 135 d.f.
/// scales as 33.75 * L / (L + 136)^2 per contig.
#[inline]
pub fn tnf_len_var_term(len: usize) -> f64 {
    let l = (len as f64).max(500.0);
    let d = l + (TNF_DIM as f64);
    33.75 * l / (d * d)
}

/// Computes squared Hellinger distance ||h1 - h2||_2^2 = 2 - 2 * dot(h1, h2) between unit vectors.
#[inline]
pub fn hellinger_dist_sq(h1: &[f32; TNF_DIM], h2: &[f32; TNF_DIM]) -> f64 {
    let mut dot = 0.0f32;
    for i in 0..TNF_DIM {
        dot += h1[i] * h2[i];
    }
    (2.0 - 2.0 * (dot as f64)).max(0.0)
}

/// Computes TNF same-genome probability s_tnf = 1 - p_tnf in [0, 1] using the length-adjusted
/// logistic model on Hellinger TNF distance.
/// `len_var1` and `len_var2` are precomputed via `tnf_len_var_term(len)`.
#[inline]
pub fn tnf_similarity(h1: &[f32; TNF_DIM], len_var1: f64, h2: &[f32; TNF_DIM], len_var2: f64) -> f64 {
    let d = hellinger_dist_sq(h1, h2).sqrt();
    let v_samp = len_var1 + len_var2;
    // Biological intra-genome midpoint b0 = 0.120; total midpoint shifts upward for short contigs.
    let b = (0.0144 + v_samp).sqrt();
    let s = (0.000529 + 0.012 * v_samp).sqrt();
    let z = (d - b) / s;
    if z > 20.0 {
        return 0.0;
    }
    if z < -20.0 {
        return 1.0;
    }
    1.0 / (1.0 + z.exp())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_canonical_map_136() {
        let map = CanonicalTnfMap::new();
        // AAAA (0) and TTTT (255) map to the same canonical index.
        assert_eq!(map.kmer_to_canon[0], map.kmer_to_canon[255]);
        // ACGT is palindromic: 0*64 + 1*16 + 2*4 + 3 = 27.
        assert_eq!(revcomp_4mer(27), 27);
        // Exactly 136 distinct canonical values exist.
        let mut seen = [false; TNF_DIM];
        for &c in &map.kmer_to_canon {
            seen[c as usize] = true;
        }
        assert!(seen.iter().all(|&x| x));
    }

    #[test]
    fn test_revcomp_invariance_and_length_adjustment() {
        let map = CanonicalTnfMap::new();
        let seq = b"ACGTTGCACTGACTGACCGGTTAACCGGTTAACCGGTTAACTGACTGACGTTGCACTGACTGA".repeat(40);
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
        let f1 = map.compute_freqs(&seq);
        let f2 = map.compute_freqs(&rc);
        let h1 = freqs_to_hellinger(&f1);
        let h2 = freqs_to_hellinger(&f2);
        assert!(hellinger_dist_sq(&h1, &h2) < 1e-6);

        // Short contigs have a higher midpoint than long contigs for the same distance.
        let mut h_perturbed = h1;
        h_perturbed[0] = (h_perturbed[0] + 0.16).min(1.0);
        let norm: f32 = h_perturbed.iter().map(|x| x * x).sum::<f32>().sqrt();
        for v in &mut h_perturbed {
            *v /= norm;
        }
        let s_short = tnf_similarity(&h1, tnf_len_var_term(1500), &h_perturbed, tnf_len_var_term(1500));
        let s_long = tnf_similarity(&h1, tnf_len_var_term(50000), &h_perturbed, tnf_len_var_term(50000));
        assert!(
            s_short > s_long,
            "expected short contigs to tolerate higher TNF noise: short={} long={}",
            s_short,
            s_long
        );
    }
}
