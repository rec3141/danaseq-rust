//! Exact O(L) sliding-window k-mer Shannon entropy filter matching BBTools `entropy=0.95`.

use crate::kmer::BASE_TO_2BIT;

/// Precomputed tables for zero-allocation O(L) sliding-window normalized k-mer Shannon entropy.
pub struct EntropyFilter {
    pub k: usize,
    pub min_entropy: f64,
    window_kmers: usize,
    kmer_mask: usize,
    n_ln_n: [f64; 256],
    inv_ln: [f64; 256],
}

impl EntropyFilter {
    pub fn new(window: usize, k: usize, min_entropy: f64) -> Self {
        let k = k.clamp(2, 5);
        let window = window.clamp(k + 2, 200);
        let window_kmers = window - k + 1;
        let kmer_mask = (1usize << (2 * k)) - 1;

        let mut n_ln_n = [0.0f64; 256];
        let mut inv_ln = [0.0f64; 256];
        for i in 2..256 {
            let f = i as f64;
            let l = f.ln();
            n_ln_n[i] = f * l;
            inv_ln[i] = 1.0 / l;
        }
        Self {
            k,
            min_entropy,
            window_kmers,
            kmer_mask,
            n_ln_n,
            inv_ln,
        }
    }

    /// Compute the average normalized sliding-window k-mer Shannon entropy in `[0.0, 1.0]`.
    ///
    /// For each window of `window` bases (`window - k + 1` k-mer slots):
    /// `H_norm = 1 - (sum_i c_i ln(c_i)) / (N * ln(N))`, where `N` is the number of valid
    /// ACGT k-mers in the window (windows with `N <= 1` contribute `0.0`).
    /// For reads shorter than `window`, a single window spanning the whole read is evaluated.
    pub fn average_entropy(&self, seq: &[u8]) -> f64 {
        let len = seq.len();
        if len < self.k + 1 {
            return 0.0;
        }

        const INVALID: u16 = u16::MAX;
        let mut counts = [0u16; 1024]; // 4^5 = 1024 max k-mers, stack-allocated in L1 cache
        let mut ring = [INVALID; 256];
        let win_k = self.window_kmers.min(len - self.k + 1);
        let mut ring_pos = 0usize;

        let mut code_acc = 0usize;
        let mut valid_run = 0usize;
        let mut valid_in_win = 0usize;
        let mut sum_c_ln_c = 0.0f64;

        let mut total_entropy = 0.0f64;
        let mut n_windows = 0usize;
        let mut kmer_idx = 0usize;

        for &b in seq {
            let base = BASE_TO_2BIT[b as usize];
            if base == 0xFF {
                code_acc = 0;
                valid_run = 0;
            } else {
                code_acc = ((code_acc << 2) | (base as usize)) & self.kmer_mask;
                valid_run += 1;
            }

            if kmer_idx + 1 >= self.k {
                let km_slot = kmer_idx + 1 - self.k;
                let entering = if valid_run >= self.k {
                    code_acc as u16
                } else {
                    INVALID
                };

                // Remove outgoing k-mer once ring buffer is full
                if km_slot >= win_k {
                    let outgoing = ring[ring_pos];
                    if outgoing != INVALID {
                        let c = counts[outgoing as usize] as usize;
                        sum_c_ln_c += self.n_ln_n[c - 1] - self.n_ln_n[c];
                        counts[outgoing as usize] = (c - 1) as u16;
                        valid_in_win -= 1;
                    }
                }

                // Insert entering k-mer
                ring[ring_pos] = entering;
                ring_pos += 1;
                if ring_pos == win_k {
                    ring_pos = 0;
                }
                if entering != INVALID {
                    let c = counts[entering as usize] as usize;
                    sum_c_ln_c += self.n_ln_n[c + 1] - self.n_ln_n[c];
                    counts[entering as usize] = (c + 1) as u16;
                    valid_in_win += 1;
                }

                // Record window entropy once first full window is populated
                if km_slot + 1 >= win_k {
                    let h_norm = if valid_in_win <= 1 {
                        0.0
                    } else {
                        let raw = 1.0 - (sum_c_ln_c / (valid_in_win as f64)) * self.inv_ln[valid_in_win];
                        raw.clamp(0.0, 1.0)
                    };
                    total_entropy += h_norm;
                    n_windows += 1;
                }
            }
            kmer_idx += 1;
        }

        if n_windows == 0 {
            0.0
        } else {
            total_entropy / (n_windows as f64)
        }
    }

    #[inline]
    pub fn passes(&self, seq: &[u8]) -> bool {
        if self.min_entropy <= 0.0 {
            return true;
        }
        self.average_entropy(seq) >= self.min_entropy
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_entropy_discriminates_complexity() {
        let ef = EntropyFilter::new(50, 5, 0.95);

        // Homopolymer and dinucleotide repeats fail clearly
        let poly_a = vec![b'A'; 150];
        assert!(ef.average_entropy(&poly_a) < 0.01);
        assert!(!ef.passes(&poly_a));

        let dinuc: Vec<u8> = b"AT".iter().copied().cycle().take(150).collect();
        assert!(ef.average_entropy(&dinuc) < 0.30);
        assert!(!ef.passes(&dinuc));

        // All-N read fails
        let all_n = vec![b'N'; 150];
        assert_eq!(ef.average_entropy(&all_n), 0.0);
        assert!(!ef.passes(&all_n));

        // High-complexity pseudo-random sequence passes >= 0.95
        let mut x = 0x123456789abcdef0u64;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut rand_seq = Vec::with_capacity(150);
        for _ in 0..150 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            rand_seq.push(bases[(x as usize) & 3]);
        }
        let h = ef.average_entropy(&rand_seq);
        assert!(h >= 0.95, "expected >=0.95 for random DNA, got {h}");
        assert!(ef.passes(&rand_seq));

        // 100 bp random + 50 bp poly-A fails
        let mut mixed = rand_seq[..100].to_vec();
        mixed.extend_from_slice(&[b'A'; 50]);
        assert!(!ef.passes(&mixed), "mixed polyA tail should fail entropy>=0.95");
    }
}
