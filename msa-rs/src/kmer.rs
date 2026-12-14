//! Fast k-mer bitset sketches (DNA 6-mers, Protein Murphy-11 4-mers) and parallel pairwise distance computation.

use crate::scoring::Alphabet;

/// Number of 64-bit words for DNA 6-mers (`4^6 = 4096` bits).
const DNA_KMER_WORDS: usize = 64;
/// Number of 64-bit words for Protein Murphy-11 4-mers (`11^4 = 14641` bits -> 229 words).
const PROT_KMER_WORDS: usize = 229;

/// Murphy-11 reduced amino acid alphabet map for encoded protein residues `0..21`
/// (`A R N D C Q E G H I L K M F P S T W Y V X`).
/// Groups: `{A}, {C}, {G}, {I,L,M,V}, {S,T}, {P}, {F,W,Y}, {D,E}, {N,Q}, {K,R}, {H}`.
const MURPHY11_MAP: [u8; 21] = [
    0,  // A
    9,  // R
    8,  // N
    7,  // D
    1,  // C
    8,  // Q
    7,  // E
    2,  // G
    10, // H
    3,  // I
    3,  // L
    9,  // K
    3,  // M
    6,  // F
    5,  // P
    4,  // S
    4,  // T
    6,  // W
    6,  // Y
    3,  // V
    255, // X (skip)
];

/// Compact k-mer presence bitset for a single sequence.
#[derive(Clone)]
pub enum KmerSketch {
    Dna {
        bits: [u64; DNA_KMER_WORDS],
        count: u32,
        len: usize,
    },
    Protein {
        bits: Box<[u64; PROT_KMER_WORDS]>,
        count: u32,
        len: usize,
    },
}

impl KmerSketch {
    /// Builds a k-mer bitset sketch from encoded sequence residues (`0..alphabet.size()`).
    pub fn from_encoded(seq: &[u8], alphabet: Alphabet) -> Self {
        match alphabet {
            Alphabet::Dna => {
                let mut bits = [0u64; DNA_KMER_WORDS];
                let mut kmer: u32 = 0;
                let mut valid: usize = 0;
                for &code in seq {
                    if code < 4 {
                        kmer = ((kmer << 2) | (code as u32)) & 0x0FFF;
                        valid += 1;
                        if valid >= 6 {
                            let idx = kmer as usize;
                            bits[idx >> 6] |= 1u64 << (idx & 63);
                        }
                    } else {
                        kmer = 0;
                        valid = 0;
                    }
                }
                let mut count = 0u32;
                for &w in &bits {
                    count += w.count_ones();
                }
                KmerSketch::Dna {
                    bits,
                    count,
                    len: seq.len(),
                }
            }
            Alphabet::Protein => {
                let mut bits = Box::new([0u64; PROT_KMER_WORDS]);
                let mut kmer: usize = 0;
                let mut valid: usize = 0;
                const BASE: usize = 11;
                const MOD: usize = 11 * 11 * 11; // 1331
                for &code in seq {
                    let g = if (code as usize) < 21 {
                        MURPHY11_MAP[code as usize]
                    } else {
                        255
                    };
                    if g < 11 {
                        if valid >= 4 {
                            kmer %= MOD;
                        }
                        kmer = kmer * BASE + (g as usize);
                        valid += 1;
                        if valid >= 4 {
                            bits[kmer >> 6] |= 1u64 << (kmer & 63);
                        }
                    } else {
                        kmer = 0;
                        valid = 0;
                    }
                }
                let mut count = 0u32;
                for &w in bits.iter() {
                    count += w.count_ones();
                }
                KmerSketch::Protein {
                    bits,
                    count,
                    len: seq.len(),
                }
            }
        }
    }

    #[inline]
    pub fn seq_len(&self) -> usize {
        match self {
            KmerSketch::Dna { len, .. } => *len,
            KmerSketch::Protein { len, .. } => *len,
        }
    }

    /// Computes fractional k-mer distance `1.0 - shared / min(count_a, count_b)` in `[0.0, 1.0]`.
    #[inline]
    pub fn distance(&self, other: &Self) -> f32 {
        match (self, other) {
            (
                KmerSketch::Dna {
                    bits: a,
                    count: ca,
                    ..
                },
                KmerSketch::Dna {
                    bits: b,
                    count: cb,
                    ..
                },
            ) => {
                let denom = (*ca).min(*cb);
                if denom == 0 {
                    return 1.0;
                }
                let mut shared = 0u32;
                for i in 0..DNA_KMER_WORDS {
                    shared += (a[i] & b[i]).count_ones();
                }
                let f = (shared as f32 / denom as f32).clamp(0.0, 1.0);
                1.0 - f
            }
            (
                KmerSketch::Protein {
                    bits: a,
                    count: ca,
                    ..
                },
                KmerSketch::Protein {
                    bits: b,
                    count: cb,
                    ..
                },
            ) => {
                let denom = (*ca).min(*cb);
                if denom == 0 {
                    return 1.0;
                }
                let mut shared = 0u32;
                for i in 0..PROT_KMER_WORDS {
                    shared += (a[i] & b[i]).count_ones();
                }
                let f = (shared as f32 / denom as f32).clamp(0.0, 1.0);
                1.0 - f
            }
            _ => 1.0,
        }
    }
}

/// Builds k-mer sketches for all encoded sequences, parallelized when `threads > 1`.
pub fn build_sketches(
    encoded_seqs: &[Vec<u8>],
    alphabet: Alphabet,
    threads: usize,
) -> Vec<KmerSketch> {
    let n = encoded_seqs.len();
    let t = threads.max(1).min(n.max(1));
    if t <= 1 || n < 32 {
        return encoded_seqs
            .iter()
            .map(|s| KmerSketch::from_encoded(s, alphabet))
            .collect();
    }

    let chunk_size = (n + t - 1) / t;
    let mut parts: Vec<Vec<KmerSketch>> = Vec::with_capacity(t);
    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(t);
        for chunk in encoded_seqs.chunks(chunk_size) {
            handles.push(s.spawn(move || {
                chunk
                    .iter()
                    .map(|seq| KmerSketch::from_encoded(seq, alphabet))
                    .collect::<Vec<_>>()
            }));
        }
        for h in handles {
            parts.push(h.join().expect("kmer sketch worker panicked"));
        }
    });
    let mut out = Vec::with_capacity(n);
    for mut p in parts {
        out.append(&mut p);
    }
    out
}

/// Computes the full symmetric `m x m` k-mer distance matrix for `indices` in parallel.
pub fn compute_distance_matrix(
    sketches: &[KmerSketch],
    indices: &[usize],
    threads: usize,
) -> Vec<f32> {
    let m = indices.len();
    let mut dist = vec![0.0f32; m * m];
    if m <= 1 {
        return dist;
    }

    let t = threads.max(1).min(m);
    if t <= 1 || m < 24 {
        for i in 0..m {
            let si = &sketches[indices[i]];
            for j in (i + 1)..m {
                let d = si.distance(&sketches[indices[j]]);
                dist[i * m + j] = d;
                dist[j * m + i] = d;
            }
        }
        return dist;
    }

    // Compute upper triangle rows in parallel with strided assignment for balanced load.
    let mut row_results: Vec<Vec<(usize, Vec<f32>)>> = Vec::with_capacity(t);
    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(t);
        for tid in 0..t {
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                let mut i = tid;
                while i < m {
                    let si = &sketches[indices[i]];
                    let mut row = Vec::with_capacity(m - i - 1);
                    for j in (i + 1)..m {
                        row.push(si.distance(&sketches[indices[j]]));
                    }
                    local.push((i, row));
                    i += t;
                }
                local
            }));
        }
        for h in handles {
            row_results.push(h.join().expect("distance matrix worker panicked"));
        }
    });

    for chunk in row_results {
        for (i, row) in chunk {
            for (off, d) in row.into_iter().enumerate() {
                let j = i + 1 + off;
                dist[i * m + j] = d;
                dist[j * m + i] = d;
            }
        }
    }
    dist
}
