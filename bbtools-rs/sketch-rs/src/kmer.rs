/// Sketching strategy stored in a `.skdb` database.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SketchMode {
    /// FracMinHash: retains every canonical k-mer hash `<= u64::MAX / scaled`.
    FracMinHash { scaled: u64 },
    /// Bottom-K MinHash: retains the smallest `size` distinct canonical k-mer hashes.
    BottomK { size: usize },
}

impl SketchMode {
    pub fn mode_byte(self) -> u8 {
        match self {
            SketchMode::FracMinHash { .. } => 0,
            SketchMode::BottomK { .. } => 1,
        }
    }

    pub fn param(self) -> u64 {
        match self {
            SketchMode::FracMinHash { scaled } => scaled,
            SketchMode::BottomK { size } => size as u64,
        }
    }

    pub fn from_parts(mode: u8, param: u64) -> Result<Self, String> {
        match mode {
            0 => {
                if param == 0 {
                    return Err("Invalid FracMinHash scaled=0".to_string());
                }
                Ok(SketchMode::FracMinHash { scaled: param })
            }
            1 => {
                if param == 0 {
                    return Err("Invalid BottomK sketch_size=0".to_string());
                }
                Ok(SketchMode::BottomK {
                    size: param as usize,
                })
            }
            other => Err(format!("Unknown sketch mode byte: {}", other)),
        }
    }

    #[inline]
    pub fn frac_threshold(scaled: u64) -> u64 {
        u64::MAX / scaled.max(1)
    }
}

/// Completed canonical k-mer sketch with sorted, deduplicated 64-bit hashes.
#[derive(Clone, Debug)]
pub struct Sketch {
    pub hashes: Vec<u64>,
    pub max_hash: u64,
    pub seq_len: u64,
}

/// Bijective 64-bit SplitMix64 finalizer for uniform k-mer hashing.
#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// ASCII-to-2bit lookup table (`A=0, C=1, G=2, T/U=3`, invalid=`0xFF`).
const BASE_LUT: [u8; 256] = {
    let mut t = [0xFFu8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Incremental canonical k-mer sketch builder supporting multi-contig streaming.
pub struct SketchBuilder {
    k: u8,
    mode: SketchMode,
    threshold: u64,
    buf: Vec<u64>,
    seq_len: u64,
}

impl SketchBuilder {
    pub fn new(k: u8, mode: SketchMode) -> Self {
        assert!((1..=32).contains(&k), "k must be in 1..=32");
        let (threshold, cap) = match mode {
            SketchMode::FracMinHash { scaled } => (SketchMode::frac_threshold(scaled), 1024),
            SketchMode::BottomK { size } => (u64::MAX, (size * 4).max(256)),
        };
        Self {
            k,
            mode,
            threshold,
            buf: Vec::with_capacity(cap),
            seq_len: 0,
        }
    }

    /// Streams canonical k-mer hashes from one contiguous sequence into this sketch.
    pub fn add_sequence(&mut self, seq: &[u8]) {
        self.seq_len += seq.len() as u64;
        let k = self.k as usize;
        if seq.len() < k {
            return;
        }
        let mask: u64 = if k == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k)) - 1
        };
        let rev_shift = 2 * (k - 1);

        let mut fwd: u64 = 0;
        let mut rev: u64 = 0;
        let mut valid_run: usize = 0;

        match self.mode {
            SketchMode::FracMinHash { .. } => {
                let thresh = self.threshold;
                for &b in seq {
                    let enc = BASE_LUT[b as usize];
                    if enc > 3 {
                        valid_run = 0;
                        fwd = 0;
                        rev = 0;
                        continue;
                    }
                    let base = enc as u64;
                    fwd = ((fwd << 2) | base) & mask;
                    rev = (rev >> 2) | ((base ^ 3) << rev_shift);
                    valid_run += 1;
                    if valid_run >= k {
                        let canon = if fwd < rev { fwd } else { rev };
                        let h = hash64(canon);
                        if h <= thresh {
                            self.buf.push(h);
                        }
                    }
                }
            }
            SketchMode::BottomK { size } => {
                let compact_at = (size * 4).max(256);
                let mut thresh = self.threshold;
                for &b in seq {
                    let enc = BASE_LUT[b as usize];
                    if enc > 3 {
                        valid_run = 0;
                        fwd = 0;
                        rev = 0;
                        continue;
                    }
                    let base = enc as u64;
                    fwd = ((fwd << 2) | base) & mask;
                    rev = (rev >> 2) | ((base ^ 3) << rev_shift);
                    valid_run += 1;
                    if valid_run >= k {
                        let canon = if fwd < rev { fwd } else { rev };
                        let h = hash64(canon);
                        if h <= thresh {
                            self.buf.push(h);
                            if self.buf.len() >= compact_at {
                                self.buf.sort_unstable();
                                self.buf.dedup();
                                if self.buf.len() > size {
                                    self.buf.truncate(size);
                                    thresh = self.buf[size - 1];
                                }
                            }
                        }
                    }
                }
                self.threshold = thresh;
            }
        }
    }

    pub fn finish(mut self) -> Sketch {
        self.buf.sort_unstable();
        self.buf.dedup();
        let max_hash = match self.mode {
            SketchMode::FracMinHash { .. } => self.threshold,
            SketchMode::BottomK { size } => {
                if self.buf.len() > size {
                    self.buf.truncate(size);
                }
                if self.buf.len() == size {
                    self.buf[size - 1]
                } else {
                    u64::MAX
                }
            }
        };
        Sketch {
            hashes: self.buf,
            max_hash,
            seq_len: self.seq_len,
        }
    }
}

/// Extracts all distinct canonical k-mer hashes `<= threshold` from a single sequence.
pub fn sketch_below_threshold(seq: &[u8], k: u8, threshold: u64, buf: &mut Vec<u64>) -> u64 {
    buf.clear();
    let ku = k as usize;
    if seq.len() < ku {
        return 0;
    }
    let mask: u64 = if ku == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * ku)) - 1
    };
    let rev_shift = 2 * (ku - 1);

    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;
    let mut total_kmers: u64 = 0;

    for &b in seq {
        let enc = BASE_LUT[b as usize];
        if enc > 3 {
            valid_run = 0;
            fwd = 0;
            rev = 0;
            continue;
        }
        let base = enc as u64;
        fwd = ((fwd << 2) | base) & mask;
        rev = (rev >> 2) | ((base ^ 3) << rev_shift);
        valid_run += 1;
        if valid_run >= ku {
            total_kmers += 1;
            let canon = if fwd < rev { fwd } else { rev };
            let h = hash64(canon);
            if h <= threshold {
                buf.push(h);
            }
        }
    }
    buf.sort_unstable();
    buf.dedup();
    total_kmers
}

/// Computes containment-based ANI (%) as `100 * c^(1/k)`.
#[inline]
pub fn containment_ani(containment: f64, k: u8) -> f64 {
    if containment <= 0.0 {
        return 0.0;
    }
    if containment >= 1.0 {
        return 100.0;
    }
    (100.0 * containment.powf(1.0 / k as f64)).clamp(0.0, 100.0)
}

/// Computes Mash-style Jaccard ANI (%) as `100 * (1 + ln(2*J / (1 + J)) / k)`.
#[inline]
pub fn mash_ani(jaccard: f64, k: u8) -> f64 {
    if jaccard <= 0.0 {
        return 0.0;
    }
    if jaccard >= 1.0 {
        return 100.0;
    }
    let ratio = (2.0 * jaccard) / (1.0 + jaccard);
    let dist = -ratio.ln() / k as f64;
    (100.0 * (1.0 - dist)).clamp(0.0, 100.0)
}

/// Pairwise distance and similarity metrics between two genome sketches.
#[derive(Clone, Copy, Debug)]
pub struct PairwiseMetrics {
    pub jaccard: f64,
    pub containment_ab: f64,
    pub containment_ba: f64,
    pub max_containment: f64,
    pub mash_ani: f64,
    pub containment_ani: f64,
    pub shared_hashes: u64,
    pub hashes_a: u64,
    pub hashes_b: u64,
}

/// Counts exact intersection between two sorted ascending hash slices.
pub fn sorted_intersection_count(a: &[u64], b: &[u64]) -> u64 {
    let (mut i, mut j) = (0usize, 0usize);
    let mut shared = 0u64;
    while i < a.len() && j < b.len() {
        let va = a[i];
        let vb = b[j];
        if va == vb {
            shared += 1;
            i += 1;
            j += 1;
        } else if va < vb {
            i += 1;
        } else {
            j += 1;
        }
    }
    shared
}

/// Computes pairwise Jaccard, containment, Mash ANI, and containment ANI for two sketches.
pub fn compare_sketches(a: &Sketch, b: &Sketch, k: u8, mode: SketchMode) -> PairwiseMetrics {
    match mode {
        SketchMode::FracMinHash { .. } => {
            let shared = sorted_intersection_count(&a.hashes, &b.hashes);
            let na = a.hashes.len() as u64;
            let nb = b.hashes.len() as u64;
            let union = na + nb - shared;
            let jaccard = if union > 0 {
                shared as f64 / union as f64
            } else {
                0.0
            };
            let cab = if na > 0 { shared as f64 / na as f64 } else { 0.0 };
            let cba = if nb > 0 { shared as f64 / nb as f64 } else { 0.0 };
            let cmax = cab.max(cba);
            PairwiseMetrics {
                jaccard,
                containment_ab: cab,
                containment_ba: cba,
                max_containment: cmax,
                mash_ani: mash_ani(jaccard, k),
                containment_ani: containment_ani(cmax, k),
                shared_hashes: shared,
                hashes_a: na,
                hashes_b: nb,
            }
        }
        SketchMode::BottomK { size } => {
            // Mash bottom-S merge for Jaccard
            let (mut i, mut j) = (0usize, 0usize);
            let mut union = 0usize;
            let mut shared_mash = 0u64;
            while union < size && (i < a.hashes.len() || j < b.hashes.len()) {
                if i < a.hashes.len() && j < b.hashes.len() {
                    let va = a.hashes[i];
                    let vb = b.hashes[j];
                    if va == vb {
                        shared_mash += 1;
                        i += 1;
                        j += 1;
                    } else if va < vb {
                        i += 1;
                    } else {
                        j += 1;
                    }
                } else if i < a.hashes.len() {
                    i += 1;
                } else {
                    j += 1;
                }
                union += 1;
            }
            let jaccard = if union > 0 {
                shared_mash as f64 / union as f64
            } else {
                0.0
            };

            // Shared threshold for unbiased containment under BottomK
            let t_min = a.max_hash.min(b.max_hash);
            let na_t = a.hashes.partition_point(|&h| h <= t_min);
            let nb_t = b.hashes.partition_point(|&h| h <= t_min);
            let shared_t = sorted_intersection_count(&a.hashes[..na_t], &b.hashes[..nb_t]);
            let cab = if na_t > 0 {
                shared_t as f64 / na_t as f64
            } else {
                0.0
            };
            let cba = if nb_t > 0 {
                shared_t as f64 / nb_t as f64
            } else {
                0.0
            };
            let cmax = cab.max(cba);
            PairwiseMetrics {
                jaccard,
                containment_ab: cab,
                containment_ba: cba,
                max_containment: cmax,
                mash_ani: mash_ani(jaccard, k),
                containment_ani: containment_ani(cmax, k),
                shared_hashes: shared_t,
                hashes_a: na_t as u64,
                hashes_b: nb_t as u64,
            }
        }
    }
}
