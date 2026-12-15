//! Packed 2-bit canonical k-mer primitives (`k = 1..=31`), fast hashing,
//! deterministic PRNG (`Xoshiro256**`), and compact open-addressed hash sets.

/// Maps ASCII DNA bases to 2-bit values (`A=0, C=1, G=2, T/U=3`, invalid=`0xFF`).
pub const BASE_ENC: [u8; 256] = {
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

/// Maps ASCII bases to their DNA complement.
pub const COMP_BASE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'a' as usize] = b't';
    t[b'C' as usize] = b'G';
    t[b'c' as usize] = b'g';
    t[b'G' as usize] = b'C';
    t[b'g' as usize] = b'c';
    t[b'T' as usize] = b'A';
    t[b't' as usize] = b'a';
    t[b'U' as usize] = b'A';
    t[b'u' as usize] = b'a';
    t[b'N' as usize] = b'N';
    t[b'n' as usize] = b'n';
    t
};

pub const DEC_BASE: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// SplitMix64 avalanche finalizer providing strong 64-bit mixing.
#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^= x >> 31;
    x
}

/// Bitmask for a `k`-mer (`1..=31`).
#[inline(always)]
pub fn kmer_mask(k: usize) -> u64 {
    debug_assert!((1..=31).contains(&k));
    (1u64 << (2 * k)) - 1
}

/// Decodes a packed 2-bit `k`-mer into ASCII bytes appended to `out`.
#[inline]
pub fn decode_kmer(km: u64, k: usize, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(k);
    for i in (0..k).rev() {
        let code = ((km >> (2 * i)) & 3) as usize;
        out.push(DEC_BASE[code]);
    }
}

/// Builds log-correctness probability table for Phred+33 ASCII quality bytes.
pub fn build_phred33_log_prob_table() -> [f64; 256] {
    let mut table = [0.0f64; 256];
    for ascii in 0usize..256 {
        let q = if ascii >= 33 { (ascii - 33).min(93) } else { 0 };
        let err = 10.0f64.powf(-(q as f64) / 10.0);
        let p_corr = (1.0 - err).max(1e-12);
        table[ascii] = p_corr.ln();
    }
    table
}

/// Streams all valid `k`-mers in `seq` (canonical when `rcomp` is true) into `cb`.
#[inline(always)]
pub fn for_each_kmer<F: FnMut(u64)>(seq: &[u8], k: usize, rcomp: bool, mut cb: F) {
    if seq.len() < k {
        return;
    }
    let mask = kmer_mask(k);
    let rev_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    for &byte in seq {
        let enc = BASE_ENC[byte as usize];
        if enc < 4 {
            let b = enc as u64;
            fwd = ((fwd << 2) | b) & mask;
            rev = (rev >> 2) | ((3u64 - b) << rev_shift);
            valid += 1;
            if valid >= k {
                let km = if rcomp && rev > fwd { rev } else { fwd };
                cb(km);
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

/// Streams all valid `k`-mers whose overall Phred correctness probability meets `min_prob`.
pub fn for_each_kmer_minprob<F: FnMut(u64)>(
    seq: &[u8],
    qual: &[u8],
    k: usize,
    rcomp: bool,
    min_log_prob: f64,
    log_prob_table: &[f64; 256],
    mut cb: F,
) {
    if seq.len() < k {
        return;
    }
    if qual.len() != seq.len() {
        for_each_kmer(seq, k, rcomp, cb);
        return;
    }
    let mask = kmer_mask(k);
    let rev_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    let mut log_p_sum = 0.0f64;

    for i in 0..seq.len() {
        let enc = BASE_ENC[seq[i] as usize];
        if enc < 4 {
            let b = enc as u64;
            fwd = ((fwd << 2) | b) & mask;
            rev = (rev >> 2) | ((3u64 - b) << rev_shift);
            log_p_sum += log_prob_table[qual[i] as usize];
            valid += 1;
            if valid > k {
                log_p_sum -= log_prob_table[qual[i - k] as usize];
            }
            if valid >= k && log_p_sum >= min_log_prob {
                let km = if rcomp && rev > fwd { rev } else { fwd };
                cb(km);
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
            log_p_sum = 0.0;
        }
    }
}

/// Encodes a single `k`-mer starting at `pos` in `seq`. Returns `None` if it contains an invalid base.
#[inline]
pub fn encode_kmer_at(seq: &[u8], pos: usize, k: usize, rcomp: bool) -> Option<u64> {
    if pos + k > seq.len() {
        return None;
    }
    let rev_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    for &byte in &seq[pos..pos + k] {
        let enc = BASE_ENC[byte as usize];
        if enc >= 4 {
            return None;
        }
        let b = enc as u64;
        fwd = (fwd << 2) | b;
        rev = (rev >> 2) | ((3u64 - b) << rev_shift);
    }
    Some(if rcomp && rev > fwd { rev } else { fwd })
}

/// Fast deterministic `Xoshiro256**` PRNG seeded via SplitMix64.
#[derive(Debug, Clone)]
pub struct Rng {
    s: [u64; 4],
    spare_normal: Option<f64>,
}

impl Rng {
    pub fn from_seed(mut seed: u64) -> Self {
        let mut sm = || {
            seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
            hash64(seed)
        };
        let mut s = [sm(), sm(), sm(), sm()];
        if s == [0, 0, 0, 0] {
            s[0] = 1;
        }
        Self {
            s,
            spare_normal: None,
        }
    }

    #[inline(always)]
    pub fn next_u64(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    /// Uniform float in `[0.0, 1.0)`.
    #[inline(always)]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Uniform integer in `[0, upper)`.
    #[inline(always)]
    pub fn gen_range_usize(&mut self, upper: usize) -> usize {
        if upper <= 1 {
            return 0;
        }
        // Lemire's fast ranged reduction.
        (((self.next_u64() as u128) * (upper as u128)) >> 64) as usize
    }

    /// Standard normal `N(0, 1)` variate via Marsaglia polar method.
    pub fn next_normal(&mut self) -> f64 {
        if let Some(z) = self.spare_normal.take() {
            return z;
        }
        loop {
            let u = 2.0 * self.next_f64() - 1.0;
            let v = 2.0 * self.next_f64() - 1.0;
            let s = u * u + v * v;
            if s > 0.0 && s < 1.0 {
                let m = (-2.0 * s.ln() / s).sqrt();
                self.spare_normal = Some(v * m);
                return u * m;
            }
        }
    }
}

/// Compact 8-byte-per-slot open-addressed `u64` hash set using `u64::MAX` as the empty sentinel.
pub struct CompactU64Set {
    slots: Vec<u64>,
    mask: usize,
    len: usize,
    grow_at: usize,
}

impl CompactU64Set {
    const EMPTY: u64 = u64::MAX;

    pub fn with_capacity(cap_hint: usize) -> Self {
        let cap = (cap_hint.max(16) * 4 / 3).next_power_of_two();
        Self {
            slots: vec![Self::EMPTY; cap],
            mask: cap - 1,
            len: 0,
            grow_at: (cap * 7) / 10,
        }
    }

    /// Inserts `key` (must not be `u64::MAX`). Returns `true` if newly inserted.
    #[inline]
    pub fn insert(&mut self, mut key: u64) -> bool {
        if key == Self::EMPTY {
            key ^= 1;
        }
        if self.len >= self.grow_at {
            self.rehash();
        }
        let mut idx = (hash64(key) as usize) & self.mask;
        loop {
            let slot = self.slots[idx];
            if slot == Self::EMPTY {
                self.slots[idx] = key;
                self.len += 1;
                return true;
            }
            if slot == key {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn rehash(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![Self::EMPTY; new_cap];
        for &k in &self.slots {
            if k != Self::EMPTY {
                let mut idx = (hash64(k) as usize) & new_mask;
                while new_slots[idx] != Self::EMPTY {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = k;
            }
        }
        self.slots = new_slots;
        self.mask = new_mask;
        self.grow_at = (new_cap * 7) / 10;
    }
}
