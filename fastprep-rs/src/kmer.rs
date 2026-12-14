//! 2-bit DNA k-mer hashing, Bloom-accelerated open-addressed sets, adapter index, and PhiX/artifact filter.

/// ASCII -> 2-bit DNA encoding (`A=0, C=1, G=2, T=3`, invalid = `0xFF`).
pub const BASE_TO_2BIT: [u8; 256] = {
    let mut t = [0xFFu8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Fast SplitMix64 mixing function for 64-bit k-mer hashing.
#[inline(always)]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Compute the reverse complement of a 2-bit encoded k-mer of length `k` (1..=31).
#[inline(always)]
pub fn revcomp_kmer(mut kmer: u64, k: usize) -> u64 {
    let mut rc = 0u64;
    for _ in 0..k {
        rc = (rc << 2) | (3 - (kmer & 3));
        kmer >>= 2;
    }
    rc
}

/// Compact 256 KiB (2,097,152-bit) Bloom filter residing in L2 cache for fast negative k-mer rejection.
pub struct BloomFilter {
    bits: Vec<u64>,
    mask: usize,
}

impl BloomFilter {
    /// Allocate a Bloom filter with `num_words` 64-bit words (must be power of two).
    pub fn with_words(num_words: usize) -> Self {
        let words = num_words.next_power_of_two().max(64);
        Self {
            bits: vec![0u64; words],
            mask: (words * 64) - 1,
        }
    }

    #[inline(always)]
    pub fn insert(&mut self, key: u64) {
        let h1 = mix64(key);
        let h2 = h1.rotate_left(31).wrapping_mul(0x9e3779b97f4a7c15);
        let i1 = (h1 as usize) & self.mask;
        let i2 = (h2 as usize) & self.mask;
        self.bits[i1 >> 6] |= 1u64 << (i1 & 63);
        self.bits[i2 >> 6] |= 1u64 << (i2 & 63);
    }

    #[inline(always)]
    pub fn may_contain(&self, key: u64) -> bool {
        let h1 = mix64(key);
        let i1 = (h1 as usize) & self.mask;
        if (self.bits[i1 >> 6] & (1u64 << (i1 & 63))) == 0 {
            return false;
        }
        let h2 = h1.rotate_left(31).wrapping_mul(0x9e3779b97f4a7c15);
        let i2 = (h2 as usize) & self.mask;
        (self.bits[i2 >> 6] & (1u64 << (i2 & 63))) != 0
    }
}

const EMPTY_KEY: u64 = u64::MAX;

/// Flat open-addressed linear-probing `u64` hash set with optional L2 Bloom pre-filter.
pub struct KmerSet {
    slots: Vec<u64>,
    mask: usize,
    len: usize,
    bloom: BloomFilter,
}

impl KmerSet {
    pub fn with_capacity(expected: usize, bloom_words: usize) -> Self {
        let cap = (expected.saturating_mul(2).max(64)).next_power_of_two();
        Self {
            slots: vec![EMPTY_KEY; cap],
            mask: cap - 1,
            len: 0,
            bloom: BloomFilter::with_words(bloom_words),
        }
    }

    #[cfg(test)]
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![EMPTY_KEY; new_cap];
        for &k in &self.slots {
            if k != EMPTY_KEY {
                let mut idx = (mix64(k) as usize) & new_mask;
                while new_slots[idx] != EMPTY_KEY {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = k;
            }
        }
        self.slots = new_slots;
        self.mask = new_mask;
    }

    pub fn insert(&mut self, key: u64) -> bool {
        debug_assert!(key != EMPTY_KEY);
        if (self.len + 1) * 10 >= self.slots.len() * 7 {
            self.grow();
        }
        let mut idx = (mix64(key) as usize) & self.mask;
        loop {
            let slot = self.slots[idx];
            if slot == EMPTY_KEY {
                self.slots[idx] = key;
                self.len += 1;
                self.bloom.insert(key);
                return true;
            }
            if slot == key {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline(always)]
    pub fn contains(&self, key: u64) -> bool {
        if self.len == 0 || !self.bloom.may_contain(key) {
            return false;
        }
        let mut idx = (mix64(key) as usize) & self.mask;
        loop {
            let slot = unsafe { *self.slots.get_unchecked(idx) };
            if slot == key {
                return true;
            }
            if slot == EMPTY_KEY {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Insert a canonical k-mer and optionally all 1-mismatch Hamming neighbors into `set`.
fn insert_with_hdist(set: &mut KmerSet, fwd: u64, k: usize, hdist: usize) {
    let rc = revcomp_kmer(fwd, k);
    set.insert(fwd.min(rc));
    if hdist >= 1 {
        for pos in 0..k {
            let shift = pos * 2;
            let orig = (fwd >> shift) & 3;
            let cleared = fwd & !(3u64 << shift);
            for alt in 0..4u64 {
                if alt != orig {
                    let mut_fwd = cleared | (alt << shift);
                    let mut_rc = revcomp_kmer(mut_fwd, k);
                    set.insert(mut_fwd.min(mut_rc));
                }
            }
        }
    }
}

/// Adapter trimming index supporting full k-mer matching (`k=23`, `hdist=1`) and
/// right-end partial matching (`mink=11..k-1`).
pub struct AdapterIndex {
    pub k: usize,
    pub mink: usize,
    pub hdist: usize,
    /// Pre-expanded canonical k-mer set (includes hdist=1 neighbors when small).
    full_kmers: KmerSet,
    /// Whether `full_kmers` already has 1-mismatch neighbors expanded.
    hdist_preexpanded: bool,
    /// Right-end prefix sets indexed by `(len - mink)` for `len` in `mink..k`.
    /// Stores forward prefixes (and reverse-complement suffixes) of adapter sequences.
    mink_sets: Vec<KmerSet>,
}

impl AdapterIndex {
    /// Build an adapter k-mer index from a list of adapter DNA sequences.
    pub fn build(seqs: &[&[u8]], k: usize, mink: usize, hdist: usize) -> Self {
        let k = k.clamp(11, 31);
        let mink = mink.clamp(8, k);
        let mask = (1u64 << (2 * k)) - 1;

        // First collect exact canonical k-mers to decide whether to pre-expand hdist=1.
        let mut exact_fwd: Vec<u64> = Vec::new();
        for &seq in seqs {
            if seq.len() < k {
                continue;
            }
            let mut fwd = 0u64;
            let mut valid = 0usize;
            for &b in seq {
                let code = BASE_TO_2BIT[b as usize];
                if code == 0xFF {
                    fwd = 0;
                    valid = 0;
                } else {
                    fwd = ((fwd << 2) | (code as u64)) & mask;
                    valid += 1;
                    if valid >= k {
                        exact_fwd.push(fwd);
                    }
                }
            }
        }

        // Deduplicate canonical exact k-mers before deciding expansion budget.
        let mut canonical_exact: Vec<u64> = exact_fwd
            .iter()
            .map(|&f| f.min(revcomp_kmer(f, k)))
            .collect();
        canonical_exact.sort_unstable();
        canonical_exact.dedup();

        let hdist_preexpanded = hdist >= 1 && canonical_exact.len() <= 20_000;
        let expected_full = if hdist_preexpanded {
            canonical_exact.len() * (1 + 3 * k)
        } else {
            canonical_exact.len().max(64)
        };
        // 32768 u64 words = 256 KiB Bloom filter (fits in L2 cache)
        let mut full_kmers = KmerSet::with_capacity(expected_full, 32_768);
        for &canon in &canonical_exact {
            if hdist_preexpanded {
                insert_with_hdist(&mut full_kmers, canon, k, 1);
            } else {
                full_kmers.insert(canon);
            }
        }

        // Build right-end partial prefix sets for lengths mink..k
        let mut mink_sets = Vec::with_capacity(k.saturating_sub(mink));
        for len in mink..k {
            // Collect adapter prefixes of length `len` (plus RC prefixes for reverse-strand adapters)
            let mut prefix_keys: Vec<u64> = Vec::new();
            for &seq in seqs {
                if seq.len() >= len {
                    if let Some(code) = encode_kmer(&seq[..len]) {
                        prefix_keys.push(code);
                    }
                    // Also allow reverse-complement of adapter prefix (matching adapter read-through)
                    let tail = &seq[seq.len() - len..];
                    if let Some(tail_code) = encode_kmer(tail) {
                        prefix_keys.push(revcomp_kmer(tail_code, len));
                    }
                }
            }
            prefix_keys.sort_unstable();
            prefix_keys.dedup();

            // Expand 1-mismatch neighbors for partial lengths >= 15 when hdist >= 1 and set is small
            let expand_mink = hdist >= 1 && len >= 15 && prefix_keys.len() <= 2_000;
            let cap = if expand_mink {
                prefix_keys.len() * (1 + 3 * len)
            } else {
                prefix_keys.len().max(64)
            };
            let mut set = KmerSet::with_capacity(cap, 4_096);
            for key in prefix_keys {
                set.insert(key);
                if expand_mink {
                    for pos in 0..len {
                        let shift = pos * 2;
                        let orig = (key >> shift) & 3;
                        let cleared = key & !(3u64 << shift);
                        for alt in 0..4u64 {
                            if alt != orig {
                                set.insert(cleared | (alt << shift));
                            }
                        }
                    }
                }
            }
            mink_sets.push(set);
        }

        Self {
            k,
            mink,
            hdist,
            full_kmers,
            hdist_preexpanded,
            mink_sets,
        }
    }

    /// Return the leftmost 0-based coordinate where adapter sequence begins (for right-trimming `ktrim=r`).
    pub fn find_right_trim_pos(&self, seq: &[u8]) -> Option<usize> {
        let len = seq.len();
        if len < self.mink {
            return None;
        }

        // 1. Scan full k-mers left-to-right (rolling 2-bit forward + RC canonical k-mer)
        if len >= self.k && !self.full_kmers.is_empty() {
            let k = self.k;
            let mask = (1u64 << (2 * k)) - 1;
            let rc_shift = 2 * (k - 1);
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut valid = 0usize;

            for (i, &b) in seq.iter().enumerate() {
                let code = BASE_TO_2BIT[b as usize];
                if code == 0xFF {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    continue;
                }
                fwd = ((fwd << 2) | (code as u64)) & mask;
                rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
                valid += 1;
                if valid >= k {
                    let canon = fwd.min(rc);
                    if self.full_kmers.contains(canon) {
                        return Some(i + 1 - k);
                    }
                    if self.hdist >= 1 && !self.hdist_preexpanded {
                        if self.contains_hdist1_fallback(fwd) {
                            return Some(i + 1 - k);
                        }
                    }
                }
            }
        }

        // 2. Check right-end partial adapter prefixes for lengths (k - 1) down to mink
        //    Encode the trailing valid bases once from right to left and test each suffix length in O(1).
        let max_partial = (self.k - 1).min(len);
        let mut suffix_code = 0u64;
        let mut hit_pos: Option<usize> = None;
        for plen in 1..=max_partial {
            let b = seq[len - plen];
            let code = BASE_TO_2BIT[b as usize];
            if code == 0xFF {
                break;
            }
            suffix_code |= (code as u64) << (2 * (plen - 1));
            if plen >= self.mink {
                let set = &self.mink_sets[plen - self.mink];
                if !set.is_empty() && set.contains(suffix_code) {
                    // Keep the longest (leftmost) matching partial adapter prefix
                    hit_pos = Some(len - plen);
                }
            }
        }
        hit_pos
    }

    fn contains_hdist1_fallback(&self, fwd: u64) -> bool {
        for pos in 0..self.k {
            let shift = pos * 2;
            let orig = (fwd >> shift) & 3;
            let cleared = fwd & !(3u64 << shift);
            for alt in 0..4u64 {
                if alt != orig {
                    let m = cleared | (alt << shift);
                    let canon = m.min(revcomp_kmer(m, self.k));
                    if self.full_kmers.contains(canon) {
                        return true;
                    }
                }
            }
        }
        false
    }
}

/// Canonical `k=31` contaminant/PhiX/artifact k-mer filter index.
pub struct FilterIndex {
    pub k: usize,
    kmers: KmerSet,
}

impl FilterIndex {
    pub fn build(seqs: &[&[u8]], k: usize) -> Self {
        let k = k.clamp(15, 31);
        let mask = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);
        let total_bp: usize = seqs.iter().map(|s| s.len()).sum();
        let mut kmers = KmerSet::with_capacity(total_bp.max(256), 32_768);

        for &seq in seqs {
            if seq.len() < k {
                continue;
            }
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut valid = 0usize;
            for &b in seq {
                let code = BASE_TO_2BIT[b as usize];
                if code == 0xFF {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    continue;
                }
                fwd = ((fwd << 2) | (code as u64)) & mask;
                rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
                valid += 1;
                if valid >= k {
                    kmers.insert(fwd.min(rc));
                }
            }
        }
        Self { k, kmers }
    }

    #[cfg(test)]
    #[inline]
    pub fn num_kmers(&self) -> usize {
        self.kmers.len()
    }

    /// Return `true` if `seq` contains at least `min_hits` canonical k-mers from the index.
    #[inline]
    pub fn matches(&self, seq: &[u8], min_hits: usize) -> bool {
        if self.kmers.is_empty() || seq.len() < self.k {
            return false;
        }
        let k = self.k;
        let mask = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut hits = 0usize;

        for &b in seq {
            let code = BASE_TO_2BIT[b as usize];
            if code == 0xFF {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            fwd = ((fwd << 2) | (code as u64)) & mask;
            rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
            valid += 1;
            if valid >= k {
                if self.kmers.contains(fwd.min(rc)) {
                    hits += 1;
                    if hits >= min_hits {
                        return true;
                    }
                }
            }
        }
        false
    }
}

/// Encode a DNA slice (`len <= 31`) into a 2-bit `u64`, returning `None` if any non-ACGT base occurs.
#[inline]
pub fn encode_kmer(slice: &[u8]) -> Option<u64> {
    let mut val = 0u64;
    for &b in slice {
        let code = BASE_TO_2BIT[b as usize];
        if code == 0xFF {
            return None;
        }
        val = (val << 2) | (code as u64);
    }
    Some(val)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builtins::{BUILTIN_ADAPTER_SEQS, BUILTIN_PHIX_SEQS};
    use crate::fastq::revcomp;

    #[test]
    fn test_adapter_exact_hdist1_and_mink() {
        let adapters: Vec<&[u8]> = BUILTIN_ADAPTER_SEQS.iter().map(|s| s.as_bytes()).collect();
        let idx = AdapterIndex::build(&adapters, 23, 11, 1);

        let bio = b"CGTACGTTAGCGATCGATTCGATCGATCGTTAGCTAGCATCGATCGTAGCTAGCTAGCAT";
        // Exact TruSeq R1 adapter appended
        let mut r_exact = bio.to_vec();
        r_exact.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        assert_eq!(idx.find_right_trim_pos(&r_exact), Some(bio.len()));

        // 1-mismatch TruSeq R1 adapter (hdist=1)
        let mut r_mm1 = bio.to_vec();
        r_mm1.extend_from_slice(b"AGATCGGAAGTGCACACGTCTGAACTCCAGTCAC"); // A->T at offset 10
        assert_eq!(idx.find_right_trim_pos(&r_mm1), Some(bio.len()));

        // Right-end partial 12 bp TruSeq adapter (mink=11)
        let mut r_mink = bio.to_vec();
        r_mink.extend_from_slice(b"AGATCGGAAGAG");
        assert_eq!(idx.find_right_trim_pos(&r_mink), Some(bio.len()));

        // Nextera transposase adapter
        let mut r_nex = bio.to_vec();
        r_nex.extend_from_slice(b"CTGTCTCTTATACACATCTCCGAGCCCACGAGAC");
        assert_eq!(idx.find_right_trim_pos(&r_nex), Some(bio.len()));

        // Clean biological read should not match
        assert_eq!(idx.find_right_trim_pos(bio), None);
    }

    #[test]
    fn test_phix_filter_forward_and_rc() {
        let phix: Vec<&[u8]> = BUILTIN_PHIX_SEQS.iter().map(|s| s.as_bytes()).collect();
        let idx = FilterIndex::build(&phix, 31);
        assert!(idx.num_kmers() > 5000);

        let phix_slice = &BUILTIN_PHIX_SEQS[0].as_bytes()[100..250];
        assert!(idx.matches(phix_slice, 1));
        assert!(idx.matches(&revcomp(phix_slice), 1));

        // Unrelated sequence
        let clean = b"GCTAGCATGCATGCTAGCTAGCTACGATCGATCGTAGCTAGCATGCTAGCATGCTAGCTACGATCGATCGTAGCTAG";
        assert!(!idx.matches(clean, 1));
    }
}
