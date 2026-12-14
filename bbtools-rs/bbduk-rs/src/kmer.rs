//! High-speed 2-bit rolling k-mer hash table (`k = 1..=31`) with `hdist = 0|1|2`,
//! reverse-complement canonicalization (`rcomp=t|f`), and tip `mink` matching.

use crate::io::RefSequence;

/// Base-to-2bit lookup (`A=0, C=1, G=2, T/U=3, invalid=255`).
pub const BASE_TO_2BIT: [u8; 256] = {
    let mut t = [255u8; 256];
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

/// DNA complement byte lookup table.
pub const COMPLEMENT_BYTE: [u8; 256] = {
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

const EMPTY_KEY: u64 = u64::MAX;
const MAX_PREEXPAND_ENTRIES: usize = 30_000_000;

/// Reverse-complement a 2-bit encoded `k`-mer (`1 <= k <= 31`).
#[allow(dead_code)]
#[inline(always)]
pub fn revcomp_kmer(mut kmer: u64, k: usize) -> u64 {
    let mut rc = 0u64;
    for _ in 0..k {
        rc = (rc << 2) | ((kmer & 3) ^ 3);
        kmer >>= 2;
    }
    rc
}

#[inline(always)]
fn hash_slot(key: u64, shift: u32) -> usize {
    let h = (key ^ (key >> 31)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    (h >> shift) as usize
}

/// Flat open-addressed hash map from 2-bit k-mer (`u64`) to reference ID (`u32`).
/// Keys and values live in parallel arrays so cache misses on clean reads only touch `keys`.
#[derive(Debug, Clone)]
pub struct KmerMap {
    keys: Vec<u64>,
    vals: Vec<u32>,
    mask: usize,
    shift: u32,
    len: usize,
}

impl KmerMap {
    pub fn with_capacity(expected_items: usize) -> Self {
        let min_cap = ((expected_items.max(16) as f64) / 0.58).ceil() as usize;
        let cap = min_cap.next_power_of_two().max(64);
        let log2_cap = cap.trailing_zeros();
        Self {
            keys: vec![EMPTY_KEY; cap],
            vals: vec![0u32; cap],
            mask: cap - 1,
            shift: 64 - log2_cap,
            len: 0,
        }
    }

    #[allow(dead_code)]
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    fn grow(&mut self) {
        let new_cap = (self.keys.len() * 2).max(64);
        let new_mask = new_cap - 1;
        let new_shift = 64 - new_cap.trailing_zeros();
        let mut new_keys = vec![EMPTY_KEY; new_cap];
        let mut new_vals = vec![0u32; new_cap];
        for i in 0..self.keys.len() {
            let k = self.keys[i];
            if k != EMPTY_KEY {
                let mut slot = hash_slot(k, new_shift);
                while new_keys[slot] != EMPTY_KEY {
                    slot = (slot + 1) & new_mask;
                }
                new_keys[slot] = k;
                new_vals[slot] = self.vals[i];
            }
        }
        self.keys = new_keys;
        self.vals = new_vals;
        self.mask = new_mask;
        self.shift = new_shift;
    }

    /// Insert `key -> val` if not already present.
    #[inline]
    pub fn insert_if_absent(&mut self, key: u64, val: u32) {
        if (self.len + 1) * 10 >= self.keys.len() * 6 {
            self.grow();
        }
        let mut slot = hash_slot(key, self.shift);
        loop {
            let cur = self.keys[slot];
            if cur == EMPTY_KEY {
                self.keys[slot] = key;
                self.vals[slot] = val;
                self.len += 1;
                return;
            }
            if cur == key {
                return;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    /// Look up `key`, returning its reference ID if present.
    #[inline(always)]
    pub fn get(&self, key: u64) -> Option<u32> {
        let mut slot = hash_slot(key, self.shift);
        loop {
            let cur = unsafe { *self.keys.get_unchecked(slot) };
            if cur == key {
                return Some(unsafe { *self.vals.get_unchecked(slot) });
            }
            if cur == EMPTY_KEY {
                return None;
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

/// K-mer trimming direction for `ktrim=`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KtrimMode {
    None,
    Right,
    Left,
}

/// Complete k-mer index supporting `k=1..=31`, `mink`, `hdist=0|1|2`, and `rcomp=t|f`.
#[derive(Debug)]
pub struct KmerIndex {
    pub k: usize,
    pub mink: usize,
    #[allow(dead_code)]
    pub hdist: usize,
    pub rcomp: bool,
    #[allow(dead_code)]
    pub ktrim: KtrimMode,
    pub ref_names: Vec<String>,
    main: KmerMap,
    query_hdist: usize,
    /// Optional short tip-kmer tables for lengths `mink..k` (index `len - mink`).
    mink_tables: Vec<KmerMap>,
}

impl KmerIndex {
    pub fn build(
        refs: &[RefSequence],
        k: usize,
        mink: usize,
        hdist: usize,
        rcomp: bool,
        ktrim: KtrimMode,
    ) -> Self {
        assert!((1..=31).contains(&k), "k must be in 1..=31");
        let hdist = hdist.min(2);
        let ref_names: Vec<String> = refs.iter().map(|r| r.name.clone()).collect();

        // Estimate unique raw k-mer count to choose pre-expansion vs query-time probing.
        let approx_raw: usize = refs
            .iter()
            .map(|r| r.seq.len().saturating_sub(k.saturating_sub(1)))
            .sum();

        let (table_hdist, query_hdist) = match hdist {
            0 => (0, 0),
            1 => {
                if approx_raw.saturating_mul(3 * k + 1) <= MAX_PREEXPAND_ENTRIES {
                    (1, 0)
                } else {
                    (0, 1)
                }
            }
            _ => {
                // Meet-in-the-middle for hdist=2: 1 mismatch in index + 1 mismatch at query.
                if approx_raw.saturating_mul(3 * k + 1) <= MAX_PREEXPAND_ENTRIES {
                    (1, 1)
                } else {
                    (0, 2)
                }
            }
        };

        let expected = if table_hdist == 1 {
            approx_raw.saturating_mul(3 * k + 1).min(MAX_PREEXPAND_ENTRIES)
        } else {
            approx_raw
        };
        let mut main = KmerMap::with_capacity(expected);
        let mask = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);

        // Pass 1: exact k-mers first so exact ref_id takes precedence over mutated neighbors.
        for (ref_id, r) in refs.iter().enumerate() {
            let rid = ref_id as u32;
            let mut fwd = 0u64;
            let mut rev = 0u64;
            let mut valid = 0usize;
            for &b in &r.seq {
                let c = BASE_TO_2BIT[b as usize];
                if c < 4 {
                    fwd = ((fwd << 2) | c as u64) & mask;
                    rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
                    valid += 1;
                    if valid >= k {
                        let key = if rcomp { fwd.min(rev) } else { fwd };
                        main.insert_if_absent(key, rid);
                    }
                } else {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                }
            }
        }

        // Pass 2: 1-mismatch expansion when pre-expanding.
        if table_hdist == 1 {
            for (ref_id, r) in refs.iter().enumerate() {
                let rid = ref_id as u32;
                let mut fwd = 0u64;
                let mut rev = 0u64;
                let mut valid = 0usize;
                for &b in &r.seq {
                    let c = BASE_TO_2BIT[b as usize];
                    if c < 4 {
                        fwd = ((fwd << 2) | c as u64) & mask;
                        rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
                        valid += 1;
                        if valid >= k {
                            for pos in 0..k {
                                let shift = 2 * pos;
                                let rc_pos_shift = 2 * (k - 1 - pos);
                                for delta in 1u64..=3 {
                                    let mf = fwd ^ (delta << shift);
                                    let key = if rcomp {
                                        let mr = rev ^ (delta << rc_pos_shift);
                                        mf.min(mr)
                                    } else {
                                        mf
                                    };
                                    main.insert_if_absent(key, rid);
                                }
                            }
                        }
                    } else {
                        fwd = 0;
                        rev = 0;
                        valid = 0;
                    }
                }
            }
        }

        // Build short tip-kmer tables when mink is active for right/left k-trimming.
        let mut mink_tables = Vec::new();
        if mink > 0 && mink < k && ktrim != KtrimMode::None {
            let n_lens = k - mink;
            for idx in 0..n_lens {
                let len = mink + idx;
                let lmask = (1u64 << (2 * len)) - 1;
                let lrc_shift = 2 * (len - 1);
                let mut table = KmerMap::with_capacity(refs.len().saturating_mul(64));

                for (ref_id, r) in refs.iter().enumerate() {
                    let rid = ref_id as u32;
                    if r.seq.len() < len {
                        continue;
                    }
                    // Index tip k-mers (prefix for ktrim=r, suffix for ktrim=l) with optional hdist=1.
                    let tip_slice = match ktrim {
                        KtrimMode::Right => &r.seq[..len],
                        KtrimMode::Left => &r.seq[r.seq.len() - len..],
                        KtrimMode::None => &[],
                    };
                    if let Some((tf, tr)) = encode_exact_kmer(tip_slice) {
                        let key = if rcomp { tf.min(tr) } else { tf };
                        table.insert_if_absent(key, rid);
                        if hdist >= 1 {
                            for pos in 0..len {
                                let sh = 2 * pos;
                                let rsh = 2 * (len - 1 - pos);
                                for delta in 1u64..=3 {
                                    let mf = tf ^ (delta << sh);
                                    let mkey = if rcomp {
                                        mf.min(tr ^ (delta << rsh))
                                    } else {
                                        mf
                                    };
                                    table.insert_if_absent(mkey, rid);
                                }
                            }
                        }
                    }
                    // Also index reverse-complement opposite tip when rcomp=t.
                    if rcomp {
                        let opp_slice = match ktrim {
                            KtrimMode::Right => &r.seq[r.seq.len() - len..],
                            KtrimMode::Left => &r.seq[..len],
                            KtrimMode::None => &[],
                        };
                        if let Some((tf, tr)) = encode_exact_kmer(opp_slice) {
                            let key = tf.min(tr);
                            table.insert_if_absent(key, rid);
                            if hdist >= 1 {
                                for pos in 0..len {
                                    let sh = 2 * pos;
                                    let rsh = 2 * (len - 1 - pos);
                                    for delta in 1u64..=3 {
                                        let mf = tf ^ (delta << sh);
                                        let mr = tr ^ (delta << rsh);
                                        table.insert_if_absent(mf.min(mr), rid);
                                    }
                                }
                            }
                        }
                    }

                    // For short adapter-like references (<= 500 bp), also index exact internal L-mers.
                    if r.seq.len() <= 500 {
                        let mut fwd = 0u64;
                        let mut rev = 0u64;
                        let mut valid = 0usize;
                        for &b in &r.seq {
                            let c = BASE_TO_2BIT[b as usize];
                            if c < 4 {
                                fwd = ((fwd << 2) | c as u64) & lmask;
                                rev = (rev >> 2) | (((c ^ 3) as u64) << lrc_shift);
                                valid += 1;
                                if valid >= len {
                                    let key = if rcomp { fwd.min(rev) } else { fwd };
                                    table.insert_if_absent(key, rid);
                                }
                            } else {
                                fwd = 0;
                                rev = 0;
                                valid = 0;
                            }
                        }
                    }
                }
                mink_tables.push(table);
            }
        }

        Self {
            k,
            mink,
            hdist,
            rcomp,
            ktrim,
            ref_names,
            main,
            query_hdist,
            mink_tables,
        }
    }

    #[allow(dead_code)]
    pub fn is_empty(&self) -> bool {
        self.main.is_empty() && self.mink_tables.is_empty()
    }

    #[allow(dead_code)]
    pub fn num_kmers(&self) -> usize {
        self.main.len()
    }

    #[inline(always)]
    fn lookup_main(&self, fwd: u64, rev: u64) -> Option<u32> {
        let key = if self.rcomp { fwd.min(rev) } else { fwd };
        if let Some(rid) = self.main.get(key) {
            return Some(rid);
        }
        if self.query_hdist == 0 {
            return None;
        }
        let k = self.k;
        // 1-mismatch query probing (also serves as second half of meet-in-the-middle for hdist=2).
        for pos in 0..k {
            let sh = 2 * pos;
            let rsh = 2 * (k - 1 - pos);
            for delta in 1u64..=3 {
                let mf = fwd ^ (delta << sh);
                let mkey = if self.rcomp {
                    mf.min(rev ^ (delta << rsh))
                } else {
                    mf
                };
                if let Some(rid) = self.main.get(mkey) {
                    return Some(rid);
                }
            }
        }
        if self.query_hdist >= 2 {
            for p1 in 0..k {
                let sh1 = 2 * p1;
                let rsh1 = 2 * (k - 1 - p1);
                for d1 in 1u64..=3 {
                    let f1 = fwd ^ (d1 << sh1);
                    let r1 = rev ^ (d1 << rsh1);
                    for p2 in (p1 + 1)..k {
                        let sh2 = 2 * p2;
                        let rsh2 = 2 * (k - 1 - p2);
                        for d2 in 1u64..=3 {
                            let f2 = f1 ^ (d2 << sh2);
                            let mkey = if self.rcomp {
                                f2.min(r1 ^ (d2 << rsh2))
                            } else {
                                f2
                            };
                            if let Some(rid) = self.main.get(mkey) {
                                return Some(rid);
                            }
                        }
                    }
                }
            }
        }
        None
    }

    /// Filter-mode check: returns `Some((hit_count, first_ref_id))` when at least `min_hits`
    /// k-mers in `seq` match the reference index.
    pub fn match_filter(&self, seq: &[u8], min_hits: usize) -> Option<(usize, u32)> {
        if seq.len() < self.k || self.main.is_empty() {
            return None;
        }
        let k = self.k;
        let mask = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);
        let mut fwd = 0u64;
        let mut rev = 0u64;
        let mut valid = 0usize;
        let mut hits = 0usize;
        let mut first_rid = 0u32;

        for &b in seq {
            let c = BASE_TO_2BIT[b as usize];
            if c < 4 {
                fwd = ((fwd << 2) | c as u64) & mask;
                rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
                valid += 1;
                if valid >= k {
                    if let Some(rid) = self.lookup_main(fwd, rev) {
                        if hits == 0 {
                            first_rid = rid;
                        }
                        hits += 1;
                        if hits >= min_hits {
                            return Some((hits, first_rid));
                        }
                    }
                }
            } else {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
        }
        None
    }

    /// `ktrim=r`: find leftmost k-mer match position (including right-tip `mink` matches).
    /// Returns `Some((trim_pos, ref_id))` where `seq[trim_pos..]` should be removed.
    pub fn find_right_trim(&self, seq: &[u8]) -> Option<(usize, u32)> {
        let len = seq.len();
        let k = self.k;
        if len >= k && !self.main.is_empty() {
            let mask = (1u64 << (2 * k)) - 1;
            let rc_shift = 2 * (k - 1);
            let mut fwd = 0u64;
            let mut rev = 0u64;
            let mut valid = 0usize;
            for (i, &b) in seq.iter().enumerate() {
                let c = BASE_TO_2BIT[b as usize];
                if c < 4 {
                    fwd = ((fwd << 2) | c as u64) & mask;
                    rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
                    valid += 1;
                    if valid >= k {
                        if let Some(rid) = self.lookup_main(fwd, rev) {
                            return Some((i + 1 - k, rid));
                        }
                    }
                } else {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                }
            }
        }

        // Check right-tip shorter k-mers from longest (`min(len, k-1)`) down to `mink`.
        if !self.mink_tables.is_empty() && len >= self.mink {
            let max_l = len.min(k - 1);
            for l in (self.mink..=max_l).rev() {
                let start = len - l;
                if let Some((tf, tr)) = encode_exact_kmer(&seq[start..]) {
                    let key = if self.rcomp { tf.min(tr) } else { tf };
                    if let Some(rid) = self.mink_tables[l - self.mink].get(key) {
                        return Some((start, rid));
                    }
                }
            }
        }
        None
    }

    /// `ktrim=l`: find rightmost k-mer match end position (including left-tip `mink` matches).
    /// Returns `Some((new_start, ref_id))` where `seq[..new_start]` should be removed.
    pub fn find_left_trim(&self, seq: &[u8]) -> Option<(usize, u32)> {
        let len = seq.len();
        let k = self.k;
        let mut best: Option<(usize, u32)> = None;

        if len >= k && !self.main.is_empty() {
            let mask = (1u64 << (2 * k)) - 1;
            let rc_shift = 2 * (k - 1);
            let mut fwd = 0u64;
            let mut rev = 0u64;
            let mut valid = 0usize;
            for (i, &b) in seq.iter().enumerate() {
                let c = BASE_TO_2BIT[b as usize];
                if c < 4 {
                    fwd = ((fwd << 2) | c as u64) & mask;
                    rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
                    valid += 1;
                    if valid >= k {
                        if let Some(rid) = self.lookup_main(fwd, rev) {
                            best = Some((i + 1, rid));
                        }
                    }
                } else {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                }
            }
        }

        if best.is_some() {
            return best;
        }

        if !self.mink_tables.is_empty() && len >= self.mink {
            let max_l = len.min(k - 1);
            for l in (self.mink..=max_l).rev() {
                if let Some((tf, tr)) = encode_exact_kmer(&seq[..l]) {
                    let key = if self.rcomp { tf.min(tr) } else { tf };
                    if let Some(rid) = self.mink_tables[l - self.mink].get(key) {
                        return Some((l, rid));
                    }
                }
            }
        }
        None
    }

    /// `kmask=`: mask all bases covered by matching k-mers in `seq`.
    /// Returns `Some((masked_bases, first_ref_id))` if at least one k-mer matched.
    pub fn mask_kmers(&self, seq: &mut [u8], mask_char: Option<u8>) -> Option<(usize, u32)> {
        let len = seq.len();
        let k = self.k;
        if len < k || self.main.is_empty() {
            return None;
        }
        let mask = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);
        let mut fwd = 0u64;
        let mut rev = 0u64;
        let mut valid = 0usize;
        let mut first_rid: Option<u32> = None;
        let mut hit_ends: Vec<usize> = Vec::new();

        for (i, &b) in seq.iter().enumerate() {
            let c = BASE_TO_2BIT[b as usize];
            if c < 4 {
                fwd = ((fwd << 2) | c as u64) & mask;
                rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
                valid += 1;
                if valid >= k {
                    if let Some(rid) = self.lookup_main(fwd, rev) {
                        if first_rid.is_none() {
                            first_rid = Some(rid);
                        }
                        hit_ends.push(i + 1);
                    }
                }
            } else {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
        }

        let rid = first_rid?;
        let mut masked = 0usize;
        let mut covered_until = 0usize;
        for end in hit_ends {
            let start = (end - k).max(covered_until);
            for b in &mut seq[start..end] {
                match mask_char {
                    Some(ch) => *b = ch,
                    None => *b = b.to_ascii_lowercase(),
                }
                masked += 1;
            }
            covered_until = end;
        }
        Some((masked, rid))
    }
}

#[inline]
fn encode_exact_kmer(slice: &[u8]) -> Option<(u64, u64)> {
    let len = slice.len();
    if len == 0 || len > 31 {
        return None;
    }
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let rc_shift = 2 * (len - 1);
    for &b in slice {
        let c = BASE_TO_2BIT[b as usize];
        if c >= 4 {
            return None;
        }
        fwd = (fwd << 2) | c as u64;
        rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
    }
    Some((fwd, rev))
}
