use std::cmp::Ordering;
use std::hash::{Hash, Hasher};

pub const BASE_TO_BITS: [u8; 256] = {
    let mut tbl = [0xFFu8; 256];
    tbl[b'A' as usize] = 0;
    tbl[b'a' as usize] = 0;
    tbl[b'C' as usize] = 1;
    tbl[b'c' as usize] = 1;
    tbl[b'G' as usize] = 2;
    tbl[b'g' as usize] = 2;
    tbl[b'T' as usize] = 3;
    tbl[b't' as usize] = 3;
    tbl
};

pub const BITS_TO_BASE: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[inline(always)]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline(always)]
fn revcomp_u64_full(mut x: u64) -> u64 {
    x = !x;
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4) | ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F);
    x.swap_bytes()
}

pub trait KmerWord: Copy + Eq + Hash + Ord + Send + Sync + std::fmt::Debug + 'static {
    const ZERO: Self;
    const MAX_K: usize;

    fn mask(k: usize) -> Self;
    fn push_right(self, base: u8, mask: Self) -> Self;
    fn push_left(self, base: u8, k: usize) -> Self;
    fn last_base(self) -> u8;
    fn base_at(self, idx_from_left: usize, k: usize) -> u8;
    fn revcomp(self, k: usize) -> Self;
    fn hash64(self) -> u64;

    #[inline(always)]
    fn canonical(fwd: Self, rc: Self) -> Self {
        if fwd <= rc {
            fwd
        } else {
            rc
        }
    }

    #[inline(always)]
    fn to_canonical(self, k: usize) -> Self {
        let rc = self.revcomp(k);
        Self::canonical(self, rc)
    }

    fn append_dna(self, k: usize, out: &mut Vec<u8>) {
        out.reserve(k);
        for i in 0..k {
            out.push(BITS_TO_BASE[self.base_at(i, k) as usize]);
        }
    }
}

impl KmerWord for u64 {
    const ZERO: Self = 0;
    const MAX_K: usize = 31;

    #[inline(always)]
    fn mask(k: usize) -> Self {
        (1u64 << (2 * k)) - 1
    }

    #[inline(always)]
    fn push_right(self, base: u8, mask: Self) -> Self {
        ((self << 2) | (base as u64)) & mask
    }

    #[inline(always)]
    fn push_left(self, base: u8, k: usize) -> Self {
        (self >> 2) | ((base as u64) << (2 * (k - 1)))
    }

    #[inline(always)]
    fn last_base(self) -> u8 {
        (self & 3) as u8
    }

    #[inline(always)]
    fn base_at(self, idx_from_left: usize, k: usize) -> u8 {
        let shift = 2 * (k - 1 - idx_from_left);
        ((self >> shift) & 3) as u8
    }

    #[inline(always)]
    fn revcomp(self, k: usize) -> Self {
        revcomp_u64_full(self) >> (64 - 2 * k)
    }

    #[inline(always)]
    fn hash64(self) -> u64 {
        mix64(self)
    }
}

impl KmerWord for u128 {
    const ZERO: Self = 0;
    const MAX_K: usize = 63;

    #[inline(always)]
    fn mask(k: usize) -> Self {
        (1u128 << (2 * k)) - 1
    }

    #[inline(always)]
    fn push_right(self, base: u8, mask: Self) -> Self {
        ((self << 2) | (base as u128)) & mask
    }

    #[inline(always)]
    fn push_left(self, base: u8, k: usize) -> Self {
        (self >> 2) | ((base as u128) << (2 * (k - 1)))
    }

    #[inline(always)]
    fn last_base(self) -> u8 {
        (self & 3) as u8
    }

    #[inline(always)]
    fn base_at(self, idx_from_left: usize, k: usize) -> u8 {
        let shift = 2 * (k - 1 - idx_from_left);
        ((self >> shift) & 3) as u8
    }

    #[inline(always)]
    fn revcomp(self, k: usize) -> Self {
        let lo = revcomp_u64_full(self as u64) as u128;
        let hi = revcomp_u64_full((self >> 64) as u64) as u128;
        ((lo << 64) | hi) >> (128 - 2 * k)
    }

    #[inline(always)]
    fn hash64(self) -> u64 {
        let lo = self as u64;
        let hi = (self >> 64) as u64;
        mix64(lo ^ mix64(hi.wrapping_add(0x9E37_79B9_7F4A_7C15)))
    }
}

#[derive(Copy, Clone, Eq, PartialEq, Debug)]
pub struct Kmer256(pub [u64; 4]);

impl Ord for Kmer256 {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                Ordering::Equal => continue,
                ord => return ord,
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for Kmer256 {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Hash for Kmer256 {
    #[inline(always)]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.hash64());
    }
}

impl KmerWord for Kmer256 {
    const ZERO: Self = Kmer256([0; 4]);
    const MAX_K: usize = 127;

    fn mask(k: usize) -> Self {
        let bits = 2 * k;
        let mut w = [0u64; 4];
        for (i, slot) in w.iter_mut().enumerate() {
            let start = i * 64;
            if bits >= start + 64 {
                *slot = u64::MAX;
            } else if bits > start {
                *slot = (1u64 << (bits - start)) - 1;
            }
        }
        Kmer256(w)
    }

    #[inline(always)]
    fn push_right(self, base: u8, mask: Self) -> Self {
        let w = self.0;
        let m = mask.0;
        let w3 = ((w[3] << 2) | (w[2] >> 62)) & m[3];
        let w2 = ((w[2] << 2) | (w[1] >> 62)) & m[2];
        let w1 = ((w[1] << 2) | (w[0] >> 62)) & m[1];
        let w0 = ((w[0] << 2) | (base as u64)) & m[0];
        Kmer256([w0, w1, w2, w3])
    }

    #[inline(always)]
    fn push_left(self, base: u8, k: usize) -> Self {
        let w = self.0;
        let mut out = [
            (w[0] >> 2) | (w[1] << 62),
            (w[1] >> 2) | (w[2] << 62),
            (w[2] >> 2) | (w[3] << 62),
            w[3] >> 2,
        ];
        let bit_pos = 2 * (k - 1);
        out[bit_pos / 64] |= (base as u64) << (bit_pos % 64);
        Kmer256(out)
    }

    #[inline(always)]
    fn last_base(self) -> u8 {
        (self.0[0] & 3) as u8
    }

    #[inline(always)]
    fn base_at(self, idx_from_left: usize, k: usize) -> u8 {
        let bit_pos = 2 * (k - 1 - idx_from_left);
        ((self.0[bit_pos / 64] >> (bit_pos % 64)) & 3) as u8
    }

    #[inline(always)]
    fn revcomp(self, k: usize) -> Self {
        let rev = [
            revcomp_u64_full(self.0[3]),
            revcomp_u64_full(self.0[2]),
            revcomp_u64_full(self.0[1]),
            revcomp_u64_full(self.0[0]),
        ];
        let shift = 256 - 2 * k;
        let ws = shift / 64;
        let bs = shift % 64;
        let mut out = [0u64; 4];
        for (i, slot) in out.iter_mut().enumerate() {
            let src = i + ws;
            if src < 4 {
                *slot = rev[src] >> bs;
                if bs > 0 && src + 1 < 4 {
                    *slot |= rev[src + 1] << (64 - bs);
                }
            }
        }
        Kmer256(out)
    }

    #[inline(always)]
    fn hash64(self) -> u64 {
        let mut h = mix64(self.0[0]);
        h = mix64(h ^ self.0[1].wrapping_add(0x9E37_79B9_7F4A_7C15));
        h = mix64(h ^ self.0[2].wrapping_add(0xBF58_476D_1CE4_E5B9));
        mix64(h ^ self.0[3].wrapping_add(0x94D0_49BB_1331_11EB))
    }
}

/// Stream canonical k-mers from `seq`, skipping non-ACGT bases and bases below `min_qual`.
#[inline]
pub fn for_each_canonical_kmer<K: KmerWord, F: FnMut(usize, K)>(
    seq: &[u8],
    qual: &[u8],
    k: usize,
    min_qual: u8,
    mut f: F,
) {
    if seq.len() < k {
        return;
    }
    let mask = K::mask(k);
    let q_thresh = min_qual.saturating_add(33);
    let check_qual = min_qual > 0 && qual.len() == seq.len();

    let mut fwd = K::ZERO;
    let mut rc = K::ZERO;
    let mut valid_run = 0usize;

    for i in 0..seq.len() {
        let bits = BASE_TO_BITS[seq[i] as usize];
        if bits > 3 || (check_qual && qual[i] < q_thresh) {
            fwd = K::ZERO;
            rc = K::ZERO;
            valid_run = 0;
            continue;
        }
        fwd = fwd.push_right(bits, mask);
        rc = rc.push_left(bits ^ 3, k);
        valid_run += 1;
        if valid_run >= k {
            f(i + 1 - k, K::canonical(fwd, rc));
        }
    }
}

/// Extract a forward k-mer starting at `start`, returning `None` if any base is non-ACGT.
#[inline]
pub fn encode_kmer_at<K: KmerWord>(seq: &[u8], start: usize, k: usize) -> Option<K> {
    if start + k > seq.len() {
        return None;
    }
    let mask = K::mask(k);
    let mut fwd = K::ZERO;
    for &b in &seq[start..start + k] {
        let bits = BASE_TO_BITS[b as usize];
        if bits > 3 {
            return None;
        }
        fwd = fwd.push_right(bits, mask);
    }
    Some(fwd)
}

/// Extract a canonical k-mer starting at `start`, returning `None` if any base is non-ACGT.
#[inline]
pub fn encode_canonical_at<K: KmerWord>(seq: &[u8], start: usize, k: usize) -> Option<K> {
    encode_kmer_at::<K>(seq, start, k).map(|fwd| fwd.to_canonical(k))
}

#[cfg(test)]
pub fn revcomp_dna(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        });
    }
    out
}
