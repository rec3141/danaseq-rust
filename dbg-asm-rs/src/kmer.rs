//! Fixed-width 2-bit DNA k-mer encodings supporting k up to 127.
//!
//! Base encoding: A=0, C=1, G=2, T=3 (complement is `b ^ 3`).
//! Leftmost base occupies the most-significant 2-bit slot; rightmost base occupies bits `0..2`.

use std::cmp::Ordering;
use std::fmt::Debug;
use std::hash::Hash;

pub const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[inline]
pub fn encode_base(ch: u8) -> Option<u8> {
    match ch {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
pub fn decode_base(b: u8) -> u8 {
    BASES[(b & 3) as usize]
}

#[inline]
pub fn comp_ascii(ch: u8) -> u8 {
    match ch {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        _ => b'N',
    }
}

pub fn revcomp_dna(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| comp_ascii(b)).collect()
}

/// SplitMix64 finalizer for fast, high-avalanche 64-bit hashing.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Reverse the 32 2-bit base symbols in a 64-bit word and complement every base.
#[inline]
fn revcomp_u64_full(mut x: u64) -> u64 {
    x = !x; // Complement all 2-bit symbols (00<->11, 01<->10).
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x0f0f_0f0f_0f0f_0f0f) << 4) | ((x >> 4) & 0x0f0f_0f0f_0f0f_0f0f);
    x = ((x & 0x00ff_00ff_00ff_00ff) << 8) | ((x >> 8) & 0x00ff_00ff_00ff_00ff);
    x = ((x & 0x0000_ffff_0000_ffff) << 16) | ((x >> 16) & 0x0000_ffff_0000_ffff);
    (x << 32) | (x >> 32)
}

/// Common interface for fixed-width 2-bit encoded DNA k-mers.
pub trait Kmer: Copy + Clone + Eq + Ord + Hash + Debug + Send + Sync + 'static {
    const MAX_K: usize;

    fn zero() -> Self;
    fn push_right(self, base: u8, k: usize) -> Self;
    fn push_left(self, base: u8, k: usize) -> Self;
    fn first_base(self, k: usize) -> u8;
    fn last_base(self) -> u8;
    fn revcomp(self, k: usize) -> Self;
    fn hash64(self) -> u64;

    #[inline]
    fn canonical(self, k: usize) -> (Self, bool) {
        let rc = self.revcomp(k);
        if self <= rc {
            (self, true)
        } else {
            (rc, false)
        }
    }

    fn from_slice(seq: &[u8]) -> Option<Self> {
        let k = seq.len();
        debug_assert!(k > 0 && k <= Self::MAX_K);
        let mut km = Self::zero();
        for &ch in seq {
            let b = encode_base(ch)?;
            km = km.push_right(b, k);
        }
        Some(km)
    }

    fn to_dna(self, k: usize) -> Vec<u8> {
        let mut out = vec![0u8; k];
        let mut cur = self;
        for i in (0..k).rev() {
            out[i] = decode_base(cur.last_base());
            cur = cur.push_left(0, k);
        }
        out
    }
}

/// 64-bit k-mer supporting `k <= 31`.
#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Hash, Debug, Default)]
pub struct Kmer64(pub u64);

impl Kmer for Kmer64 {
    const MAX_K: usize = 31;

    #[inline]
    fn zero() -> Self {
        Self(0)
    }

    #[inline]
    fn push_right(self, base: u8, k: usize) -> Self {
        let mask = (1u64 << (2 * k)) - 1;
        Self(((self.0 << 2) | (base as u64)) & mask)
    }

    #[inline]
    fn push_left(self, base: u8, k: usize) -> Self {
        let shift = 2 * (k - 1);
        Self((self.0 >> 2) | ((base as u64) << shift))
    }

    #[inline]
    fn first_base(self, k: usize) -> u8 {
        ((self.0 >> (2 * (k - 1))) & 3) as u8
    }

    #[inline]
    fn last_base(self) -> u8 {
        (self.0 & 3) as u8
    }

    #[inline]
    fn revcomp(self, k: usize) -> Self {
        let full = revcomp_u64_full(self.0);
        Self(full >> (64 - 2 * k))
    }

    #[inline]
    fn hash64(self) -> u64 {
        mix64(self.0.wrapping_add(0x9e37_79b9_7f4a_7c15))
    }
}

/// 128-bit k-mer supporting `k <= 63`.
#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Hash, Debug, Default)]
pub struct Kmer128(pub u128);

impl Kmer for Kmer128 {
    const MAX_K: usize = 63;

    #[inline]
    fn zero() -> Self {
        Self(0)
    }

    #[inline]
    fn push_right(self, base: u8, k: usize) -> Self {
        let mask = (1u128 << (2 * k)) - 1;
        Self(((self.0 << 2) | (base as u128)) & mask)
    }

    #[inline]
    fn push_left(self, base: u8, k: usize) -> Self {
        let shift = 2 * (k - 1);
        Self((self.0 >> 2) | ((base as u128) << shift))
    }

    #[inline]
    fn first_base(self, k: usize) -> u8 {
        ((self.0 >> (2 * (k - 1))) & 3) as u8
    }

    #[inline]
    fn last_base(self) -> u8 {
        (self.0 & 3) as u8
    }

    #[inline]
    fn revcomp(self, k: usize) -> Self {
        let lo = self.0 as u64;
        let hi = (self.0 >> 64) as u64;
        let rc_full = ((revcomp_u64_full(lo) as u128) << 64) | (revcomp_u64_full(hi) as u128);
        Self(rc_full >> (128 - 2 * k))
    }

    #[inline]
    fn hash64(self) -> u64 {
        let lo = self.0 as u64;
        let hi = (self.0 >> 64) as u64;
        mix64(lo ^ mix64(hi.wrapping_add(0x9e37_79b9_7f4a_7c15)))
    }
}

/// 256-bit k-mer supporting `k <= 127` in little-endian limb order (`w[0]` is LSB).
#[derive(Copy, Clone, Eq, PartialEq, Hash, Debug, Default)]
pub struct Kmer256(pub [u64; 4]);

impl Ord for Kmer256 {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.0[3]
            .cmp(&other.0[3])
            .then_with(|| self.0[2].cmp(&other.0[2]))
            .then_with(|| self.0[1].cmp(&other.0[1]))
            .then_with(|| self.0[0].cmp(&other.0[0]))
    }
}

impl PartialOrd for Kmer256 {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Kmer for Kmer256 {
    const MAX_K: usize = 127;

    #[inline]
    fn zero() -> Self {
        Self([0; 4])
    }

    #[inline]
    fn push_right(self, base: u8, k: usize) -> Self {
        let w = self.0;
        let mut out = [
            (w[0] << 2) | (base as u64),
            (w[1] << 2) | (w[0] >> 62),
            (w[2] << 2) | (w[1] >> 62),
            (w[3] << 2) | (w[2] >> 62),
        ];
        let total_bits = 2 * k;
        let top_limb = (total_bits - 1) / 64;
        let rem = total_bits - top_limb * 64;
        if rem < 64 {
            out[top_limb] &= (1u64 << rem) - 1;
        }
        for i in (top_limb + 1)..4 {
            out[i] = 0;
        }
        Self(out)
    }

    #[inline]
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
        Self(out)
    }

    #[inline]
    fn first_base(self, k: usize) -> u8 {
        let bit_pos = 2 * (k - 1);
        ((self.0[bit_pos / 64] >> (bit_pos % 64)) & 3) as u8
    }

    #[inline]
    fn last_base(self) -> u8 {
        (self.0[0] & 3) as u8
    }

    #[inline]
    fn revcomp(self, k: usize) -> Self {
        // Reverse all 4 limbs (256 bits) then shift right by `256 - 2*k` bits.
        let r = [
            revcomp_u64_full(self.0[3]),
            revcomp_u64_full(self.0[2]),
            revcomp_u64_full(self.0[1]),
            revcomp_u64_full(self.0[0]),
        ];
        let shift = 256 - 2 * k;
        let limb_shift = shift / 64;
        let bit_shift = shift % 64;
        let mut out = [0u64; 4];
        for i in 0..4 {
            let src = i + limb_shift;
            if src < 4 {
                let mut val = r[src] >> bit_shift;
                if bit_shift > 0 && src + 1 < 4 {
                    val |= r[src + 1] << (64 - bit_shift);
                }
                out[i] = val;
            }
        }
        Self(out)
    }

    #[inline]
    fn hash64(self) -> u64 {
        let a = mix64(self.0[0] ^ mix64(self.0[1].wrapping_add(0x9e37_79b9_7f4a_7c15)));
        let b = mix64(self.0[2] ^ mix64(self.0[3].wrapping_add(0x517c_c1b7_2722_0a95)));
        mix64(a ^ b.rotate_left(31))
    }
}

/// Stream every canonical k-mer in `seq` (breaking across non-ACGT bases) via `f`.
#[inline]
pub fn for_each_canonical_kmer<K: Kmer, F: FnMut(K)>(seq: &[u8], k: usize, mut f: F) {
    if seq.len() < k {
        return;
    }
    let mut fwd = K::zero();
    let mut rc = K::zero();
    let mut valid = 0usize;
    for &ch in seq {
        match encode_base(ch) {
            Some(b) => {
                fwd = fwd.push_right(b, k);
                rc = rc.push_left(b ^ 3, k);
                valid += 1;
                if valid >= k {
                    let canon = if fwd <= rc { fwd } else { rc };
                    f(canon);
                }
            }
            None => {
                valid = 0;
                fwd = K::zero();
                rc = K::zero();
            }
        }
    }
}
