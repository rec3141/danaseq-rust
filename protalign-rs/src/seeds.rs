//! Murphy-11 reduced amino-acid alphabet, complementary spaced seed shapes,
//! and bijective 34-bit seed mixing for collision-free prefix-bucketed CSR indexing.

use crate::blosum::ALPHABET_SIZE;

/// Number of valid equivalence classes in the reduced alphabet (`0..10`);
/// class `10` marks ambiguous/masked residues (`X`, `*`).
pub const NUM_CLASSES: u64 = 10;
pub const INVALID_CLASS: u8 = 10;
pub const MAX_SEED_WEIGHT: usize = 16;

/// Maps each `0..24` BLOSUM62 amino-acid index into Murphy-11 equivalence classes:
/// - `0`: `{K, R}`
/// - `1`: `{E, D, N, Q}` (plus `B`, `Z`)
/// - `2`: `{S, T}`
/// - `3`: `{A}`
/// - `4`: `{G}`
/// - `5`: `{P}`
/// - `6`: `{C}`
/// - `7`: `{I, L, V, M}`
/// - `8`: `{F, Y, W}`
/// - `9`: `{H}`
/// - `10`: `{X, *}` (masked, excluded from seeds)
pub const REDUCED_AA: [u8; ALPHABET_SIZE] = [
    3,  // 0: A -> {A}
    0,  // 1: R -> {K,R}
    1,  // 2: N -> {E,D,N,Q}
    1,  // 3: D -> {E,D,N,Q}
    6,  // 4: C -> {C}
    1,  // 5: Q -> {E,D,N,Q}
    1,  // 6: E -> {E,D,N,Q}
    4,  // 7: G -> {G}
    9,  // 8: H -> {H}
    7,  // 9: I -> {I,L,V,M}
    7,  // 10: L -> {I,L,V,M}
    0,  // 11: K -> {K,R}
    7,  // 12: M -> {I,L,V,M}
    8,  // 13: F -> {F,Y,W}
    5,  // 14: P -> {P}
    2,  // 15: S -> {S,T}
    2,  // 16: T -> {S,T}
    8,  // 17: W -> {F,Y,W}
    8,  // 18: Y -> {F,Y,W}
    7,  // 19: V -> {I,L,V,M}
    1,  // 20: B (D/N) -> {E,D,N,Q}
    1,  // 21: Z (E/Q) -> {E,D,N,Q}
    10, // 22: X -> invalid
    10, // 23: * -> invalid
];

/// Converts an encoded BLOSUM62 sequence (`0..24`) into Murphy-11 reduced classes (`0..=10`).
#[inline]
pub fn reduce_seq(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &aa in seq {
        out.push(REDUCED_AA[aa as usize]);
    }
}

/// A spaced seed shape storing the exact match offsets (`1`-positions).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SpacedSeed {
    pub weight: u8,
    pub span: u8,
    pub offsets: [u8; MAX_SEED_WEIGHT],
}

impl SpacedSeed {
    /// Parses a binary spaced-seed pattern such as `"11101011011011"`.
    pub fn from_pattern(pattern: &str) -> Self {
        let mut offsets = [0u8; MAX_SEED_WEIGHT];
        let mut weight = 0usize;
        let bytes = pattern.as_bytes();
        assert!(bytes.len() <= 255, "spaced seed span exceeds u8::MAX");
        for (i, &b) in bytes.iter().enumerate() {
            match b {
                b'1' => {
                    assert!(
                        weight < MAX_SEED_WEIGHT,
                        "spaced seed weight exceeds MAX_SEED_WEIGHT"
                    );
                    offsets[weight] = i as u8;
                    weight += 1;
                }
                b'0' => {}
                other => panic!("invalid char '{}' in spaced seed pattern", other as char),
            }
        }
        assert!(weight > 0 && weight <= 10, "seed weight must be in 1..=10 for 34-bit exact key");
        Self {
            weight: weight as u8,
            span: bytes.len() as u8,
            offsets,
        }
    }

    /// Formats the spaced seed back to its `'1'`/`'0'` pattern string.
    pub fn to_pattern(&self) -> String {
        let mut s = vec![b'0'; self.span as usize];
        for i in 0..(self.weight as usize) {
            s[self.offsets[i] as usize] = b'1';
        }
        String::from_utf8(s).unwrap()
    }

    /// Extracts the base-10 exact seed integer `< 10^weight` starting at `pos` in a reduced sequence.
    /// Returns `None` if any sampled position contains an invalid class (`>= 10`).
    #[inline(always)]
    pub fn extract(&self, reduced: &[u8], pos: usize) -> Option<u64> {
        let win = &reduced[pos..pos + self.span as usize];
        let o = &self.offsets;
        match self.weight {
            10 => {
                let c0 = win[o[0] as usize];
                let c1 = win[o[1] as usize];
                let c2 = win[o[2] as usize];
                let c3 = win[o[3] as usize];
                let c4 = win[o[4] as usize];
                let c5 = win[o[5] as usize];
                let c6 = win[o[6] as usize];
                let c7 = win[o[7] as usize];
                let c8 = win[o[8] as usize];
                let c9 = win[o[9] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7 | c8 | c9) >= INVALID_CLASS
                    && (c0 >= INVALID_CLASS
                        || c1 >= INVALID_CLASS
                        || c2 >= INVALID_CLASS
                        || c3 >= INVALID_CLASS
                        || c4 >= INVALID_CLASS
                        || c5 >= INVALID_CLASS
                        || c6 >= INVALID_CLASS
                        || c7 >= INVALID_CLASS
                        || c8 >= INVALID_CLASS
                        || c9 >= INVALID_CLASS)
                {
                    return None;
                }
                let k = (((((((((c0 as u64) * 10 + c1 as u64) * 10 + c2 as u64) * 10
                    + c3 as u64)
                    * 10
                    + c4 as u64)
                    * 10
                    + c5 as u64)
                    * 10
                    + c6 as u64)
                    * 10
                    + c7 as u64)
                    * 10
                    + c8 as u64)
                    * 10
                    + c9 as u64;
                Some(k)
            }
            9 => {
                let c0 = win[o[0] as usize];
                let c1 = win[o[1] as usize];
                let c2 = win[o[2] as usize];
                let c3 = win[o[3] as usize];
                let c4 = win[o[4] as usize];
                let c5 = win[o[5] as usize];
                let c6 = win[o[6] as usize];
                let c7 = win[o[7] as usize];
                let c8 = win[o[8] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7 | c8) >= INVALID_CLASS
                    && (c0 >= INVALID_CLASS
                        || c1 >= INVALID_CLASS
                        || c2 >= INVALID_CLASS
                        || c3 >= INVALID_CLASS
                        || c4 >= INVALID_CLASS
                        || c5 >= INVALID_CLASS
                        || c6 >= INVALID_CLASS
                        || c7 >= INVALID_CLASS
                        || c8 >= INVALID_CLASS)
                {
                    return None;
                }
                let k = ((((((((c0 as u64) * 10 + c1 as u64) * 10 + c2 as u64) * 10
                    + c3 as u64)
                    * 10
                    + c4 as u64)
                    * 10
                    + c5 as u64)
                    * 10
                    + c6 as u64)
                    * 10
                    + c7 as u64)
                    * 10
                    + c8 as u64;
                Some(k)
            }
            w => {
                let mut key = 0u64;
                for i in 0..(w as usize) {
                    let c = win[o[i] as usize];
                    if c >= INVALID_CLASS {
                        return None;
                    }
                    key = key * NUM_CLASSES + c as u64;
                }
                Some(key)
            }
        }
    }
}

/// Default complementary weight-10 spaced seeds (span 14–15).
pub fn default_shapes() -> Vec<SpacedSeed> {
    vec![
        SpacedSeed::from_pattern("11101011011011"),
        SpacedSeed::from_pattern("11011001101111"),
        SpacedSeed::from_pattern("11100101110111"),
        SpacedSeed::from_pattern("110101101011011"),
    ]
}

/// Sensitive complementary weight-9 spaced seeds (span 13–14) for deeper remote-homology recall.
pub fn sensitive_shapes() -> Vec<SpacedSeed> {
    vec![
        SpacedSeed::from_pattern("1110101101011"),
        SpacedSeed::from_pattern("1101010110111"),
        SpacedSeed::from_pattern("11100101100111"),
        SpacedSeed::from_pattern("11011001010111"),
    ]
}

/// 34-bit mask covering `[0, 2^34)`, strictly containing all weight-10 base-10 seeds (`10^10 < 2^34`).
pub const KEY_BITS: u32 = 34;
const MASK34: u64 = (1u64 << KEY_BITS) - 1;

/// Bijective permutation on `[0, 2^34)`.
/// Every step is either an involution (`x ^ (x >> 17)`) or odd multiplication mod `2^34`,
/// guaranteeing zero hash collisions when split into `(prefix_bits, remainder)`.
#[inline(always)]
pub fn mix34(mut x: u64) -> u64 {
    x &= MASK34;
    x = (x ^ (x >> 17)).wrapping_mul(0x3196_42b2_d24d_8ec3) & MASK34;
    x = (x ^ (x >> 17)).wrapping_mul(0x9e37_79b9_7f4a_7c15) & MASK34;
    x ^ (x >> 17)
}

/// Splits a 34-bit exact seed key into `(bucket_idx, exact_remainder_u16)`.
/// Requires `prefix_bits >= 18` so `34 - prefix_bits <= 16`.
#[inline(always)]
pub fn split_seed_key(key: u64, prefix_bits: u32) -> (usize, u16) {
    let h = mix34(key);
    let rem_bits = KEY_BITS - prefix_bits;
    let bucket = (h >> rem_bits) as usize;
    let rem = (h & ((1u64 << rem_bits) - 1)) as u16;
    (bucket, rem)
}
