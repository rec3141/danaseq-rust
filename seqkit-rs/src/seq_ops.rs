//! Fast sequence transformations, hashing (128-bit streaming & SHA-256), and deterministic PRNG.

/// IUPAC nucleotide complement lookup table preserving case.
pub const COMPLEMENT_LUT: [u8; 256] = {
    let mut lut = [0u8; 256];
    let mut i = 0usize;
    while i < 256 {
        lut[i] = i as u8;
        i += 1;
    }
    lut[b'A' as usize] = b'T';
    lut[b'T' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'C' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'R' as usize] = b'Y';
    lut[b'Y' as usize] = b'R';
    lut[b'S' as usize] = b'S';
    lut[b'W' as usize] = b'W';
    lut[b'K' as usize] = b'M';
    lut[b'M' as usize] = b'K';
    lut[b'B' as usize] = b'V';
    lut[b'V' as usize] = b'B';
    lut[b'D' as usize] = b'H';
    lut[b'H' as usize] = b'D';
    lut[b'N' as usize] = b'N';

    lut[b'a' as usize] = b't';
    lut[b't' as usize] = b'a';
    lut[b'u' as usize] = b'a';
    lut[b'c' as usize] = b'g';
    lut[b'g' as usize] = b'c';
    lut[b'r' as usize] = b'y';
    lut[b'y' as usize] = b'r';
    lut[b's' as usize] = b's';
    lut[b'w' as usize] = b'w';
    lut[b'k' as usize] = b'm';
    lut[b'm' as usize] = b'k';
    lut[b'b' as usize] = b'v';
    lut[b'v' as usize] = b'b';
    lut[b'd' as usize] = b'h';
    lut[b'h' as usize] = b'd';
    lut[b'n' as usize] = b'n';
    lut
};

#[inline]
pub fn complement_in_place(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        *b = COMPLEMENT_LUT[*b as usize];
    }
}

#[inline]
pub fn reverse_complement_in_place(seq: &mut [u8]) {
    seq.reverse();
    complement_in_place(seq);
}

#[inline]
pub fn reverse_complement_vec(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(COMPLEMENT_LUT[b as usize]);
    }
    out
}

#[inline]
pub fn to_upper_in_place(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        *b = b.to_ascii_uppercase();
    }
}

#[inline]
pub fn to_lower_in_place(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        *b = b.to_ascii_lowercase();
    }
}

#[inline]
pub fn rna2dna_in_place(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        if *b == b'U' {
            *b = b'T';
        } else if *b == b'u' {
            *b = b't';
        }
    }
}

#[inline]
pub fn dna2rna_in_place(seq: &mut [u8]) {
    for b in seq.iter_mut() {
        if *b == b'T' {
            *b = b'U';
        } else if *b == b't' {
            *b = b'u';
        }
    }
}

/// Remove gap characters from `seq` (and synchronized positions in `qual` when non-empty).
pub fn remove_gaps(seq: &mut Vec<u8>, qual: &mut Vec<u8>, gap_table: &[bool; 256]) {
    let has_qual = !qual.is_empty() && qual.len() == seq.len();
    let mut write_idx = 0usize;
    for read_idx in 0..seq.len() {
        let b = seq[read_idx];
        if !gap_table[b as usize] {
            seq[write_idx] = b;
            if has_qual {
                qual[write_idx] = qual[read_idx];
            }
            write_idx += 1;
        }
    }
    seq.truncate(write_idx);
    if has_qual {
        qual.truncate(write_idx);
    }
}

/// Build a 256-entry membership table for gap characters.
pub fn build_byte_table(chars: &[u8]) -> [bool; 256] {
    let mut t = [false; 256];
    for &b in chars {
        t[b as usize] = true;
    }
    t
}

/// 128-bit streaming/block hash state using dual independent 64-bit mixing lanes.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Hash128(pub u64, pub u64);

#[inline]
fn fmix64(mut k: u64) -> u64 {
    k ^= k >> 33;
    k = k.wrapping_mul(0xff51_afd7_ed55_8ccd);
    k ^= k >> 33;
    k = k.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    k ^= k >> 33;
    k
}

/// Compute a 128-bit avalanche hash over raw bytes.
pub fn hash128_bytes(data: &[u8], ignore_case: bool) -> Hash128 {
    const C1: u64 = 0x87c3_7b91_1142_53d5;
    const C2: u64 = 0x4cf5_ad43_2745_937f;

    let mut h1: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut h2: u64 = 0xbf58_476d_1ce4_e5b9;
    let len = data.len();

    let mut i = 0usize;
    if !ignore_case {
        let ptr = data.as_ptr();
        while i + 16 <= len {
            let mut k1 = unsafe { (ptr.add(i) as *const u64).read_unaligned().to_le() };
            let mut k2 = unsafe { (ptr.add(i + 8) as *const u64).read_unaligned().to_le() };
            k1 = k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
            h1 ^= k1;
            h1 = h1.rotate_left(27).wrapping_add(h2).wrapping_mul(5).wrapping_add(0x52dc_e729);

            k2 = k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
            h2 ^= k2;
            h2 = h2.rotate_left(31).wrapping_add(h1).wrapping_mul(5).wrapping_add(0x3849_5ab5);
            i += 16;
        }
    } else {
        while i + 16 <= len {
            let mut b1 = [0u8; 8];
            let mut b2 = [0u8; 8];
            for j in 0..8 {
                b1[j] = data[i + j].to_ascii_uppercase();
                b2[j] = data[i + 8 + j].to_ascii_uppercase();
            }
            let mut k1 = u64::from_le_bytes(b1);
            let mut k2 = u64::from_le_bytes(b2);
            k1 = k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
            h1 ^= k1;
            h1 = h1.rotate_left(27).wrapping_add(h2).wrapping_mul(5).wrapping_add(0x52dc_e729);

            k2 = k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
            h2 ^= k2;
            h2 = h2.rotate_left(31).wrapping_add(h1).wrapping_mul(5).wrapping_add(0x3849_5ab5);
            i += 16;
        }
    }

    let mut k1 = 0u64;
    let mut k2 = 0u64;
    let tail = &data[i..];
    for (idx, &raw) in tail.iter().enumerate() {
        let b = if ignore_case { raw.to_ascii_uppercase() } else { raw };
        if idx < 8 {
            k1 |= (b as u64) << (idx * 8);
        } else {
            k2 |= (b as u64) << ((idx - 8) * 8);
        }
    }
    if tail.len() > 8 {
        k2 = k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
        h2 ^= k2;
    }
    if !tail.is_empty() {
        k1 = k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
        h1 ^= k1;
    }

    h1 ^= len as u64;
    h2 ^= len as u64;
    h1 = h1.wrapping_add(h2);
    h2 = h2.wrapping_add(h1);
    h1 = fmix64(h1);
    h2 = fmix64(h2);
    h1 = h1.wrapping_add(h2);
    h2 = h2.wrapping_add(h1);
    Hash128(h1, h2)
}

/// Compute a 128-bit avalanche hash over the reverse-complement of `data` without allocation.
pub fn hash128_rc_bytes(data: &[u8], ignore_case: bool) -> Hash128 {
    const C1: u64 = 0x87c3_7b91_1142_53d5;
    const C2: u64 = 0x4cf5_ad43_2745_937f;

    let mut h1: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut h2: u64 = 0xbf58_476d_1ce4_e5b9;
    let len = data.len();

    let mut pos = len;
    while pos >= 16 {
        let mut b1 = [0u8; 8];
        let mut b2 = [0u8; 8];
        if !ignore_case {
            for j in 0..8 {
                b1[j] = COMPLEMENT_LUT[data[pos - 1 - j] as usize];
                b2[j] = COMPLEMENT_LUT[data[pos - 9 - j] as usize];
            }
        } else {
            for j in 0..8 {
                b1[j] = COMPLEMENT_LUT[data[pos - 1 - j] as usize].to_ascii_uppercase();
                b2[j] = COMPLEMENT_LUT[data[pos - 9 - j] as usize].to_ascii_uppercase();
            }
        }
        let mut k1 = u64::from_le_bytes(b1);
        let mut k2 = u64::from_le_bytes(b2);
        k1 = k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
        h1 ^= k1;
        h1 = h1.rotate_left(27).wrapping_add(h2).wrapping_mul(5).wrapping_add(0x52dc_e729);

        k2 = k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
        h2 ^= k2;
        h2 = h2.rotate_left(31).wrapping_add(h1).wrapping_mul(5).wrapping_add(0x3849_5ab5);
        pos -= 16;
    }

    let mut k1 = 0u64;
    let mut k2 = 0u64;
    for idx in 0..pos {
        let raw = COMPLEMENT_LUT[data[pos - 1 - idx] as usize];
        let b = if ignore_case { raw.to_ascii_uppercase() } else { raw };
        if idx < 8 {
            k1 |= (b as u64) << (idx * 8);
        } else {
            k2 |= (b as u64) << ((idx - 8) * 8);
        }
    }
    if pos > 8 {
        k2 = k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
        h2 ^= k2;
    }
    if pos > 0 {
        k1 = k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
        h1 ^= k1;
    }

    h1 ^= len as u64;
    h2 ^= len as u64;
    h1 = h1.wrapping_add(h2);
    h2 = h2.wrapping_add(h1);
    h1 = fmix64(h1);
    h2 = fmix64(h2);
    h1 = h1.wrapping_add(h2);
    h2 = h2.wrapping_add(h1);
    Hash128(h1, h2)
}

/// Canonical 128-bit sequence hash (`min(hash(fwd), hash(rc))`).
#[inline]
pub fn hash128_canonical(seq: &[u8], ignore_case: bool) -> Hash128 {
    let fwd = hash128_bytes(seq, ignore_case);
    let rc = hash128_rc_bytes(seq, ignore_case);
    if fwd <= rc { fwd } else { rc }
}

/// Pure-Rust FIPS 180-4 SHA-256 implementation.
pub struct Sha256 {
    state: [u32; 8],
    block: [u8; 64],
    block_len: usize,
    total_len: u64,
}

const SHA256_K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

impl Sha256 {
    pub fn new() -> Self {
        Self {
            state: [
                0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
            ],
            block: [0u8; 64],
            block_len: 0,
            total_len: 0,
        }
    }

    #[inline]
    fn compress_scalar(state: &mut [u32; 8], chunk: &[u8; 64]) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[i * 4],
                chunk[i * 4 + 1],
                chunk[i * 4 + 2],
                chunk[i * 4 + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }

        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = *state;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(SHA256_K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);

            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }

        state[0] = state[0].wrapping_add(a);
        state[1] = state[1].wrapping_add(b);
        state[2] = state[2].wrapping_add(c);
        state[3] = state[3].wrapping_add(d);
        state[4] = state[4].wrapping_add(e);
        state[5] = state[5].wrapping_add(f);
        state[6] = state[6].wrapping_add(g);
        state[7] = state[7].wrapping_add(h);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "sha,sse4.1,ssse3")]
    unsafe fn compress_blocks_shani(state: &mut [u32; 8], blocks: &[u8]) {
        use std::arch::x86_64::*;

        // Pack state into abef = [A, B, E, F] and cdgh = [C, D, G, H] (lane 3..0).
        let mut tmp = _mm_loadu_si128(state.as_ptr() as *const __m128i);
        let mut state1 = _mm_loadu_si128(state.as_ptr().add(4) as *const __m128i);
        tmp = _mm_shuffle_epi32(tmp, 0xB1); // CDAB
        state1 = _mm_shuffle_epi32(state1, 0x1B); // EFGH
        let mut state0 = _mm_alignr_epi8(tmp, state1, 8); // ABEF
        state1 = _mm_blend_epi16(state1, tmp, 0xF0); // CDGH

        let shuf_mask = _mm_set_epi64x(0x0c0d_0e0f_0809_0a0b_u64 as i64, 0x0405_0607_0001_0203_u64 as i64);

        let mut offset = 0usize;
        while offset + 64 <= blocks.len() {
            let ptr = blocks.as_ptr().add(offset) as *const __m128i;
            let abef_save = state0;
            let cdgh_save = state1;

            // Rounds 0..3
            let mut msg0 = _mm_shuffle_epi8(_mm_loadu_si128(ptr), shuf_mask);
            let mut msg = _mm_add_epi32(msg0, _mm_loadu_si128(SHA256_K.as_ptr() as *const __m128i));
            state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
            msg = _mm_shuffle_epi32(msg, 0x0E);
            state0 = _mm_sha256rnds2_epu32(state0, state1, msg);

            // Rounds 4..7
            let mut msg1 = _mm_shuffle_epi8(_mm_loadu_si128(ptr.add(1)), shuf_mask);
            msg = _mm_add_epi32(msg1, _mm_loadu_si128(SHA256_K.as_ptr().add(4) as *const __m128i));
            state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
            msg = _mm_shuffle_epi32(msg, 0x0E);
            state0 = _mm_sha256rnds2_epu32(state0, state1, msg);
            msg0 = _mm_sha256msg1_epu32(msg0, msg1);

            // Rounds 8..11
            let mut msg2 = _mm_shuffle_epi8(_mm_loadu_si128(ptr.add(2)), shuf_mask);
            msg = _mm_add_epi32(msg2, _mm_loadu_si128(SHA256_K.as_ptr().add(8) as *const __m128i));
            state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
            msg = _mm_shuffle_epi32(msg, 0x0E);
            state0 = _mm_sha256rnds2_epu32(state0, state1, msg);
            msg1 = _mm_sha256msg1_epu32(msg1, msg2);

            // Rounds 12..15
            let mut msg3 = _mm_shuffle_epi8(_mm_loadu_si128(ptr.add(3)), shuf_mask);
            msg = _mm_add_epi32(msg3, _mm_loadu_si128(SHA256_K.as_ptr().add(12) as *const __m128i));
            state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
            let mut tmp2 = _mm_alignr_epi8(msg3, msg2, 4);
            msg0 = _mm_add_epi32(msg0, tmp2);
            msg0 = _mm_sha256msg2_epu32(msg0, msg3);
            msg = _mm_shuffle_epi32(msg, 0x0E);
            state0 = _mm_sha256rnds2_epu32(state0, state1, msg);
            msg2 = _mm_sha256msg1_epu32(msg2, msg3);

            macro_rules! sha256_quad {
                ($k_idx:expr, $m0:ident, $m1:ident, $m2:ident, $m3:ident, $do_msg:expr) => {
                    msg = _mm_add_epi32(
                        $m0,
                        _mm_loadu_si128(SHA256_K.as_ptr().add($k_idx) as *const __m128i),
                    );
                    state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
                    if $do_msg {
                        tmp2 = _mm_alignr_epi8($m0, $m3, 4);
                        $m1 = _mm_add_epi32($m1, tmp2);
                        $m1 = _mm_sha256msg2_epu32($m1, $m0);
                    }
                    msg = _mm_shuffle_epi32(msg, 0x0E);
                    state0 = _mm_sha256rnds2_epu32(state0, state1, msg);
                    if $do_msg {
                        $m3 = _mm_sha256msg1_epu32($m3, $m0);
                    }
                };
            }

            // Rounds 16..51
            sha256_quad!(16, msg0, msg1, msg2, msg3, true);
            sha256_quad!(20, msg1, msg2, msg3, msg0, true);
            sha256_quad!(24, msg2, msg3, msg0, msg1, true);
            sha256_quad!(28, msg3, msg0, msg1, msg2, true);
            sha256_quad!(32, msg0, msg1, msg2, msg3, true);
            sha256_quad!(36, msg1, msg2, msg3, msg0, true);
            sha256_quad!(40, msg2, msg3, msg0, msg1, true);
            sha256_quad!(44, msg3, msg0, msg1, msg2, true);
            sha256_quad!(48, msg0, msg1, msg2, msg3, true);

            // Rounds 52..55 (last msg2 update for msg2, no msg1 needed after)
            msg = _mm_add_epi32(msg1, _mm_loadu_si128(SHA256_K.as_ptr().add(52) as *const __m128i));
            state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
            tmp2 = _mm_alignr_epi8(msg1, msg0, 4);
            msg2 = _mm_add_epi32(msg2, tmp2);
            msg2 = _mm_sha256msg2_epu32(msg2, msg1);
            msg = _mm_shuffle_epi32(msg, 0x0E);
            state0 = _mm_sha256rnds2_epu32(state0, state1, msg);

            // Rounds 56..59 (last msg2 update for msg3)
            msg = _mm_add_epi32(msg2, _mm_loadu_si128(SHA256_K.as_ptr().add(56) as *const __m128i));
            state1 = _mm_sha256rnds2_epu32(state1, state0, msg);
            tmp2 = _mm_alignr_epi8(msg2, msg1, 4);
            msg3 = _mm_add_epi32(msg3, tmp2);
            msg3 = _mm_sha256msg2_epu32(msg3, msg2);
            msg = _mm_shuffle_epi32(msg, 0x0E);
            state0 = _mm_sha256rnds2_epu32(state0, state1, msg);

            // Rounds 60..63
            sha256_quad!(60, msg3, msg0, msg1, msg2, false);

            state0 = _mm_add_epi32(state0, abef_save);
            state1 = _mm_add_epi32(state1, cdgh_save);
            offset += 64;
        }

        // Unpack back to memory order [A, B, C, D] and [E, F, G, H] (lane 3..0: DCBA and HGFE).
        let tmp_out = _mm_shuffle_epi32(state0, 0x1B); // FEBA
        state1 = _mm_shuffle_epi32(state1, 0xB1); // DCHG
        state0 = _mm_blend_epi16(tmp_out, state1, 0xF0); // DCBA -> [A, B, C, D]
        state1 = _mm_alignr_epi8(state1, tmp_out, 8); // HGFE -> [E, F, G, H]
        _mm_storeu_si128(state.as_mut_ptr() as *mut __m128i, state0);
        _mm_storeu_si128(state.as_mut_ptr().add(4) as *mut __m128i, state1);
    }

    #[inline]
    fn compress_blocks(state: &mut [u32; 8], blocks: &[u8]) {
        #[cfg(target_arch = "x86_64")]
        {
            if is_x86_feature_detected!("sha")
                && is_x86_feature_detected!("sse4.1")
                && is_x86_feature_detected!("ssse3")
            {
                unsafe {
                    Self::compress_blocks_shani(state, blocks);
                }
                return;
            }
        }
        for chunk in blocks.chunks_exact(64) {
            let arr: &[u8; 64] = chunk.try_into().unwrap();
            Self::compress_scalar(state, arr);
        }
    }

    pub fn update(&mut self, mut data: &[u8]) {
        self.total_len += data.len() as u64;
        if self.block_len > 0 {
            let take = (64 - self.block_len).min(data.len());
            self.block[self.block_len..self.block_len + take].copy_from_slice(&data[..take]);
            self.block_len += take;
            data = &data[take..];
            if self.block_len == 64 {
                let blk = self.block;
                Self::compress_blocks(&mut self.state, &blk);
                self.block_len = 0;
            }
        }
        let full_bytes = data.len() & !63;
        if full_bytes > 0 {
            Self::compress_blocks(&mut self.state, &data[..full_bytes]);
            data = &data[full_bytes..];
        }
        if !data.is_empty() {
            self.block[..data.len()].copy_from_slice(data);
            self.block_len = data.len();
        }
    }

    pub fn finalize(mut self) -> [u8; 32] {
        let bit_len = self.total_len.wrapping_mul(8);
        self.block[self.block_len] = 0x80;
        self.block_len += 1;
        if self.block_len > 56 {
            self.block[self.block_len..64].fill(0);
            let blk = self.block;
            Self::compress_blocks(&mut self.state, &blk);
            self.block_len = 0;
        }
        self.block[self.block_len..56].fill(0);
        self.block[56..64].copy_from_slice(&bit_len.to_be_bytes());
        let blk = self.block;
        Self::compress_blocks(&mut self.state, &blk);

        let mut out = [0u8; 32];
        for i in 0..8 {
            out[i * 4..i * 4 + 4].copy_from_slice(&self.state[i].to_be_bytes());
        }
        out
    }
}

/// Compute lowercase hex SHA-256 digest of `data`.
pub fn sha256_hex(data: &[u8]) -> [u8; 64] {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut h = Sha256::new();
    h.update(data);
    let digest = h.finalize();
    let mut out = [0u8; 64];
    for i in 0..32 {
        out[i * 2] = HEX[(digest[i] >> 4) as usize];
        out[i * 2 + 1] = HEX[(digest[i] & 0x0f) as usize];
    }
    out
}

/// Compute lowercase hex SHA-256 digest of ASCII-uppercased `data`.
pub fn sha256_hex_upper(data: &[u8]) -> [u8; 64] {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut h = Sha256::new();
    let mut buf = [0u8; 1024];
    for chunk in data.chunks(1024) {
        for (dst, &b) in buf.iter_mut().zip(chunk.iter()) {
            *dst = b.to_ascii_uppercase();
        }
        h.update(&buf[..chunk.len()]);
    }
    let digest = h.finalize();
    let mut out = [0u8; 64];
    for i in 0..32 {
        out[i * 2] = HEX[(digest[i] >> 4) as usize];
        out[i * 2 + 1] = HEX[(digest[i] & 0x0f) as usize];
    }
    out
}

/// Deterministic Xoshiro256** PRNG seeded via SplitMix64.
#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn from_seed(seed: u64) -> Self {
        let mut x = seed;
        let mut next_sm = || {
            x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        Self {
            s: [next_sm(), next_sm(), next_sm(), next_sm()],
        }
    }

    #[inline]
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
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    /// Unbiased uniform integer in `0..bound` (Lemire rejection method).
    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let mut x = self.next_u64();
        let mut m = (x as u128) * (bound as u128);
        let mut l = m as u64;
        if l < bound {
            let t = bound.wrapping_neg() % bound;
            while l < t {
                x = self.next_u64();
                m = (x as u128) * (bound as u128);
                l = m as u64;
            }
        }
        (m >> 64) as u64
    }
}
