//! DNA 2-bit encoding, reverse complementation, canonical k-mers, and 64-bit hashing.

/// Lookup table mapping ASCII bases to 2-bit codes (`A=0, C=1, G=2, T/U=3`, invalid=`0xFF`).
pub const BASE_TO_2BIT: [u8; 256] = {
    let mut tbl = [0xFFu8; 256];
    tbl[b'A' as usize] = 0;
    tbl[b'a' as usize] = 0;
    tbl[b'C' as usize] = 1;
    tbl[b'c' as usize] = 1;
    tbl[b'G' as usize] = 2;
    tbl[b'g' as usize] = 2;
    tbl[b'T' as usize] = 3;
    tbl[b't' as usize] = 3;
    tbl[b'U' as usize] = 3;
    tbl[b'u' as usize] = 3;
    tbl
};

/// Lookup table mapping ASCII DNA bases to their uppercase complements.
pub const COMP_BASE: [u8; 256] = {
    let mut tbl = [b'N'; 256];
    tbl[b'A' as usize] = b'T';
    tbl[b'a' as usize] = b'T';
    tbl[b'C' as usize] = b'G';
    tbl[b'c' as usize] = b'G';
    tbl[b'G' as usize] = b'C';
    tbl[b'g' as usize] = b'C';
    tbl[b'T' as usize] = b'A';
    tbl[b't' as usize] = b'A';
    tbl[b'U' as usize] = b'A';
    tbl[b'u' as usize] = b'A';
    tbl
};

/// Convert an ASCII sequence to uppercase ACGTN in place or into a new buffer.
pub fn normalize_dna(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq {
        let u = match b {
            b'a' | b'A' => b'A',
            b'c' | b'C' => b'C',
            b'g' | b'G' => b'G',
            b't' | b'T' | b'u' | b'U' => b'T',
            _ => b'N',
        };
        out.push(u);
    }
    out
}

/// Compute the uppercase reverse complement of `seq` into `dst`.
pub fn revcomp_into(seq: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(seq.len());
    for &b in seq.iter().rev() {
        dst.push(COMP_BASE[b as usize]);
    }
}

/// Fast 64-bit SplitMix64 mixing function.
#[inline(always)]
pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Independent secondary 64-bit wyhash-style mixer for Kirsch-Mitzenmacher double hashing.
#[inline(always)]
pub fn wyhash64(x: u64, seed: u64) -> u64 {
    let a = x ^ seed ^ 0xA076_1D64_78BD_642F;
    let b = x.wrapping_mul(0xE703_7ED1_A0B4_28DB) ^ 0x8EBC_6AF0_9C88_C6E3;
    let prod = (a as u128).wrapping_mul(b as u128);
    let lo = prod as u64;
    let hi = (prod >> 64) as u64;
    lo ^ hi
}

/// Build the middle-base bitmask for a `k`-mer (`mask_len` bases masked to 0 in the center).
#[inline]
pub fn middle_mask(k: usize, mask_len: usize) -> u64 {
    let full = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    if mask_len == 0 || mask_len >= k {
        return full;
    }
    let start_base = (k - mask_len) / 2;
    let clear_bits = ((1u64 << (2 * mask_len)) - 1) << (2 * start_base);
    full & !clear_bits
}

/// Iterate over valid 2-bit `k`-mers in `seq`, invoking `f(pos, fwd_kmer, rc_kmer, canonical_kmer)`.
#[inline]
pub fn for_each_kmer<F>(seq: &[u8], k: usize, rcomp: bool, mask: u64, mut f: F)
where
    F: FnMut(usize, u64),
{
    if seq.len() < k || k == 0 || k > 31 {
        return;
    }
    let kmask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            fwd = 0;
            rev = 0;
            valid = 0;
            continue;
        }
        let c = code as u64;
        fwd = ((fwd << 2) | c) & kmask;
        rev = (rev >> 2) | ((3 - c) << shift);
        valid += 1;
        if valid >= k {
            let key = if rcomp {
                let mf = fwd & mask;
                let mr = rev & mask;
                mf.min(mr)
            } else {
                fwd & mask
            };
            f(i + 1 - k, key);
        }
    }
}

/// Extract canonical `(k, w)` minimizers from `seq`, invoking `f(kmer, pos, is_rev)` for each
/// distinct minimizer window winner.
///
/// `is_rev` is `false` when the forward `k`-mer is canonical (`fwd <= rev`) and `true` otherwise.
#[inline]
pub fn for_each_minimizer<F>(seq: &[u8], k: usize, w: usize, mut f: F)
where
    F: FnMut(u32, u32, bool),
{
    if seq.len() < k || k == 0 || k > 15 {
        return;
    }
    let w = w.max(1);
    let kmask = (1u32 << (2 * k)) - 1;
    let shift = 2 * (k - 1);

    if w == 1 {
        let mut fwd = 0u32;
        let mut rev = 0u32;
        let mut valid = 0usize;
        for (i, &b) in seq.iter().enumerate() {
            let code = BASE_TO_2BIT[b as usize];
            if code > 3 {
                fwd = 0;
                rev = 0;
                valid = 0;
                continue;
            }
            let c = code as u32;
            fwd = ((fwd << 2) | c) & kmask;
            rev = (rev >> 2) | ((3 - c) << shift);
            valid += 1;
            if valid >= k {
                let pos = (i + 1 - k) as u32;
                if fwd <= rev {
                    f(fwd, pos, false);
                } else {
                    f(rev, pos, true);
                }
            }
        }
        return;
    }

    // Ring buffer of `(hash, kmer, pos, is_rev)` for O(L) sliding-window minimum.
    let mut ring = [(u64::MAX, 0u32, 0u32, false); 32];
    let w_eff = w.min(32);
    let mut head = 0usize;
    let mut count = 0usize;
    let mut fwd = 0u32;
    let mut rev = 0u32;
    let mut valid = 0usize;
    let mut last_emitted_pos = u32::MAX;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            fwd = 0;
            rev = 0;
            valid = 0;
            head = 0;
            count = 0;
            last_emitted_pos = u32::MAX;
            continue;
        }
        let c = code as u32;
        fwd = ((fwd << 2) | c) & kmask;
        rev = (rev >> 2) | ((3 - c) << shift);
        valid += 1;
        if valid >= k {
            let pos = (i + 1 - k) as u32;
            let (canon, is_rev) = if fwd <= rev { (fwd, false) } else { (rev, true) };
            let h = splitmix64(canon as u64);
            ring[head] = (h, canon, pos, is_rev);
            head = (head + 1) % w_eff;
            if count < w_eff {
                count += 1;
            }
            if count == w_eff {
                let mut best = (u64::MAX, 0u32, 0u32, false);
                for slot in &ring[..w_eff] {
                    if slot.0 < best.0 || (slot.0 == best.0 && slot.2 < best.2) {
                        best = *slot;
                    }
                }
                if best.2 != last_emitted_pos {
                    last_emitted_pos = best.2;
                    f(best.1, best.2, best.3);
                }
            }
        }
    }
}
