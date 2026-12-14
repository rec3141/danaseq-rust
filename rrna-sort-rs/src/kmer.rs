//! Canonical k-mers, palindromic spaced seeds, minimizers, 2-bit DNA packing, and banded alignment.

use std::collections::VecDeque;

/// Lookup table mapping ASCII nucleotide bases (DNA or RNA) to 2-bit codes.
/// A=0, C=1, G=2, T/U=3, invalid=0xFF.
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
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// 2-bit code back to ASCII uppercase DNA base.
pub const TWO_BIT_TO_BASE: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// Complement table for ASCII DNA/RNA bases.
pub const COMP_BASE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'a' as usize] = b'T';
    t[b'C' as usize] = b'G';
    t[b'c' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'g' as usize] = b'C';
    t[b'T' as usize] = b'A';
    t[b't' as usize] = b'A';
    t[b'U' as usize] = b'A';
    t[b'u' as usize] = b'A';
    t
};

/// Fast 64-bit SplitMix64 mixing function for seed hashing and minimizer ordering.
#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Detect low-complexity 2-bit k-mers (homopolymers, dinucleotide and trinucleotide tandem repeats).
/// Genuine rRNA seeds have >= 5 distinct dinucleotides and no single base >= 72% of weight.
#[inline]
pub fn is_low_complexity_kmer(mut kmer: u64, weight: usize) -> bool {
    if weight < 8 {
        return false;
    }
    let mut base_counts = [0u8; 4];
    let mut dinuc_mask: u16 = 0;
    let mut prev = (kmer & 3) as u8;
    base_counts[prev as usize] += 1;
    kmer >>= 2;
    for _ in 1..weight {
        let cur = (kmer & 3) as u8;
        base_counts[cur as usize] += 1;
        dinuc_mask |= 1u16 << (((cur as usize) << 2) | (prev as usize));
        prev = cur;
        kmer >>= 2;
    }
    if dinuc_mask.count_ones() < 5 {
        return true;
    }
    let max_b = base_counts[0]
        .max(base_counts[1])
        .max(base_counts[2])
        .max(base_counts[3]) as usize;
    max_b * 100 >= weight * 72
}

/// Reverse-complement an ASCII DNA/RNA sequence into uppercase ACGTN.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(COMP_BASE[b as usize]);
    }
    out
}

/// Pack a DNA sequence into 2-bit-per-base representation (ambiguous bases map to A=0).
pub fn pack_2bit(seq: &[u8]) -> Vec<u8> {
    let n_bytes = (seq.len() + 3) / 4;
    let mut out = vec![0u8; n_bytes];
    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        let v = if code < 4 { code } else { 0 };
        out[i >> 2] |= v << ((i & 3) * 2);
    }
    out
}

/// Unpack a slice `[start..end]` from a 2-bit packed DNA buffer into uppercase ASCII bases.
pub fn unpack_2bit_slice(packed: &[u8], start: usize, end: usize) -> Vec<u8> {
    let len = end.saturating_sub(start);
    let mut out = Vec::with_capacity(len);
    for i in start..end {
        let v = (packed[i >> 2] >> ((i & 3) * 2)) & 3;
        out.push(TWO_BIT_TO_BASE[v as usize]);
    }
    out
}

/// A palindromic spaced-seed shape defined by cared bit positions within `[0..span)`.
/// Because every shape is palindromic (`pos` cared iff `span - 1 - pos` cared),
/// the reverse-complement of any spaced seed extracted from a window equals the
/// spaced seed extracted from the reverse-complemented window.
#[derive(Clone, Debug)]
pub struct SpacedShape {
    pub shape_id: u8,
    pub span: usize,
    pub weight: usize,
    /// Indices of cared positions in ascending order.
    pub cared: Vec<usize>,
}

impl SpacedShape {
    /// Construct two complementary palindromic spaced-seed shapes for primary `k` in `15..=21`.
    /// Each spaced shape has weight `ws = k - 2` and span `k + 4`, with disjoint don't-care positions.
    pub fn spaced_pair(k: usize) -> [Self; 2] {
        assert!((15..=21).contains(&k), "k must be in 15..=21");
        let span = k + 4;
        // Shape 1: 111010110 + 1^(k-14) + 011010111 (weight k-2, span k+4, palindromic)
        let mut s1 = Vec::with_capacity(k - 2);
        let prefix1 = [1u8, 1, 1, 0, 1, 0, 1, 1, 0];
        let mid1 = k - 14;
        for (i, &bit) in prefix1.iter().enumerate() {
            if bit == 1 {
                s1.push(i);
            }
        }
        for i in 0..mid1 {
            s1.push(prefix1.len() + i);
        }
        for (i, &bit) in prefix1.iter().rev().enumerate() {
            if bit == 1 {
                s1.push(prefix1.len() + mid1 + i);
            }
        }

        // Shape 2: disjoint don't-care positions, palindromic, weight k-2, span k+4
        let mut s2 = Vec::with_capacity(k - 2);
        if k == 15 {
            // 11010110 + 111 + 01101011 -> len 19, weight 13
            let p = [1u8, 1, 0, 1, 0, 1, 1, 0];
            for (i, &b) in p.iter().enumerate() {
                if b == 1 {
                    s2.push(i);
                }
            }
            for i in 0..3 {
                s2.push(p.len() + i);
            }
            for (i, &b) in p.iter().rev().enumerate() {
                if b == 1 {
                    s2.push(p.len() + 3 + i);
                }
            }
        } else {
            // 1101110110 + 1^(k-16) + 0110111011 -> len k+4, weight k-2
            let p = [1u8, 1, 0, 1, 1, 1, 0, 1, 1, 0];
            let mid2 = k - 16;
            for (i, &b) in p.iter().enumerate() {
                if b == 1 {
                    s2.push(i);
                }
            }
            for i in 0..mid2 {
                s2.push(p.len() + i);
            }
            for (i, &b) in p.iter().rev().enumerate() {
                if b == 1 {
                    s2.push(p.len() + mid2 + i);
                }
            }
        }

        let sh1 = Self {
            shape_id: 1,
            span,
            weight: s1.len(),
            cared: s1,
        };
        let sh2 = Self {
            shape_id: 2,
            span,
            weight: s2.len(),
            cared: s2,
        };
        debug_assert!(sh1.is_palindromic());
        debug_assert!(sh2.is_palindromic());
        [sh1, sh2]
    }

    pub fn is_palindromic(&self) -> bool {
        let n = self.cared.len();
        for i in 0..n {
            if self.cared[i] + self.cared[n - 1 - i] != self.span - 1 {
                return false;
            }
        }
        true
    }
}

/// Pack canonical key (`<= 42` bits) and `shape_id` (`0..=2`) into a 44-bit tagged seed key.
#[inline(always)]
pub fn tag_seed_key(shape_id: u8, canon: u64) -> u64 {
    ((shape_id as u64) << 42) | (canon & ((1u64 << 42) - 1))
}

/// Extract a canonical spaced seed at `seq[pos..pos + shape.span]`.
/// Returns `Some((tagged_key, strand))` where `strand = 0` (forward) or `1` (reverse-complement).
#[inline]
pub fn extract_spaced_at(seq: &[u8], pos: usize, shape: &SpacedShape) -> Option<(u64, u8)> {
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let w = shape.weight;
    let mut idx = 0usize;
    for &offset in &shape.cared {
        let code = BASE_TO_2BIT[seq[pos + offset] as usize];
        if code > 3 {
            return None;
        }
        fwd = (fwd << 2) | (code as u64);
        let comp = (3 - code) as u64;
        rev |= comp << (idx * 2);
        idx += 1;
    }
    debug_assert_eq!(idx, w);
    let (canon, strand) = if fwd <= rev { (fwd, 0u8) } else { (rev, 1u8) };
    Some((tag_seed_key(shape.shape_id, canon), strand))
}

/// Emit all valid contiguous canonical k-mers `(pos, tagged_key, strand)` in O(L) time.
pub fn for_each_contiguous_kmer<F: FnMut(usize, u64, u8)>(seq: &[u8], k: usize, mut f: F) {
    if seq.len() < k {
        return;
    }
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            valid = 0;
            fwd = 0;
            rev = 0;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rev = (rev >> 2) | (((3 - code) as u64) << shift);
        valid += 1;
        if valid >= k {
            let pos = i + 1 - k;
            let (canon, strand) = if fwd <= rev { (fwd, 0u8) } else { (rev, 1u8) };
            f(pos, tag_seed_key(0, canon), strand);
        }
    }
}

/// Emit reference minimizers `(pos, tagged_key, strand)` for a contiguous k-mer with window `w`.
/// When `w <= 1`, emits every valid k-mer.
pub fn for_each_contiguous_minimizer<F: FnMut(usize, u64, u8)>(
    seq: &[u8],
    k: usize,
    w: usize,
    mut f: F,
) {
    if w <= 1 {
        for_each_contiguous_kmer(seq, k, f);
        return;
    }
    if seq.len() < k {
        return;
    }
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid = 0usize;
    // Monotonic queue of (hash, pos, tagged_key, strand)
    let mut deque: VecDeque<(u64, usize, u64, u8)> = VecDeque::with_capacity(w + 1);
    let mut last_emitted_pos = usize::MAX;
    let mut run_kmers = 0usize;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            valid = 0;
            fwd = 0;
            rev = 0;
            run_kmers = 0;
            deque.clear();
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & mask;
        rev = (rev >> 2) | (((3 - code) as u64) << shift);
        valid += 1;
        if valid >= k {
            let pos = i + 1 - k;
            let (canon, strand) = if fwd <= rev { (fwd, 0u8) } else { (rev, 1u8) };
            let key = tag_seed_key(0, canon);
            let h = hash64(key);
            while let Some(&(bh, _, _, _)) = deque.back() {
                if bh >= h {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back((h, pos, key, strand));
            run_kmers += 1;
            let min_pos = pos.saturating_sub(w - 1);
            while let Some(&(_, fp, _, _)) = deque.front() {
                if fp < min_pos {
                    deque.pop_front();
                } else {
                    break;
                }
            }
            if run_kmers >= w {
                if let Some(&(_, mp, mk, ms)) = deque.front() {
                    if mp != last_emitted_pos {
                        last_emitted_pos = mp;
                        f(mp, mk, ms);
                    }
                }
            }
        }
    }
    // Emit tail minimizer if sequence run was shorter than w
    if run_kmers > 0 && run_kmers < w {
        if let Some(&(_, mp, mk, ms)) = deque.front() {
            if mp != last_emitted_pos {
                f(mp, mk, ms);
            }
        }
    }
}

/// Emit reference minimizers `(pos, tagged_key, strand)` for a spaced shape with window `w`.
/// When `w <= 1`, emits every valid spaced seed.
pub fn for_each_spaced_minimizer<F: FnMut(usize, u64, u8)>(
    seq: &[u8],
    shape: &SpacedShape,
    w: usize,
    mut f: F,
) {
    if seq.len() < shape.span {
        return;
    }
    let last_start = seq.len() - shape.span;
    if w <= 1 {
        for pos in 0..=last_start {
            if let Some((key, strand)) = extract_spaced_at(seq, pos, shape) {
                f(pos, key, strand);
            }
        }
        return;
    }

    let mut deque: VecDeque<(u64, usize, u64, u8)> = VecDeque::with_capacity(w + 1);
    let mut last_emitted_pos = usize::MAX;
    let mut run_seeds = 0usize;

    for pos in 0..=last_start {
        if let Some((key, strand)) = extract_spaced_at(seq, pos, shape) {
            let h = hash64(key);
            while let Some(&(bh, _, _, _)) = deque.back() {
                if bh >= h {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back((h, pos, key, strand));
            run_seeds += 1;
            let min_pos = pos.saturating_sub(w - 1);
            while let Some(&(_, fp, _, _)) = deque.front() {
                if fp < min_pos {
                    deque.pop_front();
                } else {
                    break;
                }
            }
            if run_seeds >= w {
                if let Some(&(_, mp, mk, ms)) = deque.front() {
                    if mp != last_emitted_pos {
                        last_emitted_pos = mp;
                        f(mp, mk, ms);
                    }
                }
            }
        } else {
            run_seeds = 0;
            deque.clear();
        }
    }
    if run_seeds > 0 && run_seeds < w {
        if let Some(&(_, mp, mk, ms)) = deque.front() {
            if mp != last_emitted_pos {
                f(mp, mk, ms);
            }
        }
    }
}

/// Fast banded semi-global edit-distance alignment of `query` against `reference` slice.
/// `reference` should cover the expected target window (with optional flank padding).
/// Returns `(best_edit_distance, aligned_len, identity_fraction)`.
pub fn banded_semi_global_identity(query: &[u8], reference: &[u8], band: usize) -> (usize, usize, f64) {
    let m = query.len();
    let n = reference.len();
    if m == 0 || n == 0 {
        return (m, 0, 0.0);
    }

    // Standard semi-global banded DP: free start gap in reference (first row = 0),
    // penalize gaps in query and internal reference gaps; free end gap in reference.
    // To stay fast and handle small shifts between query and reference window,
    // use a band centered around expected diagonal `(n - m) / 2`.
    let shift = n.saturating_sub(m) / 2;
    let width = 2 * band + 1;
    let inf = (m + n + 10) as u32;
    let mut prev = vec![inf; width];
    let mut curr = vec![inf; width];

    // Row 0: free starting position in reference within the band
    for k in 0..width {
        let j_signed = (shift as isize) + (k as isize) - (band as isize);
        if j_signed >= 0 && (j_signed as usize) <= n {
            prev[k] = 0;
        }
    }

    for i in 1..=m {
        let qb = BASE_TO_2BIT[query[i - 1] as usize];
        curr.fill(inf);
        for k in 0..width {
            let j_signed = (i as isize) + (shift as isize) + (k as isize) - (band as isize);
            if j_signed < 0 || (j_signed as usize) > n {
                continue;
            }
            let j = j_signed as usize;
            // Deletion in query (from prev[k+1] if k+1 < width) -> (i-1, j)
            let mut best = if k + 1 < width {
                prev[k + 1].saturating_add(1)
            } else {
                inf
            };
            // Match / mismatch from (i-1, j-1) -> prev[k]
            if j > 0 {
                let rb = BASE_TO_2BIT[reference[j - 1] as usize];
                let sub_cost = if qb < 4 && qb == rb { 0 } else { 1 };
                let diag = prev[k].saturating_add(sub_cost);
                if diag < best {
                    best = diag;
                }
            }
            // Insertion in reference (from curr[k-1]) -> (i, j-1)
            if k > 0 && j > 0 {
                let ins = curr[k - 1].saturating_add(1);
                if ins < best {
                    best = ins;
                }
            }
            curr[k] = best;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let best_ed = prev.iter().copied().min().unwrap_or(m as u32) as usize;
    let ed_clamped = best_ed.min(m);
    let identity = 1.0 - (ed_clamped as f64) / (m as f64);
    (ed_clamped, m, identity)
}
