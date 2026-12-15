//! Canonical 25-mer FracMinHash sketching and canonical 15-mer SSU sketching + inverted index lookup.

use crate::spectra::BASE_TO_2BIT;

pub const DNA_SKETCH_K: usize = 25;
pub const DEFAULT_SCALE: u32 = 500;
pub const SSU_SKETCH_K: usize = 15;

const MASK_25: u64 = (1u64 << (2 * DNA_SKETCH_K)) - 1;
const RC_SHIFT_25: u32 = (2 * (DNA_SKETCH_K - 1)) as u32;

const MASK_15: u32 = (1u32 << (2 * SSU_SKETCH_K)) - 1;
const RC_SHIFT_15: u32 = (2 * (SSU_SKETCH_K - 1)) as u32;

/// Bijective 64-bit SplitMix64 mixer for uniform FracMinHash subsampling.
#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Compute the FracMinHash maximum hash threshold for `scale`.
#[inline]
pub fn scale_threshold(scale: u32) -> u64 {
    let s = scale.max(1) as u64;
    u64::MAX / s
}

/// Accumulate canonical 25-mer FracMinHash values from `seq` into `out`.
pub fn sketch_dna_25mers_into(seq: &[u8], scale: u32, out: &mut Vec<u64>) {
    if seq.len() < DNA_SKETCH_K {
        return;
    }
    let thresh = scale_threshold(scale);
    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut run: usize = 0;

    for &b in seq {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            fwd = 0;
            rc = 0;
            run = 0;
            continue;
        }
        let c = code as u64;
        fwd = ((fwd << 2) | c) & MASK_25;
        rc = (rc >> 2) | ((3 - c) << RC_SHIFT_25);
        run += 1;
        if run >= DNA_SKETCH_K {
            let canon = fwd.min(rc);
            let h = hash64(canon);
            if h <= thresh {
                out.push(h);
            }
        }
    }
}

/// Sort and deduplicate a sketch vector in place.
pub fn finalize_sketch_u64(hashes: &mut Vec<u64>) {
    hashes.sort_unstable();
    hashes.dedup();
}

/// Accumulate canonical 25-mer FracMinHash values from `seq`, skipping sorted half-open
/// intervals in `excluded` (such as conserved rRNA operons).
pub fn sketch_dna_25mers_excluding_into(
    seq: &[u8],
    scale: u32,
    excluded: &[(usize, usize)],
    out: &mut Vec<u64>,
) {
    if excluded.is_empty() {
        sketch_dna_25mers_into(seq, scale, out);
        return;
    }
    let mut cur = 0usize;
    for &(a, b) in excluded {
        let start = a.min(seq.len());
        let end = b.min(seq.len());
        if start > cur {
            sketch_dna_25mers_into(&seq[cur..start], scale, out);
        }
        if end > cur {
            cur = end;
        }
    }
    if cur < seq.len() {
        sketch_dna_25mers_into(&seq[cur..], scale, out);
    }
}

/// Extract all canonical 15-mers (exact 30-bit codes) from an SSU rRNA sequence.
pub fn sketch_ssu_15mers_into(seq: &[u8], out: &mut Vec<u32>) {
    if seq.len() < SSU_SKETCH_K {
        return;
    }
    let mut fwd: u32 = 0;
    let mut rc: u32 = 0;
    let mut run: usize = 0;

    for &b in seq {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            fwd = 0;
            rc = 0;
            run = 0;
            continue;
        }
        let c = code as u32;
        fwd = ((fwd << 2) | c) & MASK_15;
        rc = (rc >> 2) | ((3 - c) << RC_SHIFT_15);
        run += 1;
        if run >= SSU_SKETCH_K {
            out.push(fwd.min(rc));
        }
    }
}

/// Sort and deduplicate an SSU 15-mer vector in place.
pub fn finalize_sketch_u32(kmers: &mut Vec<u32>) {
    kmers.sort_unstable();
    kmers.dedup();
}

/// Compact CSR inverted index mapping sorted keys to reference genome indices.
#[derive(Clone, Debug)]
pub struct InvertedIndexU64 {
    pub keys: Vec<u64>,
    pub offsets: Vec<u32>,
    pub postings: Vec<u32>,
}

impl InvertedIndexU64 {
    pub fn build(per_ref_hashes: &[Vec<u64>]) -> Self {
        let total: usize = per_ref_hashes.iter().map(|v| v.len()).sum();
        let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(total);
        for (r_idx, hashes) in per_ref_hashes.iter().enumerate() {
            let r = r_idx as u32;
            for &h in hashes {
                pairs.push((h, r));
            }
        }
        pairs.sort_unstable();

        let mut keys = Vec::new();
        let mut offsets = Vec::new();
        let mut postings = Vec::with_capacity(pairs.len());
        let mut i = 0;
        while i < pairs.len() {
            let k = pairs[i].0;
            keys.push(k);
            offsets.push(postings.len() as u32);
            while i < pairs.len() && pairs[i].0 == k {
                postings.push(pairs[i].1);
                i += 1;
            }
        }
        offsets.push(postings.len() as u32);

        Self {
            keys,
            offsets,
            postings,
        }
    }

    /// Count shared hashes between `query_hashes` (deduplicated) and every reference.
    pub fn query_counts(&self, query_hashes: &[u64], n_refs: usize) -> Vec<u32> {
        let mut counts = vec![0u32; n_refs];
        if self.keys.is_empty() || query_hashes.is_empty() {
            return counts;
        }
        for &h in query_hashes {
            if let Ok(pos) = self.keys.binary_search(&h) {
                let start = self.offsets[pos] as usize;
                let end = self.offsets[pos + 1] as usize;
                for &r in &self.postings[start..end] {
                    counts[r as usize] += 1;
                }
            }
        }
        counts
    }
}

/// Compact CSR inverted index for exact 30-bit canonical SSU 15-mers.
#[derive(Clone, Debug)]
pub struct InvertedIndexU32 {
    pub keys: Vec<u32>,
    pub offsets: Vec<u32>,
    pub postings: Vec<u32>,
}

impl InvertedIndexU32 {
    pub fn build(per_ref_kmers: &[Vec<u32>]) -> Self {
        let total: usize = per_ref_kmers.iter().map(|v| v.len()).sum();
        let mut pairs: Vec<(u32, u32)> = Vec::with_capacity(total);
        for (r_idx, kmers) in per_ref_kmers.iter().enumerate() {
            let r = r_idx as u32;
            for &k in kmers {
                pairs.push((k, r));
            }
        }
        pairs.sort_unstable();

        let mut keys = Vec::new();
        let mut offsets = Vec::new();
        let mut postings = Vec::with_capacity(pairs.len());
        let mut i = 0;
        while i < pairs.len() {
            let k = pairs[i].0;
            keys.push(k);
            offsets.push(postings.len() as u32);
            while i < pairs.len() && pairs[i].0 == k {
                postings.push(pairs[i].1);
                i += 1;
            }
        }
        offsets.push(postings.len() as u32);

        Self {
            keys,
            offsets,
            postings,
        }
    }

    /// Count shared 15-mers between `query_kmers` (deduplicated) and every reference.
    pub fn query_counts(&self, query_kmers: &[u32], n_refs: usize) -> Vec<u32> {
        let mut counts = vec![0u32; n_refs];
        if self.keys.is_empty() || query_kmers.is_empty() {
            return counts;
        }
        for &k in query_kmers {
            if let Ok(pos) = self.keys.binary_search(&k) {
                let start = self.offsets[pos] as usize;
                let end = self.offsets[pos + 1] as usize;
                for &r in &self.postings[start..end] {
                    counts[r as usize] += 1;
                }
            }
        }
        counts
    }
}

/// Estimate nucleotide identity from k-mer containment `c = shared / q_len`.
#[inline]
pub fn containment_to_ani(shared: u32, q_len: usize, k: usize) -> f32 {
    if shared == 0 || q_len == 0 {
        return 0.0;
    }
    let c = (shared as f64 / q_len as f64).clamp(0.0, 1.0);
    c.powf(1.0 / (k as f64)) as f32
}
