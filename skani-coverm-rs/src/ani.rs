use std::fs::{self, File};
use std::io::{self, Read};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;

use crate::fasta::for_each_fasta_record;

/// Plain FASTA files up to this byte size are read into a reusable buffer for zero-copy scanning.
const MAX_DIRECT_FASTA_BYTES: usize = 128 * 1024 * 1024;

/// Number of canonical flanking bases stored per marker k-mer for base-level ANI verification.
pub const FLANK_LEN: usize = 128;

/// Maximum per-genome multiplicity of a sketch k-mer retained for collinear chaining.
const MAX_KMER_COPY: usize = 8;

/// Planar 2-bit encoded 128-bp canonical right flank for O(1) Hamming and banded edit verification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Flank128 {
    pub lo0: u64,
    pub lo1: u64,
    pub hi0: u64,
    pub hi1: u64,
}

impl Flank128 {
    /// Fast 6-instruction ungapped Hamming distance over 128 bases.
    #[inline]
    pub fn hamming(&self, other: &Self) -> u32 {
        ((self.lo0 ^ other.lo0) | (self.hi0 ^ other.hi0)).count_ones()
            + ((self.lo1 ^ other.lo1) | (self.hi1 ^ other.hi1)).count_ones()
    }

    /// Unpacks the 128 bases into 2-bit symbols (`0..=3`).
    #[inline]
    pub fn unpack(&self) -> [u8; FLANK_LEN] {
        let mut out = [0u8; FLANK_LEN];
        for i in 0..64 {
            let b0 = ((self.lo0 >> i) & 1) as u8;
            let b1 = (((self.hi0 >> i) & 1) as u8) << 1;
            out[i] = b0 | b1;
        }
        for i in 0..64 {
            let b0 = ((self.lo1 >> i) & 1) as u8;
            let b1 = (((self.hi1 >> i) & 1) as u8) << 1;
            out[64 + i] = b0 | b1;
        }
        out
    }
}

/// Configuration for FracMinHash sketching, collinear chaining, and ANI/AF reporting.
#[derive(Clone, Debug)]
pub struct AniConfig {
    pub k: u8,
    pub c: u32,
    pub m: u32,
    pub screen_s: f64,
    pub min_af: f64,
    pub both_min_af: Option<f64>,
    pub max_gap: u32,
    pub max_indel: u32,
    pub verify_flanks: bool,
    pub threads: usize,
}

impl Default for AniConfig {
    fn default() -> Self {
        Self {
            k: 15,
            c: 125,
            m: 1000,
            screen_s: 80.0,
            min_af: 15.0,
            both_min_af: None,
            max_gap: 25_000,
            max_indel: 2_000,
            verify_flanks: true,
            threads: 1,
        }
    }
}

/// Hash-indexed sketch k-mer entry stored in sorted `hash` order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KmerEntry {
    pub hash: u64,
    pub contig_id: u32,
    /// Bit 31 encodes canonical reverse-complement strand (`1` if `rc < fwd`); bits 0..31 hold 0-based position.
    pub pos_strand: u32,
    /// Index into `GenomeSketch::flanks`, or `u32::MAX` when no flank is stored.
    pub flank_idx: u32,
}

impl KmerEntry {
    #[inline]
    pub fn pos(&self) -> u32 {
        self.pos_strand & 0x7fff_ffff
    }

    #[inline]
    pub fn is_rev(&self) -> bool {
        (self.pos_strand & 0x8000_0000) != 0
    }
}

/// Compact FracMinHash + marker-flank sketch representing one genome or MAG.
#[derive(Clone, Debug)]
pub struct GenomeSketch {
    pub file_path: String,
    pub first_contig_name: String,
    pub total_len: u64,
    pub n50: u64,
    pub contig_lengths: Vec<u32>,
    pub k: u8,
    pub c: u32,
    pub m: u32,
    /// Sorted unique marker hashes (`h <= u64::MAX / m`) for fast pair screening.
    pub markers: Vec<u64>,
    /// Retained non-repetitive sketch k-mers sorted by `(hash, contig_id, pos)`.
    pub kmer_table: Vec<KmerEntry>,
    /// Per-contig start offsets into `contig_kmer_positions` (length `contig_lengths.len() + 1`).
    pub contig_kmer_offsets: Vec<u32>,
    /// Sorted 0-based positions of retained non-repetitive sketch k-mers per contig.
    pub contig_kmer_positions: Vec<u32>,
    /// Compact 128-bp canonical right flanks indexed by `KmerEntry::flank_idx`.
    pub flanks: Vec<Flank128>,
}

/// Pairwise ANI and Aligned Fraction comparison result.
#[derive(Clone, Debug)]
pub struct AniPairResult {
    pub ref_idx: usize,
    pub query_idx: usize,
    pub ani: f64,
    pub af_ref: f64,
    pub af_query: f64,
    pub ani_kmer: f64,
    pub ani_base: Option<f64>,
    pub num_chains: usize,
    pub verified_flanks: usize,
}

/// Lookup table classifying ASCII bytes for single-pass FASTA DNA scanning:
/// `0..=3` = A/C/T/G (`(b >> 1) & 3`, complement = `code ^ 2`),
/// `4` = ASCII whitespace, `5` = `'>'`, `6` = ambiguous/other.
static FASTA_DNA_LUT: [u8; 256] = {
    let mut t = [6u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'T' as usize] = 2;
    t[b't' as usize] = 2;
    t[b'G' as usize] = 3;
    t[b'g' as usize] = 3;
    t[b' ' as usize] = 4;
    t[b'\t' as usize] = 4;
    t[b'\n' as usize] = 4;
    t[b'\x0c' as usize] = 4;
    t[b'\r' as usize] = 4;
    t[b'>' as usize] = 5;
    t
};

#[inline(always)]
fn encode_dna(b: u8) -> Option<u8> {
    let c = FASTA_DNA_LUT[b as usize];
    if c < 4 {
        Some(c)
    } else {
        None
    }
}

/// Bijective 32-bit finalizer for `k <= 16` canonical k-mers (`2*k <= 32` bits).
#[inline(always)]
fn fmix32(mut x: u32) -> u32 {
    x ^= x >> 16;
    x = x.wrapping_mul(0x7feb_352d);
    x ^= x >> 15;
    x = x.wrapping_mul(0x846c_a68b);
    x ^= x >> 16;
    x
}

/// Bijective SplitMix64 finalizer for `k > 16` canonical k-mers.
#[inline(always)]
fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline(always)]
fn hash_kmer(canon: u64, use_32: bool) -> u64 {
    if use_32 {
        fmix32(canon as u32) as u64
    } else {
        mix64(canon)
    }
}

#[inline(always)]
fn sketch_thresholds(k: u8, c: u32, m: u32) -> (bool, u64, u64) {
    if k <= 16 {
        (true, (u32::MAX / c) as u64, (u32::MAX / m) as u64)
    } else {
        (false, u64::MAX / (c as u64), u64::MAX / (m as u64))
    }
}

/// Packs 128 contiguous valid ASCII DNA bases into a `Flank128` using AVX2 `movemask`, or returns `None` if any byte is non-ACGT.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pack_flank_128_avx2(slice: &[u8], is_rev: bool) -> Option<Flank128> {
    use std::arch::x86_64::*;
    debug_assert!(slice.len() >= FLANK_LEN);
    let ptr = slice.as_ptr();
    let v0 = _mm256_loadu_si256(ptr as *const __m256i);
    let v1 = _mm256_loadu_si256(ptr.add(32) as *const __m256i);
    let v2 = _mm256_loadu_si256(ptr.add(64) as *const __m256i);
    let v3 = _mm256_loadu_si256(ptr.add(96) as *const __m256i);

    let upper = _mm256_set1_epi8(0xDFu8 as i8);
    let va = _mm256_set1_epi8(b'A' as i8);
    let vc = _mm256_set1_epi8(b'C' as i8);
    let vg = _mm256_set1_epi8(b'G' as i8);
    let vt = _mm256_set1_epi8(b'T' as i8);

    let is_acgt = |v: __m256i| -> __m256i {
        let u = _mm256_and_si256(v, upper);
        _mm256_or_si256(
            _mm256_or_si256(_mm256_cmpeq_epi8(u, va), _mm256_cmpeq_epi8(u, vc)),
            _mm256_or_si256(_mm256_cmpeq_epi8(u, vg), _mm256_cmpeq_epi8(u, vt)),
        )
    };

    let all_ok = _mm256_and_si256(
        _mm256_and_si256(is_acgt(v0), is_acgt(v1)),
        _mm256_and_si256(is_acgt(v2), is_acgt(v3)),
    );
    if _mm256_movemask_epi8(all_ok) != -1 {
        return None;
    }

    let l0 = _mm256_movemask_epi8(_mm256_slli_epi16(v0, 6)) as u32 as u64;
    let l1 = _mm256_movemask_epi8(_mm256_slli_epi16(v1, 6)) as u32 as u64;
    let l2 = _mm256_movemask_epi8(_mm256_slli_epi16(v2, 6)) as u32 as u64;
    let l3 = _mm256_movemask_epi8(_mm256_slli_epi16(v3, 6)) as u32 as u64;

    let h0 = _mm256_movemask_epi8(_mm256_slli_epi16(v0, 5)) as u32 as u64;
    let h1 = _mm256_movemask_epi8(_mm256_slli_epi16(v1, 5)) as u32 as u64;
    let h2 = _mm256_movemask_epi8(_mm256_slli_epi16(v2, 5)) as u32 as u64;
    let h3 = _mm256_movemask_epi8(_mm256_slli_epi16(v3, 5)) as u32 as u64;

    let lo0 = l0 | (l1 << 32);
    let lo1 = l2 | (l3 << 32);
    let hi0 = h0 | (h1 << 32);
    let hi1 = h2 | (h3 << 32);

    if !is_rev {
        Some(Flank128 { lo0, lo1, hi0, hi1 })
    } else {
        Some(Flank128 {
            lo0: lo1.reverse_bits(),
            lo1: lo0.reverse_bits(),
            hi0: (!hi1).reverse_bits(),
            hi1: (!hi0).reverse_bits(),
        })
    }
}

/// Extracts a 128-bp canonical right flank from a contiguous contig slice.
#[inline]
fn extract_canonical_flank(seq: &[u8], pos: usize, k: usize, is_rev: bool) -> Option<Flank128> {
    let mut lo0 = 0u64;
    let mut lo1 = 0u64;
    let mut hi0 = 0u64;
    let mut hi1 = 0u64;

    if !is_rev {
        let start = pos + k;
        if start + FLANK_LEN > seq.len() {
            return None;
        }
        let slice = &seq[start..start + FLANK_LEN];
        for (i, &b) in slice.iter().enumerate() {
            let code = encode_dna(b)?;
            let b0 = (code & 1) as u64;
            let b1 = ((code >> 1) & 1) as u64;
            if i < 64 {
                lo0 |= b0 << i;
                hi0 |= b1 << i;
            } else {
                let s = i - 64;
                lo1 |= b0 << s;
                hi1 |= b1 << s;
            }
        }
    } else {
        if pos < FLANK_LEN {
            return None;
        }
        let slice = &seq[pos - FLANK_LEN..pos];
        for i in 0..FLANK_LEN {
            let b = slice[FLANK_LEN - 1 - i];
            let code = 2 ^ encode_dna(b)?;
            let b0 = (code & 1) as u64;
            let b1 = ((code >> 1) & 1) as u64;
            if i < 64 {
                lo0 |= b0 << i;
                hi0 |= b1 << i;
            } else {
                let s = i - 64;
                lo1 |= b0 << s;
                hi1 |= b1 << s;
            }
        }
    }

    Some(Flank128 { lo0, lo1, hi0, hi1 })
}

/// Extracts a 128-bp canonical right flank directly from a raw FASTA buffer, skipping ASCII whitespace.
#[inline]
fn extract_canonical_flank_raw(
    buf: &[u8],
    contig_start: usize,
    last_base_byte: usize,
    k: usize,
    is_rev: bool,
) -> Option<Flank128> {
    let mut lo0 = 0u64;
    let mut lo1 = 0u64;
    let mut hi0 = 0u64;
    let mut hi1 = 0u64;

    if !is_rev {
        let mut j = last_base_byte + 1;
        let len = buf.len();
        let mut count = 0usize;
        while j < len {
            let c = FASTA_DNA_LUT[buf[j] as usize];
            if c < 4 {
                let b0 = (c & 1) as u64;
                let b1 = ((c >> 1) & 1) as u64;
                if count < 64 {
                    lo0 |= b0 << count;
                    hi0 |= b1 << count;
                } else {
                    let s = count - 64;
                    lo1 |= b0 << s;
                    hi1 |= b1 << s;
                }
                count += 1;
                if count == FLANK_LEN {
                    return Some(Flank128 { lo0, lo1, hi0, hi1 });
                }
            } else if c != 4 {
                return None;
            }
            j += 1;
        }
        None
    } else {
        let mut j = last_base_byte;
        let mut skip = k - 1;
        while skip > 0 {
            if j <= contig_start {
                return None;
            }
            j -= 1;
            if FASTA_DNA_LUT[buf[j] as usize] != 4 {
                skip -= 1;
            }
        }
        let mut count = 0usize;
        while j > contig_start {
            j -= 1;
            let c = FASTA_DNA_LUT[buf[j] as usize];
            if c < 4 {
                let code = 2 ^ c;
                let b0 = (code & 1) as u64;
                let b1 = ((code >> 1) & 1) as u64;
                if count < 64 {
                    lo0 |= b0 << count;
                    hi0 |= b1 << count;
                } else {
                    let s = count - 64;
                    lo1 |= b0 << s;
                    hi1 |= b1 << s;
                }
                count += 1;
                if count == FLANK_LEN {
                    return Some(Flank128 { lo0, lo1, hi0, hi1 });
                }
            } else if c != 4 {
                return None;
            }
        }
        None
    }
}

/// Computes assembly N50 from contig lengths.
pub fn compute_n50(lengths: &[u32]) -> u64 {
    if lengths.is_empty() {
        return 0;
    }
    let mut sorted: Vec<u64> = lengths.iter().map(|&l| l as u64).collect();
    sorted.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = sorted.iter().sum();
    let half = (total + 1) / 2;
    let mut acc = 0u64;
    for l in sorted {
        acc += l;
        if acc >= half {
            return l;
        }
    }
    0
}

/// Scans a contiguous contig byte slice with 8-way unrolled FracMinHash sketching.
#[allow(clippy::too_many_arguments)]
fn sketch_contig_slice(
    seq: &[u8],
    cid: u32,
    k_usize: usize,
    use_32: bool,
    mask: u64,
    rc_shift: u32,
    thresh: u64,
    marker_thresh: u64,
    verify_flanks: bool,
    raw_hits: &mut Vec<KmerEntry>,
    contig_kmer_positions: &mut Vec<u32>,
    markers: &mut Vec<u64>,
    flanks: &mut Vec<Flank128>,
) {
    let n = seq.len();
    if n < k_usize {
        return;
    }
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut run = 0usize;
    let mut i = 0usize;

    while i < n {
        if run >= k_usize - 1 {
            while i + 8 <= n {
                let s = &seq[i..i + 8];
                let c0 = FASTA_DNA_LUT[s[0] as usize];
                let c1 = FASTA_DNA_LUT[s[1] as usize];
                let c2 = FASTA_DNA_LUT[s[2] as usize];
                let c3 = FASTA_DNA_LUT[s[3] as usize];
                let c4 = FASTA_DNA_LUT[s[4] as usize];
                let c5 = FASTA_DNA_LUT[s[5] as usize];
                let c6 = FASTA_DNA_LUT[s[6] as usize];
                let c7 = FASTA_DNA_LUT[s[7] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) >= 4 {
                    break;
                }
                let f0 = ((fwd << 2) | (c0 as u64)) & mask;
                let r0 = (rc >> 2) | (((2 ^ c0) as u64) << rc_shift);
                let f1 = ((f0 << 2) | (c1 as u64)) & mask;
                let r1 = (r0 >> 2) | (((2 ^ c1) as u64) << rc_shift);
                let f2 = ((f1 << 2) | (c2 as u64)) & mask;
                let r2 = (r1 >> 2) | (((2 ^ c2) as u64) << rc_shift);
                let f3 = ((f2 << 2) | (c3 as u64)) & mask;
                let r3 = (r2 >> 2) | (((2 ^ c3) as u64) << rc_shift);
                let f4 = ((f3 << 2) | (c4 as u64)) & mask;
                let r4 = (r3 >> 2) | (((2 ^ c4) as u64) << rc_shift);
                let f5 = ((f4 << 2) | (c5 as u64)) & mask;
                let r5 = (r4 >> 2) | (((2 ^ c5) as u64) << rc_shift);
                let f6 = ((f5 << 2) | (c6 as u64)) & mask;
                let r6 = (r5 >> 2) | (((2 ^ c6) as u64) << rc_shift);
                let f7 = ((f6 << 2) | (c7 as u64)) & mask;
                let r7 = (r6 >> 2) | (((2 ^ c7) as u64) << rc_shift);
                fwd = f7;
                rc = r7;

                let h0 = hash_kmer(f0.min(r0), use_32);
                let h1 = hash_kmer(f1.min(r1), use_32);
                let h2 = hash_kmer(f2.min(r2), use_32);
                let h3 = hash_kmer(f3.min(r3), use_32);
                let h4 = hash_kmer(f4.min(r4), use_32);
                let h5 = hash_kmer(f5.min(r5), use_32);
                let h6 = hash_kmer(f6.min(r6), use_32);
                let h7 = hash_kmer(f7.min(r7), use_32);

                let m0 = h0.min(h1).min(h2.min(h3));
                let m1 = h4.min(h5).min(h6.min(h7));
                if m0.min(m1) <= thresh {
                    let hs = [h0, h1, h2, h3, h4, h5, h6, h7];
                    let fs = [f0, f1, f2, f3, f4, f5, f6, f7];
                    let rs = [r0, r1, r2, r3, r4, r5, r6, r7];
                    for o in 0..8 {
                        let h = hs[o];
                        if h <= thresh {
                            let start_pos = i + o + 1 - k_usize;
                            if start_pos <= 0x7fff_ffff {
                                let is_rev = rs[o] < fs[o];
                                let mut flank_idx = u32::MAX;
                                if h <= marker_thresh {
                                    markers.push(h);
                                    if verify_flanks {
                                        if let Some(fl) =
                                            extract_canonical_flank(seq, start_pos, k_usize, is_rev)
                                        {
                                            flank_idx = flanks.len() as u32;
                                            flanks.push(fl);
                                        }
                                    }
                                }
                                let pos_u32 = start_pos as u32;
                                let pos_strand = pos_u32 | if is_rev { 0x8000_0000 } else { 0 };
                                raw_hits.push(KmerEntry {
                                    hash: h,
                                    contig_id: cid,
                                    pos_strand,
                                    flank_idx,
                                });
                                contig_kmer_positions.push(pos_u32);
                            }
                        }
                    }
                }
                i += 8;
                run += 8;
            }
            if i >= n {
                break;
            }
        }

        let c = FASTA_DNA_LUT[seq[i] as usize];
        if c < 4 {
            let code = c as u64;
            fwd = ((fwd << 2) | code) & mask;
            rc = (rc >> 2) | ((2 ^ code) << rc_shift);
            run += 1;
            if run >= k_usize {
                let is_rev = rc < fwd;
                let canon = if is_rev { rc } else { fwd };
                let h = hash_kmer(canon, use_32);
                if h <= thresh {
                    let start_pos = i + 1 - k_usize;
                    if start_pos <= 0x7fff_ffff {
                        let mut flank_idx = u32::MAX;
                        if h <= marker_thresh {
                            markers.push(h);
                            if verify_flanks {
                                if let Some(fl) =
                                    extract_canonical_flank(seq, start_pos, k_usize, is_rev)
                                {
                                    flank_idx = flanks.len() as u32;
                                    flanks.push(fl);
                                }
                            }
                        }
                        let pos_u32 = start_pos as u32;
                        let pos_strand = pos_u32 | if is_rev { 0x8000_0000 } else { 0 };
                        raw_hits.push(KmerEntry {
                            hash: h,
                            contig_id: cid,
                            pos_strand,
                            flank_idx,
                        });
                        contig_kmer_positions.push(pos_u32);
                    }
                }
            }
        } else {
            fwd = 0;
            rc = 0;
            run = 0;
        }
        i += 1;
    }
}

/// Finalizes raw k-mer hits into a `GenomeSketch` using in-place repeat filtering and pre-sorted contig positions.
#[allow(clippy::too_many_arguments)]
fn finalize_sketch(
    file_path: String,
    first_contig_name: String,
    total_len: u64,
    contig_lengths: Vec<u32>,
    k: u8,
    c: u32,
    m: u32,
    mut raw_hits: Vec<KmerEntry>,
    mut contig_kmer_offsets: Vec<u32>,
    mut contig_kmer_positions: Vec<u32>,
    mut markers: Vec<u64>,
    flanks: Vec<Flank128>,
) -> GenomeSketch {
    // Sort by hash to identify and exclude high-copy repetitive k-mers consistently from both index and density counts.
    raw_hits.sort_unstable_by(|a, b| {
        a.hash
            .cmp(&b.hash)
            .then_with(|| a.contig_id.cmp(&b.contig_id))
            .then_with(|| (a.pos_strand & 0x7fff_ffff).cmp(&(b.pos_strand & 0x7fff_ffff)))
    });

    let mut write = 0usize;
    let mut dropped: Vec<(u32, u32)> = Vec::new();
    let mut i = 0usize;
    let raw_len = raw_hits.len();
    while i < raw_len {
        let h = raw_hits[i].hash;
        let mut j = i + 1;
        while j < raw_len && raw_hits[j].hash == h {
            j += 1;
        }
        if j - i <= MAX_KMER_COPY {
            if write != i {
                for r in i..j {
                    raw_hits[write] = raw_hits[r];
                    write += 1;
                }
            } else {
                write = j;
            }
        } else {
            for r in i..j {
                let e = raw_hits[r];
                dropped.push((e.contig_id, e.pos_strand & 0x7fff_ffff));
            }
        }
        i = j;
    }
    raw_hits.truncate(write);

    // `contig_kmer_positions` is already sorted per contig; compact out only dropped high-copy positions if any.
    if !dropped.is_empty() {
        dropped.sort_unstable();
        let n_contigs = contig_lengths.len();
        let mut d_idx = 0usize;
        let mut pos_write = 0usize;
        let mut prev_start = 0usize;
        for cid in 0..n_contigs {
            let seg_end = contig_kmer_offsets[cid + 1] as usize;
            let cid_u32 = cid as u32;
            for read in prev_start..seg_end {
                let p = contig_kmer_positions[read];
                while d_idx < dropped.len()
                    && (dropped[d_idx].0 < cid_u32
                        || (dropped[d_idx].0 == cid_u32 && dropped[d_idx].1 < p))
                {
                    d_idx += 1;
                }
                if d_idx < dropped.len() && dropped[d_idx] == (cid_u32, p) {
                    d_idx += 1;
                } else {
                    contig_kmer_positions[pos_write] = p;
                    pos_write += 1;
                }
            }
            prev_start = seg_end;
            contig_kmer_offsets[cid + 1] = pos_write as u32;
        }
        contig_kmer_positions.truncate(pos_write);
    }

    markers.sort_unstable();
    markers.dedup();
    let n50 = compute_n50(&contig_lengths);

    GenomeSketch {
        file_path,
        first_contig_name,
        total_len,
        n50,
        contig_lengths,
        k,
        c,
        m,
        markers,
        kmer_table: raw_hits,
        contig_kmer_offsets,
        contig_kmer_positions,
        flanks,
    }
}

/// AVX2+BMI2 zero-copy plain-FASTA scanner specialized for `k = 15` (`fmix32`).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,bmi2")]
unsafe fn sketch_raw_fasta_buffer_avx2_k15(
    file_path: String,
    buf: &[u8],
    cfg: &AniConfig,
) -> GenomeSketch {
    use std::arch::x86_64::*;

    const K: usize = 15;
    const MASK32: u32 = (1u32 << (2 * K)) - 1;
    const MASK64: u64 = MASK32 as u64;
    const RC_SHIFT: u32 = 2 * (K as u32 - 1);
    const OFF_TO_LANE: [usize; 8] = [0, 1, 4, 5, 2, 3, 6, 7];

    let c = cfg.c.max(1);
    let m = cfg.m.max(c);
    let thresh: u32 = u32::MAX / c;
    let marker_thresh: u32 = u32::MAX / m;
    let verify_flanks = cfg.verify_flanks;

    let upper_mask = _mm256_set1_epi8(0xDFu8 as i8);
    let va = _mm256_set1_epi8(b'A' as i8);
    let vc = _mm256_set1_epi8(b'C' as i8);
    let vg = _mm256_set1_epi8(b'G' as i8);
    let vt = _mm256_set1_epi8(b'T' as i8);
    let mask_30 = _mm256_set1_epi32(MASK32 as i32);
    let mul1 = _mm256_set1_epi32(0x7feb_352du32 as i32);
    let mul2 = _mm256_set1_epi32(0x846c_a68bu32 as i32);
    let sign_flip = _mm256_set1_epi32(0x8000_0000u32 as i32);
    let thresh_signed = _mm256_set1_epi32((thresh ^ 0x8000_0000) as i32);
    let f_sh0 = _mm256_setr_epi64x(14, 12, 10, 8);
    let f_sh1 = _mm256_setr_epi64x(6, 4, 2, 0);
    let r_sh0 = _mm256_setr_epi64x(2, 4, 6, 8);
    let r_sh1 = _mm256_setr_epi64x(10, 12, 14, 16);

    let n = buf.len();
    let est_hits = n / (c as usize) + 64;
    let mut first_contig_name = String::new();
    let mut contig_lengths: Vec<u32> = Vec::with_capacity(256);
    let mut contig_kmer_offsets: Vec<u32> = Vec::with_capacity(257);
    contig_kmer_offsets.push(0);
    let mut contig_kmer_positions: Vec<u32> = Vec::with_capacity(est_hits);
    let mut total_len = 0u64;
    let mut raw_hits: Vec<KmerEntry> = Vec::with_capacity(est_hits);
    let mut flanks: Vec<Flank128> = Vec::with_capacity(n / (m as usize) + 16);
    let mut markers: Vec<u64> = Vec::with_capacity(n / (m as usize) + 16);

    let mut i = 0usize;
    let mut at_line_start = true;
    let mut has_rec = false;
    let mut cid = 0u32;
    let mut contig_start_byte = 0usize;
    let mut pos = 0usize;
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut run = 0usize;
    let mut clean_bytes = 0usize;

    while i < n {
        if has_rec && run >= K - 1 {
            while i + 32 <= n {
                let raw = _mm256_loadu_si256(buf.as_ptr().add(i) as *const __m256i);
                let u = _mm256_and_si256(raw, upper_mask);
                let ok = _mm256_or_si256(
                    _mm256_or_si256(_mm256_cmpeq_epi8(u, va), _mm256_cmpeq_epi8(u, vc)),
                    _mm256_or_si256(_mm256_cmpeq_epi8(u, vg), _mm256_cmpeq_epi8(u, vt)),
                );
                if _mm256_movemask_epi8(ok) != -1 {
                    break;
                }
                let b_lo = _mm256_movemask_epi8(_mm256_slli_epi16(raw, 6)) as u32;
                let b_hi = _mm256_movemask_epi8(_mm256_slli_epi16(raw, 5)) as u32;

                for blk in 0..4 {
                    let sh = blk * 8;
                    let lo8 = ((b_lo >> sh) & 0xff) as u64;
                    let hi8 = ((b_hi >> sh) & 0xff) as u64;
                    let f_lo = (lo8 as u8).reverse_bits() as u64;
                    let f_hi = (hi8 as u8).reverse_bits() as u64;
                    let f16 = _pdep_u64(f_lo, 0x5555) | _pdep_u64(f_hi, 0xAAAA);
                    let r_hi = (!hi8) & 0xff;
                    let r16 = _pdep_u64(lo8, 0x5555) | _pdep_u64(r_hi, 0xAAAA);

                    let f_win = (fwd << 16) | f16;
                    let r_win = rc | (r16 << 30);
                    fwd = f_win & MASK64;
                    rc = (r_win >> 16) & MASK64;

                    let fw = _mm256_set1_epi64x(f_win as i64);
                    let rw = _mm256_set1_epi64x(r_win as i64);
                    let f03 = _mm256_srlv_epi64(fw, f_sh0);
                    let f47 = _mm256_srlv_epi64(fw, f_sh1);
                    let r03 = _mm256_srlv_epi64(rw, r_sh0);
                    let r47 = _mm256_srlv_epi64(rw, r_sh1);

                    let fv = _mm256_and_si256(
                        _mm256_castps_si256(_mm256_shuffle_ps(
                            _mm256_castsi256_ps(f03),
                            _mm256_castsi256_ps(f47),
                            0x88,
                        )),
                        mask_30,
                    );
                    let rv = _mm256_and_si256(
                        _mm256_castps_si256(_mm256_shuffle_ps(
                            _mm256_castsi256_ps(r03),
                            _mm256_castsi256_ps(r47),
                            0x88,
                        )),
                        mask_30,
                    );

                    let mut x = _mm256_min_epi32(fv, rv);
                    x = _mm256_xor_si256(x, _mm256_srli_epi32(x, 16));
                    x = _mm256_mullo_epi32(x, mul1);
                    x = _mm256_xor_si256(x, _mm256_srli_epi32(x, 15));
                    x = _mm256_mullo_epi32(x, mul2);
                    x = _mm256_xor_si256(x, _mm256_srli_epi32(x, 16));

                    let xs = _mm256_xor_si256(x, sign_flip);
                    let gt = _mm256_cmpgt_epi32(xs, thresh_signed);
                    let lane_mask = ((!_mm256_movemask_ps(_mm256_castsi256_ps(gt))) & 0xff) as u32;
                    if lane_mask != 0 {
                        let mut out_h = [0u32; 8];
                        _mm256_storeu_si256(out_h.as_mut_ptr() as *mut __m256i, x);
                        // Permute lane bits `[0,1,4,5,2,3,6,7]` into ascending offset order `0..8`.
                        let mut o_mask = (lane_mask & 0x03)
                            | ((lane_mask & 0x30) >> 2)
                            | ((lane_mask & 0x0C) << 2)
                            | (lane_mask & 0xC0);
                        while o_mask != 0 {
                            let o = o_mask.trailing_zeros() as usize;
                            o_mask &= o_mask - 1;
                            let h32 = out_h[OFF_TO_LANE[o]];
                            let start_pos = pos + sh + o + 1 - K;
                            if start_pos <= 0x7fff_ffff {
                                let fo = (f_win >> (14 - 2 * o)) & MASK64;
                                let ro = (r_win >> (2 + 2 * o)) & MASK64;
                                let is_rev = ro < fo;
                                let mut flank_idx = u32::MAX;
                                if h32 <= marker_thresh {
                                    markers.push(h32 as u64);
                                    if verify_flanks {
                                        let last_b = i + sh + o;
                                        let fl_opt = if !is_rev {
                                            if last_b + 1 + FLANK_LEN <= n {
                                                pack_flank_128_avx2(
                                                    &buf[last_b + 1..last_b + 1 + FLANK_LEN],
                                                    false,
                                                )
                                                .or_else(|| {
                                                    extract_canonical_flank_raw(
                                                        buf,
                                                        contig_start_byte,
                                                        last_b,
                                                        K,
                                                        false,
                                                    )
                                                })
                                            } else {
                                                extract_canonical_flank_raw(
                                                    buf,
                                                    contig_start_byte,
                                                    last_b,
                                                    K,
                                                    false,
                                                )
                                            }
                                        } else if clean_bytes + sh + o + 1 >= K + FLANK_LEN {
                                            let fl_start = last_b + 1 - K - FLANK_LEN;
                                            pack_flank_128_avx2(
                                                &buf[fl_start..fl_start + FLANK_LEN],
                                                true,
                                            )
                                        } else {
                                            extract_canonical_flank_raw(
                                                buf,
                                                contig_start_byte,
                                                last_b,
                                                K,
                                                true,
                                            )
                                        };
                                        if let Some(fl) = fl_opt {
                                            flank_idx = flanks.len() as u32;
                                            flanks.push(fl);
                                        }
                                    }
                                }
                                let pos_u32 = start_pos as u32;
                                let pos_strand = pos_u32 | if is_rev { 0x8000_0000 } else { 0 };
                                raw_hits.push(KmerEntry {
                                    hash: h32 as u64,
                                    contig_id: cid,
                                    pos_strand,
                                    flank_idx,
                                });
                                contig_kmer_positions.push(pos_u32);
                            }
                        }
                    }
                }
                pos += 32;
                run += 32;
                clean_bytes += 32;
                i += 32;
                at_line_start = false;
            }
            if i >= n {
                break;
            }
        }

        let b = buf[i];
        if at_line_start && b == b'>' {
            if has_rec {
                contig_lengths.push(pos.min(0x7fff_ffff) as u32);
                contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
                total_len += pos as u64;
            }
            let hdr_start = i + 1;
            let mut hdr_end = hdr_start;
            while hdr_end < n && buf[hdr_end] != b'\n' {
                hdr_end += 1;
            }
            let next_i = if hdr_end < n { hdr_end + 1 } else { n };
            let mut trimmed_end = hdr_end;
            while trimmed_end > hdr_start && buf[trimmed_end - 1] == b'\r' {
                trimmed_end -= 1;
            }
            if !has_rec && contig_lengths.is_empty() {
                first_contig_name = String::from_utf8_lossy(&buf[hdr_start..trimmed_end])
                    .trim()
                    .to_string();
            }
            has_rec = true;
            cid = contig_lengths.len() as u32;
            contig_start_byte = next_i;
            pos = 0;
            fwd = 0;
            rc = 0;
            run = 0;
            clean_bytes = 0;
            at_line_start = true;
            i = next_i;
            continue;
        }

        if !has_rec {
            at_line_start = b == b'\n';
            i += 1;
            continue;
        }

        let c_code = FASTA_DNA_LUT[b as usize];
        if c_code < 4 {
            let code = c_code as u64;
            fwd = ((fwd << 2) | code) & MASK64;
            rc = (rc >> 2) | ((2 ^ code) << RC_SHIFT);
            run += 1;
            pos += 1;
            clean_bytes += 1;
            if run >= K {
                let is_rev = rc < fwd;
                let canon = if is_rev { rc } else { fwd };
                let h32 = fmix32(canon as u32);
                if h32 <= thresh {
                    let start_pos = pos - K;
                    if start_pos <= 0x7fff_ffff {
                        let mut flank_idx = u32::MAX;
                        if h32 <= marker_thresh {
                            markers.push(h32 as u64);
                            if verify_flanks {
                                if let Some(fl) = extract_canonical_flank_raw(
                                    buf,
                                    contig_start_byte,
                                    i,
                                    K,
                                    is_rev,
                                ) {
                                    flank_idx = flanks.len() as u32;
                                    flanks.push(fl);
                                }
                            }
                        }
                        let pos_u32 = start_pos as u32;
                        let pos_strand = pos_u32 | if is_rev { 0x8000_0000 } else { 0 };
                        raw_hits.push(KmerEntry {
                            hash: h32 as u64,
                            contig_id: cid,
                            pos_strand,
                            flank_idx,
                        });
                        contig_kmer_positions.push(pos_u32);
                    }
                }
            }
            at_line_start = false;
        } else if c_code == 4 {
            clean_bytes = 0;
            at_line_start = b == b'\n';
        } else {
            fwd = 0;
            rc = 0;
            run = 0;
            clean_bytes = 0;
            pos += 1;
            at_line_start = false;
        }
        i += 1;
    }

    if has_rec {
        contig_lengths.push(pos.min(0x7fff_ffff) as u32);
        contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
        total_len += pos as u64;
    }

    finalize_sketch(
        file_path,
        first_contig_name,
        total_len,
        contig_lengths,
        K as u8,
        c,
        m,
        raw_hits,
        contig_kmer_offsets,
        contig_kmer_positions,
        markers,
        flanks,
    )
}

/// Scalar zero-copy plain-FASTA scanner supporting all `k = 11..=31`.
fn sketch_raw_fasta_buffer_scalar(file_path: String, buf: &[u8], cfg: &AniConfig) -> GenomeSketch {
    let k = cfg.k.clamp(11, 31);
    let k_usize = k as usize;
    let c = cfg.c.max(1);
    let m = cfg.m.max(c);
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k as u32 - 1);
    let (use_32, thresh, marker_thresh) = sketch_thresholds(k, c, m);
    let verify_flanks = cfg.verify_flanks;

    let n = buf.len();
    let est_hits = n / (c as usize) + 64;
    let mut first_contig_name = String::new();
    let mut contig_lengths: Vec<u32> = Vec::with_capacity(256);
    let mut contig_kmer_offsets: Vec<u32> = Vec::with_capacity(257);
    contig_kmer_offsets.push(0);
    let mut contig_kmer_positions: Vec<u32> = Vec::with_capacity(est_hits);
    let mut total_len = 0u64;
    let mut raw_hits: Vec<KmerEntry> = Vec::with_capacity(est_hits);
    let mut flanks: Vec<Flank128> = Vec::with_capacity(n / (m as usize) + 16);
    let mut markers: Vec<u64> = Vec::with_capacity(n / (m as usize) + 16);

    let mut i = 0usize;
    let mut at_line_start = true;
    let mut has_rec = false;
    let mut cid = 0u32;
    let mut contig_start_byte = 0usize;
    let mut pos = 0usize;
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut run = 0usize;

    while i < n {
        if has_rec && run >= k_usize - 1 {
            while i + 8 <= n {
                let s = &buf[i..i + 8];
                let c0 = FASTA_DNA_LUT[s[0] as usize];
                let c1 = FASTA_DNA_LUT[s[1] as usize];
                let c2 = FASTA_DNA_LUT[s[2] as usize];
                let c3 = FASTA_DNA_LUT[s[3] as usize];
                let c4 = FASTA_DNA_LUT[s[4] as usize];
                let c5 = FASTA_DNA_LUT[s[5] as usize];
                let c6 = FASTA_DNA_LUT[s[6] as usize];
                let c7 = FASTA_DNA_LUT[s[7] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) >= 4 {
                    break;
                }
                let f0 = ((fwd << 2) | (c0 as u64)) & mask;
                let r0 = (rc >> 2) | (((2 ^ c0) as u64) << rc_shift);
                let f1 = ((f0 << 2) | (c1 as u64)) & mask;
                let r1 = (r0 >> 2) | (((2 ^ c1) as u64) << rc_shift);
                let f2 = ((f1 << 2) | (c2 as u64)) & mask;
                let r2 = (r1 >> 2) | (((2 ^ c2) as u64) << rc_shift);
                let f3 = ((f2 << 2) | (c3 as u64)) & mask;
                let r3 = (r2 >> 2) | (((2 ^ c3) as u64) << rc_shift);
                let f4 = ((f3 << 2) | (c4 as u64)) & mask;
                let r4 = (r3 >> 2) | (((2 ^ c4) as u64) << rc_shift);
                let f5 = ((f4 << 2) | (c5 as u64)) & mask;
                let r5 = (r4 >> 2) | (((2 ^ c5) as u64) << rc_shift);
                let f6 = ((f5 << 2) | (c6 as u64)) & mask;
                let r6 = (r5 >> 2) | (((2 ^ c6) as u64) << rc_shift);
                let f7 = ((f6 << 2) | (c7 as u64)) & mask;
                let r7 = (r6 >> 2) | (((2 ^ c7) as u64) << rc_shift);
                fwd = f7;
                rc = r7;

                let h0 = hash_kmer(f0.min(r0), use_32);
                let h1 = hash_kmer(f1.min(r1), use_32);
                let h2 = hash_kmer(f2.min(r2), use_32);
                let h3 = hash_kmer(f3.min(r3), use_32);
                let h4 = hash_kmer(f4.min(r4), use_32);
                let h5 = hash_kmer(f5.min(r5), use_32);
                let h6 = hash_kmer(f6.min(r6), use_32);
                let h7 = hash_kmer(f7.min(r7), use_32);

                let m0 = h0.min(h1).min(h2.min(h3));
                let m1 = h4.min(h5).min(h6.min(h7));
                if m0.min(m1) <= thresh {
                    let hs = [h0, h1, h2, h3, h4, h5, h6, h7];
                    let fs = [f0, f1, f2, f3, f4, f5, f6, f7];
                    let rs = [r0, r1, r2, r3, r4, r5, r6, r7];
                    for o in 0..8 {
                        let h = hs[o];
                        if h <= thresh {
                            let start_pos = pos + o + 1 - k_usize;
                            if start_pos <= 0x7fff_ffff {
                                let is_rev = rs[o] < fs[o];
                                let mut flank_idx = u32::MAX;
                                if h <= marker_thresh {
                                    markers.push(h);
                                    if verify_flanks {
                                        if let Some(fl) = extract_canonical_flank_raw(
                                            buf,
                                            contig_start_byte,
                                            i + o,
                                            k_usize,
                                            is_rev,
                                        ) {
                                            flank_idx = flanks.len() as u32;
                                            flanks.push(fl);
                                        }
                                    }
                                }
                                let pos_u32 = start_pos as u32;
                                let pos_strand = pos_u32 | if is_rev { 0x8000_0000 } else { 0 };
                                raw_hits.push(KmerEntry {
                                    hash: h,
                                    contig_id: cid,
                                    pos_strand,
                                    flank_idx,
                                });
                                contig_kmer_positions.push(pos_u32);
                            }
                        }
                    }
                }
                pos += 8;
                run += 8;
                i += 8;
                at_line_start = false;
            }
            if i >= n {
                break;
            }
        }

        let b = buf[i];
        if at_line_start && b == b'>' {
            if has_rec {
                contig_lengths.push(pos.min(0x7fff_ffff) as u32);
                contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
                total_len += pos as u64;
            }
            let hdr_start = i + 1;
            let mut hdr_end = hdr_start;
            while hdr_end < n && buf[hdr_end] != b'\n' {
                hdr_end += 1;
            }
            let next_i = if hdr_end < n { hdr_end + 1 } else { n };
            let mut trimmed_end = hdr_end;
            while trimmed_end > hdr_start && buf[trimmed_end - 1] == b'\r' {
                trimmed_end -= 1;
            }
            if !has_rec && contig_lengths.is_empty() {
                first_contig_name = String::from_utf8_lossy(&buf[hdr_start..trimmed_end])
                    .trim()
                    .to_string();
            }
            has_rec = true;
            cid = contig_lengths.len() as u32;
            contig_start_byte = next_i;
            pos = 0;
            fwd = 0;
            rc = 0;
            run = 0;
            at_line_start = true;
            i = next_i;
            continue;
        }

        if !has_rec {
            at_line_start = b == b'\n';
            i += 1;
            continue;
        }

        let c_code = FASTA_DNA_LUT[b as usize];
        if c_code < 4 {
            let code = c_code as u64;
            fwd = ((fwd << 2) | code) & mask;
            rc = (rc >> 2) | ((2 ^ code) << rc_shift);
            run += 1;
            pos += 1;
            if run >= k_usize {
                let is_rev = rc < fwd;
                let canon = if is_rev { rc } else { fwd };
                let h = hash_kmer(canon, use_32);
                if h <= thresh {
                    let start_pos = pos - k_usize;
                    if start_pos <= 0x7fff_ffff {
                        let mut flank_idx = u32::MAX;
                        if h <= marker_thresh {
                            markers.push(h);
                            if verify_flanks {
                                if let Some(fl) = extract_canonical_flank_raw(
                                    buf,
                                    contig_start_byte,
                                    i,
                                    k_usize,
                                    is_rev,
                                ) {
                                    flank_idx = flanks.len() as u32;
                                    flanks.push(fl);
                                }
                            }
                        }
                        let pos_u32 = start_pos as u32;
                        let pos_strand = pos_u32 | if is_rev { 0x8000_0000 } else { 0 };
                        raw_hits.push(KmerEntry {
                            hash: h,
                            contig_id: cid,
                            pos_strand,
                            flank_idx,
                        });
                        contig_kmer_positions.push(pos_u32);
                    }
                }
            }
            at_line_start = false;
        } else if c_code == 4 {
            at_line_start = b == b'\n';
        } else {
            fwd = 0;
            rc = 0;
            run = 0;
            pos += 1;
            at_line_start = false;
        }
        i += 1;
    }

    if has_rec {
        contig_lengths.push(pos.min(0x7fff_ffff) as u32);
        contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
        total_len += pos as u64;
    }

    finalize_sketch(
        file_path,
        first_contig_name,
        total_len,
        contig_lengths,
        k,
        c,
        m,
        raw_hits,
        contig_kmer_offsets,
        contig_kmer_positions,
        markers,
        flanks,
    )
}

/// Sketches an uncompressed FASTA byte buffer, dispatching to AVX2+BMI2 when available for `k = 15`.
fn sketch_raw_fasta_buffer(file_path: String, buf: &[u8], cfg: &AniConfig) -> GenomeSketch {
    #[cfg(target_arch = "x86_64")]
    {
        if cfg.k.clamp(11, 31) == 15
            && std::is_x86_feature_detected!("avx2")
            && std::is_x86_feature_detected!("bmi2")
        {
            // SAFETY: Runtime CPU feature detection confirmed AVX2 and BMI2 support.
            return unsafe { sketch_raw_fasta_buffer_avx2_k15(file_path, buf, cfg) };
        }
    }
    sketch_raw_fasta_buffer_scalar(file_path, buf, cfg)
}

/// Builds a `GenomeSketch` directly from in-memory contigs `(name, seq)`.
pub fn sketch_contigs(
    file_path: String,
    contigs: &[(&str, &[u8])],
    cfg: &AniConfig,
) -> GenomeSketch {
    let k = cfg.k.clamp(11, 31);
    let k_usize = k as usize;
    let c = cfg.c.max(1);
    let m = cfg.m.max(c);
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k as u32 - 1);
    let (use_32, thresh, marker_thresh) = sketch_thresholds(k, c, m);

    let mut first_contig_name = String::new();
    let mut contig_lengths: Vec<u32> = Vec::with_capacity(contigs.len());
    let mut contig_kmer_offsets: Vec<u32> = Vec::with_capacity(contigs.len() + 1);
    contig_kmer_offsets.push(0);
    let mut total_len = 0u64;

    let est_kmers = contigs.iter().map(|(_, s)| s.len()).sum::<usize>() / (c as usize) + 64;
    let mut raw_hits: Vec<KmerEntry> = Vec::with_capacity(est_kmers);
    let mut contig_kmer_positions: Vec<u32> = Vec::with_capacity(est_kmers);
    let mut flanks: Vec<Flank128> = Vec::new();
    let mut markers: Vec<u64> = Vec::new();

    for (cid_usize, &(name, seq)) in contigs.iter().enumerate() {
        if cid_usize == 0 {
            first_contig_name = name.to_string();
        }
        let cid = cid_usize as u32;
        contig_lengths.push(seq.len().min(0x7fff_ffff) as u32);
        total_len += seq.len() as u64;
        sketch_contig_slice(
            seq,
            cid,
            k_usize,
            use_32,
            mask,
            rc_shift,
            thresh,
            marker_thresh,
            cfg.verify_flanks,
            &mut raw_hits,
            &mut contig_kmer_positions,
            &mut markers,
            &mut flanks,
        );
        contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
    }

    finalize_sketch(
        file_path,
        first_contig_name,
        total_len,
        contig_lengths,
        k,
        c,
        m,
        raw_hits,
        contig_kmer_offsets,
        contig_kmer_positions,
        markers,
        flanks,
    )
}

fn sketch_fasta_file_with_buf(
    path: &Path,
    cfg: &AniConfig,
    read_buf: &mut Vec<u8>,
) -> io::Result<GenomeSketch> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n_magic = file.read(&mut magic)?;
    let is_gz = n_magic == 2 && magic == [0x1f, 0x8b];

    if !is_gz {
        if let Ok(meta) = file.metadata() {
            let file_len = meta.len() as usize;
            if file_len <= MAX_DIRECT_FASTA_BYTES {
                read_buf.clear();
                read_buf.reserve(file_len + 1);
                read_buf.extend_from_slice(&magic[..n_magic]);
                file.read_to_end(read_buf)?;
                return Ok(sketch_raw_fasta_buffer(
                    path.to_string_lossy().into_owned(),
                    read_buf,
                    cfg,
                ));
            }
        }
    }
    drop(file);

    let k = cfg.k.clamp(11, 31);
    let k_usize = k as usize;
    let c = cfg.c.max(1);
    let m = cfg.m.max(c);
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k as u32 - 1);
    let (use_32, thresh, marker_thresh) = sketch_thresholds(k, c, m);

    let mut first_contig_name = String::new();
    let mut contig_lengths: Vec<u32> = Vec::new();
    let mut contig_kmer_offsets: Vec<u32> = vec![0];
    let mut contig_kmer_positions: Vec<u32> = Vec::with_capacity(32768);
    let mut total_len = 0u64;
    let mut raw_hits: Vec<KmerEntry> = Vec::with_capacity(32768);
    let mut flanks: Vec<Flank128> = Vec::new();
    let mut markers: Vec<u64> = Vec::new();

    for_each_fasta_record(path, |_short, full, seq| {
        let cid = contig_lengths.len() as u32;
        if cid == 0 {
            first_contig_name = full.to_string();
        }
        contig_lengths.push(seq.len().min(0x7fff_ffff) as u32);
        total_len += seq.len() as u64;
        sketch_contig_slice(
            seq,
            cid,
            k_usize,
            use_32,
            mask,
            rc_shift,
            thresh,
            marker_thresh,
            cfg.verify_flanks,
            &mut raw_hits,
            &mut contig_kmer_positions,
            &mut markers,
            &mut flanks,
        );
        contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
    })?;

    Ok(finalize_sketch(
        path.to_string_lossy().into_owned(),
        first_contig_name,
        total_len,
        contig_lengths,
        k,
        c,
        m,
        raw_hits,
        contig_kmer_offsets,
        contig_kmer_positions,
        markers,
        flanks,
    ))
}

/// Streams a FASTA (or `.gz`) genome file directly into a `GenomeSketch`.
pub fn sketch_fasta_file(path: &Path, cfg: &AniConfig) -> io::Result<GenomeSketch> {
    let mut read_buf = Vec::new();
    sketch_fasta_file_with_buf(path, cfg, &mut read_buf)
}

/// Counts shared unique markers between two sorted marker slices via branchless two-pointer merge.
#[inline]
fn count_shared_markers(a: &[u64], b: &[u64]) -> usize {
    let (mut i, mut j, mut shared) = (0usize, 0usize, 0usize);
    let na = a.len();
    let nb = b.len();
    while i < na && j < nb {
        let ai = a[i];
        let bj = b[j];
        shared += usize::from(ai == bj);
        i += usize::from(ai <= bj);
        j += usize::from(ai >= bj);
    }
    shared
}

/// Counts retained sketch k-mers in `[lo, hi]` on `contig_id` via binary search.
#[inline]
fn count_kmers_in_range(sketch: &GenomeSketch, contig_id: u32, lo: u32, hi: u32) -> usize {
    let cid = contig_id as usize;
    let start = sketch.contig_kmer_offsets[cid] as usize;
    let end = sketch.contig_kmer_offsets[cid + 1] as usize;
    let slice = &sketch.contig_kmer_positions[start..end];
    let left = slice.partition_point(|&p| p < lo);
    let right = slice.partition_point(|&p| p <= hi);
    right.saturating_sub(left)
}

#[derive(Clone, Copy)]
struct AnchorHit {
    r_pos: u32,
    q_pos: u32,
    r_flank: u32,
    q_flank: u32,
}

struct Chain {
    r_contig: u32,
    q_contig: u32,
    rel_rev: bool,
    r_start: u32,
    r_end: u32,
    q_start: u32,
    q_end: u32,
    score: f64,
    anchors: Vec<AnchorHit>,
}

/// Banded semi-global edit distance for two 128-bp flanks anchored at position 0 (allowing <= `band` free end-gap).
fn banded_flank_identity(a: &Flank128, b: &Flank128) -> Option<(u32, u32)> {
    let hdist = a.hamming(b);
    if hdist <= 22 {
        return Some((FLANK_LEN as u32 - hdist, FLANK_LEN as u32));
    }
    let sa = a.unpack();
    let sb = b.unpack();
    const BAND: usize = 8;
    const INF: u16 = 1000;
    let mut prev = [INF; FLANK_LEN + 1];
    let mut curr = [INF; FLANK_LEN + 1];

    for j in 0..=BAND {
        prev[j] = j as u16;
    }

    let mut best_ed = INF;
    let mut best_len = FLANK_LEN as u32;

    for i in 1..=FLANK_LEN {
        let j_lo = i.saturating_sub(BAND);
        let j_hi = (i + BAND).min(FLANK_LEN);
        if j_lo > 0 {
            curr[j_lo - 1] = INF;
        }
        if j_hi < FLANK_LEN {
            curr[j_hi + 1] = INF;
        }
        if j_lo == 0 {
            curr[0] = i as u16;
        }
        let j_start = j_lo.max(1);
        let base_a = sa[i - 1];
        for j in j_start..=j_hi {
            let sub = prev[j - 1] + u16::from(base_a != sb[j - 1]);
            let del = prev[j] + 1;
            let ins = curr[j - 1] + 1;
            curr[j] = sub.min(del).min(ins);
        }
        if i >= FLANK_LEN - BAND && curr[FLANK_LEN] < best_ed {
            best_ed = curr[FLANK_LEN];
            best_len = FLANK_LEN as u32;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    for j in (FLANK_LEN - BAND)..=FLANK_LEN {
        if prev[j] < best_ed {
            best_ed = prev[j];
            best_len = FLANK_LEN as u32;
        }
    }

    if best_ed <= 32 {
        Some((best_len.saturating_sub(best_ed as u32), best_len))
    } else {
        None
    }
}

/// Computes newly uncovered length of `[start, end]` against existing sorted merged intervals.
fn uncovered_length(intervals: &[(u32, u32)], start: u32, end: u32) -> u32 {
    if end <= start {
        return 0;
    }
    let mut cur = start;
    let mut uncov = 0u32;
    for &(s, e) in intervals {
        if e <= cur {
            continue;
        }
        if s >= end {
            break;
        }
        if s > cur {
            uncov += s - cur;
        }
        cur = cur.max(e);
        if cur >= end {
            break;
        }
    }
    if cur < end {
        uncov += end - cur;
    }
    uncov
}

/// Inserts `[start, end]` into a sorted, disjoint interval vector, coalescing overlaps.
fn insert_merged_interval(intervals: &mut Vec<(u32, u32)>, start: u32, end: u32) {
    if end <= start {
        return;
    }
    intervals.push((start, end));
    intervals.sort_unstable_by_key(|&(s, _)| s);
    let mut write = 0usize;
    for read in 1..intervals.len() {
        if intervals[read].0 <= intervals[write].1 {
            intervals[write].1 = intervals[write].1.max(intervals[read].1);
        } else {
            write += 1;
            intervals[write] = intervals[read];
        }
    }
    intervals.truncate(write + 1);
}

/// Computes weighted trimmed mean (dropping bottom and top `trim_frac` weight fractions when `n >= 10`).
fn weighted_trimmed_mean(mut samples: Vec<(f64, f64)>, trim_frac: f64) -> Option<f64> {
    if samples.is_empty() {
        return None;
    }
    samples.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let total_w: f64 = samples.iter().map(|&(_, w)| w).sum();
    if total_w <= 0.0 {
        return None;
    }
    if samples.len() < 10 || trim_frac <= 0.0 {
        let num: f64 = samples.iter().map(|&(v, w)| v * w).sum();
        return Some(num / total_w);
    }

    let lo_cut = total_w * trim_frac;
    let hi_cut = total_w * (1.0 - trim_frac);
    let mut acc = 0.0f64;
    let mut sum_vw = 0.0f64;
    let mut sum_w = 0.0f64;

    for (v, w) in samples {
        let next = acc + w;
        let overlap_lo = acc.max(lo_cut);
        let overlap_hi = next.min(hi_cut);
        if overlap_hi > overlap_lo {
            let eff_w = overlap_hi - overlap_lo;
            sum_vw += v * eff_w;
            sum_w += eff_w;
        }
        acc = next;
    }

    if sum_w > 0.0 {
        Some(sum_vw / sum_w)
    } else {
        None
    }
}

#[derive(Clone, Copy)]
struct RawAnchor {
    /// Packs `(r_contig << 33) | (q_contig << 1) | (rel_rev as u64)` for single-pass grouping.
    group_key: u64,
    r_pos: u32,
    q_pos: u32,
    r_flank: u32,
    q_flank: u32,
}

#[inline(always)]
fn pack_group_key(r_contig: u32, q_contig: u32, rel_rev: bool) -> u64 {
    ((r_contig as u64) << 33) | ((q_contig as u64) << 1) | (rel_rev as u64)
}

#[derive(Default)]
struct ChainScratch {
    hits: Vec<AnchorHit>,
    dp: Vec<f64>,
    prev: Vec<u32>,
    order: Vec<usize>,
    used: Vec<bool>,
}

/// Runs collinear anchor chaining on a pre-sorted `(r_contig, q_contig, rel_rev)` hit slice.
fn chain_group_sorted(
    r_contig: u32,
    q_contig: u32,
    rel_rev: bool,
    raw: &[RawAnchor],
    cfg: &AniConfig,
    scratch: &mut ChainScratch,
    out_chains: &mut Vec<Chain>,
) {
    scratch.hits.clear();
    let mut prev_r = u32::MAX;
    let mut prev_q = u32::MAX;
    for a in raw {
        if a.r_pos == prev_r && a.q_pos == prev_q {
            continue;
        }
        prev_r = a.r_pos;
        prev_q = a.q_pos;
        scratch.hits.push(AnchorHit {
            r_pos: a.r_pos,
            q_pos: a.q_pos,
            r_flank: a.r_flank,
            q_flank: a.q_flank,
        });
    }

    let n = scratch.hits.len();
    if n < 3 {
        return;
    }

    let max_gap = cfg.max_gap as i64;
    let max_indel = cfg.max_indel as i64;
    const LOOKBACK: usize = 64;

    scratch.dp.clear();
    scratch.dp.resize(n, 100.0f64);
    scratch.prev.clear();
    scratch.prev.resize(n, u32::MAX);

    let hits = &scratch.hits;
    let dp = &mut scratch.dp;
    let prev = &mut scratch.prev;

    for i in 1..n {
        let ri = hits[i].r_pos as i64;
        let qi = hits[i].q_pos as i64;
        let mut best_score = 100.0f64;
        let mut best_prev = u32::MAX;
        let j_min = i.saturating_sub(LOOKBACK);

        for j in (j_min..i).rev() {
            let dr = ri - hits[j].r_pos as i64;
            if dr <= 0 {
                continue;
            }
            if dr > max_gap {
                break;
            }
            if dp[j] + 100.0 <= best_score {
                continue;
            }
            let dq = if !rel_rev {
                qi - hits[j].q_pos as i64
            } else {
                hits[j].q_pos as i64 - qi
            };
            if dq <= 0 || dq > max_gap {
                continue;
            }
            let diag_diff = (dr - dq).abs();
            if diag_diff > max_indel {
                continue;
            }
            let dyn_limit = ((dr.min(dq) * 2) / 5) + 250;
            if diag_diff > dyn_limit {
                continue;
            }
            let cand = dp[j] + 100.0 - 0.02 * (diag_diff as f64) - 0.0005 * (dr as f64);
            if cand > best_score {
                best_score = cand;
                best_prev = j as u32;
            }
        }
        dp[i] = best_score;
        prev[i] = best_prev;
    }

    // Greedily extract disjoint chains in descending DP score order.
    scratch.order.clear();
    scratch.order.extend(0..n);
    scratch.order.sort_unstable_by(|&a, &b| dp[b].total_cmp(&dp[a]));
    scratch.used.clear();
    scratch.used.resize(n, false);

    let used = &mut scratch.used;
    let mut path = Vec::new();
    for &end_idx in &scratch.order {
        if used[end_idx] {
            continue;
        }
        path.clear();
        let mut cur = end_idx;
        while !used[cur] {
            path.push(cur);
            if prev[cur] == u32::MAX {
                break;
            }
            cur = prev[cur] as usize;
        }
        if path.len() < 3 {
            continue;
        }
        for &idx in &path {
            used[idx] = true;
        }
        path.reverse();
        let anchors: Vec<AnchorHit> = path.iter().map(|&idx| hits[idx]).collect();
        let r_start = anchors[0].r_pos;
        let r_end = anchors[anchors.len() - 1].r_pos;
        let (q_start, q_end) = if !rel_rev {
            (anchors[0].q_pos, anchors[anchors.len() - 1].q_pos)
        } else {
            (anchors[anchors.len() - 1].q_pos, anchors[0].q_pos)
        };
        let span = (r_end - r_start).min(q_end - q_start);
        if anchors.len() < 3 && span < 500 {
            continue;
        }
        let score = (anchors.len() as f64) * 100.0 + (span as f64) * 0.05;
        out_chains.push(Chain {
            r_contig,
            q_contig,
            rel_rev,
            r_start,
            r_end,
            q_start,
            q_end,
            score,
            anchors,
        });
    }
}

/// Checks whether a genome pair passes the marker containment-ANI prefilter given `shared_m`.
#[inline]
fn passes_marker_screen(
    ref_sk: &GenomeSketch,
    qry_sk: &GenomeSketch,
    shared_m: usize,
    cfg: &AniConfig,
) -> bool {
    if ref_sk.total_len == 0 || qry_sk.total_len == 0 {
        return false;
    }
    let min_len = ref_sk.total_len.min(qry_sk.total_len);
    let min_markers = ref_sk.markers.len().min(qry_sk.markers.len());
    if cfg.screen_s > 0.0 && min_markers >= 3 {
        if min_len >= 100_000 && shared_m < 3 {
            return false;
        }
        if shared_m == 0 {
            return false;
        }
        let containment = (shared_m as f64) / (min_markers as f64);
        let screen_ani = 100.0 * containment.powf(1.0 / (ref_sk.k as f64));
        screen_ani >= cfg.screen_s
    } else if min_len >= 100_000 {
        shared_m >= 3
    } else {
        true
    }
}

/// Compares two `GenomeSketch` instances, returning `None` if screened out or unaligned.
pub fn compare_sketches(
    ref_sk: &GenomeSketch,
    qry_sk: &GenomeSketch,
    ref_idx: usize,
    query_idx: usize,
    cfg: &AniConfig,
) -> Option<AniPairResult> {
    if ref_sk.total_len == 0 || qry_sk.total_len == 0 {
        return None;
    }

    let min_len = ref_sk.total_len.min(qry_sk.total_len);
    let min_markers = ref_sk.markers.len().min(qry_sk.markers.len());
    if (cfg.screen_s > 0.0 && min_markers >= 3) || min_len >= 100_000 {
        let shared_m = count_shared_markers(&ref_sk.markers, &qry_sk.markers);
        if !passes_marker_screen(ref_sk, qry_sk, shared_m, cfg) {
            return None;
        }
    }

    compare_sketches_prescreened(ref_sk, qry_sk, ref_idx, query_idx, cfg)
}

/// Core k-mer merge, chaining, and ANI/AF estimation for a pair that passed marker screening.
fn compare_sketches_prescreened(
    ref_sk: &GenomeSketch,
    qry_sk: &GenomeSketch,
    ref_idx: usize,
    query_idx: usize,
    cfg: &AniConfig,
) -> Option<AniPairResult> {
    let min_markers = ref_sk.markers.len().min(qry_sk.markers.len());
    let k_f64 = ref_sk.k as f64;

    // Branchless linear two-pointer merge over hash-sorted sketch tables into a single flat anchor buffer.
    let r_tab = &ref_sk.kmer_table;
    let q_tab = &qry_sk.kmer_table;
    let r_len = r_tab.len();
    let q_len = q_tab.len();
    let mut raw_anchors: Vec<RawAnchor> = Vec::new();

    let (mut ri, mut qi) = (0usize, 0usize);
    while ri < r_len && qi < q_len {
        let rh = r_tab[ri].hash;
        let qh = q_tab[qi].hash;
        if rh == qh {
            let mut rj = ri + 1;
            while rj < r_len && r_tab[rj].hash == rh {
                rj += 1;
            }
            let mut qj = qi + 1;
            while qj < q_len && q_tab[qj].hash == qh {
                qj += 1;
            }
            for re in &r_tab[ri..rj] {
                let rc = re.contig_id;
                let rp = re.pos();
                let r_rev = re.is_rev();
                let rf = re.flank_idx;
                for qe in &q_tab[qi..qj] {
                    let rel_rev = r_rev != qe.is_rev();
                    raw_anchors.push(RawAnchor {
                        group_key: pack_group_key(rc, qe.contig_id, rel_rev),
                        r_pos: rp,
                        q_pos: qe.pos(),
                        r_flank: rf,
                        q_flank: qe.flank_idx,
                    });
                }
            }
            ri = rj;
            qi = qj;
        } else {
            ri += usize::from(rh < qh);
            qi += usize::from(rh > qh);
        }
    }

    if raw_anchors.len() < 3 {
        return None;
    }

    raw_anchors.sort_unstable_by(|a, b| {
        a.group_key
            .cmp(&b.group_key)
            .then_with(|| a.r_pos.cmp(&b.r_pos))
            .then_with(|| {
                if (a.group_key & 1) == 0 {
                    a.q_pos.cmp(&b.q_pos)
                } else {
                    b.q_pos.cmp(&a.q_pos)
                }
            })
    });

    let mut all_chains: Vec<Chain> = Vec::new();
    let mut scratch = ChainScratch::default();
    let mut g_start = 0usize;
    let total_anchors = raw_anchors.len();
    while g_start < total_anchors {
        let gk = raw_anchors[g_start].group_key;
        let mut g_end = g_start + 1;
        while g_end < total_anchors && raw_anchors[g_end].group_key == gk {
            g_end += 1;
        }
        if g_end - g_start >= 3 {
            let rc = (gk >> 33) as u32;
            let qc = ((gk >> 1) & 0xffff_ffff) as u32;
            let rel_rev = (gk & 1) != 0;
            chain_group_sorted(
                rc,
                qc,
                rel_rev,
                &raw_anchors[g_start..g_end],
                cfg,
                &mut scratch,
                &mut all_chains,
            );
        }
        g_start = g_end;
    }

    if all_chains.is_empty() {
        return None;
    }

    // Select reciprocal primary orthologous chains in descending score order.
    all_chains.sort_unstable_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| a.r_contig.cmp(&b.r_contig))
            .then_with(|| a.q_contig.cmp(&b.q_contig))
            .then_with(|| a.r_start.cmp(&b.r_start))
    });

    let k_u32 = ref_sk.k as u32;
    let mut ref_cov: Vec<Vec<(u32, u32)>> = vec![Vec::new(); ref_sk.contig_lengths.len()];
    let mut qry_cov: Vec<Vec<(u32, u32)>> = vec![Vec::new(); qry_sk.contig_lengths.len()];
    let mut primary_chains: Vec<Chain> = Vec::new();

    for ch in all_chains {
        let rc_len = ref_sk.contig_lengths[ch.r_contig as usize];
        let qc_len = qry_sk.contig_lengths[ch.q_contig as usize];
        let r_lo = ch.r_start;
        let r_hi = (ch.r_end + k_u32).min(rc_len);
        let q_lo = ch.q_start;
        let q_hi = (ch.q_end + k_u32).min(qc_len);

        let r_span = r_hi.saturating_sub(r_lo);
        let q_span = q_hi.saturating_sub(q_lo);
        if r_span == 0 || q_span == 0 {
            continue;
        }

        let r_uncov = uncovered_length(&ref_cov[ch.r_contig as usize], r_lo, r_hi);
        let q_uncov = uncovered_length(&qry_cov[ch.q_contig as usize], q_lo, q_hi);
        if (r_uncov as f64) < 0.50 * (r_span as f64) || (q_uncov as f64) < 0.50 * (q_span as f64) {
            continue;
        }

        // Extend chain tips slightly toward contig ends to compensate for expected edge sketch spacing.
        let avg_step = ((r_span as f64) / (ch.anchors.len().saturating_sub(1).max(1) as f64))
            .clamp(ref_sk.c as f64, 1500.0);
        let slack = (avg_step * 0.5).round() as u32;
        let r_ext_lo = r_lo.saturating_sub(slack.min(q_lo));
        let r_ext_hi = (r_hi + slack.min(qc_len.saturating_sub(q_hi))).min(rc_len);
        let q_ext_lo = q_lo.saturating_sub(slack.min(r_lo));
        let q_ext_hi = (q_hi + slack.min(rc_len.saturating_sub(r_hi))).min(qc_len);

        insert_merged_interval(&mut ref_cov[ch.r_contig as usize], r_ext_lo, r_ext_hi);
        insert_merged_interval(&mut qry_cov[ch.q_contig as usize], q_ext_lo, q_ext_hi);
        primary_chains.push(ch);
    }

    if primary_chains.is_empty() {
        return None;
    }

    let aligned_ref_bases: u64 = ref_cov
        .iter()
        .flat_map(|v| v.iter())
        .map(|&(s, e)| (e - s) as u64)
        .sum();
    let aligned_qry_bases: u64 = qry_cov
        .iter()
        .flat_map(|v| v.iter())
        .map(|&(s, e)| (e - s) as u64)
        .sum();

    let af_ref = (100.0 * (aligned_ref_bases as f64) / (ref_sk.total_len as f64)).clamp(0.0, 100.0);
    let af_query =
        (100.0 * (aligned_qry_bases as f64) / (qry_sk.total_len as f64)).clamp(0.0, 100.0);

    // Step A & B: Untrimmed length-weighted 20 kb chunked containment ANI + chunk-stratified base verification.
    // Chains already enforce collinearity (`max_indel`), so every interval inside a primary chain stays in the denominator.
    const CHUNK_SPAN: u32 = 20_000;
    let mut chunk_kmer_estimates: Vec<(f64, f64)> = Vec::new();
    let mut chunk_fused_estimates: Vec<(f64, f64)> = Vec::new();
    let mut total_m_minus_1 = 0u64;
    let mut total_denom_sum = 0u64;
    let mut verified_flanks = 0usize;
    let mut total_flank_matches = 0u64;
    let mut total_flank_bases = 0u64;

    let total_cand_flanks: usize = if cfg.verify_flanks
        && !ref_sk.flanks.is_empty()
        && !qry_sk.flanks.is_empty()
    {
        primary_chains
            .iter()
            .flat_map(|ch| ch.anchors.iter())
            .filter(|a| a.r_flank != u32::MAX && a.q_flank != u32::MAX)
            .count()
    } else {
        0
    };
    let flank_stride = (total_cand_flanks / 300).max(1);
    let mut flank_seen = 0usize;

    for ch in &primary_chains {
        let anchors = &ch.anchors;
        let mut seg_start = 0usize;
        while seg_start + 1 < anchors.len() {
            let mut seg_end = seg_start + 1;
            while seg_end < anchors.len() {
                let span_so_far = anchors[seg_end].r_pos.saturating_sub(anchors[seg_start].r_pos);
                seg_end += 1;
                if span_so_far >= CHUNK_SPAN {
                    break;
                }
            }

            let m_cnt = seg_end - seg_start;
            if m_cnt >= 2 {
                let first = anchors[seg_start];
                let last = anchors[seg_end - 1];
                let r_lo = first.r_pos;
                let r_hi = last.r_pos;
                let (q_lo, q_hi) = if !ch.rel_rev {
                    (first.q_pos, last.q_pos)
                } else {
                    (last.q_pos, first.q_pos)
                };

                let n_r = count_kmers_in_range(ref_sk, ch.r_contig, r_lo, r_hi);
                let n_q = count_kmers_in_range(qry_sk, ch.q_contig, q_lo, q_hi);
                let m_gaps = (m_cnt - 1) as u64;
                let denom_r = n_r.saturating_sub(1).max(m_cnt - 1) as u64;
                let denom_q = n_q.saturating_sub(1).max(m_cnt - 1) as u64;
                let avg_denom = 0.5 * ((denom_r + denom_q) as f64);
                let theta = ((m_gaps as f64) / avg_denom).clamp(1e-9, 1.0);
                let ani_chunk = 100.0 * theta.powf(1.0 / k_f64);

                chunk_kmer_estimates.push((ani_chunk, avg_denom));
                total_m_minus_1 += m_gaps;
                total_denom_sum += denom_r + denom_q;

                let mut c_flank_matches = 0u64;
                let mut c_flank_bases = 0u64;
                if total_cand_flanks > 0 {
                    for a in &anchors[seg_start..seg_end] {
                        if a.r_flank != u32::MAX && a.q_flank != u32::MAX {
                            if flank_seen % flank_stride == 0 {
                                let fl_r = &ref_sk.flanks[a.r_flank as usize];
                                let fl_q = &qry_sk.flanks[a.q_flank as usize];
                                if let Some((matches, len)) = banded_flank_identity(fl_r, fl_q) {
                                    c_flank_matches += matches as u64;
                                    c_flank_bases += len as u64;
                                    total_flank_matches += matches as u64;
                                    total_flank_bases += len as u64;
                                    verified_flanks += 1;
                                }
                            }
                            flank_seen += 1;
                        }
                    }
                }

                let chunk_val = if c_flank_bases > 0 && ani_chunk >= 90.0 {
                    let base_c = 100.0 * (c_flank_matches as f64) / (c_flank_bases as f64);
                    // Blend base-level verification gently without overriding local indel/recombination signal.
                    if (base_c - ani_chunk).abs() <= 2.0 {
                        0.25 * base_c + 0.75 * ani_chunk
                    } else {
                        ani_chunk
                    }
                } else {
                    ani_chunk
                };
                chunk_fused_estimates.push((chunk_val, avg_denom));
            }

            seg_start = seg_end - 1;
        }
    }

    let ani_kmer = if let Some(avg) = weighted_trimmed_mean(chunk_kmer_estimates, 0.0) {
        avg
    } else if total_denom_sum > 0 {
        let theta = ((2.0 * (total_m_minus_1 as f64)) / (total_denom_sum as f64)).clamp(1e-9, 1.0);
        100.0 * theta.powf(1.0 / k_f64)
    } else {
        return None;
    };

    let ani_base = if verified_flanks >= 15 && total_flank_bases > 0 {
        Some(100.0 * (total_flank_matches as f64) / (total_flank_bases as f64))
    } else {
        None
    };

    let ani = if ani_kmer >= 90.0 && verified_flanks >= 15 {
        weighted_trimmed_mean(chunk_fused_estimates, 0.0)
            .unwrap_or(ani_kmer)
            .clamp(0.0, 100.0)
    } else {
        ani_kmer.clamp(0.0, 100.0)
    };

    if cfg.screen_s > 0.0 && min_markers < 3 && ani < cfg.screen_s {
        return None;
    }

    Some(AniPairResult {
        ref_idx,
        query_idx,
        ani,
        af_ref,
        af_query,
        ani_kmer,
        ani_base,
        num_chains: primary_chains.len(),
        verified_flanks,
    })
}

/// Filters a pairwise comparison against `min_af` and optional `both_min_af`.
#[inline]
pub fn passes_af_filter(res: &AniPairResult, cfg: &AniConfig) -> bool {
    if let Some(both) = cfg.both_min_af {
        res.af_ref >= both && res.af_query >= both
    } else {
        res.af_ref.max(res.af_query) >= cfg.min_af
    }
}

/// Sketches a slice of genome FASTA files in parallel, preserving exact input order.
pub fn sketch_files_parallel(paths: &[String], cfg: &AniConfig) -> io::Result<Vec<GenomeSketch>> {
    let n = paths.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let threads = cfg.threads.max(1).min(n);
    if threads == 1 {
        let mut out = Vec::with_capacity(n);
        let mut read_buf = Vec::new();
        for p in paths {
            out.push(sketch_fasta_file_with_buf(Path::new(p), cfg, &mut read_buf)?);
        }
        return Ok(out);
    }

    // Dispatch largest files first (LPT) to minimize tail load imbalance across worker threads.
    let mut order: Vec<(usize, u64)> = paths
        .iter()
        .enumerate()
        .map(|(i, p)| (i, fs::metadata(p).map(|m| m.len()).unwrap_or(0)))
        .collect();
    order.sort_unstable_by(|a, b| b.1.cmp(&a.1));
    let dispatch: Vec<usize> = order.into_iter().map(|(i, _)| i).collect();

    let paths_arc = Arc::new(paths.to_vec());
    let dispatch_arc = Arc::new(dispatch);
    let cfg_arc = Arc::new(cfg.clone());
    let next_idx = Arc::new(AtomicUsize::new(0));
    let mut handles = Vec::with_capacity(threads);

    for _ in 0..threads {
        let p_arc = Arc::clone(&paths_arc);
        let d_arc = Arc::clone(&dispatch_arc);
        let c_arc = Arc::clone(&cfg_arc);
        let idx_arc = Arc::clone(&next_idx);
        handles.push(thread::spawn(move || -> io::Result<Vec<(usize, GenomeSketch)>> {
            let mut local = Vec::new();
            let mut read_buf = Vec::with_capacity(4 * 1024 * 1024);
            loop {
                let k = idx_arc.fetch_add(1, Ordering::Relaxed);
                if k >= d_arc.len() {
                    break;
                }
                let i = d_arc[k];
                let sk = sketch_fasta_file_with_buf(Path::new(&p_arc[i]), &c_arc, &mut read_buf)?;
                local.push((i, sk));
            }
            Ok(local)
        }));
    }

    let mut slots: Vec<Option<GenomeSketch>> = (0..n).map(|_| None).collect();
    for h in handles {
        let chunk = h
            .join()
            .map_err(|_| io::Error::new(io::ErrorKind::Other, "sketch worker thread panicked"))??;
        for (i, sk) in chunk {
            slots[i] = Some(sk);
        }
    }
    Ok(slots.into_iter().map(|s| s.unwrap()).collect())
}

/// Computes exact shared marker counts for all `i < j` genome pairs via a radix-partitioned inverted marker index.
fn triangle_marker_screen(sketches: &[GenomeSketch], cfg: &AniConfig) -> Vec<(usize, usize, u32)> {
    const BUCKETS: usize = 256;
    let n = sketches.len();
    let total_markers: usize = sketches.iter().map(|s| s.markers.len()).sum();

    let mut counts = [0usize; BUCKETS];
    for sk in sketches {
        for &h in &sk.markers {
            let b = (h.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 56) as usize;
            counts[b] += 1;
        }
    }

    let mut offsets = [0usize; BUCKETS + 1];
    for b in 0..BUCKETS {
        offsets[b + 1] = offsets[b] + counts[b];
    }

    let mut cursors = [0usize; BUCKETS];
    cursors.copy_from_slice(&offsets[..BUCKETS]);
    let mut entries: Vec<(u64, u16)> = vec![(0, 0); total_markers];
    for (gid, sk) in sketches.iter().enumerate() {
        let g = gid as u16;
        for &h in &sk.markers {
            let b = (h.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 56) as usize;
            let dst = cursors[b];
            entries[dst] = (h, g);
            cursors[b] = dst + 1;
        }
    }

    let mut shared = vec![0u32; n * n];
    for b in 0..BUCKETS {
        let s = offsets[b];
        let e = offsets[b + 1];
        if e - s < 2 {
            continue;
        }
        let slice = &mut entries[s..e];
        slice.sort_unstable_by_key(|&(h, _)| h);
        let mut i = 0usize;
        let slen = slice.len();
        while i < slen {
            let h = slice[i].0;
            let mut j = i + 1;
            while j < slen && slice[j].0 == h {
                j += 1;
            }
            if j - i >= 2 {
                for a in i..j {
                    let ga = slice[a].1 as usize;
                    for c in (a + 1)..j {
                        let gb = slice[c].1 as usize;
                        let (lo, hi) = if ga < gb { (ga, gb) } else { (gb, ga) };
                        shared[lo * n + hi] += 1;
                    }
                }
            }
            i = j;
        }
    }

    let mut candidates = Vec::new();
    for g1 in 0..n {
        let row = g1 * n;
        for g2 in (g1 + 1)..n {
            let sm = shared[row + g2];
            if passes_marker_screen(&sketches[g1], &sketches[g2], sm as usize, cfg) {
                candidates.push((g1, g2, sm));
            }
        }
    }
    // Schedule highest-shared-marker pairs first so heavy comparisons run in parallel.
    candidates.sort_unstable_by(|a, b| b.2.cmp(&a.2));
    candidates
}

#[inline]
fn diagonal_result(sk: &GenomeSketch, idx: usize) -> AniPairResult {
    AniPairResult {
        ref_idx: idx,
        query_idx: idx,
        ani: 100.0,
        af_ref: 100.0,
        af_query: 100.0,
        ani_kmer: 100.0,
        ani_base: Some(100.0),
        num_chains: sk.contig_lengths.len(),
        verified_flanks: sk.flanks.len().min(250),
    }
}

/// Computes all-vs-all pairwise comparisons (`i < j`, plus optional diagonal) in parallel, sorted deterministically.
pub fn compute_triangle_parallel(
    sketches: &[GenomeSketch],
    cfg: &AniConfig,
    include_diagonal: bool,
) -> Vec<AniPairResult> {
    let n = sketches.len();
    if n == 0 {
        return Vec::new();
    }

    let mut out = Vec::new();
    if include_diagonal {
        out.reserve(n);
        for (i, sk) in sketches.iter().enumerate() {
            out.push(diagonal_result(sk, i));
        }
    }

    if n < 2 {
        return out;
    }

    // Use inverted marker pre-screening when `n` fits comfortably in a dense count table.
    let use_inverted_screen = (8..=2048).contains(&n);
    let pairs: Vec<(usize, usize)> = if use_inverted_screen {
        triangle_marker_screen(sketches, cfg)
            .into_iter()
            .map(|(i, j, _)| (i, j))
            .collect()
    } else {
        let mut p = Vec::with_capacity(n * (n - 1) / 2);
        for i in 0..n {
            for j in (i + 1)..n {
                p.push((i, j));
            }
        }
        p
    };

    if pairs.is_empty() {
        out.sort_unstable_by_key(|r| (r.ref_idx, r.query_idx));
        return out;
    }

    let threads = cfg.threads.max(1).min(pairs.len());
    if threads == 1 {
        for (i, j) in pairs {
            let res = if use_inverted_screen {
                compare_sketches_prescreened(&sketches[i], &sketches[j], i, j, cfg)
            } else {
                compare_sketches(&sketches[i], &sketches[j], i, j, cfg)
            };
            if let Some(r) = res {
                if passes_af_filter(&r, cfg) {
                    out.push(r);
                }
            }
        }
        out.sort_unstable_by_key(|r| (r.ref_idx, r.query_idx));
        return out;
    }

    let pairs_arc = Arc::new(pairs);
    let next_idx = Arc::new(AtomicUsize::new(0));
    let merged = thread::scope(|s| {
        let mut handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let p_arc = Arc::clone(&pairs_arc);
            let idx_arc = Arc::clone(&next_idx);
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let k = idx_arc.fetch_add(1, Ordering::Relaxed);
                    if k >= p_arc.len() {
                        break;
                    }
                    let (i, j) = p_arc[k];
                    let res = if use_inverted_screen {
                        compare_sketches_prescreened(&sketches[i], &sketches[j], i, j, cfg)
                    } else {
                        compare_sketches(&sketches[i], &sketches[j], i, j, cfg)
                    };
                    if let Some(r) = res {
                        if passes_af_filter(&r, cfg) {
                            local.push(r);
                        }
                    }
                }
                local
            }));
        }
        let mut merged = Vec::new();
        for h in handles {
            merged.extend(h.join().unwrap());
        }
        merged
    });

    out.extend(merged);
    out.sort_unstable_by_key(|r| (r.ref_idx, r.query_idx));
    out
}

/// Compares all `queries` against all `refs` in parallel, sorted deterministically by `(query_idx, ref_idx)`.
pub fn compute_dist_parallel(
    refs: &[GenomeSketch],
    queries: &[GenomeSketch],
    cfg: &AniConfig,
) -> Vec<AniPairResult> {
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(refs.len() * queries.len());
    for qi in 0..queries.len() {
        for ri in 0..refs.len() {
            pairs.push((ri, qi));
        }
    }
    if pairs.is_empty() {
        return Vec::new();
    }

    let threads = cfg.threads.max(1).min(pairs.len());
    if threads == 1 {
        let mut out = Vec::new();
        for (ri, qi) in pairs {
            if let Some(res) = compare_sketches(&refs[ri], &queries[qi], ri, qi, cfg) {
                if passes_af_filter(&res, cfg) {
                    out.push(res);
                }
            }
        }
        return out;
    }

    let pairs_arc = Arc::new(pairs);
    let next_idx = Arc::new(AtomicUsize::new(0));
    let mut out = thread::scope(|s| {
        let mut handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let p_arc = Arc::clone(&pairs_arc);
            let idx_arc = Arc::clone(&next_idx);
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let k = idx_arc.fetch_add(1, Ordering::Relaxed);
                    if k >= p_arc.len() {
                        break;
                    }
                    let (ri, qi) = p_arc[k];
                    if let Some(res) = compare_sketches(&refs[ri], &queries[qi], ri, qi, cfg) {
                        if passes_af_filter(&res, cfg) {
                            local.push(res);
                        }
                    }
                }
                local
            }));
        }
        let mut merged = Vec::new();
        for h in handles {
            merged.extend(h.join().unwrap());
        }
        merged
    });

    out.sort_unstable_by_key(|r| (r.query_idx, r.ref_idx));
    out
}

/// Formats `skani`-compatible 7-column sparse TSV output.
pub fn format_skani_tsv<W: io::Write>(
    writer: &mut W,
    refs: &[GenomeSketch],
    queries: &[GenomeSketch],
    results: &[AniPairResult],
) -> io::Result<()> {
    writeln!(
        writer,
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name"
    )?;
    for r in results {
        let ref_sk = &refs[r.ref_idx];
        let qry_sk = &queries[r.query_idx];
        writeln!(
            writer,
            "{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}",
            ref_sk.file_path,
            qry_sk.file_path,
            r.ani,
            r.af_ref,
            r.af_query,
            ref_sk.first_contig_name,
            qry_sk.first_contig_name
        )?;
    }
    Ok(())
}

/// Formats a PHYLIP lower-triangular ANI similarity or distance (`100 - ANI`) matrix.
pub fn format_phylip_triangle<W: io::Write>(
    writer: &mut W,
    sketches: &[GenomeSketch],
    results: &[AniPairResult],
    as_distance: bool,
    include_diagonal: bool,
) -> io::Result<()> {
    let n = sketches.len();
    let mut ani_mat = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        ani_mat[i][i] = 100.0;
    }
    for r in results {
        ani_mat[r.ref_idx][r.query_idx] = r.ani;
        ani_mat[r.query_idx][r.ref_idx] = r.ani;
    }

    writeln!(writer, "{}", n)?;
    for i in 0..n {
        write!(writer, "{}", sketches[i].file_path)?;
        let col_end = if include_diagonal { i + 1 } else { i };
        for j in 0..col_end {
            let val = if as_distance {
                100.0 - ani_mat[i][j]
            } else {
                ani_mat[i][j]
            };
            write!(writer, "\t{:.2}", val)?;
        }
        writeln!(writer)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn raw_buffer_avx2_and_scalar_match_sketch_contigs_exactly() {
        // Deterministic pseudo-random DNA generator with mixed case, Ns, wrapped & single-line contigs.
        let mut state: u64 = 0x1234_5678_9abc_def0;
        let bases = [b'A', b'C', b'G', b'T', b'a', b'c', b'g', b't'];
        let mut gen_seq = |len: usize| -> Vec<u8> {
            let mut s = Vec::with_capacity(len);
            for i in 0..len {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                if i % 701 == 333 {
                    s.push(b'N');
                } else {
                    s.push(bases[((state >> 56) as usize) & 7]);
                }
            }
            s
        };

        let c1 = gen_seq(40_000);
        let c2 = Vec::new(); // Empty contig edge case.
        let c3 = gen_seq(25_000);
        let c4 = gen_seq(120); // Short contig (< 128 + k).

        // Build a raw FASTA buffer with leading blank line, CRLF, wrapped 60-bp lines, and single-line contigs.
        let mut raw = Vec::new();
        raw.extend_from_slice(b"\r\n>ctg1 desc one\r\n");
        raw.extend_from_slice(&c1);
        raw.extend_from_slice(b"\r\n>ctg2_empty\n>ctg3 wrapped contig\n");
        for chunk in c3.chunks(60) {
            raw.extend_from_slice(chunk);
            raw.extend_from_slice(b"\r\n");
        }
        raw.extend_from_slice(b"\n>ctg4_short\n");
        raw.extend_from_slice(&c4);

        let mut cfg = AniConfig::default();
        cfg.c = 25;
        cfg.m = 100;

        let sk_dispatch = sketch_raw_fasta_buffer("test.fa".to_string(), &raw, &cfg);
        let sk_scalar = sketch_raw_fasta_buffer_scalar("test.fa".to_string(), &raw, &cfg);
        let sk_mem = sketch_contigs(
            "test.fa".to_string(),
            &[
                ("ctg1 desc one", &c1),
                ("ctg2_empty", &c2),
                ("ctg3 wrapped contig", &c3),
                ("ctg4_short", &c4),
            ],
            &cfg,
        );

        for (label, sk) in [("dispatch_vs_scalar", &sk_scalar), ("dispatch_vs_mem", &sk_mem)] {
            assert_eq!(sk_dispatch.first_contig_name, sk.first_contig_name, "{label}");
            assert_eq!(sk_dispatch.total_len, sk.total_len, "{label}");
            assert_eq!(sk_dispatch.n50, sk.n50, "{label}");
            assert_eq!(sk_dispatch.contig_lengths, sk.contig_lengths, "{label}");
            assert_eq!(sk_dispatch.markers, sk.markers, "{label}");
            assert_eq!(sk_dispatch.kmer_table, sk.kmer_table, "{label}");
            assert_eq!(sk_dispatch.contig_kmer_offsets, sk.contig_kmer_offsets, "{label}");
            assert_eq!(sk_dispatch.contig_kmer_positions, sk.contig_kmer_positions, "{label}");
            assert_eq!(sk_dispatch.flanks, sk.flanks, "{label}");
        }
        assert!(sk_dispatch.flanks.len() > 100);
    }

    #[test]
    fn triangle_marker_screen_matches_pairwise_filter() {
        let mut state: u64 = 0xfeed_face_cafe_babe;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut base_seq = Vec::with_capacity(60_000);
        for _ in 0..60_000 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            base_seq.push(bases[((state >> 58) as usize) & 3]);
        }

        let cfg = AniConfig::default();
        let mut sketches = Vec::new();
        for g in 0..10 {
            let mut seq = if g < 3 {
                base_seq.clone()
            } else {
                let mut s = Vec::with_capacity(60_000);
                for _ in 0..60_000 {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    s.push(bases[((state >> 58) as usize) & 3]);
                }
                s
            };
            if g == 1 || g == 2 {
                for pos in (0..seq.len()).step_by(50) {
                    seq[pos] = bases[(pos + g) & 3];
                }
            }
            sketches.push(sketch_contigs(format!("g{g}.fa"), &[("c0", &seq)], &cfg));
        }

        let mut fast_pairs: Vec<(usize, usize)> = triangle_marker_screen(&sketches, &cfg)
            .into_iter()
            .map(|(i, j, _)| (i, j))
            .collect();
        fast_pairs.sort_unstable();

        let mut brute_pairs = Vec::new();
        for i in 0..sketches.len() {
            for j in (i + 1)..sketches.len() {
                let sm = count_shared_markers(&sketches[i].markers, &sketches[j].markers);
                if passes_marker_screen(&sketches[i], &sketches[j], sm, &cfg) {
                    brute_pairs.push((i, j));
                }
            }
        }
        assert_eq!(fast_pairs, brute_pairs);
        assert!(fast_pairs.contains(&(0, 1)));
        assert!(fast_pairs.contains(&(0, 2)));
        assert!(fast_pairs.contains(&(1, 2)));
    }
}
