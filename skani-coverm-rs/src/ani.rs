use std::collections::HashMap;
use std::io;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;

use crate::fasta::for_each_fasta_record;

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

#[inline]
fn encode_dna(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Bijective SplitMix64 finalizer for uniform FracMinHash k-mer hashing.
#[inline]
fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Extracts a 128-bp canonical right flank if fully in-bounds and free of ambiguous bases.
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
            let code = 3 - encode_dna(b)?;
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
    let thresh = u64::MAX / (c as u64);
    let marker_thresh = u64::MAX / (m as u64);

    let mut first_contig_name = String::new();
    let mut contig_lengths: Vec<u32> = Vec::with_capacity(contigs.len());
    let mut total_len = 0u64;

    struct RawHit {
        hash: u64,
        contig_id: u32,
        pos_strand: u32,
        flank_idx: u32,
    }

    let est_kmers = contigs.iter().map(|(_, s)| s.len()).sum::<usize>() / (c as usize) + 64;
    let mut raw_hits: Vec<RawHit> = Vec::with_capacity(est_kmers);
    let mut flanks: Vec<Flank128> = Vec::new();
    let mut markers: Vec<u64> = Vec::new();

    for (cid_usize, &(name, seq)) in contigs.iter().enumerate() {
        if cid_usize == 0 {
            first_contig_name = name.to_string();
        }
        let cid = cid_usize as u32;
        let clen = seq.len().min(0x7fff_ffff) as u32;
        contig_lengths.push(clen);
        total_len += seq.len() as u64;

        if seq.len() < k_usize {
            continue;
        }

        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut run = 0usize;

        for (idx, &b) in seq.iter().enumerate() {
            if let Some(code) = encode_dna(b) {
                fwd = ((fwd << 2) | (code as u64)) & mask;
                rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
                run += 1;
                if run >= k_usize {
                    let is_rev = rc < fwd;
                    let canon = if is_rev { rc } else { fwd };
                    let h = mix64(canon);
                    if h <= thresh {
                        let start_pos = idx + 1 - k_usize;
                        if start_pos <= 0x7fff_ffff {
                            let mut flank_idx = u32::MAX;
                            if h <= marker_thresh {
                                markers.push(h);
                                if cfg.verify_flanks {
                                    if let Some(fl) =
                                        extract_canonical_flank(seq, start_pos, k_usize, is_rev)
                                    {
                                        flank_idx = flanks.len() as u32;
                                        flanks.push(fl);
                                    }
                                }
                            }
                            let pos_strand = (start_pos as u32)
                                | if is_rev { 0x8000_0000 } else { 0 };
                            raw_hits.push(RawHit {
                                hash: h,
                                contig_id: cid,
                                pos_strand,
                                flank_idx,
                            });
                        }
                    }
                }
            } else {
                fwd = 0;
                rc = 0;
                run = 0;
            }
        }
    }

    // Sort by hash to identify and exclude high-copy repetitive k-mers consistently from both index and density counts.
    raw_hits.sort_unstable_by_key(|e| (e.hash, e.contig_id, e.pos_strand & 0x7fff_ffff));

    let mut kmer_table: Vec<KmerEntry> = Vec::with_capacity(raw_hits.len());
    let mut per_contig_pos: Vec<Vec<u32>> = vec![Vec::new(); contig_lengths.len()];

    let mut i = 0usize;
    while i < raw_hits.len() {
        let h = raw_hits[i].hash;
        let mut j = i + 1;
        while j < raw_hits.len() && raw_hits[j].hash == h {
            j += 1;
        }
        let mult = j - i;
        if mult <= MAX_KMER_COPY {
            for r in &raw_hits[i..j] {
                kmer_table.push(KmerEntry {
                    hash: r.hash,
                    contig_id: r.contig_id,
                    pos_strand: r.pos_strand,
                    flank_idx: r.flank_idx,
                });
                per_contig_pos[r.contig_id as usize].push(r.pos_strand & 0x7fff_ffff);
            }
        }
        i = j;
    }

    let mut contig_kmer_offsets = Vec::with_capacity(contig_lengths.len() + 1);
    let mut contig_kmer_positions = Vec::with_capacity(kmer_table.len());
    contig_kmer_offsets.push(0);
    for mut positions in per_contig_pos {
        positions.sort_unstable();
        contig_kmer_positions.extend_from_slice(&positions);
        contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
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
        kmer_table,
        contig_kmer_offsets,
        contig_kmer_positions,
        flanks,
    }
}

/// Streams a FASTA (or `.gz`) genome file directly into a `GenomeSketch`.
pub fn sketch_fasta_file(path: &Path, cfg: &AniConfig) -> io::Result<GenomeSketch> {
    let k = cfg.k.clamp(11, 31);
    let k_usize = k as usize;
    let c = cfg.c.max(1);
    let m = cfg.m.max(c);
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rc_shift = 2 * (k as u32 - 1);
    let thresh = u64::MAX / (c as u64);
    let marker_thresh = u64::MAX / (m as u64);

    let mut first_contig_name = String::new();
    let mut contig_lengths: Vec<u32> = Vec::new();
    let mut total_len = 0u64;

    struct RawHit {
        hash: u64,
        contig_id: u32,
        pos_strand: u32,
        flank_idx: u32,
    }

    let mut raw_hits: Vec<RawHit> = Vec::with_capacity(32768);
    let mut flanks: Vec<Flank128> = Vec::new();
    let mut markers: Vec<u64> = Vec::new();

    for_each_fasta_record(path, |_short, full, seq| {
        let cid = contig_lengths.len() as u32;
        if cid == 0 {
            first_contig_name = full.to_string();
        }
        contig_lengths.push(seq.len().min(0x7fff_ffff) as u32);
        total_len += seq.len() as u64;

        if seq.len() < k_usize {
            return;
        }

        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut run = 0usize;

        for (idx, &b) in seq.iter().enumerate() {
            if let Some(code) = encode_dna(b) {
                fwd = ((fwd << 2) | (code as u64)) & mask;
                rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
                run += 1;
                if run >= k_usize {
                    let is_rev = rc < fwd;
                    let canon = if is_rev { rc } else { fwd };
                    let h = mix64(canon);
                    if h <= thresh {
                        let start_pos = idx + 1 - k_usize;
                        if start_pos <= 0x7fff_ffff {
                            let mut flank_idx = u32::MAX;
                            if h <= marker_thresh {
                                markers.push(h);
                                if cfg.verify_flanks {
                                    if let Some(fl) =
                                        extract_canonical_flank(seq, start_pos, k_usize, is_rev)
                                    {
                                        flank_idx = flanks.len() as u32;
                                        flanks.push(fl);
                                    }
                                }
                            }
                            let pos_strand = (start_pos as u32)
                                | if is_rev { 0x8000_0000 } else { 0 };
                            raw_hits.push(RawHit {
                                hash: h,
                                contig_id: cid,
                                pos_strand,
                                flank_idx,
                            });
                        }
                    }
                }
            } else {
                fwd = 0;
                rc = 0;
                run = 0;
            }
        }
    })?;

    raw_hits.sort_unstable_by_key(|e| (e.hash, e.contig_id, e.pos_strand & 0x7fff_ffff));

    let mut kmer_table: Vec<KmerEntry> = Vec::with_capacity(raw_hits.len());
    let mut per_contig_pos: Vec<Vec<u32>> = vec![Vec::new(); contig_lengths.len()];

    let mut i = 0usize;
    while i < raw_hits.len() {
        let h = raw_hits[i].hash;
        let mut j = i + 1;
        while j < raw_hits.len() && raw_hits[j].hash == h {
            j += 1;
        }
        if j - i <= MAX_KMER_COPY {
            for r in &raw_hits[i..j] {
                kmer_table.push(KmerEntry {
                    hash: r.hash,
                    contig_id: r.contig_id,
                    pos_strand: r.pos_strand,
                    flank_idx: r.flank_idx,
                });
                per_contig_pos[r.contig_id as usize].push(r.pos_strand & 0x7fff_ffff);
            }
        }
        i = j;
    }

    let mut contig_kmer_offsets = Vec::with_capacity(contig_lengths.len() + 1);
    let mut contig_kmer_positions = Vec::with_capacity(kmer_table.len());
    contig_kmer_offsets.push(0);
    for mut positions in per_contig_pos {
        positions.sort_unstable();
        contig_kmer_positions.extend_from_slice(&positions);
        contig_kmer_offsets.push(contig_kmer_positions.len() as u32);
    }

    markers.sort_unstable();
    markers.dedup();
    let n50 = compute_n50(&contig_lengths);

    Ok(GenomeSketch {
        file_path: path.to_string_lossy().into_owned(),
        first_contig_name,
        total_len,
        n50,
        contig_lengths,
        k,
        c,
        m,
        markers,
        kmer_table,
        contig_kmer_offsets,
        contig_kmer_positions,
        flanks,
    })
}

/// Counts shared unique markers between two sorted marker slices.
#[inline]
fn count_shared_markers(a: &[u64], b: &[u64]) -> usize {
    let (mut i, mut j, mut shared) = (0usize, 0usize, 0usize);
    while i < a.len() && j < b.len() {
        if a[i] == b[j] {
            shared += 1;
            i += 1;
            j += 1;
        } else if a[i] < b[j] {
            i += 1;
        } else {
            j += 1;
        }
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

/// Runs collinear anchor chaining on a single `(r_contig, q_contig, rel_rev)` hit group.
fn chain_group(
    r_contig: u32,
    q_contig: u32,
    rel_rev: bool,
    mut hits: Vec<AnchorHit>,
    cfg: &AniConfig,
) -> Vec<Chain> {
    if hits.len() < 2 {
        return Vec::new();
    }

    if !rel_rev {
        hits.sort_unstable_by_key(|h| (h.r_pos, h.q_pos));
    } else {
        hits.sort_unstable_by(|a, b| a.r_pos.cmp(&b.r_pos).then_with(|| b.q_pos.cmp(&a.q_pos)));
    }
    hits.dedup_by(|a, b| a.r_pos == b.r_pos && a.q_pos == b.q_pos);

    let n = hits.len();
    if n < 2 {
        return Vec::new();
    }

    let max_gap = cfg.max_gap as i64;
    let max_indel = cfg.max_indel as i64;
    const LOOKBACK: usize = 64;

    let mut dp = vec![100.0f64; n];
    let mut prev = vec![u32::MAX; n];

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
            let dq = if !rel_rev {
                qi - hits[j].q_pos as i64
            } else {
                hits[j].q_pos as i64 - qi
            };
            if dq <= 0 || dq > max_gap {
                continue;
            }
            let diag_diff = (dr - dq).abs();
            let dyn_limit = ((dr.min(dq) as f64) * 0.40 + 250.0) as i64;
            if diag_diff > max_indel || diag_diff > dyn_limit {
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
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| dp[b].total_cmp(&dp[a]));
    let mut used = vec![false; n];
    let mut chains = Vec::new();

    for end_idx in order {
        if used[end_idx] {
            continue;
        }
        let mut path = Vec::new();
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
        chains.push(Chain {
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

    chains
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

    // Marker containment-ANI prefilter (skips full k-mer merge and chaining for distant pairs).
    let min_len = ref_sk.total_len.min(qry_sk.total_len);
    let min_markers = ref_sk.markers.len().min(qry_sk.markers.len());
    let k_f64 = ref_sk.k as f64;
    if cfg.screen_s > 0.0 && min_markers >= 3 {
        let shared_m = count_shared_markers(&ref_sk.markers, &qry_sk.markers);
        if min_len >= 100_000 && shared_m < 3 {
            return None;
        }
        let containment = (shared_m as f64) / (min_markers as f64);
        let screen_ani = if containment > 0.0 {
            100.0 * containment.powf(1.0 / k_f64)
        } else {
            0.0
        };
        if screen_ani < cfg.screen_s {
            return None;
        }
    } else if min_len >= 100_000 {
        let shared_m = count_shared_markers(&ref_sk.markers, &qry_sk.markers);
        if shared_m < 3 {
            return None;
        }
    }

    // Linear two-pointer merge over hash-sorted sketch tables to collect exact k-mer hits.
    let r_tab = &ref_sk.kmer_table;
    let q_tab = &qry_sk.kmer_table;
    let mut grouped: HashMap<(u32, u32, bool), Vec<AnchorHit>> = HashMap::new();

    let (mut ri, mut qi) = (0usize, 0usize);
    while ri < r_tab.len() && qi < q_tab.len() {
        let rh = r_tab[ri].hash;
        let qh = q_tab[qi].hash;
        if rh < qh {
            ri += 1;
        } else if rh > qh {
            qi += 1;
        } else {
            let mut rj = ri + 1;
            while rj < r_tab.len() && r_tab[rj].hash == rh {
                rj += 1;
            }
            let mut qj = qi + 1;
            while qj < q_tab.len() && q_tab[qj].hash == qh {
                qj += 1;
            }
            for re in &r_tab[ri..rj] {
                for qe in &q_tab[qi..qj] {
                    let rel_rev = re.is_rev() != qe.is_rev();
                    grouped
                        .entry((re.contig_id, qe.contig_id, rel_rev))
                        .or_default()
                        .push(AnchorHit {
                            r_pos: re.pos(),
                            q_pos: qe.pos(),
                            r_flank: re.flank_idx,
                            q_flank: qe.flank_idx,
                        });
                }
            }
            ri = rj;
            qi = qj;
        }
    }

    if grouped.is_empty() {
        return None;
    }

    let mut all_chains: Vec<Chain> = Vec::new();
    for ((rc, qc, rel_rev), hits) in grouped {
        if hits.len() >= 3 {
            let mut cs = chain_group(rc, qc, rel_rev, hits, cfg);
            all_chains.append(&mut cs);
        }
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
        for p in paths {
            out.push(sketch_fasta_file(Path::new(p), cfg)?);
        }
        return Ok(out);
    }

    let paths_arc = Arc::new(paths.to_vec());
    let cfg_arc = Arc::new(cfg.clone());
    let next_idx = Arc::new(AtomicUsize::new(0));
    let mut handles = Vec::with_capacity(threads);

    for _ in 0..threads {
        let p_arc = Arc::clone(&paths_arc);
        let c_arc = Arc::clone(&cfg_arc);
        let idx_arc = Arc::clone(&next_idx);
        handles.push(thread::spawn(move || -> io::Result<Vec<(usize, GenomeSketch)>> {
            let mut local = Vec::new();
            loop {
                let i = idx_arc.fetch_add(1, Ordering::Relaxed);
                if i >= p_arc.len() {
                    break;
                }
                let sk = sketch_fasta_file(Path::new(&p_arc[i]), &c_arc)?;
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

/// Computes all-vs-all pairwise comparisons (`i < j`, plus optional diagonal) in parallel, sorted deterministically.
pub fn compute_triangle_parallel(
    sketches: &[GenomeSketch],
    cfg: &AniConfig,
    include_diagonal: bool,
) -> Vec<AniPairResult> {
    let n = sketches.len();
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for i in 0..n {
        if include_diagonal {
            pairs.push((i, i));
        }
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }
    if pairs.is_empty() {
        return Vec::new();
    }

    let threads = cfg.threads.max(1).min(pairs.len());
    if threads == 1 {
        let mut results = Vec::new();
        for (i, j) in pairs {
            if i == j {
                results.push(AniPairResult {
                    ref_idx: i,
                    query_idx: j,
                    ani: 100.0,
                    af_ref: 100.0,
                    af_query: 100.0,
                    ani_kmer: 100.0,
                    ani_base: Some(100.0),
                    num_chains: sketches[i].contig_lengths.len(),
                    verified_flanks: sketches[i].flanks.len().min(250),
                });
            } else if let Some(res) = compare_sketches(&sketches[i], &sketches[j], i, j, cfg) {
                if passes_af_filter(&res, cfg) {
                    results.push(res);
                }
            }
        }
        return results;
    }

    let pairs_arc = Arc::new(pairs);
    let next_idx = Arc::new(AtomicUsize::new(0));
    let results = thread::scope(|s| {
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
                    if i == j {
                        local.push(AniPairResult {
                            ref_idx: i,
                            query_idx: j,
                            ani: 100.0,
                            af_ref: 100.0,
                            af_query: 100.0,
                            ani_kmer: 100.0,
                            ani_base: Some(100.0),
                            num_chains: sketches[i].contig_lengths.len(),
                            verified_flanks: sketches[i].flanks.len().min(250),
                        });
                    } else if let Some(res) =
                        compare_sketches(&sketches[i], &sketches[j], i, j, cfg)
                    {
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

    let mut out = results;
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
