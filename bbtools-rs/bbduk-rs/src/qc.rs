//! Quality trimming (Mott's algorithm), average quality (`maq`), `ftm`, `maxns`,
//! O(1)-per-base BBTools-compatible sliding-window Shannon entropy, and paired-end overlap detection.

use crate::kmer::{BASE_TO_2BIT, COMPLEMENT_BYTE};

/// Quality trimming direction for `qtrim=`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QtrimMode {
    None,
    Right,
    Left,
    Both,
}

/// Precomputed Phred-to-error-probability lookup table for Phred 0..=127.
pub struct QualLut {
    pub prob: [f64; 128],
    pub qin: u8,
}

impl QualLut {
    pub fn new(qin: u8) -> Self {
        let mut prob = [1.0f64; 128];
        for q in 0..128 {
            prob[q] = 10.0f64.powf(-(q as f64) / 10.0);
        }
        Self { prob, qin }
    }

    #[inline(always)]
    pub fn error_prob(&self, qual_byte: u8) -> f64 {
        let q = qual_byte.saturating_sub(self.qin).min(127) as usize;
        self.prob[q]
    }

    /// Average Phred quality computed via mean error probability (`-10 * log10(mean_p)`).
    pub fn average_quality(&self, qual: &[u8]) -> f64 {
        if qual.is_empty() {
            return 0.0;
        }
        let mut sum_p = 0.0f64;
        for &b in qual {
            sum_p += self.error_prob(b);
        }
        let mean_p = (sum_p / qual.len() as f64).max(1e-12);
        -10.0 * mean_p.log10()
    }

    /// Compute `(start, end)` bounds after Mott quality trimming (`qtrim=r|l|rl`, `trimq`).
    /// Finds the optimal high-quality segment maximizing `sum(thresh - error_prob(q))`,
    /// then trims the requested end(s) matching BBTools `TrimRead.testOptimal`.
    pub fn mott_trim_bounds(&self, qual: &[u8], mode: QtrimMode, trimq: f64) -> (usize, usize) {
        let n = qual.len();
        if n == 0 || mode == QtrimMode::None {
            return (0, n);
        }
        let thresh = 10.0f64.powf(-trimq / 10.0);

        let mut best_score = 0.0f64;
        let mut best_start = 0usize;
        let mut best_end = 0usize;
        let mut cur_score = 0.0f64;
        let mut cur_start = 0usize;

        for i in 0..n {
            let s = thresh - self.error_prob(qual[i]);
            if cur_score + s <= 0.0 {
                cur_score = 0.0;
                cur_start = i + 1;
            } else {
                cur_score += s;
                if cur_score > best_score {
                    best_score = cur_score;
                    best_start = cur_start;
                    best_end = i + 1;
                }
            }
        }

        if best_score <= 0.0 {
            return (0, 0);
        }

        match mode {
            QtrimMode::None => (0, n),
            QtrimMode::Right => (0, best_end),
            QtrimMode::Left => (best_start, n),
            QtrimMode::Both => (best_start, best_end),
        }
    }
}

/// Force-trim-modulo (`ftm=N`): trim right end down to the largest multiple of `ftm`.
#[inline]
pub fn ftm_new_len(len: usize, ftm: usize) -> usize {
    if ftm == 0 {
        return len;
    }
    let rem = len % ftm;
    len - rem
}

/// Count ambiguous (`N`/`n`) bases in a read sequence.
#[inline]
pub fn count_ns(seq: &[u8]) -> usize {
    seq.iter().filter(|&&b| BASE_TO_2BIT[b as usize] >= 4).count()
}

/// Precomputed constants for O(1)-per-base BBTools-compatible sliding-window Shannon entropy.
#[derive(Debug, Clone)]
pub struct EntropyConfig {
    pub k: usize,
    pub window_bases: usize,
    pub window_kmers: usize,
    pub mask: usize,
    pub num_kmers: usize,
    /// `contrib[c] = -(c / W) * ln(c / W)` for `c in 0..=window_kmers`.
    pub contrib: Vec<f64>,
    pub inv_max_entropy: f64,
}

impl EntropyConfig {
    pub fn new(k: usize, window_bases: usize) -> Self {
        let k = k.clamp(1, 7);
        let window_bases = window_bases.max(k + 1);
        let window_kmers = window_bases - k + 1;
        let num_kmers = 1usize << (2 * k);
        let mask = num_kmers - 1;
        let wf = window_kmers as f64;

        let mut contrib = vec![0.0f64; window_kmers + 1];
        for c in 1..=window_kmers {
            let p = (c as f64) / wf;
            contrib[c] = -p * p.ln();
        }

        // Exact maximum entropy when distributing `window_kmers` items across `num_kmers` bins.
        let max_ent = if window_kmers <= num_kmers {
            wf.ln()
        } else {
            let q = window_kmers / num_kmers;
            let r = window_kmers % num_kmers;
            (r as f64) * contrib[q + 1] + ((num_kmers - r) as f64) * contrib[q]
        };

        Self {
            k,
            window_bases,
            window_kmers,
            mask,
            num_kmers,
            contrib,
            inv_max_entropy: if max_ent > 0.0 { 1.0 / max_ent } else { 0.0 },
        }
    }
}

/// Reusable per-thread scratch buffer for zero-allocation sliding-window Shannon entropy.
pub struct EntropyScratch {
    counts: Vec<u16>,
    ring: Vec<u32>,
}

impl EntropyScratch {
    pub fn new(cfg: &EntropyConfig) -> Self {
        Self {
            counts: vec![0u16; cfg.num_kmers],
            ring: Vec::with_capacity(cfg.window_kmers),
        }
    }

    /// Average normalized Shannon entropy across sliding windows (matching BBTools `EntropyTracker`).
    pub fn average_entropy(&mut self, seq: &[u8], cfg: &EntropyConfig) -> f64 {
        let len = seq.len();
        if len < cfg.k {
            return 0.0;
        }
        // Short sequence fallback (shorter than full window)
        if len < cfg.window_bases {
            return self.short_entropy(seq, cfg);
        }

        let k = cfg.k;
        let wk = cfg.window_kmers;
        let mask = cfg.mask;
        let contrib = &cfg.contrib;

        // Track ring buffer of the last `wk` k-mer IDs.
        self.ring.clear();
        self.ring.resize(wk, 0);
        let mut ring_pos = 0usize;

        let mut kmer = 0usize;
        let mut cur_esum = 0.0f64;
        let mut sum_ent = 0.0f64;
        let mut windows = 0usize;

        // Track touched k-mers for O(len) cleanup instead of clearing the full `counts` array.
        let mut touched: Vec<u32> = Vec::with_capacity(len);

        for (i, &b) in seq.iter().enumerate() {
            let c = BASE_TO_2BIT[b as usize];
            // Map non-ACGT bases to 0 ('A'), matching BBTools EntropyTracker.
            let code = if c < 4 { c as usize } else { 0 };
            kmer = ((kmer << 2) | code) & mask;

            if i + 1 < k {
                continue;
            }

            let new_id = kmer as u32;
            let kmer_idx = i + 1 - k;
            if kmer_idx >= wk {
                // Evict oldest k-mer from the sliding window.
                let old_id = self.ring[ring_pos];
                let cnt = self.counts[old_id as usize] as usize;
                cur_esum += contrib[cnt - 1] - contrib[cnt];
                self.counts[old_id as usize] = (cnt - 1) as u16;
            }

            self.ring[ring_pos] = new_id;
            ring_pos += 1;
            if ring_pos == wk {
                ring_pos = 0;
            }

            let cnt = self.counts[new_id as usize] as usize;
            if cnt == 0 {
                touched.push(new_id);
            }
            cur_esum += contrib[cnt + 1] - contrib[cnt];
            self.counts[new_id as usize] = (cnt + 1) as u16;

            if kmer_idx + 1 >= wk {
                let e = (cur_esum * cfg.inv_max_entropy).clamp(0.0, 1.0);
                sum_ent += e;
                windows += 1;
            }
        }

        for id in touched {
            self.counts[id as usize] = 0;
        }

        if windows == 0 {
            0.0
        } else {
            sum_ent / windows as f64
        }
    }

    fn short_entropy(&mut self, seq: &[u8], cfg: &EntropyConfig) -> f64 {
        let k = cfg.k;
        let mask = cfg.mask;
        let mut kmer = 0usize;
        let mut touched = Vec::with_capacity(seq.len());

        for (i, &b) in seq.iter().enumerate() {
            let c = BASE_TO_2BIT[b as usize];
            let code = if c < 4 { c as usize } else { 0 };
            kmer = ((kmer << 2) | code) & mask;
            if i + 1 >= k {
                if self.counts[kmer] == 0 {
                    touched.push(kmer as u32);
                }
                self.counts[kmer] += 1;
            }
        }

        let mut esum = 0.0f64;
        for &id in &touched {
            let c = self.counts[id as usize] as usize;
            esum += cfg.contrib[c];
            self.counts[id as usize] = 0;
        }
        (esum * cfg.inv_max_entropy).clamp(0.0, 1.0)
    }
}

/// Reverse-complement a DNA sequence and reverse its quality vector into reusable buffers.
pub fn revcomp_into(seq: &[u8], qual: &[u8], rc_seq: &mut Vec<u8>, rc_qual: &mut Vec<u8>) {
    rc_seq.clear();
    rc_seq.reserve(seq.len());
    for &b in seq.iter().rev() {
        rc_seq.push(COMPLEMENT_BYTE[b as usize]);
    }
    rc_qual.clear();
    rc_qual.reserve(qual.len());
    for &q in qual.iter().rev() {
        rc_qual.push(q);
    }
}

/// Overlap alignment result between R1 and reverse-complemented R2.
#[derive(Debug, Clone, Copy)]
pub struct OverlapHit {
    /// Total inferred insert length (bases).
    /// When `insert < r1.len()` or `insert < r2.len()`, the reads read through into adapters (`tbo`).
    pub insert_len: usize,
    /// Start offset in R1 where the overlap begins.
    pub r1_start: usize,
    /// Start offset in R2_rc where the overlap begins.
    pub r2_rc_start: usize,
    /// Length of the overlapping region.
    pub overlap_len: usize,
    /// Number of mismatches in the overlap.
    #[allow(dead_code)]
    pub mismatches: usize,
}

/// Lookup table converting Phred quality (0..=63) to base correctness probability
/// (matching BBTools `BBMergeOverlapper.probCorrect3`).
const PROB_CORRECT: [f64; 64] = [
    0.000, 0.251, 0.369, 0.499, 0.602, 0.684, 0.749, 0.800, 0.842, 0.874, 0.900, 0.921, 0.937,
    0.950, 0.960, 0.968, 0.975, 0.980, 0.984, 0.987, 0.990, 0.992, 0.994, 0.995, 0.996, 0.997,
    0.997, 0.998, 0.998, 0.999, 0.999, 0.999, 0.999, 0.999, 1.000, 1.000, 1.000, 1.000, 1.000,
    1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000,
    1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000,
];

/// Compute BBTools-compatible 3-mer overlap complexity score (`ones * 4 + twos`).
/// Low-complexity sequences (homopolymers=5, dinucleotides=10, trinucleotides=15) score far below
/// typical complex overlaps (>=39).
pub fn overlap_entropy_score(seq: &[u8]) -> usize {
    let mut counts = [0u16; 64];
    let mut kmer = 0usize;
    let mut run = 0usize;
    let mut ones = 0usize;
    let mut twos = 0usize;

    for &b in seq {
        let c = BASE_TO_2BIT[b as usize];
        if c < 4 {
            kmer = ((kmer << 2) | (c as usize)) & 63;
            run += 1;
            if run >= 3 {
                let cnt = counts[kmer].saturating_add(1);
                counts[kmer] = cnt;
                if cnt == 1 {
                    ones += 1;
                } else if cnt == 2 {
                    twos += 1;
                }
            }
        } else {
            run = 0;
            kmer = 0;
        }
    }
    ones * 4 + twos
}

/// Minimum suffix length of `seq` required to reach 3-mer complexity `min_score`.
fn min_overlap_by_entropy_tail(seq: &[u8], min_score: usize) -> usize {
    if min_score == 0 {
        return 0;
    }
    let mut counts = [0u16; 64];
    let mut kmer = 0usize;
    let mut run = 0usize;
    let mut ones = 0usize;
    let mut twos = 0usize;

    for (i, &b) in seq.iter().rev().enumerate() {
        let c = BASE_TO_2BIT[b as usize];
        if c < 4 {
            kmer = ((kmer << 2) | (c as usize)) & 63;
            run += 1;
            if run >= 3 {
                let cnt = counts[kmer].saturating_add(1);
                counts[kmer] = cnt;
                if cnt == 1 {
                    ones += 1;
                } else if cnt == 2 {
                    twos += 1;
                }
                if ones * 4 + twos >= min_score {
                    return i + 1;
                }
            }
        } else {
            run = 0;
            kmer = 0;
        }
    }
    seq.len() + 1
}

/// Minimum prefix length of `seq` required to reach 3-mer complexity `min_score`.
fn min_overlap_by_entropy_head(seq: &[u8], min_score: usize) -> usize {
    if min_score == 0 {
        return 0;
    }
    let mut counts = [0u16; 64];
    let mut kmer = 0usize;
    let mut run = 0usize;
    let mut ones = 0usize;
    let mut twos = 0usize;

    for (i, &b) in seq.iter().enumerate() {
        let c = BASE_TO_2BIT[b as usize];
        if c < 4 {
            kmer = ((kmer << 2) | (c as usize)) & 63;
            run += 1;
            if run >= 3 {
                let cnt = counts[kmer].saturating_add(1);
                counts[kmer] = cnt;
                if cnt == 1 {
                    ones += 1;
                } else if cnt == 2 {
                    twos += 1;
                }
                if ones * 4 + twos >= min_score {
                    return i + 1;
                }
            }
        } else {
            run = 0;
            kmer = 0;
        }
    }
    seq.len() + 1
}

/// Parameters controlling paired-end overlap detection.
#[derive(Debug, Clone, Copy)]
pub struct OverlapParams {
    pub min_overlap: usize,
    pub min_insert: usize,
    pub max_mismatch_ratio: f64,
    pub max_mismatches: Option<usize>,
    /// Minimum ratio multiplier (`second_best_ratio / best_ratio`) to avoid ambiguous overlaps.
    pub ratio_margin: f64,
    /// Numerator offset in `(weighted_bad + ratio_offset) / overlap_len`.
    pub ratio_offset: f64,
    /// Minimum acceptable ratio for the second-best candidate alignment.
    pub min_second_ratio: f64,
    /// Minimum 3-mer complexity score (`ones * 4 + twos`) required for the overlap region.
    pub min_entropy: usize,
    pub qin: u8,
}

impl OverlapParams {
    pub fn default_merge() -> Self {
        Self {
            min_overlap: 12,
            min_insert: 35,
            max_mismatch_ratio: 0.09,
            max_mismatches: None,
            ratio_margin: 5.5,
            ratio_offset: 0.55,
            min_second_ratio: 0.10,
            min_entropy: 39,
            qin: 33,
        }
    }

    pub fn strict_merge() -> Self {
        Self {
            min_overlap: 12,
            min_insert: 35,
            max_mismatch_ratio: 0.075,
            max_mismatches: None,
            ratio_margin: 7.5,
            ratio_offset: 0.55,
            min_second_ratio: 0.12,
            min_entropy: 42,
            qin: 33,
        }
    }

    pub fn vstrict_merge() -> Self {
        Self {
            min_overlap: 12,
            min_insert: 35,
            max_mismatch_ratio: 0.05,
            max_mismatches: None,
            ratio_margin: 12.0,
            ratio_offset: 0.50,
            min_second_ratio: 0.16,
            min_entropy: 52,
            qin: 33,
        }
    }

    pub fn loose_merge() -> Self {
        Self {
            min_overlap: 8,
            min_insert: 20,
            max_mismatch_ratio: 0.11,
            max_mismatches: None,
            ratio_margin: 4.7,
            ratio_offset: 0.40,
            min_second_ratio: 0.08,
            min_entropy: 30,
            qin: 33,
        }
    }

    pub fn tbo_default() -> Self {
        Self {
            min_overlap: 14,
            min_insert: 14,
            max_mismatch_ratio: 0.08,
            max_mismatches: None,
            ratio_margin: 5.5,
            ratio_offset: 0.55,
            min_second_ratio: 0.12,
            min_entropy: 30,
            qin: 33,
        }
    }
}

/// Find the best ungapped overlap between `r1` and `r2_rc`.
/// When `readthrough_only` is true (used by `bbduk tbo`), only scans short read-through
/// inserts (`insert < max(l1, l2)`) where adapter trimming is actually needed.
pub fn find_best_overlap(
    r1: &[u8],
    q1: &[u8],
    r2_rc: &[u8],
    q2_rc: &[u8],
    params: &OverlapParams,
    allow_readthrough: bool,
) -> Option<OverlapHit> {
    find_best_overlap_bounded(r1, q1, r2_rc, q2_rc, params, allow_readthrough, false)
}

/// Fast read-through-only overlap detector for `bbduk tbo`.
pub fn find_readthrough_overlap(
    r1: &[u8],
    q1: &[u8],
    r2_rc: &[u8],
    q2_rc: &[u8],
    params: &OverlapParams,
) -> Option<OverlapHit> {
    find_best_overlap_bounded(r1, q1, r2_rc, q2_rc, params, true, true)
}

#[inline]
fn fill_base_probs(seq: &[u8], qual: &[u8], qin: u8, out: &mut [f64]) {
    for i in 0..seq.len() {
        let b = unsafe { *seq.get_unchecked(i) };
        if BASE_TO_2BIT[b as usize] >= 4 {
            out[i] = 0.0;
        } else {
            let q = unsafe { *qual.get_unchecked(i) }.saturating_sub(qin).min(63) as usize;
            out[i] = PROB_CORRECT[q];
        }
    }
}

fn find_best_overlap_bounded(
    r1: &[u8],
    q1: &[u8],
    r2_rc: &[u8],
    q2_rc: &[u8],
    params: &OverlapParams,
    allow_readthrough: bool,
    readthrough_only: bool,
) -> Option<OverlapHit> {
    let l1 = r1.len();
    let l2 = r2_rc.len();
    if l1 < params.min_overlap || l2 < params.min_overlap {
        return None;
    }

    let min_i = if allow_readthrough {
        params.min_insert.max(params.min_overlap)
    } else {
        l1.max(l2).max(params.min_insert)
    };
    let max_i = if readthrough_only {
        l1.max(l2).saturating_sub(1)
    } else {
        l1 + l2 - params.min_overlap
    };
    if min_i > max_i {
        return None;
    }

    // Raise effective minimum overlap on low-complexity ends (matching BBTools BBMergeOverlapper).
    let (eff_min_ov_normal, eff_min_ov_rt) = if params.min_entropy > 0 {
        let tail1 = min_overlap_by_entropy_tail(r1, params.min_entropy);
        let head2 = min_overlap_by_entropy_head(r2_rc, params.min_entropy);
        let normal = params.min_overlap.max(tail1).max(head2);
        let rt = if allow_readthrough {
            let head1 = min_overlap_by_entropy_head(r1, params.min_entropy);
            let tail2 = min_overlap_by_entropy_tail(r2_rc, params.min_entropy);
            params.min_overlap.max(head1).max(tail2)
        } else {
            params.min_overlap
        };
        (normal, rt)
    } else {
        (params.min_overlap, params.min_overlap)
    };

    let min_possible = eff_min_ov_normal.min(eff_min_ov_rt);
    if min_possible > l1.min(l2) {
        return None;
    }

    // Precompute per-base correctness probabilities (stack-allocated for standard reads <= 512 bp).
    let mut stack_p1 = [0.0f64; 512];
    let mut stack_p2 = [0.0f64; 512];
    let mut heap_p1: Vec<f64> = Vec::new();
    let mut heap_p2: Vec<f64> = Vec::new();
    let p1: &[f64] = if l1 <= 512 {
        fill_base_probs(r1, q1, params.qin, &mut stack_p1[..l1]);
        &stack_p1[..l1]
    } else {
        heap_p1.resize(l1, 0.0);
        fill_base_probs(r1, q1, params.qin, &mut heap_p1);
        &heap_p1
    };
    let p2: &[f64] = if l2 <= 512 {
        fill_base_probs(r2_rc, q2_rc, params.qin, &mut stack_p2[..l2]);
        &stack_p2[..l2]
    } else {
        heap_p2.resize(l2, 0.0);
        fill_base_probs(r2_rc, q2_rc, params.qin, &mut heap_p2);
        &heap_p2
    };

    let mut best_ratio = f64::INFINITY;
    let mut second_best_ratio = f64::INFINITY;
    let mut best_hit: Option<OverlapHit> = None;

    for ins in min_i..=max_i {
        let r1_start = ins.saturating_sub(l2);
        let ov_end = l1.min(ins);
        if ov_end <= r1_start {
            continue;
        }
        let ov_len = ov_end - r1_start;
        if ov_len < params.min_overlap {
            continue;
        }
        let r2_start = l2.saturating_sub(ins);
        if r2_start == 0 && r1_start + ov_len == l1 {
            if ov_len < eff_min_ov_normal {
                continue;
            }
        } else if r1_start == 0 && r2_start + ov_len == l2 && ov_len < eff_min_ov_rt {
            continue;
        }

        let cap_ratio = (best_ratio.min(params.max_mismatch_ratio) * params.ratio_margin)
            .max(params.min_second_ratio)
            .max(params.max_mismatch_ratio);
        let bad_limit = cap_ratio * (ov_len as f64) - params.ratio_offset + 1e-9;

        let s1 = &r1[r1_start..r1_start + ov_len];
        let s2 = &r2_rc[r2_start..r2_start + ov_len];
        let ap = &p1[r1_start..r1_start + ov_len];
        let bp = &p2[r2_start..r2_start + ov_len];

        let mut good = 0.0f64;
        let mut bad = 0.0f64;
        let mut mm = 0usize;
        let mut raw_matches = 0usize;
        let mut exceeded = false;

        for idx in 0..ov_len {
            let w = unsafe { *ap.get_unchecked(idx) * *bp.get_unchecked(idx) };
            if w == 0.0 {
                continue;
            }
            let b1 = unsafe { *s1.get_unchecked(idx) };
            let b2 = unsafe { *s2.get_unchecked(idx) };
            if b1 == b2 || b1.eq_ignore_ascii_case(&b2) {
                good += w;
                raw_matches += 1;
            } else {
                bad += w;
                mm += 1;
                if bad > bad_limit {
                    exceeded = true;
                    break;
                }
            }
        }
        if exceeded {
            continue;
        }
        if raw_matches < params.min_overlap.min(ov_len) / 2 + 1 || good <= 0.0 {
            continue;
        }

        let ratio = (bad + params.ratio_offset) / (ov_len as f64);
        if ratio < best_ratio {
            second_best_ratio = best_ratio;
            best_ratio = ratio;
            best_hit = Some(OverlapHit {
                insert_len: ins,
                r1_start,
                r2_rc_start: r2_start,
                overlap_len: ov_len,
                mismatches: mm,
            });
        } else if ratio < second_best_ratio {
            second_best_ratio = ratio;
        }
    }

    let hit = best_hit?;
    if best_ratio > params.max_mismatch_ratio {
        return None;
    }
    if let Some(max_mm) = params.max_mismatches {
        if hit.mismatches > max_mm {
            return None;
        }
    }
    if second_best_ratio < params.min_second_ratio {
        return None;
    }
    if second_best_ratio < best_ratio * params.ratio_margin {
        return None;
    }
    if params.min_entropy > 0 {
        let ov_s1 = &r1[hit.r1_start..hit.r1_start + hit.overlap_len];
        let ov_s2 = &r2_rc[hit.r2_rc_start..hit.r2_rc_start + hit.overlap_len];
        if overlap_entropy_score(ov_s1) < params.min_entropy
            || overlap_entropy_score(ov_s2) < params.min_entropy
        {
            return None;
        }
    }
    Some(hit)
}
