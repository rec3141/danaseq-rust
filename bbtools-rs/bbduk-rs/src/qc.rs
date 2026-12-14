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

        // Track ring buffer of the last `wk` k-mer IDs (`u32::MAX` marks an N-containing k-mer).
        self.ring.clear();
        self.ring.resize(wk, u32::MAX);
        let mut ring_pos = 0usize;

        let mut kmer = 0usize;
        let mut valid = 0usize;
        let mut cur_esum = 0.0f64;
        let mut sum_ent = 0.0f64;
        let mut windows = 0usize;

        // Track touched k-mers for O(len) cleanup instead of clearing the full `counts` array.
        let mut touched: Vec<u32> = Vec::with_capacity(len);

        for (i, &b) in seq.iter().enumerate() {
            let c = BASE_TO_2BIT[b as usize];
            let new_id = if c < 4 {
                kmer = ((kmer << 2) | c as usize) & mask;
                valid += 1;
                if valid >= k {
                    kmer as u32
                } else {
                    u32::MAX
                }
            } else {
                kmer = 0;
                valid = 0;
                u32::MAX
            };

            if i + 1 < k {
                continue;
            }

            let kmer_idx = i + 1 - k;
            if kmer_idx >= wk {
                // Evict oldest k-mer from the sliding window.
                let old_id = self.ring[ring_pos];
                if old_id != u32::MAX {
                    let cnt = self.counts[old_id as usize] as usize;
                    cur_esum += contrib[cnt - 1] - contrib[cnt];
                    self.counts[old_id as usize] = (cnt - 1) as u16;
                }
            }

            self.ring[ring_pos] = new_id;
            ring_pos += 1;
            if ring_pos == wk {
                ring_pos = 0;
            }

            if new_id != u32::MAX {
                let cnt = self.counts[new_id as usize] as usize;
                if cnt == 0 {
                    touched.push(new_id);
                }
                cur_esum += contrib[cnt + 1] - contrib[cnt];
                self.counts[new_id as usize] = (cnt + 1) as u16;
            }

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
        let mut valid = 0usize;
        let mut total = 0usize;
        let mut touched = Vec::with_capacity(seq.len());

        for &b in seq {
            let c = BASE_TO_2BIT[b as usize];
            if c < 4 {
                kmer = ((kmer << 2) | c as usize) & mask;
                valid += 1;
                if valid >= k {
                    if self.counts[kmer] == 0 {
                        touched.push(kmer as u32);
                    }
                    self.counts[kmer] += 1;
                    total += 1;
                }
            } else {
                kmer = 0;
                valid = 0;
            }
        }

        if total <= 1 {
            for id in touched {
                self.counts[id as usize] = 0;
            }
            return 0.0;
        }

        let tf = total as f64;
        let mut ent = 0.0f64;
        for &id in &touched {
            let c = self.counts[id as usize] as f64;
            let p = c / tf;
            ent -= p * p.ln();
            self.counts[id as usize] = 0;
        }
        let max_ent = (total.min(cfg.num_kmers) as f64).ln();
        if max_ent > 0.0 {
            (ent / max_ent).clamp(0.0, 1.0)
        } else {
            0.0
        }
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

/// Parameters controlling paired-end overlap detection.
#[derive(Debug, Clone, Copy)]
pub struct OverlapParams {
    pub min_overlap: usize,
    pub min_insert: usize,
    pub max_mismatch_ratio: f64,
    pub max_mismatches: usize,
    /// Minimum score margin over the second-best candidate alignment.
    pub min_margin: i32,
    pub qin: u8,
}

impl OverlapParams {
    pub fn default_merge() -> Self {
        Self {
            min_overlap: 12,
            min_insert: 35,
            max_mismatch_ratio: 0.12,
            max_mismatches: 15,
            min_margin: 2,
            qin: 33,
        }
    }

    pub fn strict_merge() -> Self {
        Self {
            min_overlap: 14,
            min_insert: 35,
            max_mismatch_ratio: 0.08,
            max_mismatches: 8,
            min_margin: 4,
            qin: 33,
        }
    }

    pub fn vstrict_merge() -> Self {
        Self {
            min_overlap: 16,
            min_insert: 35,
            max_mismatch_ratio: 0.05,
            max_mismatches: 5,
            min_margin: 6,
            qin: 33,
        }
    }

    pub fn loose_merge() -> Self {
        Self {
            min_overlap: 8,
            min_insert: 20,
            max_mismatch_ratio: 0.20,
            max_mismatches: 20,
            min_margin: 1,
            qin: 33,
        }
    }

    pub fn tbo_default() -> Self {
        Self {
            min_overlap: 14,
            min_insert: 14,
            max_mismatch_ratio: 0.08,
            max_mismatches: 4,
            min_margin: 5,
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

    let mut best_score = i32::MIN;
    let mut second_score = i32::MIN;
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
        let max_mm = ((ov_len as f64) * params.max_mismatch_ratio)
            .floor()
            .min(params.max_mismatches as f64) as usize;

        let s1 = &r1[r1_start..r1_start + ov_len];
        let s2 = &r2_rc[r2_start..r2_start + ov_len];

        let mut mm = 0usize;
        let mut ns = 0usize;
        let mut bad_q_pen = 0i32;
        let mut exceeded = false;

        for idx in 0..ov_len {
            let b1 = unsafe { *s1.get_unchecked(idx) };
            let b2 = unsafe { *s2.get_unchecked(idx) };
            if b1 == b2 {
                if b1 == b'N' || b1 == b'n' {
                    ns += 1;
                }
            } else if b1 == b'N' || b1 == b'n' || b2 == b'N' || b2 == b'n' {
                ns += 1;
            } else {
                mm += 1;
                if mm > max_mm {
                    exceeded = true;
                    break;
                }
                let q1v = unsafe { *q1.get_unchecked(r1_start + idx) }.saturating_sub(params.qin) as i32;
                let q2v = unsafe { *q2_rc.get_unchecked(r2_start + idx) }.saturating_sub(params.qin) as i32;
                bad_q_pen += q1v.min(q2v).max(2);
            }
        }
        if exceeded {
            continue;
        }
        let good = ov_len.saturating_sub(mm + ns);
        if good < params.min_overlap.min(ov_len) / 2 + 1 {
            continue;
        }
        // Score rewards matching bases and penalizes mismatches (especially high-quality mismatches).
        let score = (good as i32) * 2 - (mm as i32) * 6 - bad_q_pen / 5;
        if score > best_score {
            second_score = best_score;
            best_score = score;
            best_hit = Some(OverlapHit {
                insert_len: ins,
                r1_start,
                r2_rc_start: r2_start,
                overlap_len: ov_len,
                mismatches: mm,
            });
        } else if score > second_score {
            second_score = score;
        }
    }

    let hit = best_hit?;
    let min_req_score = if readthrough_only {
        (params.min_overlap as i32) * 2 - 4
    } else {
        params.min_overlap as i32
    };
    if best_score < min_req_score {
        return None;
    }
    if second_score != i32::MIN && (best_score - second_score) < params.min_margin {
        return None;
    }
    Some(hit)
}
