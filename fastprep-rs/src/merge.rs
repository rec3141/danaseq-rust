//! Ungapped paired-end overlap alignment, consensus base/Q recalibration, and TBO adapter detection.

use crate::fastq::{comp_base, FastqRecord};

/// Parameters controlling paired-end overlap detection and merging.
#[derive(Clone, Copy, Debug)]
pub struct MergeConfig {
    pub min_overlap: usize,
    pub max_mismatch_rate: f64,
    pub max_mismatches: usize,
    /// Minimum score gap between the best and second-best overlap to accept a merge.
    pub min_score_margin: f64,
}

impl Default for MergeConfig {
    fn default() -> Self {
        Self {
            min_overlap: 12,
            max_mismatch_rate: 0.10,
            max_mismatches: 15,
            min_score_margin: 6.0,
        }
    }
}

/// Detected best overlap alignment between R1 and revcomp(R2).
#[derive(Clone, Copy, Debug)]
pub struct OverlapHit {
    /// Fragment insert length (biological bases spanned by R1 + R2).
    pub insert_size: usize,
}

/// Count differing bytes in two 8-byte words without branching or cross-byte carries.
#[inline(always)]
fn count_diff_bytes_u64(a: u64, b: u64) -> usize {
    let diff = a ^ b;
    if diff == 0 {
        return 0;
    }
    let d1 = (diff | (diff >> 4)) & 0x0f0f_0f0f_0f0f_0f0f;
    let d2 = (d1 | (d1 >> 2)) & 0x0303_0303_0303_0303;
    let d3 = (d2 | (d2 >> 1)) & 0x0101_0101_0101_0101;
    d3.count_ones() as usize
}

/// Fast mismatch count on slices guaranteed to contain no `'N'` bytes, using 8-byte SWAR loads.
#[inline(always)]
fn count_mismatches_no_n(a: &[u8], b: &[u8], max_mm: usize) -> Option<usize> {
    let len = a.len();
    let mut mm = 0usize;
    let mut i = 0usize;
    let pa = a.as_ptr();
    let pb = b.as_ptr();

    while i + 8 <= len {
        let wa = unsafe { (pa.add(i) as *const u64).read_unaligned() };
        let wb = unsafe { (pb.add(i) as *const u64).read_unaligned() };
        mm += count_diff_bytes_u64(wa, wb);
        if mm > max_mm {
            return None;
        }
        i += 8;
    }
    while i < len {
        if unsafe { *pa.add(i) != *pb.add(i) } {
            mm += 1;
            if mm > max_mm {
                return None;
            }
        }
        i += 1;
    }
    Some(mm)
}

/// Find the best unambiguous ungapped overlap between `r1` and `r2` within `[min_ins, max_ins]`.
fn find_best_overlap_range(
    r1: &[u8],
    r2: &[u8],
    cfg: &MergeConfig,
    min_ins: usize,
    max_ins: usize,
) -> Option<OverlapHit> {
    let l1 = r1.len();
    let l2 = r2.len();
    if l1 < cfg.min_overlap || l2 < cfg.min_overlap || min_ins > max_ins {
        return None;
    }

    // Reverse-complement R2 into a stack/local buffer and detect any 'N' bases once.
    let has_n1 = r1.contains(&b'N');
    let mut has_n2 = false;
    let mut r2_rc = [0u8; 512];
    let r2_rc_vec: Vec<u8>;
    let rc_slice: &[u8] = if l2 <= r2_rc.len() {
        for (i, &b) in r2.iter().rev().enumerate() {
            let c = comp_base(b);
            if c == b'N' {
                has_n2 = true;
            }
            r2_rc[i] = c;
        }
        &r2_rc[..l2]
    } else {
        r2_rc_vec = r2
            .iter()
            .rev()
            .map(|&b| {
                let c = comp_base(b);
                if c == b'N' {
                    has_n2 = true;
                }
                c
            })
            .collect();
        &r2_rc_vec
    };
    let no_n = !has_n1 && !has_n2;

    let mut best_score = f64::NEG_INFINITY;
    let mut second_score = f64::NEG_INFINITY;
    let mut best_hit: Option<OverlapHit> = None;

    for ins in min_ins..=max_ins {
        let off = (ins as isize) - (l2 as isize);
        let s1 = off.max(0) as usize;
        let s2 = (-off).max(0) as usize;
        let ov_len = (l1 - s1).min(l2 - s2);
        if ov_len < cfg.min_overlap {
            continue;
        }

        let max_mm = (((ov_len as f64) * cfg.max_mismatch_rate).floor() as usize)
            .min(cfg.max_mismatches);

        let a = &r1[s1..s1 + ov_len];
        let b = &rc_slice[s2..s2 + ov_len];

        let (mm, compared) = if no_n {
            match count_mismatches_no_n(a, b, max_mm) {
                Some(m) => (m, ov_len),
                None => continue,
            }
        } else {
            let mut mm = 0usize;
            let mut n_ambig = 0usize;
            let mut aborted = false;
            for j in 0..ov_len {
                let b1 = unsafe { *a.get_unchecked(j) };
                let b2 = unsafe { *b.get_unchecked(j) };
                if b1 == b'N' || b2 == b'N' {
                    n_ambig += 1;
                } else if b1 != b2 {
                    mm += 1;
                    if mm > max_mm {
                        aborted = true;
                        break;
                    }
                }
            }
            if aborted {
                continue;
            }
            (mm, ov_len - n_ambig)
        };

        if compared < cfg.min_overlap {
            continue;
        }
        if (mm as f64) / (compared as f64) > cfg.max_mismatch_rate {
            continue;
        }

        let matches = compared - mm;
        // Reward longer matching overlaps and penalize mismatches strongly.
        let score = (matches as f64) - 4.0 * (mm as f64);
        if score > best_score {
            second_score = best_score;
            best_score = score;
            best_hit = Some(OverlapHit { insert_size: ins });
        } else if score > second_score {
            second_score = score;
        }
    }

    let hit = best_hit?;
    // Reject ambiguous repeat overlaps where a competing offset scores nearly as well.
    if second_score.is_finite() && (best_score - second_score) < cfg.min_score_margin {
        return None;
    }
    Some(hit)
}

/// Find the best unambiguous ungapped overlap between `r1` and `r2`.
///
/// Handles both standard overlaps (`insert_size >= max(len1, len2)`) and read-through
/// overlaps (`insert_size < max(len1, len2)` where 3' ends extend into adapters).
pub fn find_best_overlap(
    r1: &[u8],
    r2: &[u8],
    cfg: &MergeConfig,
) -> Option<OverlapHit> {
    let min_ins = cfg.min_overlap;
    let max_ins = r1.len().saturating_add(r2.len()).saturating_sub(cfg.min_overlap);
    find_best_overlap_range(r1, r2, cfg, min_ins, max_ins)
}

/// Detect paired-end read-through overlap for `tbo` (trim-by-overlap) adapter trimming.
///
/// Uses full-range overlap scoring so a genuine longer non-read-through overlap prevents
/// spurious short read-through trims; returns `Some(insert_size)` only when the globally
/// best unambiguous overlap is strictly shorter than at least one mate.
pub fn detect_tbo_insert_size(r1: &[u8], r2: &[u8]) -> Option<usize> {
    let tbo_cfg = MergeConfig {
        min_overlap: 18,
        max_mismatch_rate: 0.06,
        max_mismatches: 5,
        min_score_margin: 8.0,
    };
    let hit = find_best_overlap(r1, r2, &tbo_cfg)?;
    if hit.insert_size < r1.len() || hit.insert_size < r2.len() {
        Some(hit.insert_size)
    } else {
        None
    }
}

/// Attempt to merge an overlapping read pair into a single consensus FASTQ record.
///
/// Uses Bayesian-style Phred quality recalibration in the overlap region:
/// - Concordant bases (`b1 == b2`): `Q_merged = min(41, q1 + q2)`
/// - Discordant bases (`b1 != b2`): choose higher-Q base with `Q_merged = max(2, |q1 - q2|)`
///   (or `'N'` with `Q2` on exact tie)
/// - Read-through overhangs (`insert_size < len1` or `insert_size < len2`) are trimmed cleanly.
pub fn merge_pair(
    r1: &FastqRecord,
    r2: &FastqRecord,
    cfg: &MergeConfig,
) -> Option<(FastqRecord, usize)> {
    let hit = find_best_overlap(&r1.seq, &r2.seq, cfg)?;
    let l1 = r1.seq.len();
    let l2 = r2.seq.len();
    let ins = hit.insert_size;

    let mut seq = Vec::with_capacity(ins);
    let mut qual = Vec::with_capacity(ins);

    // Fragment coordinates:
    //   R1 covers [0, l1)
    //   revcomp(R2) covers [ins - l2, ins)
    //   Output covers [0, ins)
    let r2_frag_start = (ins as isize) - (l2 as isize);

    for pos in 0..ins {
        let in_r1 = pos < l1;
        let r2_rc_idx = (pos as isize) - r2_frag_start;
        let in_r2 = r2_rc_idx >= 0 && (r2_rc_idx as usize) < l2;

        match (in_r1, in_r2) {
            (true, false) => {
                seq.push(r1.seq[pos]);
                qual.push(r1.qual[pos]);
            }
            (false, true) => {
                let r2_orig = l2 - 1 - (r2_rc_idx as usize);
                seq.push(comp_base(r2.seq[r2_orig]));
                qual.push(r2.qual[r2_orig]);
            }
            (true, true) => {
                let b1 = r1.seq[pos];
                let q1 = r1.qual[pos].saturating_sub(33);
                let r2_orig = l2 - 1 - (r2_rc_idx as usize);
                let b2 = comp_base(r2.seq[r2_orig]);
                let q2 = r2.qual[r2_orig].saturating_sub(33);

                let (cb, cq) = consensus_base(b1, q1, b2, q2);
                seq.push(cb);
                qual.push(cq + 33);
            }
            (false, false) => unreachable!(),
        }
    }

    Some((
        FastqRecord {
            header: r1.header.clone(),
            seq,
            qual,
        },
        ins,
    ))
}

#[inline]
fn consensus_base(b1: u8, q1: u8, b2: u8, q2: u8) -> (u8, u8) {
    if b1 == b2 {
        if b1 == b'N' {
            (b'N', 2)
        } else {
            (b1, q1.saturating_add(q2).min(41))
        }
    } else if b1 == b'N' {
        (b2, q2)
    } else if b2 == b'N' {
        (b1, q1)
    } else if q1 > q2 {
        (b1, (q1 - q2).max(2))
    } else if q2 > q1 {
        (b2, (q2 - q1).max(2))
    } else {
        (b'N', 2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq::revcomp;

    #[test]
    fn test_standard_overlap_merge_and_q_recalibration() {
        // 180 bp true fragment, 120 bp R1 + 120 bp R2 -> 60 bp overlap
        let frag = b"CGTACGTTAGCGATCGATTCGATCGATCGTTAGCTAGCATCGATCGTAGCTAGCTAGCAT\
                     GCTAGCATGCATGCTAGCATCGATCGATCGTTAGCGATCGTAGCTAGCTAGCATGCATGC\
                     TTAGCGATCGATCGTAGCTAGCATGCATGCTAGCATCGATCGTTAGCGATCGTAGCTAGC";
        assert_eq!(frag.len(), 180);

        let r1_seq = frag[..120].to_vec();
        let mut r2_seq = revcomp(&frag[60..180]);
        let mut r1_qual = vec![b'5'; 120]; // Q20
        let mut r2_qual = vec![b'5'; 120]; // Q20

        // Inject a sequencing error at fragment pos 80 (r1[80]) with lower Q in R1 than R2
        let mut r1_err = r1_seq.clone();
        r1_err[80] = if r1_err[80] == b'A' { b'T' } else { b'A' };
        r1_qual[80] = 33 + 10; // Q10
        // Corresponding position in r2_orig is 120 - 1 - (80 - 60) = 99
        r2_qual[99] = 33 + 35; // Q35
        // Verify r2_seq wasn't altered
        let _ = &mut r2_seq;

        let r1 = FastqRecord { header: b"frag1".to_vec(), seq: r1_err, qual: r1_qual };
        let r2 = FastqRecord { header: b"frag1".to_vec(), seq: r2_seq, qual: r2_qual };

        let (merged, ins) = merge_pair(&r1, &r2, &MergeConfig::default()).expect("should merge");
        assert_eq!(ins, 180);
        assert_eq!(merged.seq.as_slice(), frag);
        // Concordant overlap base boosted to Q40 (20 + 20)
        assert_eq!(merged.qual[70] - 33, 40);
        // Discordant base resolved to R2's correct base with recalibrated Q = 35 - 10 = 25
        assert_eq!(merged.qual[80] - 33, 25);
    }

    #[test]
    fn test_readthrough_tbo_detection_and_merge() {
        // 80 bp insert read by 110 bp R1 and 110 bp R2 (30 bp adapter overhang each)
        let insert = b"GCTAGCATGCATGCTAGCATCGATCGATCGTTAGCGATCGTAGCTAGCTAGCATGCATGCTTAGCGATCGATCGTAGCTA";
        assert_eq!(insert.len(), 80);
        let mut r1_seq = insert.to_vec();
        r1_seq.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAG");
        let mut r2_seq = revcomp(insert);
        r2_seq.extend_from_slice(b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAG");

        assert_eq!(detect_tbo_insert_size(&r1_seq, &r2_seq), Some(80));

        let r1 = FastqRecord { header: b"short".to_vec(), seq: r1_seq, qual: vec![b'E'; 110] };
        let r2 = FastqRecord { header: b"short".to_vec(), seq: r2_seq, qual: vec![b'E'; 110] };
        let (merged, ins) = merge_pair(&r1, &r2, &MergeConfig::default()).expect("should merge");
        assert_eq!(ins, 80);
        assert_eq!(merged.seq.as_slice(), insert);
    }
}
