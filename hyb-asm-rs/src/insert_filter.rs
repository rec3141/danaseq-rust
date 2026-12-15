//! Polypolish empirical insert-size distribution filter and `1/N` fractional weighting.

use crate::align::{CompactAlnMeta, FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_READ2, FLAG_REVERSE};

/// Fixed-point weight scale (`1.0 == 1000`).
pub const WEIGHT_SCALE: u32 = 1000;

/// Summary metrics reported by the Polypolish insert-size filter.
#[derive(Clone, Debug, Default)]
pub struct FilterSummary {
    pub insert_filter_enabled: bool,
    pub unique_concordant_pairs: u64,
    pub insert_low: u32,
    pub insert_high: u32,
    pub insert_median: u32,
    pub alignments_total: u64,
    pub alignments_kept: u64,
    pub alignments_discarded: u64,
    pub pairs_filtered_to_concordant: u64,
}

/// Computes FR inward insert size for two alignments on the same contig.
/// Returns `None` if alignments are on different contigs, same strand, or RF-inverted.
#[inline]
pub fn concordant_fr_insert(a: &CompactAlnMeta, b: &CompactAlnMeta) -> Option<u32> {
    if a.contig_idx != b.contig_idx {
        return None;
    }
    let a_rev = (a.flag & FLAG_REVERSE) != 0;
    let b_rev = (b.flag & FLAG_REVERSE) != 0;
    if a_rev == b_rev {
        return None;
    }
    let (fwd, rev) = if !a_rev { (a, b) } else { (b, a) };
    // Standard FR: forward read starts at or before reverse read (small tolerance for full-overlap fragments).
    if fwd.pos > rev.ref_end || fwd.pos > rev.pos.saturating_add(15) {
        return None;
    }
    if rev.ref_end.saturating_add(15) < fwd.ref_end {
        return None;
    }
    let start = fwd.pos.min(rev.pos);
    let end = rev.ref_end.max(fwd.ref_end);
    let ins = end.saturating_sub(start);
    if ins == 0 {
        None
    } else {
        Some(ins)
    }
}

/// Computes per-alignment fixed-point weights (`0` = discarded, `1..=1000` = `1/N` fractional weight).
///
/// Sorts `metas` in place by `qname_hash`. Returns `(weights_by_aln_idx, summary)`.
pub fn compute_alignment_weights(
    metas: &mut [CompactAlnMeta],
    total_alns: usize,
    insert_filter: bool,
    low_percentile: f64,
    high_percentile: f64,
    max_indel: usize,
) -> (Vec<u16>, FilterSummary) {
    let mut weights = vec![0u16; total_alns];
    let mut summary = FilterSummary {
        insert_filter_enabled: insert_filter,
        alignments_total: total_alns as u64,
        ..Default::default()
    };
    if metas.is_empty() {
        return (weights, summary);
    }

    metas.sort_unstable_by_key(|m| m.qname_hash);

    // Step 1: Estimate empirical concordant insert-size bounds from uniquely mapped pairs.
    let mut unique_inserts: Vec<u32> = Vec::new();
    if insert_filter {
        let mut i = 0usize;
        while i < metas.len() {
            let h = metas[i].qname_hash;
            let mut j = i + 1;
            while j < metas.len() && metas[j].qname_hash == h {
                j += 1;
            }
            if j - i == 2 {
                let m0 = &metas[i];
                let m1 = &metas[i + 1];
                let paired = (m0.flag & FLAG_PAIRED) != 0 && (m1.flag & FLAG_PAIRED) != 0;
                let diff_mates = ((m0.flag & FLAG_READ2) != 0) != ((m1.flag & FLAG_READ2) != 0);
                if paired && diff_mates {
                    if let Some(ins) = concordant_fr_insert(m0, m1) {
                        if ins <= 20_000 {
                            unique_inserts.push(ins);
                        }
                    }
                }
            }
            i = j;
        }
    }

    let bounds: Option<(u32, u32)> = if insert_filter && !unique_inserts.is_empty() {
        unique_inserts.sort_unstable();
        let n = unique_inserts.len();
        summary.unique_concordant_pairs = n as u64;
        let lo_idx = ((n as f64) * (low_percentile / 100.0)).floor() as usize;
        let hi_idx = ((n as f64) * (high_percentile / 100.0)).ceil() as usize;
        let raw_lo = unique_inserts[lo_idx.min(n - 1)];
        let raw_hi = unique_inserts[hi_idx.min(n - 1)];
        summary.insert_median = unique_inserts[n / 2];

        // Pad tight distributions (e.g. narrow simulated inserts) so real indels stay inside bounds.
        let pad = (max_indel as u32).max(15);
        let (lo, hi) = if raw_hi.saturating_sub(raw_lo) < 4 * pad {
            (raw_lo.saturating_sub(pad).max(1), raw_hi.saturating_add(pad))
        } else {
            (raw_lo.saturating_sub(5).max(1), raw_hi.saturating_add(5))
        };
        summary.insert_low = lo;
        summary.insert_high = hi;
        Some((lo, hi))
    } else {
        None
    };

    // Step 2: Filter per read-pair group and assign Polypolish 1/N fractional weights.
    let mut r1_buf: Vec<CompactAlnMeta> = Vec::with_capacity(8);
    let mut r2_buf: Vec<CompactAlnMeta> = Vec::with_capacity(8);
    let mut keep_r1: Vec<bool> = Vec::with_capacity(8);
    let mut keep_r2: Vec<bool> = Vec::with_capacity(8);

    let mut i = 0usize;
    while i < metas.len() {
        let h = metas[i].qname_hash;
        let mut j = i + 1;
        while j < metas.len() && metas[j].qname_hash == h {
            j += 1;
        }
        let group = &metas[i..j];
        let any_paired = group.iter().any(|m| (m.flag & FLAG_PAIRED) != 0);

        if !any_paired || bounds.is_none() {
            // Unpaired reads or insert filter disabled: keep all valid alignments with 1/N weight per mate.
            r1_buf.clear();
            r2_buf.clear();
            for &m in group {
                if (m.flag & FLAG_READ2) != 0 {
                    r2_buf.push(m);
                } else {
                    r1_buf.push(m);
                }
            }
            assign_uniform_weights(&r1_buf, &mut weights, &mut summary);
            assign_uniform_weights(&r2_buf, &mut weights, &mut summary);
            i = j;
            continue;
        }

        let (lo, hi) = bounds.unwrap();
        r1_buf.clear();
        r2_buf.clear();
        for &m in group {
            if (m.flag & FLAG_READ2) != 0 {
                r2_buf.push(m);
            } else {
                r1_buf.push(m);
            }
        }

        if !r1_buf.is_empty() && !r2_buf.is_empty() {
            let mut conc_pairs: Vec<(usize, usize, i32)> = Vec::new();
            let mut best_pair_as = i32::MIN;
            for (a_i, a) in r1_buf.iter().enumerate() {
                for (b_i, b) in r2_buf.iter().enumerate() {
                    if let Some(ins) = concordant_fr_insert(a, b) {
                        if ins >= lo && ins <= hi {
                            let pas = if a.as_score != i32::MIN && b.as_score != i32::MIN {
                                a.as_score.saturating_add(b.as_score)
                            } else {
                                i32::MIN
                            };
                            if pas > best_pair_as {
                                best_pair_as = pas;
                            }
                            conc_pairs.push((a_i, b_i, pas));
                        }
                    }
                }
            }
            if !conc_pairs.is_empty() {
                keep_r1.clear();
                keep_r1.resize(r1_buf.len(), false);
                keep_r2.clear();
                keep_r2.resize(r2_buf.len(), false);

                // Exact Polypolish 1/N allocation across all valid concordant placements
                // (discarding clearly suboptimal junk secondary alignments < 85% of best pair score).
                let min_pair_as = if best_pair_as > 0 {
                    ((best_pair_as as f64) * 0.85).floor() as i32
                } else {
                    i32::MIN
                };
                for &(a_i, b_i, pas) in &conc_pairs {
                    if best_pair_as != i32::MIN && pas != i32::MIN && pas < min_pair_as {
                        continue;
                    }
                    keep_r1[a_i] = true;
                    keep_r2[b_i] = true;
                }

                let n1 = keep_r1.iter().filter(|&&k| k).count();
                let n2 = keep_r2.iter().filter(|&&k| k).count();
                if n1 < r1_buf.len() || n2 < r2_buf.len() {
                    summary.pairs_filtered_to_concordant += 1;
                }
                let w1 = if n1 > 0 {
                    ((WEIGHT_SCALE + (n1 as u32) / 2) / (n1 as u32)).max(1) as u16
                } else {
                    0
                };
                let w2 = if n2 > 0 {
                    ((WEIGHT_SCALE + (n2 as u32) / 2) / (n2 as u32)).max(1) as u16
                } else {
                    0
                };
                for (a, &k) in r1_buf.iter().zip(keep_r1.iter()) {
                    if k {
                        weights[a.aln_idx as usize] = w1;
                        summary.alignments_kept += 1;
                    } else {
                        summary.alignments_discarded += 1;
                    }
                }
                for (b, &k) in r2_buf.iter().zip(keep_r2.iter()) {
                    if k {
                        weights[b.aln_idx as usize] = w2;
                        summary.alignments_kept += 1;
                    } else {
                        summary.alignments_discarded += 1;
                    }
                }
            } else if r1_buf.len() == 1
                && r2_buf.len() == 1
                && r1_buf[0].contig_idx != r2_buf[0].contig_idx
            {
                // Both mates map uniquely to different contigs (e.g., spanning a contig break):
                // retain both unique alignments to preserve depth near contig ends.
                weights[r1_buf[0].aln_idx as usize] = WEIGHT_SCALE as u16;
                weights[r2_buf[0].aln_idx as usize] = WEIGHT_SCALE as u16;
                summary.alignments_kept += 2;
            } else {
                // Both mates mapped, zero concordant pairs -> discard all discordant placements.
                summary.alignments_discarded += (r1_buf.len() + r2_buf.len()) as u64;
            }
        } else {
            // Single mapped mate: retain only if uniquely mapped and mate is genuinely unmapped.
            let single = if !r1_buf.is_empty() { &r1_buf } else { &r2_buf };
            if single.len() == 1 && (single[0].flag & FLAG_MATE_UNMAPPED) != 0 {
                weights[single[0].aln_idx as usize] = WEIGHT_SCALE as u16;
                summary.alignments_kept += 1;
            } else {
                summary.alignments_discarded += single.len() as u64;
            }
        }

        i = j;
    }

    (weights, summary)
}

fn assign_uniform_weights(
    alns: &[CompactAlnMeta],
    weights: &mut [u16],
    summary: &mut FilterSummary,
) {
    if alns.is_empty() {
        return;
    }
    let n = alns.len() as u32;
    let w = ((WEIGHT_SCALE + n / 2) / n).max(1) as u16;
    for a in alns {
        weights[a.aln_idx as usize] = w;
        summary.alignments_kept += 1;
    }
}
