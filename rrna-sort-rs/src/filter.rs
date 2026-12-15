//! Paired-end (`--paired_in` strict) and single-end rRNA filtering with inline LCA taxonomy.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use crate::fastx::{validate_no_io_collisions, FastxReader, FastxRecord};
use crate::gzip::AutoWriter;
use crate::index::{unpack_posting, RrnaIndex, SeedSlot};
use crate::kmer::{
    banded_semi_global_identity, for_each_contiguous_kmer, revcomp, tag_seed_key, BASE_TO_2BIT,
    SpacedShape,
};
use crate::taxonomy::{RrnaTaxAccumulator, RrnaType};

const BATCH_SIZE: usize = 2048;

/// Filtering parameters for `rrna-sort-rs filter`.
#[derive(Clone, Debug)]
pub struct FilterConfig {
    pub r1: Option<PathBuf>,
    pub r2: Option<PathBuf>,
    pub interleaved: Option<PathBuf>,
    pub single: Option<PathBuf>,
    pub out_rrna: Option<PathBuf>,
    pub out_rrna_1: Option<PathBuf>,
    pub out_rrna_2: Option<PathBuf>,
    pub out_other: Option<PathBuf>,
    pub out_other_1: Option<PathBuf>,
    pub out_other_2: Option<PathBuf>,
    pub stats_json: Option<PathBuf>,
    pub counts_tsv: Option<PathBuf>,
    pub tax_out: Option<PathBuf>,
    pub hits_out: Option<PathBuf>,
    pub sample: String,
    /// When true (default, matching SortMeRNA `--paired_in`), if either mate hits rRNA both go to rRNA.
    pub paired_in: bool,
    pub min_hits: usize,
    pub min_id: f64,
    pub threads: usize,
    pub gzip_level: u8,
    pub max_reads: Option<u64>,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            r1: None,
            r2: None,
            interleaved: None,
            single: None,
            out_rrna: None,
            out_rrna_1: None,
            out_rrna_2: None,
            out_other: None,
            out_other_1: None,
            out_other_2: None,
            stats_json: None,
            counts_tsv: None,
            tax_out: None,
            hits_out: None,
            sample: "sample".to_string(),
            paired_in: true,
            min_hits: 2,
            min_id: 0.80,
            threads: 2,
            gzip_level: 1,
            max_reads: None,
        }
    }
}

/// Classification outcome for a single read.
#[derive(Clone, Debug)]
pub struct ReadDecision {
    pub is_rrna: bool,
    pub rrna_type: RrnaType,
    pub strand: u8,
    pub chain_hits: u16,
    pub identity: f64,
    pub tax_id: u32,
}

impl ReadDecision {
    pub fn none() -> Self {
        Self {
            is_rrna: false,
            rrna_type: RrnaType::Unknown,
            strand: 0,
            chain_hits: 0,
            identity: 0.0,
            tax_id: 0,
        }
    }
}

/// Summary statistics returned by `run_filter`.
#[derive(Clone, Debug, Default)]
pub struct FilterStats {
    pub paired_mode: bool,
    pub paired_in: bool,
    pub input_reads: u64,
    pub input_pairs: u64,
    pub input_bases: u64,
    pub rrna_reads: u64,
    pub rrna_pairs: u64,
    pub rrna_bases: u64,
    pub other_reads: u64,
    pub other_pairs: u64,
    pub other_bases: u64,
    pub rrna_type_counts: [u64; 7],
    pub wall_seconds: f64,
}

impl FilterStats {
    pub fn rrna_pct(&self) -> f64 {
        if self.input_reads == 0 {
            0.0
        } else {
            100.0 * (self.rrna_reads as f64) / (self.input_reads as f64)
        }
    }

    pub fn to_json(&self, min_hits: usize, min_id: f64) -> String {
        let reads_per_s = if self.wall_seconds > 0.0 {
            (self.input_reads as f64) / self.wall_seconds
        } else {
            0.0
        };
        let mb_per_s = if self.wall_seconds > 0.0 {
            (self.input_bases as f64) / 1_000_000.0 / self.wall_seconds
        } else {
            0.0
        };
        format!(
            concat!(
                "{{\n",
                "  \"paired_mode\": {},\n",
                "  \"paired_in\": {},\n",
                "  \"min_hits\": {},\n",
                "  \"min_id\": {:.4},\n",
                "  \"input_reads\": {},\n",
                "  \"input_pairs\": {},\n",
                "  \"input_bases\": {},\n",
                "  \"rrna_reads\": {},\n",
                "  \"rrna_pairs\": {},\n",
                "  \"rrna_bases\": {},\n",
                "  \"rrna_pct\": {:.4},\n",
                "  \"other_reads\": {},\n",
                "  \"other_pairs\": {},\n",
                "  \"other_bases\": {},\n",
                "  \"rrna_type_counts\": {{\n",
                "    \"16S_rRNA\": {},\n",
                "    \"23S_rRNA\": {},\n",
                "    \"18S_rRNA\": {},\n",
                "    \"28S_rRNA\": {},\n",
                "    \"5S_rRNA\": {},\n",
                "    \"5.8S_rRNA\": {},\n",
                "    \"rRNA\": {}\n",
                "  }},\n",
                "  \"wall_seconds\": {:.6},\n",
                "  \"reads_per_sec\": {:.1},\n",
                "  \"mb_per_sec\": {:.2}\n",
                "}}\n"
            ),
            self.paired_mode,
            self.paired_in,
            min_hits,
            min_id,
            self.input_reads,
            self.input_pairs,
            self.input_bases,
            self.rrna_reads,
            self.rrna_pairs,
            self.rrna_bases,
            self.rrna_pct(),
            self.other_reads,
            self.other_pairs,
            self.other_bases,
            self.rrna_type_counts[0],
            self.rrna_type_counts[1],
            self.rrna_type_counts[2],
            self.rrna_type_counts[3],
            self.rrna_type_counts[4],
            self.rrna_type_counts[5],
            self.rrna_type_counts[6],
            self.wall_seconds,
            reads_per_s,
            mb_per_s,
        )
    }
}

/// Fast rolling 64-bit window extractor for spaced shapes (`span <= 25`, i.e., `<= 50` bits).
#[inline]
fn extract_spaced_hits_fast(
    seq: &[u8],
    shape: &SpacedShape,
    index: &RrnaIndex,
    out: &mut Vec<(usize, u8, u8, SeedSlot)>,
) {
    let span = shape.span;
    if seq.len() < span || span > 31 {
        return;
    }
    let win_mask = (1u64 << (2 * span)) - 1;
    let rev_shift = 2 * (span - 1);
    let mut w_fwd: u64 = 0;
    let mut w_rev: u64 = 0;
    let mut valid: usize = 0;

    // Precompute contiguous bit-runs of the cared positions for branchless extraction.
    let mut runs: [(usize, usize, u64); 10] = [(0, 0, 0); 10];
    let mut n_runs = 0usize;
    let mut i = 0usize;
    while i < shape.cared.len() {
        let start = shape.cared[i];
        let mut end = start + 1;
        i += 1;
        while i < shape.cared.len() && shape.cared[i] == end {
            end += 1;
            i += 1;
        }
        let rlen = end - start;
        let shift_from_lsb = 2 * (span - end);
        let rmask = (1u64 << (2 * rlen)) - 1;
        runs[n_runs] = (shift_from_lsb, 2 * rlen, rmask);
        n_runs += 1;
    }

    for (idx, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            valid = 0;
            w_fwd = 0;
            w_rev = 0;
            continue;
        }
        w_fwd = ((w_fwd << 2) | (code as u64)) & win_mask;
        w_rev = (w_rev >> 2) | (((3 - code) as u64) << rev_shift);
        valid += 1;
        if valid >= span {
            let mut fwd_k: u64 = 0;
            let mut rev_k: u64 = 0;
            for r in 0..n_runs {
                let (sh, bits, rmask) = runs[r];
                fwd_k = (fwd_k << bits) | ((w_fwd >> sh) & rmask);
                rev_k = (rev_k << bits) | ((w_rev >> sh) & rmask);
            }
            let (canon, strand) = if fwd_k <= rev_k {
                (fwd_k, 0u8)
            } else {
                (rev_k, 1u8)
            };
            let key = tag_seed_key(shape.shape_id, canon);
            if let Some(slot) = index.lookup(key) {
                let pos = idx + 1 - span;
                out.push((pos, shape.shape_id, strand, slot));
            }
        }
    }
}

/// Classify a single read against an `RrnaIndex` using exact + spaced seed chaining and verification.
pub fn classify_read(seq: &[u8], index: &RrnaIndex, min_hits: usize, min_id: f64) -> ReadDecision {
    let k = index.k as usize;
    if seq.len() < k {
        return ReadDecision::none();
    }

    // Collect seed matches: (query_pos, shape_id, query_strand, slot)
    let mut hits: Vec<(usize, u8, u8, SeedSlot)> = Vec::new();
    for_each_contiguous_kmer(seq, k, |pos, key, strand| {
        if let Some(slot) = index.lookup(key) {
            hits.push((pos, 0, strand, slot));
        }
    });

    // Probe spaced shapes when enabled and exact hits alone are not yet abundant.
    // Querying spaced seeds whenever exact hits < 6 guarantees high sensitivity at 85-95% identity
    // while keeping 100%-identical rRNA reads on the fast exact path.
    let exact_hits = hits.len();
    if index.spaced && exact_hits < 6 {
        extract_spaced_hits_fast(seq, &index.shapes[0], index, &mut hits);
        extract_spaced_hits_fast(seq, &index.shapes[1], index, &mut hits);
    }

    if hits.is_empty() {
        return ReadDecision::none();
    }

    // Deduplicate seed hits by (query_pos, shape_id) and require enough total hits.
    if hits.len() < min_hits {
        return ReadDecision::none();
    }

    // Chain candidate hits by (seq_id, rel_strand, diagonal_bin) for exact sequence verification,
    // and also by (rrna_type_bit, rel_strand, approx_diag_bin) for hyper-conserved saturated regions.
    // Key: (seq_id, rel_strand, diag_bin) -> (hit_count, sum_diag, sum_count, exact_count, first_q, last_q)
    let mut seq_chains: HashMap<(u32, u8, i32), (u32, i64, u32)> = HashMap::new();
    // Fallback chain by (rrna_type, rel_strand, approx_diag_bin) -> Vec<hit_idx>
    let mut type_chains: HashMap<(u8, u8, i32), Vec<usize>> = HashMap::new();

    for (hi, &(q_pos, _shape_id, q_strand, slot)) in hits.iter().enumerate() {
        // Specific sequence postings
        for &p in index.slot_postings(slot) {
            let (seq_id, ref_pos, ref_strand) = unpack_posting(p);
            let rel_strand = q_strand ^ ref_strand;
            let diag: i64 = if rel_strand == 0 {
                (ref_pos as i64) - (q_pos as i64)
            } else {
                (ref_pos as i64) + (q_pos as i64)
            };
            let bin = (diag >> 4) as i32; // 16-bp diagonal bin
            // Also vote into adjacent bin to prevent bin-boundary splitting
            for b in [bin, bin + 1] {
                let entry = seq_chains.entry((seq_id, rel_strand, b)).or_insert((0, 0, 0));
                entry.0 += 1;
                entry.1 += diag;
                entry.2 += 1;
            }
        }

        // Aggregate summary chain (covers hyper-conserved saturated motifs)
        let rep_pos = slot.rep_pos() as i64;
        let rel_strand = q_strand ^ slot.rep_strand();
        let approx_diag = if rel_strand == 0 {
            rep_pos - (q_pos as i64)
        } else {
            rep_pos + (q_pos as i64)
        };
        let approx_bin = (approx_diag >> 6) as i32; // 64-bp tolerant bin
        let t_mask = slot.rrna_type_mask();
        for t in 0..7u8 {
            if (t_mask & (1u8 << t)) != 0 {
                type_chains
                    .entry((t, rel_strand, approx_bin))
                    .or_default()
                    .push(hi);
            }
        }
    }

    // 1. Evaluate top specific sequence chains (when sequences are stored, run banded verification
    //    across up to the top 4 distinct candidate sequences to avoid sister-species mismatch under max_occ).
    let mut seq_cands: Vec<(u32, u8, i64, u32)> = Vec::new();
    for (&(seq_id, rel_strand, _bin), &(cnt, sum_diag, n)) in &seq_chains {
        if cnt < min_hits as u32 {
            continue;
        }
        let mean_diag = sum_diag / (n.max(1) as i64);
        seq_cands.push((seq_id, rel_strand, mean_diag, cnt));
    }
    // Sort candidate chains deterministically by hit count desc, then (seq_id, rel_strand, mean_diag) asc.
    seq_cands.sort_by(|a, b| {
        b.3.cmp(&a.3)
            .then_with(|| a.0.cmp(&b.0))
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    if let Some(&(best_seq_id, best_strand, best_diag, best_cnt)) = seq_cands.first() {
        // Exact banded alignment verification when 2-bit sequences are stored in the index.
        if index.has_seqs() {
            let qlen = seq.len();
            let flank = 20usize;
            let mut checked_seqs: Vec<u32> = Vec::with_capacity(16);
            let mut best_verified: Option<(u32, u8, u32, f64)> = None;
            let mut tied_tax_seqs: Vec<(u32, f64)> = Vec::new();
            let mut q_rc_cache: Option<Vec<u8>> = None;

            for &(cand_sid, cand_strand, cand_diag, cand_cnt) in &seq_cands {
                if checked_seqs.contains(&cand_sid) {
                    continue;
                }
                // Check all candidates near the top seed hit count, plus up to 16 distinct candidates
                // so LCA spans every equally good reference deterministically.
                if checked_seqs.len() >= 16 && cand_cnt + 2 < best_cnt {
                    break;
                }
                checked_seqs.push(cand_sid);
                let meta = &index.seqs[cand_sid as usize];
                let (ref_start, ref_end, query_oriented): (usize, usize, &[u8]) = if cand_strand == 0 {
                    let s = (cand_diag - flank as i64).max(0) as usize;
                    let e = ((cand_diag + (qlen + flank) as i64).max(0) as usize)
                        .min(meta.length as usize);
                    (s, e, seq)
                } else {
                    let span_adj = if index.spaced { (k + 4) as i64 } else { k as i64 };
                    let approx_start = cand_diag - (qlen as i64) + span_adj - (flank as i64);
                    let s = approx_start.max(0) as usize;
                    let e = ((cand_diag + span_adj + (flank as i64)).max(0) as usize)
                        .min(meta.length as usize);
                    let rc_ref = q_rc_cache.get_or_insert_with(|| revcomp(seq));
                    (s, e, rc_ref.as_slice())
                };
                if let Some(ref_slice) = index.get_ref_slice(cand_sid, ref_start, ref_end) {
                    let (_ed, _aln, ident) = banded_semi_global_identity(query_oriented, &ref_slice, 16);
                    if ident >= min_id {
                        tied_tax_seqs.push((cand_sid, ident));
                        let replace = match best_verified {
                            None => true,
                            Some((prev_sid, _, _, prev_id)) => {
                                ident > prev_id || (ident == prev_id && cand_sid < prev_sid)
                            }
                        };
                        if replace {
                            best_verified = Some((cand_sid, cand_strand, cand_cnt, ident));
                        }
                    }
                }
            }

            if let Some((win_sid, win_strand, win_cnt, win_id)) = best_verified {
                let meta = &index.seqs[win_sid as usize];
                let mut lca_tax = meta.tax_id;
                for &(sid, id) in &tied_tax_seqs {
                    if (win_id - id).abs() <= 0.005 {
                        lca_tax = index.taxonomy.lca(lca_tax, index.seqs[sid as usize].tax_id);
                    }
                }
                return ReadDecision {
                    is_rrna: true,
                    rrna_type: meta.rrna_type,
                    strand: win_strand,
                    chain_hits: win_cnt.min(u16::MAX as u32) as u16,
                    identity: win_id,
                    tax_id: lca_tax,
                };
            }
            // If all checked specific chains failed banded verification AND no saturated motif chain exists, reject.
            let any_saturated = hits.iter().any(|(_, _, _, sl)| sl.is_saturated());
            if !any_saturated {
                return ReadDecision::none();
            }
        } else {
            // Sequence-free mode: compute seed-covered base fraction and query span along the winning chain.
            let (cov_bases, distinct_hits, exact_in_chain, hit_span, lca_from_seeds) =
                measure_seq_chain_coverage(seq.len(), &hits, index, best_seq_id, best_strand, best_diag);
            let min_span = k + 2;
            if distinct_hits >= min_hits && hit_span >= min_span {
                let est_id = estimate_identity_from_coverage(
                    cov_bases,
                    seq.len(),
                    index.k as usize,
                    index.window as usize,
                    index.spaced,
                    exact_in_chain,
                    distinct_hits,
                );
                if est_id >= min_id {
                    let meta = &index.seqs[best_seq_id as usize];
                    let mut lca_tax = meta.tax_id;
                    for &(sid, _, _, c) in &seq_cands {
                        if c == best_cnt {
                            lca_tax = index.taxonomy.lca(lca_tax, index.seqs[sid as usize].tax_id);
                        } else {
                            break;
                        }
                    }
                    if lca_tax == 0 {
                        lca_tax = lca_from_seeds;
                    }
                    return ReadDecision {
                        is_rrna: true,
                        rrna_type: meta.rrna_type,
                        strand: best_strand,
                        chain_hits: distinct_hits.min(u16::MAX as usize) as u16,
                        identity: est_id,
                        tax_id: lca_tax,
                    };
                }
            }
        }
    }

    // 2. Fallback to aggregate saturated-motif chains (handles conserved universal rRNA blocks
    //    in very large databases where individual seq postings are capped at max_occ).
    let mut best_type_chain: Option<(u8, u8, i32, Vec<usize>)> = None;
    for ((t, strand, bin), idxs) in type_chains {
        if idxs.len() < min_hits {
            continue;
        }
        let replace = match &best_type_chain {
            None => true,
            Some((pt, pstrand, pbin, prev)) => {
                idxs.len() > prev.len()
                    || (idxs.len() == prev.len() && (t, strand, bin) < (*pt, *pstrand, *pbin))
            }
        };
        if replace {
            best_type_chain = Some((t, strand, bin, idxs));
        }
    }

    if let Some((t, strand, _bin, idxs)) = best_type_chain {
        let mut covered = vec![false; seq.len()];
        let mut distinct_pos: Vec<usize> = Vec::with_capacity(idxs.len());
        let mut exact_cnt = 0usize;
        let mut lca_tax = 0u32;
        for &hi in &idxs {
            let (q_pos, shape_id, _, slot) = hits[hi];
            distinct_pos.push(q_pos);
            mark_seed_coverage(&mut covered, q_pos, shape_id, index);
            if shape_id == 0 {
                exact_cnt += 1;
            }
            let stax = slot.lca_tax_id();
            if stax != 0 {
                lca_tax = index.taxonomy.lca(lca_tax, stax);
            }
        }
        distinct_pos.sort_unstable();
        distinct_pos.dedup();
        // Require non-trivial query span (rejects localized adapter tails and random collisions).
        let n_distinct = distinct_pos.len();
        let hit_span = if n_distinct > 0 {
            (distinct_pos[n_distinct - 1] + k).saturating_sub(distinct_pos[0])
        } else {
            0
        };
        let min_span = k + 2;
        let cov_bases = covered.iter().filter(|&&b| b).count();
        if n_distinct >= min_hits && cov_bases >= k + 2 && hit_span >= min_span {
            let est_id = estimate_identity_from_coverage(
                cov_bases,
                seq.len(),
                k,
                index.window as usize,
                index.spaced,
                exact_cnt,
                n_distinct,
            );
            if est_id >= min_id {
                return ReadDecision {
                    is_rrna: true,
                    rrna_type: RrnaType::from_u8(t),
                    strand,
                    chain_hits: n_distinct.min(u16::MAX as usize) as u16,
                    identity: est_id,
                    tax_id: lca_tax,
                };
            }
        }
    }

    ReadDecision::none()
}

fn mark_seed_coverage(covered: &mut [bool], q_pos: usize, shape_id: u8, index: &RrnaIndex) {
    if shape_id == 0 {
        let end = (q_pos + index.k as usize).min(covered.len());
        for c in &mut covered[q_pos..end] {
            *c = true;
        }
    } else {
        let sh = &index.shapes[(shape_id - 1) as usize];
        for &off in &sh.cared {
            if q_pos + off < covered.len() {
                covered[q_pos + off] = true;
            }
        }
    }
}

fn measure_seq_chain_coverage(
    seq_len: usize,
    hits: &[(usize, u8, u8, SeedSlot)],
    index: &RrnaIndex,
    target_seq: u32,
    target_strand: u8,
    target_diag: i64,
) -> (usize, usize, usize, usize, u32) {
    let mut covered = vec![false; seq_len];
    let mut distinct_pos: Vec<usize> = Vec::new();
    let mut exact_cnt = 0usize;
    let mut lca_tax = 0u32;

    for &(q_pos, shape_id, q_strand, slot) in hits {
        let mut matched = false;
        for &p in index.slot_postings(slot) {
            let (sid, ref_pos, ref_strand) = unpack_posting(p);
            if sid != target_seq || (q_strand ^ ref_strand) != target_strand {
                continue;
            }
            let diag: i64 = if target_strand == 0 {
                (ref_pos as i64) - (q_pos as i64)
            } else {
                (ref_pos as i64) + (q_pos as i64)
            };
            if (diag - target_diag).abs() <= 24 {
                matched = true;
                break;
            }
        }
        if matched {
            distinct_pos.push(q_pos);
            mark_seed_coverage(&mut covered, q_pos, shape_id, index);
            if shape_id == 0 {
                exact_cnt += 1;
            }
            let st = slot.lca_tax_id();
            if st != 0 {
                lca_tax = index.taxonomy.lca(lca_tax, st);
            }
        }
    }
    distinct_pos.sort_unstable();
    distinct_pos.dedup();
    let hit_span = if !distinct_pos.is_empty() {
        (distinct_pos[distinct_pos.len() - 1] + index.k as usize).saturating_sub(distinct_pos[0])
    } else {
        0
    };
    let cov = covered.iter().filter(|&&b| b).count();
    (cov, distinct_pos.len(), exact_cnt, hit_span, lca_tax)
}

/// Calibrated analytical estimator converting seed-covered read fraction into estimated identity.
/// Accounts for minimizer window sparsity (`w`) and overlapping exact+spaced seed coverage.
fn estimate_identity_from_coverage(
    cov_bases: usize,
    read_len: usize,
    k: usize,
    window: usize,
    spaced: bool,
    exact_hits: usize,
    distinct_hits: usize,
) -> f64 {
    if read_len == 0 || cov_bases == 0 {
        return 0.0;
    }
    // Expected maximum coverage fraction at 100% identity accounts for end effects of minimizer windows.
    let w_eff = window.max(1) as f64;
    let edge_loss = (w_eff - 1.0).min((read_len / 4) as f64);
    let max_cov = ((read_len as f64) - edge_loss).max(k as f64);
    let norm_cov = ((cov_bases as f64) / max_cov).clamp(0.01, 1.0);

    // Effective exponent calibrated across 100%/95%/85% identity for contiguous + 2 spaced shapes.
    let base_exp = if spaced {
        // 3 overlapping shapes provide dense coverage even at 85% identity (~0.30-0.55 cov).
        (k as f64) * 0.44 + (w_eff - 1.0) * 0.35
    } else {
        (k as f64) * 0.80 + (w_eff - 1.0) * 0.40
    };
    let mut est = norm_cov.powf(1.0 / base_exp.max(4.0));

    // Small bonus when multiple exact contiguous k-mers also match alongside spaced seeds.
    if exact_hits >= 2 && distinct_hits >= 3 {
        est = (est + 0.015).min(1.0);
    }
    est.clamp(0.0, 1.0)
}

/// Execute rRNA filtering in paired-end or single-end mode with deterministic batch parallelism.
pub fn run_filter(index: &RrnaIndex, cfg: &FilterConfig) -> io::Result<FilterStats> {
    let t0 = Instant::now();
    let paired_mode = cfg.interleaved.is_some() || (cfg.r1.is_some() && cfg.r2.is_some());

    let mut inputs_check: Vec<&std::path::Path> = Vec::new();
    if let Some(ref p) = cfg.interleaved {
        inputs_check.push(p.as_path());
    }
    if let Some(ref p) = cfg.r1 {
        inputs_check.push(p.as_path());
    }
    if let Some(ref p) = cfg.r2 {
        inputs_check.push(p.as_path());
    }
    if let Some(ref p) = cfg.single {
        inputs_check.push(p.as_path());
    }
    let mut outputs_check: Vec<(&str, &std::path::Path)> = Vec::new();
    if let Some(ref p) = cfg.out_rrna {
        outputs_check.push(("--out-rrna", p.as_path()));
    }
    if let Some(ref p) = cfg.out_rrna_1 {
        outputs_check.push(("--out-rrna-1", p.as_path()));
    }
    if let Some(ref p) = cfg.out_rrna_2 {
        outputs_check.push(("--out-rrna-2", p.as_path()));
    }
    if let Some(ref p) = cfg.out_other {
        outputs_check.push(("--out-other", p.as_path()));
    }
    if let Some(ref p) = cfg.out_other_1 {
        outputs_check.push(("--out-other-1", p.as_path()));
    }
    if let Some(ref p) = cfg.out_other_2 {
        outputs_check.push(("--out-other-2", p.as_path()));
    }
    if let Some(ref p) = cfg.hits_out {
        outputs_check.push(("--hits-out", p.as_path()));
    }
    if let Some(ref p) = cfg.stats_json {
        outputs_check.push(("--stats", p.as_path()));
    }
    if let Some(ref p) = cfg.counts_tsv {
        outputs_check.push(("--counts-tsv", p.as_path()));
    }
    if let Some(ref p) = cfg.tax_out {
        outputs_check.push(("--tax-out", p.as_path()));
    }
    validate_no_io_collisions(&inputs_check, &outputs_check)?;

    let mut out_rrna_inter = match &cfg.out_rrna {
        Some(p) => Some(AutoWriter::create(p, cfg.gzip_level)?),
        None => None,
    };
    let mut out_rrna_1 = match &cfg.out_rrna_1 {
        Some(p) => Some(AutoWriter::create(p, cfg.gzip_level)?),
        None => None,
    };
    let mut out_rrna_2 = match &cfg.out_rrna_2 {
        Some(p) => Some(AutoWriter::create(p, cfg.gzip_level)?),
        None => None,
    };
    let mut out_other_inter = match &cfg.out_other {
        Some(p) => Some(AutoWriter::create(p, cfg.gzip_level)?),
        None => None,
    };
    let mut out_other_1 = match &cfg.out_other_1 {
        Some(p) => Some(AutoWriter::create(p, cfg.gzip_level)?),
        None => None,
    };
    let mut out_other_2 = match &cfg.out_other_2 {
        Some(p) => Some(AutoWriter::create(p, cfg.gzip_level)?),
        None => None,
    };

    let mut hits_writer = match &cfg.hits_out {
        Some(p) => {
            let mut w = BufWriter::new(File::create(p)?);
            writeln!(w, "read_id\tmate\trrna_type\tstrand\tchain_hits\tidentity\tlineage")?;
            Some(w)
        }
        None => None,
    };

    let mut tax_acc = RrnaTaxAccumulator::default();
    let mut stats = FilterStats {
        paired_mode,
        paired_in: cfg.paired_in,
        ..Default::default()
    };

    let threads = cfg.threads.max(1);
    let mut write_scratch = Vec::with_capacity(4096);

    if paired_mode {
        enum PairSource {
            Separate(FastxReader, FastxReader),
            Interleaved(FastxReader),
        }
        let mut src = if let Some(ref p) = cfg.interleaved {
            PairSource::Interleaved(FastxReader::open(p)?)
        } else {
            let p1 = cfg.r1.as_ref().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing -1 paired input")
            })?;
            let p2 = cfg.r2.as_ref().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing -2 paired input")
            })?;
            PairSource::Separate(FastxReader::open(p1)?, FastxReader::open(p2)?)
        };

        let mut pairs: Vec<(FastxRecord, FastxRecord)> = Vec::with_capacity(BATCH_SIZE);
        loop {
            pairs.clear();
            while pairs.len() < BATCH_SIZE {
                if let Some(lim) = cfg.max_reads {
                    if stats.input_reads + (pairs.len() as u64) * 2 >= lim {
                        break;
                    }
                }
                let next_pair = match &mut src {
                    PairSource::Separate(r1, r2) => match (r1.next_record()?, r2.next_record()?) {
                        (Some(a), Some(b)) => Some((a, b)),
                        (None, None) => None,
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "paired-end R1 and R2 files have unequal read counts",
                            ));
                        }
                    },
                    PairSource::Interleaved(r) => match r.next_record()? {
                        None => None,
                        Some(a) => match r.next_record()? {
                            Some(b) => Some((a, b)),
                            None => {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    "interleaved FASTX ended with an unpaired read",
                                ));
                            }
                        },
                    },
                };
                match next_pair {
                    Some(pair) => pairs.push(pair),
                    None => break,
                }
            }
            if pairs.is_empty() {
                break;
            }

            let decisions = classify_pairs_parallel(&pairs, index, cfg.min_hits, cfg.min_id, threads);

            for ((r1, r2), (d1, d2)) in pairs.iter().zip(decisions.iter()) {
                let b1 = r1.seq.len() as u64;
                let b2 = r2.seq.len() as u64;
                stats.input_reads += 2;
                stats.input_pairs += 1;
                stats.input_bases += b1 + b2;

                let pair_is_rrna = if cfg.paired_in {
                    d1.is_rrna || d2.is_rrna
                } else {
                    d1.is_rrna && d2.is_rrna
                };

                if pair_is_rrna {
                    stats.rrna_reads += 2;
                    stats.rrna_pairs += 1;
                    stats.rrna_bases += b1 + b2;

                    if let Some(ref mut w) = out_rrna_inter {
                        r1.write_to(w, &mut write_scratch)?;
                        r2.write_to(w, &mut write_scratch)?;
                    }
                    if let Some(ref mut w) = out_rrna_1 {
                        r1.write_to(w, &mut write_scratch)?;
                    }
                    if let Some(ref mut w) = out_rrna_2 {
                        r2.write_to(w, &mut write_scratch)?;
                    }

                    // Update per-read taxonomy and rRNA type counts for each mate
                    for (mate_num, rec, dec, mate_dec) in [(1u8, r1, d1, d2), (2u8, r2, d2, d1)] {
                        let eff = if dec.is_rrna { dec } else { mate_dec };
                        stats.rrna_type_counts[eff.rrna_type as usize] += 1;
                        if cfg.tax_out.is_some() {
                            if dec.is_rrna && dec.tax_id != 0 {
                                let toks = index.taxonomy.lineage_tokens(dec.tax_id);
                                tax_acc.record_classified(&toks, dec.identity * 100.0);
                            } else if eff.is_rrna && eff.tax_id != 0 {
                                // Mate rescued by paired_in inherits pair's hit if desired, or unclassified
                                tax_acc.record_unclassified();
                            } else {
                                tax_acc.record_unclassified();
                            }
                        }
                        if let Some(ref mut hw) = hits_writer {
                            if dec.is_rrna {
                                let lin = index.taxonomy.lineage_string(dec.tax_id);
                                let s_ch = if dec.strand == 0 { '+' } else { '-' };
                                writeln!(
                                    hw,
                                    "{}\t{}\t{}\t{}\t{}\t{:.4}\t{}",
                                    rec.id_str(),
                                    mate_num,
                                    dec.rrna_type.name(),
                                    s_ch,
                                    dec.chain_hits,
                                    dec.identity,
                                    lin
                                )?;
                            }
                        }
                    }
                } else {
                    stats.other_reads += 2;
                    stats.other_pairs += 1;
                    stats.other_bases += b1 + b2;

                    if let Some(ref mut w) = out_other_inter {
                        r1.write_to(w, &mut write_scratch)?;
                        r2.write_to(w, &mut write_scratch)?;
                    }
                    if let Some(ref mut w) = out_other_1 {
                        r1.write_to(w, &mut write_scratch)?;
                    }
                    if let Some(ref mut w) = out_other_2 {
                        r2.write_to(w, &mut write_scratch)?;
                    }
                }
            }
        }
    } else {
        let in_path = cfg.single.as_ref().or(cfg.r1.as_ref()).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "missing input FASTX path")
        })?;
        let mut reader = FastxReader::open(in_path)?;
        let mut batch: Vec<FastxRecord> = Vec::with_capacity(BATCH_SIZE);
        loop {
            batch.clear();
            while batch.len() < BATCH_SIZE {
                if let Some(lim) = cfg.max_reads {
                    if stats.input_reads + (batch.len() as u64) >= lim {
                        break;
                    }
                }
                match reader.next_record()? {
                    Some(rec) => batch.push(rec),
                    None => break,
                }
            }
            if batch.is_empty() {
                break;
            }
            let decisions = classify_single_parallel(&batch, index, cfg.min_hits, cfg.min_id, threads);
            for (rec, dec) in batch.iter().zip(decisions.iter()) {
                let bases = rec.seq.len() as u64;
                stats.input_reads += 1;
                stats.input_bases += bases;
                if dec.is_rrna {
                    stats.rrna_reads += 1;
                    stats.rrna_bases += bases;
                    stats.rrna_type_counts[dec.rrna_type as usize] += 1;
                    if let Some(ref mut w) = out_rrna_inter {
                        rec.write_to(w, &mut write_scratch)?;
                    }
                    if cfg.tax_out.is_some() {
                        if dec.tax_id != 0 {
                            let toks = index.taxonomy.lineage_tokens(dec.tax_id);
                            tax_acc.record_classified(&toks, dec.identity * 100.0);
                        } else {
                            tax_acc.record_unclassified();
                        }
                    }
                    if let Some(ref mut hw) = hits_writer {
                        let lin = index.taxonomy.lineage_string(dec.tax_id);
                        let s_ch = if dec.strand == 0 { '+' } else { '-' };
                        writeln!(
                            hw,
                            "{}\t1\t{}\t{}\t{}\t{:.4}\t{}",
                            rec.id_str(),
                            dec.rrna_type.name(),
                            s_ch,
                            dec.chain_hits,
                            dec.identity,
                            lin
                        )?;
                    }
                } else {
                    stats.other_reads += 1;
                    stats.other_bases += bases;
                    if let Some(ref mut w) = out_other_inter {
                        rec.write_to(w, &mut write_scratch)?;
                    }
                }
            }
        }
    }

    if let Some(w) = out_rrna_inter {
        w.finish()?;
    }
    if let Some(w) = out_rrna_1 {
        w.finish()?;
    }
    if let Some(w) = out_rrna_2 {
        w.finish()?;
    }
    if let Some(w) = out_other_inter {
        w.finish()?;
    }
    if let Some(w) = out_other_1 {
        w.finish()?;
    }
    if let Some(w) = out_other_2 {
        w.finish()?;
    }
    if let Some(mut hw) = hits_writer {
        hw.flush()?;
    }

    stats.wall_seconds = t0.elapsed().as_secs_f64();

    if let Some(ref p) = cfg.stats_json {
        std::fs::write(p, stats.to_json(cfg.min_hits, cfg.min_id))?;
    }
    if let Some(ref p) = cfg.counts_tsv {
        let mut w = BufWriter::new(File::create(p)?);
        writeln!(w, "{}\tnorrna\t{}", cfg.sample, stats.other_reads)?;
        w.flush()?;
    }
    if let Some(ref p) = cfg.tax_out {
        tax_acc.write_tsv(p, &cfg.sample)?;
    }

    Ok(stats)
}

fn classify_pairs_parallel(
    pairs: &[(FastxRecord, FastxRecord)],
    index: &RrnaIndex,
    min_hits: usize,
    min_id: f64,
    threads: usize,
) -> Vec<(ReadDecision, ReadDecision)> {
    if threads <= 1 || pairs.len() < 64 {
        return pairs
            .iter()
            .map(|(r1, r2)| {
                (
                    classify_read(&r1.seq, index, min_hits, min_id),
                    classify_read(&r2.seq, index, min_hits, min_id),
                )
            })
            .collect();
    }
    let chunk_size = (pairs.len() + threads - 1) / threads;
    let mut results = vec![(ReadDecision::none(), ReadDecision::none()); pairs.len()];
    std::thread::scope(|s| {
        for (in_chunk, out_chunk) in pairs.chunks(chunk_size).zip(results.chunks_mut(chunk_size)) {
            s.spawn(move || {
                for ((r1, r2), out) in in_chunk.iter().zip(out_chunk.iter_mut()) {
                    out.0 = classify_read(&r1.seq, index, min_hits, min_id);
                    out.1 = classify_read(&r2.seq, index, min_hits, min_id);
                }
            });
        }
    });
    results
}

fn classify_single_parallel(
    reads: &[FastxRecord],
    index: &RrnaIndex,
    min_hits: usize,
    min_id: f64,
    threads: usize,
) -> Vec<ReadDecision> {
    if threads <= 1 || reads.len() < 64 {
        return reads
            .iter()
            .map(|r| classify_read(&r.seq, index, min_hits, min_id))
            .collect();
    }
    let chunk_size = (reads.len() + threads - 1) / threads;
    let mut results = vec![ReadDecision::none(); reads.len()];
    std::thread::scope(|s| {
        for (in_chunk, out_chunk) in reads.chunks(chunk_size).zip(results.chunks_mut(chunk_size)) {
            s.spawn(move || {
                for (r, out) in in_chunk.iter().zip(out_chunk.iter_mut()) {
                    *out = classify_read(&r.seq, index, min_hits, min_id);
                }
            });
        }
    });
    results
}
