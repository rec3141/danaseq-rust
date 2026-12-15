//! Assembly and MAG rRNA gene scanner (barrnap / danaSeq RNA_CLASSIFY replacement).
//! Supports both index-backed scanning (with taxonomy classification) and zero-DB built-in
//! universal bacterial/archaeal conserved PWM profiles for 16S, 23S, and 5S rRNA.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::fastx::{collect_fasta_paths, validate_no_io_collisions, FastxReader};
use crate::index::{unpack_posting, RrnaIndex};
use crate::kmer::{for_each_contiguous_kmer, revcomp, BASE_TO_2BIT};
use crate::motifs::{
    MotifBlock, ARC_16S_BLOCKS, ARC_16S_BLOCKS_LEN, ARC_23S_BLOCKS, ARC_23S_BLOCKS_LEN,
    BAC_16S_BLOCKS, BAC_16S_BLOCKS_LEN, BAC_23S_BLOCKS, BAC_23S_BLOCKS_LEN, BAC_5S_LEN, BAC_5S_PWM,
    EUK_18S_BLOCKS, EUK_18S_BLOCKS_LEN, EUK_28S_BLOCKS, EUK_28S_BLOCKS_LEN, RF00001_5S_CORES,
    RF00001_5S_LEN, RF00001_5S_PWM,
};
use crate::taxonomy::{Kingdom, RrnaType};

/// Kingdom filter for built-in motif scanning.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum ScanKingdom {
    All,
    Bac,
    Arc,
    Euk,
}

/// Configuration for `rrna-sort-rs scan`.
#[derive(Clone, Debug)]
pub struct ScanConfig {
    pub inputs: Vec<String>,
    pub index_path: Option<PathBuf>,
    pub kingdom: ScanKingdom,
    pub builtin_5s: bool,
    pub min_completeness: f64,
    pub max_evalue: f64,
    pub threads: usize,
    pub gff_out: Option<PathBuf>,
    pub summary_out: Option<PathBuf>,
    pub summary_json_out: Option<PathBuf>,
    pub outseq: Option<PathBuf>,
    pub genes_tsv: Option<PathBuf>,
    pub contigs_tsv: Option<PathBuf>,
}

impl Default for ScanConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            index_path: None,
            kingdom: ScanKingdom::All,
            builtin_5s: true,
            min_completeness: 0.25,
            max_evalue: 1e-6,
            threads: 2,
            gff_out: None,
            summary_out: None,
            summary_json_out: None,
            outseq: None,
            genes_tsv: None,
            contigs_tsv: None,
        }
    }
}

/// A single detected rRNA gene call on a contig.
#[derive(Clone, Debug)]
pub struct RrnaCall {
    pub mag_id: String,
    pub contig_id: String,
    /// 1-based inclusive start coordinate.
    pub start: usize,
    /// 1-based inclusive end coordinate.
    pub end: usize,
    /// '+' or '-'.
    pub strand: char,
    pub rrna_type: RrnaType,
    pub kingdom: Kingdom,
    pub score: f64,
    pub evalue: f64,
    pub completeness: f64,
    pub partial: bool,
    pub best_match: String,
    pub identity_pct: f64,
    pub taxonomy: String,
}

impl RrnaCall {
    pub fn gene_len(&self) -> usize {
        self.end.saturating_sub(self.start) + 1
    }

    pub fn gene_id(&self) -> String {
        format!(
            "{}::{}:{}-{}({})",
            self.rrna_type.name(),
            self.contig_id,
            self.start.saturating_sub(1),
            self.end,
            self.strand
        )
    }

    pub fn gff3_line(&self) -> String {
        let mut attrs = format!(
            "Name={};product={};kingdom={};completeness={:.3}",
            self.rrna_type.name(),
            self.rrna_type.product(),
            self.kingdom.name(),
            self.completeness
        );
        if self.partial {
            attrs.push_str(";note=aligned only partial sequence");
        }
        if !self.best_match.is_empty() {
            attrs.push_str(&format!(";best_match={};identity={:.1}", self.best_match, self.identity_pct));
        }
        if !self.taxonomy.is_empty() && self.taxonomy != "unclassified" {
            attrs.push_str(&format!(";taxonomy={}", self.taxonomy));
        }
        format!(
            "{}\trrna-sort-rs:0.1.0\trRNA\t{}\t{}\t{:.2e}\t{}\t.\t{}",
            self.contig_id, self.start, self.end, self.evalue, self.strand, attrs
        )
    }
}

/// Per-MAG MIMAG rRNA completeness summary.
#[derive(Clone, Debug)]
pub struct MagMimagSummary {
    pub mag_id: String,
    pub n_contigs: usize,
    pub total_bp: u64,
    pub has_16s: bool,
    pub has_23s: bool,
    pub has_5s: bool,
    pub n_16s: usize,
    pub n_23s: usize,
    pub n_5s: usize,
    pub n_18s: usize,
    pub n_28s: usize,
    pub n_5_8s: usize,
    pub n_rrna: usize,
    pub mimag_rrna_complete: bool,
}

/// Result of `run_scan`.
#[derive(Clone, Debug)]
pub struct ScanReport {
    pub calls: Vec<RrnaCall>,
    pub summaries: Vec<MagMimagSummary>,
    pub wall_seconds: f64,
}

/// Build a 4096-entry lookup table mapping every 6-mer within Hamming distance <= 1
/// of each motif block's 6-bp core to a bitmask of matching block indices.
fn build_block_core_table(blocks: &[MotifBlock]) -> [u32; 4096] {
    let mut table = [0u32; 4096];
    for (idx, blk) in blocks.iter().enumerate() {
        if idx >= 32 {
            break;
        }
        let bit = 1u32 << idx;
        let base_code = encode_6mer(&blk.core_seq);
        table[base_code] |= bit;
        // Register all 1-mismatch neighbors (18 neighbors per core)
        for pos in 0..6 {
            let shift = 2 * (5 - pos);
            let orig = (base_code >> shift) & 3;
            for alt in 0..4usize {
                if alt != orig {
                    let mut_code = (base_code & !(3 << shift)) | (alt << shift);
                    table[mut_code] |= bit;
                }
            }
        }
    }
    table
}

fn build_5s_core_table() -> [u8; 4096] {
    let mut table = [0u8; 4096];
    for (idx, &(_off, cseq)) in RF00001_5S_CORES.iter().enumerate() {
        let bit = 1u8 << idx;
        let base_code = encode_6mer(&cseq);
        table[base_code] |= bit;
        for pos in 0..6 {
            let shift = 2 * (5 - pos);
            let orig = (base_code >> shift) & 3;
            for alt in 0..4usize {
                if alt != orig {
                    let mut_code = (base_code & !(3 << shift)) | (alt << shift);
                    table[mut_code] |= bit;
                }
            }
        }
    }
    table
}

#[inline(always)]
fn encode_6mer(seq: &[u8; 6]) -> usize {
    let mut v = 0usize;
    for &b in seq {
        v = (v << 2) | (b as usize & 3);
    }
    v
}

#[inline(always)]
fn score_block_pwm(seq: &[u8], start: usize, blk: &MotifBlock) -> i32 {
    let mut s = 0i32;
    for j in 0..16 {
        let code = BASE_TO_2BIT[seq[start + j] as usize];
        if code < 4 {
            s += blk.pwm[j][code as usize] as i32;
        } else {
            s -= 5;
        }
    }
    s
}

#[derive(Copy, Clone, Debug)]
struct MotifHit {
    contig_pos: usize,
    block_idx: usize,
    model_pos: usize,
    score: i32,
}

/// Scan one strand of a contig for a 16S or 23S Rfam motif block model.
#[allow(clippy::too_many_arguments)]
fn scan_blocks_on_strand(
    seq: &[u8],
    orig_len: usize,
    is_rev: bool,
    mag_id: &str,
    contig_id: &str,
    rrna_type: RrnaType,
    kingdom: Kingdom,
    model_len: usize,
    blocks: &[MotifBlock],
    core_table: &[u32; 4096],
    min_completeness: f64,
    max_evalue: f64,
    out: &mut Vec<RrnaCall>,
) {
    if seq.len() < 40 {
        return;
    }
    let mut hits: Vec<MotifHit> = Vec::new();
    let mut kmer6: usize = 0;
    let mut valid: usize = 0;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            valid = 0;
            kmer6 = 0;
            continue;
        }
        kmer6 = ((kmer6 << 2) | (code as usize)) & 0xFFF;
        valid += 1;
        if valid < 6 {
            continue;
        }
        let mut mask = core_table[kmer6];
        if mask == 0 {
            continue;
        }
        let core_start = i + 1 - 6;
        while mask != 0 {
            let b_idx = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let blk = &blocks[b_idx];
            let coff = blk.core_off as usize;
            if core_start >= coff && core_start - coff + 16 <= seq.len() {
                let bstart = core_start - coff;
                let sc = score_block_pwm(seq, bstart, blk);
                // Require strong conserved block match (>= 60% of block max_score and >= blk.min_score)
                let eff_min = (blk.min_score as i32).max(((blk.max_score as i32) * 60) / 100);
                if sc >= eff_min {
                    hits.push(MotifHit {
                        contig_pos: bstart,
                        block_idx: b_idx,
                        model_pos: blk.model_pos as usize,
                        score: sc,
                    });
                }
            }
        }
    }

    if hits.len() < 3 {
        return;
    }

    // Sort by contig_pos and deduplicate nearby identical block hits (keep highest score).
    hits.sort_by_key(|h| (h.contig_pos, h.block_idx));
    let mut dedup: Vec<MotifHit> = Vec::with_capacity(hits.len());
    for h in hits {
        if let Some(last) = dedup.last_mut() {
            if last.block_idx == h.block_idx && h.contig_pos.saturating_sub(last.contig_pos) <= 12 {
                if h.score > last.score {
                    *last = h;
                }
                continue;
            }
        }
        dedup.push(h);
    }

    // Collinear DP chaining: find non-overlapping optimal chains of monotonic motif hits.
    let n = dedup.len();
    let mut used = vec![false; n];
    loop {
        let mut dp = vec![0i32; n];
        let mut prev = vec![usize::MAX; n];
        let mut best_end = usize::MAX;
        let mut best_sc = 0i32;

        for i in 0..n {
            if used[i] {
                continue;
            }
            dp[i] = dedup[i].score;
            for j in (0..i).rev() {
                if used[j] {
                    continue;
                }
                let dc = dedup[i].contig_pos - dedup[j].contig_pos;
                if dc > model_len + 1200 {
                    break;
                }
                if dedup[i].model_pos <= dedup[j].model_pos {
                    continue;
                }
                let dm = dedup[i].model_pos - dedup[j].model_pos;
                let min_dc = ((dm as f64) * 0.62) as usize;
                let max_dc = ((dm as f64) * 1.45) as usize + 280;
                if dc + 120 >= min_dc && dc <= max_dc {
                    let cand = dp[j] + dedup[i].score;
                    if cand > dp[i] {
                        dp[i] = cand;
                        prev[i] = j;
                    }
                }
            }
            if dp[i] > best_sc {
                best_sc = dp[i];
                best_end = i;
            }
        }

        if best_end == usize::MAX {
            break;
        }
        let mut chain_idxs = Vec::new();
        let mut cur = best_end;
        while cur != usize::MAX {
            chain_idxs.push(cur);
            cur = prev[cur];
        }
        chain_idxs.reverse();
        for &idx in &chain_idxs {
            used[idx] = true;
        }

        // Require >= 4 conserved blocks (or >= 3 high-scoring blocks if truncated near contig edge).
        let first = dedup[chain_idxs[0]];
        let last = dedup[*chain_idxs.last().unwrap()];
        let near_edge = first.contig_pos < 400 || last.contig_pos + 400 > orig_len;
        let min_blocks = if near_edge { 3 } else { 4 };
        let min_total_score = if matches!(rrna_type, RrnaType::R23S | RrnaType::R28S) {
            460
        } else {
            420
        };

        if chain_idxs.len() < min_blocks || best_sc < min_total_score {
            if chain_idxs.len() < 3 {
                break;
            }
            continue;
        }

        // Only project terminal overhangs when the outermost model block itself matched;
        // partial fragments stop at the matched block boundaries rather than extending into flanking DNA.
        let project_5p = first.block_idx == 0;
        let project_3p = last.block_idx + 1 == blocks.len();
        let est_start_0 = if project_5p {
            first.contig_pos.saturating_sub(first.model_pos)
        } else {
            first.contig_pos
        };
        let est_end_excl = if project_3p {
            let tail_rem = model_len.saturating_sub(last.model_pos);
            (last.contig_pos + tail_rem).min(orig_len)
        } else {
            (last.contig_pos + 16).min(orig_len)
        };
        if est_end_excl <= est_start_0 {
            continue;
        }
        let gene_len = est_end_excl - est_start_0;
        let aligned_model_start = if project_5p { 0 } else { first.model_pos };
        let aligned_model_end = if project_3p {
            model_len
        } else {
            (last.model_pos + 16).min(model_len)
        };
        let aligned_model_span = aligned_model_end.saturating_sub(aligned_model_start);
        let completeness = ((gene_len.min(aligned_model_span) as f64) / (model_len as f64)).min(1.0);
        if completeness < min_completeness {
            continue;
        }

        let bit_score = (best_sc as f64) / 10.0;
        let evalue = ((orig_len.max(1000) as f64) * 2.0_f64.powf(-bit_score * 0.55)).max(1e-180);
        if evalue > max_evalue {
            continue;
        }

        let (start_1, end_1, strand_ch) = if !is_rev {
            (est_start_0 + 1, est_end_excl, '+')
        } else {
            (orig_len - est_end_excl + 1, orig_len - est_start_0, '-')
        };

        out.push(RrnaCall {
            mag_id: mag_id.to_string(),
            contig_id: contig_id.to_string(),
            start: start_1,
            end: end_1,
            strand: strand_ch,
            rrna_type,
            kingdom,
            score: bit_score,
            evalue,
            completeness,
            partial: completeness < 0.80,
            best_match: String::new(),
            identity_pct: 0.0,
            taxonomy: String::new(),
        });
    }
}

/// Local affine-gap Smith-Waterman alignment of `seq[win_start..win_end]` against a 5S rRNA
/// log-odds PWM (`len <= 120`).
///
/// Tolerates both contig-edge 5'/3' truncations and internal Loop D / Helix IV indels.
/// Returns `(best_score, start_0, end_excl)` in coordinates of `seq`.
fn score_5s_local_sw(
    seq: &[u8],
    win_start: usize,
    win_end: usize,
    pwm: &[[i8; 4]],
) -> (i32, usize, usize) {
    const MAX_M: usize = 128;
    const GAP_OPEN: i32 = 26;
    const GAP_EXT: i32 = 6;
    const NEG_INF: i32 = -1_000_000;

    let m = pwm.len().min(MAX_M);
    let sub = &seq[win_start..win_end];
    if sub.len() < 40 || m == 0 {
        return (0, win_start, win_start);
    }

    let mut h = [0i32; MAX_M + 1];
    let mut e = [NEG_INF; MAX_M + 1];
    let mut h_start = [0u16; MAX_M + 1];
    let mut e_start = [0u16; MAX_M + 1];

    let mut best_score = 0i32;
    let mut best_start = 0usize;
    let mut best_end = 0usize;

    for (i0, &base_byte) in sub.iter().enumerate() {
        let code = BASE_TO_2BIT[base_byte as usize];
        let mut diag = 0i32;
        let mut diag_st = i0 as u16;
        let mut f = NEG_INF;
        let mut f_st = i0 as u16;

        for j in 1..=m {
            let old_h = h[j];
            let old_h_st = h_start[j];
            let em = if code < 4 {
                pwm[j - 1][code as usize] as i32
            } else {
                -4
            };

            // Insertion in sequence (advance seq i, stay at model col j).
            let e_open = old_h - GAP_OPEN;
            let e_ext = e[j] - GAP_EXT;
            let (e_new, e_new_st) = if e_open >= e_ext {
                (e_open, old_h_st)
            } else {
                (e_ext, e_start[j])
            };
            e[j] = e_new;
            e_start[j] = e_new_st;

            // Deletion in sequence (advance model col j, stay at seq i).
            let f_open = h[j - 1] - GAP_OPEN;
            let f_ext = f - GAP_EXT;
            if f_open >= f_ext {
                f = f_open;
                f_st = h_start[j - 1];
            } else {
                f = f_ext;
            }

            // Match / start local alignment.
            let mut best_v = 0i32;
            let mut best_st = (i0 + 1) as u16;
            let m_val = diag + em;
            if m_val > best_v {
                best_v = m_val;
                best_st = if diag == 0 { i0 as u16 } else { diag_st };
            }
            if e_new > best_v {
                best_v = e_new;
                best_st = e_new_st;
            }
            if f > best_v {
                best_v = f;
                best_st = f_st;
            }

            diag = old_h;
            diag_st = old_h_st;
            h[j] = best_v;
            h_start[j] = best_st;

            if best_v > best_score {
                best_score = best_v;
                best_start = best_st as usize;
                best_end = i0 + 1;
            }
        }
    }

    (best_score, win_start + best_start, win_start + best_end)
}

/// Fast 32-bp ungapped conserved-core prefilter (cols 30..62 of RF00001) rejecting >99.9% of
/// random 6-mer core hits before running local affine-gap Smith-Waterman alignment.
#[inline]
fn pass_5s_middle_prefilter(seq: &[u8], s0: isize) -> bool {
    let slen = seq.len() as isize;
    for sh in -2isize..=2 {
        let base = s0 + sh;
        let lo = (base + 30).max(0);
        let hi = (base + 62).min(slen);
        if hi - lo < 20 {
            continue;
        }
        let mut sc = 0i32;
        for pos in lo..hi {
            let col = (pos - base) as usize;
            let code = BASE_TO_2BIT[seq[pos as usize] as usize];
            sc += if code < 4 {
                RF00001_5S_PWM[col][code as usize] as i32
            } else {
                -4
            };
        }
        if sc >= 150 {
            return true;
        }
    }
    false
}

/// Scan one strand of a contig for 5S rRNA (bacterial RF00001 PWM for Bac/All, universal RF00001 otherwise).
#[allow(clippy::too_many_arguments)]
fn scan_5s_on_strand(
    seq: &[u8],
    orig_len: usize,
    mag_total_bp: u64,
    is_rev: bool,
    mag_id: &str,
    contig_id: &str,
    core_table: &[u8; 4096],
    use_bac_5s: bool,
    min_completeness: f64,
    max_evalue: f64,
    out: &mut Vec<RrnaCall>,
) {
    if seq.len() < 60 {
        return;
    }
    let pwm: &[[i8; 4]] = if use_bac_5s {
        &BAC_5S_PWM
    } else {
        &RF00001_5S_PWM
    };
    let model_len = if use_bac_5s { BAC_5S_LEN } else { RF00001_5S_LEN };
    let min_raw_score = if use_bac_5s { 380 } else { 500 };

    let mut candidates: Vec<(i32, usize, usize)> = Vec::new();
    let mut kmer6 = 0usize;
    let mut valid = 0usize;
    let mut last_eval_s0: isize = isize::MIN / 2;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            valid = 0;
            kmer6 = 0;
            continue;
        }
        kmer6 = ((kmer6 << 2) | (code as usize)) & 0xFFF;
        valid += 1;
        if valid < 6 {
            continue;
        }
        let mut mask = core_table[kmer6];
        if mask == 0 {
            continue;
        }
        let core_start = i + 1 - 6;
        while mask != 0 {
            let c_idx = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let (coff, _) = RF00001_5S_CORES[c_idx];
            let s0 = (core_start as isize) - (coff as isize);
            // Allow contig-edge 5' truncation up to 40 bp into the model.
            if s0 < -40 || s0 + (model_len as isize) - 40 > seq.len() as isize {
                continue;
            }
            if (s0 - last_eval_s0).abs() <= 4 {
                continue;
            }
            if !pass_5s_middle_prefilter(seq, s0) {
                continue;
            }
            last_eval_s0 = s0;
            let win_start = (s0 - 18).max(0) as usize;
            let win_end = ((s0 + model_len as isize + 18).max(0) as usize).min(seq.len());
            let (sc, st, en) = score_5s_local_sw(seq, win_start, win_end, pwm);
            if sc >= min_raw_score && en > st + 50 {
                candidates.push((sc, st, en));
            }
        }
    }

    if candidates.is_empty() {
        return;
    }
    candidates.sort_by(|a, b| b.0.cmp(&a.0));
    let mut kept: Vec<(i32, usize, usize)> = Vec::new();
    for cand in candidates {
        if kept.iter().all(|&(_, ks, ke)| cand.2 <= ks || cand.1 >= ke) {
            kept.push(cand);
        }
    }

    let db_bp = mag_total_bp.max(orig_len as u64).max(100_000) as f64;
    for (sc, st, en) in kept {
        let gene_len = en - st;
        let completeness = ((gene_len as f64) / (model_len as f64)).min(1.0);
        if completeness < min_completeness {
            continue;
        }
        let bit_score = (sc as f64) / 10.0;
        let evalue = if use_bac_5s {
            (db_bp * 2.0_f64.powf(-(sc as f64) * 0.1036 + 12.6)).max(1e-180)
        } else {
            (db_bp * 2.0_f64.powf(-bit_score + 30.5)).max(1e-180)
        };
        if evalue > max_evalue {
            continue;
        }
        let (start_1, end_1, strand_ch) = if !is_rev {
            (st + 1, en, '+')
        } else {
            (orig_len - en + 1, orig_len - st, '-')
        };
        out.push(RrnaCall {
            mag_id: mag_id.to_string(),
            contig_id: contig_id.to_string(),
            start: start_1,
            end: end_1,
            strand: strand_ch,
            rrna_type: RrnaType::R5S,
            kingdom: Kingdom::Bacteria,
            score: bit_score,
            evalue,
            completeness,
            partial: completeness < 0.80,
            best_match: String::new(),
            identity_pct: 0.0,
            taxonomy: String::new(),
        });
    }
}

/// Scan a contig against an `RrnaIndex` (for index-backed detection + taxonomy classification).
fn scan_contig_with_index(
    seq: &[u8],
    mag_id: &str,
    contig_id: &str,
    index: &RrnaIndex,
    min_completeness: f64,
    out: &mut Vec<RrnaCall>,
) {
    let k = index.k as usize;
    if seq.len() < k {
        return;
    }

    // Collect contig seed hits grouped by (rrna_type_u8, rel_strand): (contig_pos, rep_pos, slot_idx_hit)
    // Each entry stores (contig_pos, rep_pos, lca_tax_id, best_seq_id_opt)
    struct ContigSeedHit {
        cpos: usize,
        rpos: usize,
        tax_id: u32,
        king_mask: u8,
        first_seq: Option<u32>,
    }

    let mut by_type_strand: HashMap<(u8, u8), Vec<ContigSeedHit>> = HashMap::new();
    for_each_contiguous_kmer(seq, k, |pos, key, q_strand| {
        if let Some(slot) = index.lookup(key) {
            let rel_strand = q_strand ^ slot.rep_strand();
            let first_seq = index
                .slot_postings(slot)
                .first()
                .map(|&p| unpack_posting(p).0);
            let t_mask = slot.rrna_type_mask();
            for t in 0..7u8 {
                if (t_mask & (1u8 << t)) != 0 {
                    by_type_strand.entry((t, rel_strand)).or_default().push(ContigSeedHit {
                        cpos: pos,
                        rpos: slot.rep_pos() as usize,
                        tax_id: slot.lca_tax_id(),
                        king_mask: slot.kingdom_mask(),
                        first_seq,
                    });
                }
            }
        }
    });

    for ((t_u8, rel_strand), mut hits) in by_type_strand {
        let rrna_type = RrnaType::from_u8(t_u8);
        let min_hits = match rrna_type {
            RrnaType::R5S | RrnaType::R5_8S => 4,
            _ => 12,
        };
        if hits.len() < min_hits {
            continue;
        }
        hits.sort_by_key(|h| h.cpos);

        // Cluster consecutive collinear hits within max gap and consistent gene span.
        // Break cluster when reference coordinate wraps backward (separating adjacent operon genes).
        let max_gap = match rrna_type {
            RrnaType::R5S | RrnaType::R5_8S => 80,
            _ => 650,
        };
        let max_gene_span = (rrna_type.expected_len() * 145) / 100;
        let mut cluster_start = 0usize;
        while cluster_start < hits.len() {
            let mut cluster_end = cluster_start + 1;
            while cluster_end < hits.len() {
                let prev = &hits[cluster_end - 1];
                let cur = &hits[cluster_end];
                if cur.cpos - prev.cpos > max_gap {
                    break;
                }
                if cur.cpos - hits[cluster_start].cpos > max_gene_span {
                    break;
                }
                // Detect large backward jump in reference coordinate (new operon gene)
                if rel_strand == 0 && prev.rpos > cur.rpos + 600 {
                    break;
                }
                if rel_strand == 1 && cur.rpos > prev.rpos + 600 {
                    break;
                }
                cluster_end += 1;
            }
            let cl = &hits[cluster_start..cluster_end];
            cluster_start = cluster_end;

            if cl.len() < min_hits {
                continue;
            }

            // Require non-trivial collinear span across the contig (rejects localized repeat stacks).
            let raw_span = cl[cl.len() - 1].cpos + k - cl[0].cpos;
            let min_span = match rrna_type {
                RrnaType::R5S | RrnaType::R5_8S => 60,
                _ => 250,
            };
            if raw_span < min_span {
                continue;
            }

            // Pick dominant sequence ID and kingdom in cluster.
            let mut seq_votes: HashMap<u32, usize> = HashMap::new();
            let mut king_votes = [0usize; 3];
            let mut sum_tax_votes: HashMap<u32, usize> = HashMap::new();
            for h in cl {
                if let Some(sid) = h.first_seq {
                    *seq_votes.entry(sid).or_insert(0) += 1;
                }
                for kb in 0..3 {
                    if (h.king_mask & (1 << kb)) != 0 {
                        king_votes[kb] += 1;
                    }
                }
                if h.tax_id != 0 {
                    *sum_tax_votes.entry(h.tax_id).or_insert(0) += 1;
                }
            }

            let best_seq = seq_votes
                .into_iter()
                .max_by_key(|&(sid, c)| (c, std::cmp::Reverse(sid)))
                .map(|(sid, _)| sid);

            let (best_match, taxonomy_str, ref_len, kingdom) = if let Some(sid) = best_seq {
                let meta = &index.seqs[sid as usize];
                let tax_str = index.taxonomy.lineage_string(meta.tax_id);
                (
                    meta.accession.clone(),
                    tax_str,
                    meta.length as usize,
                    meta.kingdom,
                )
            } else {
                // Use highest-voted informative LCA tax_id with deterministic tie-breaking.
                let best_tax = sum_tax_votes
                    .into_iter()
                    .max_by_key(|&(tid, c)| (c, index.taxonomy.nodes[tid as usize].depth, std::cmp::Reverse(tid)))
                    .map(|(tid, _)| tid)
                    .unwrap_or(0);
                let k_idx = (0..3).max_by_key(|&i| (king_votes[i], std::cmp::Reverse(i))).unwrap_or(0);
                (
                    String::new(),
                    index.taxonomy.lineage_string(best_tax),
                    rrna_type.expected_len(),
                    Kingdom::from_u8(k_idx as u8),
                )
            };

            let expected = ref_len.max(rrna_type.expected_len());
            let first_h = &cl[0];
            let last_h = &cl[cl.len() - 1];

            // Only project small terminal overhangs (<= 80 bp) where minimizers may not hit gene tips.
            const MAX_TIP_PROJ: usize = 80;
            let (est_start_0, est_end_excl) = if rel_strand == 0 {
                let head_proj = if first_h.rpos <= MAX_TIP_PROJ { first_h.rpos } else { 0 };
                let tail_rem = expected.saturating_sub(last_h.rpos + k);
                let tail_proj = if tail_rem <= MAX_TIP_PROJ { tail_rem } else { 0 };
                let s = first_h.cpos.saturating_sub(head_proj);
                let e = (last_h.cpos + k + tail_proj).min(seq.len());
                (s, e)
            } else {
                // Reverse strand: first_h on contig corresponds to 3' end of ref, last_h to 5' end.
                let head_rem = expected.saturating_sub(first_h.rpos + k);
                let head_proj = if head_rem <= MAX_TIP_PROJ { head_rem } else { 0 };
                let tail_proj = if last_h.rpos <= MAX_TIP_PROJ { last_h.rpos } else { 0 };
                let s = first_h.cpos.saturating_sub(head_proj);
                let e = (last_h.cpos + k + tail_proj).min(seq.len());
                (s, e)
            };

            let est_len = est_end_excl.saturating_sub(est_start_0);
            // Guard against wild projection on noisy rep_pos: clamp within reasonable bounds around hit span.
            let (final_start_0, final_end_excl) = if est_len > (expected * 14) / 10 || est_len < raw_span {
                (first_h.cpos, (last_h.cpos + k).min(seq.len()))
            } else {
                (est_start_0, est_end_excl)
            };

            let gene_len = final_end_excl.saturating_sub(final_start_0);
            let completeness = ((gene_len as f64) / (rrna_type.expected_len() as f64)).min(1.0);
            if completeness < min_completeness {
                continue;
            }

            // Estimate identity from hit density relative to window sparsity.
            let w_eff = (index.window as f64).max(1.0);
            let expected_hits = ((gene_len as f64) / (w_eff * 0.65)).max(1.0);
            let hit_frac = ((cl.len() as f64) / expected_hits).clamp(0.05, 1.0);
            let est_id_pct = (hit_frac.powf(1.0 / (k as f64 * 0.75)) * 100.0).clamp(75.0, 100.0);
            let bit_score = (cl.len() as f64) * 3.5;
            let evalue = ((seq.len().max(1000) as f64) * 2.0_f64.powf(-bit_score * 0.5)).max(1e-180);

            out.push(RrnaCall {
                mag_id: mag_id.to_string(),
                contig_id: contig_id.to_string(),
                start: final_start_0 + 1,
                end: final_end_excl,
                strand: if rel_strand == 0 { '+' } else { '-' },
                rrna_type,
                kingdom,
                score: bit_score,
                evalue,
                completeness,
                partial: completeness < 0.80,
                best_match,
                identity_pct: est_id_pct,
                taxonomy: taxonomy_str,
            });
        }
    }
}

/// Deduplicate overlapping calls on the same contig (e.g., bacterial vs archaeal 16S on the same locus),
/// keeping the call with higher score / completeness.
fn deduplicate_calls(mut calls: Vec<RrnaCall>) -> Vec<RrnaCall> {
    calls.sort_by(|a, b| {
        a.mag_id
            .cmp(&b.mag_id)
            .then_with(|| a.contig_id.cmp(&b.contig_id))
            .then_with(|| {
                b.score
                    .partial_cmp(&a.score)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    let mut kept: Vec<RrnaCall> = Vec::with_capacity(calls.len());
    for c in calls {
        let overlaps_better = kept.iter().any(|k| {
            if k.mag_id != c.mag_id || k.contig_id != c.contig_id {
                return false;
            }
            // Never suppress a 5S rRNA call due to an adjacent SSU/LSU boundary projection.
            if (c.rrna_type == RrnaType::R5S) != (k.rrna_type == RrnaType::R5S) {
                return false;
            }
            if k.end < c.start || c.end < k.start {
                return false;
            }
            let ov = k.end.min(c.end).saturating_sub(k.start.max(c.start)) + 1;
            let shorter = k.gene_len().min(c.gene_len()).max(1);
            (ov as f64) / (shorter as f64) > 0.35
        });
        if !overlaps_better {
            kept.push(c);
        }
    }

    kept.sort_by(|a, b| {
        a.mag_id
            .cmp(&b.mag_id)
            .then_with(|| a.contig_id.cmp(&b.contig_id))
            .then_with(|| a.start.cmp(&b.start))
    });
    kept
}

/// Precomputed core lookup tables for built-in motif scanning.
struct BuiltinTables {
    bac_16s: [u32; 4096],
    bac_23s: [u32; 4096],
    arc_16s: [u32; 4096],
    arc_23s: [u32; 4096],
    euk_18s: [u32; 4096],
    euk_28s: [u32; 4096],
    s5: [u8; 4096],
}

impl BuiltinTables {
    fn new() -> Self {
        Self {
            bac_16s: build_block_core_table(BAC_16S_BLOCKS),
            bac_23s: build_block_core_table(BAC_23S_BLOCKS),
            arc_16s: build_block_core_table(ARC_16S_BLOCKS),
            arc_23s: build_block_core_table(ARC_23S_BLOCKS),
            euk_18s: build_block_core_table(EUK_18S_BLOCKS),
            euk_28s: build_block_core_table(EUK_28S_BLOCKS),
            s5: build_5s_core_table(),
        }
    }
}

/// Scan a single contig sequence using either the index or built-in universal motif models.
#[allow(clippy::too_many_arguments)]
fn scan_one_contig(
    seq: &[u8],
    mag_total_bp: u64,
    mag_id: &str,
    contig_id: &str,
    index: Option<&RrnaIndex>,
    tables: &BuiltinTables,
    kingdom: ScanKingdom,
    builtin_5s: bool,
    min_completeness: f64,
    max_evalue: f64,
) -> Vec<RrnaCall> {
    let mut calls = Vec::new();
    let orig_len = seq.len();

    if let Some(idx) = index {
        scan_contig_with_index(seq, mag_id, contig_id, idx, min_completeness, &mut calls);
        // Supplement 5S rRNA when the index has no 5S reference sequences (e.g., SILVA SSU+LSU).
        let index_has_5s = (idx.rrna_type_present_mask & RrnaType::R5S.bit()) != 0;
        if builtin_5s && !index_has_5s {
            let use_bac_5s = matches!(kingdom, ScanKingdom::All | ScanKingdom::Bac);
            scan_5s_on_strand(
                seq,
                orig_len,
                mag_total_bp,
                false,
                mag_id,
                contig_id,
                &tables.s5,
                use_bac_5s,
                min_completeness,
                max_evalue,
                &mut calls,
            );
            let rc = revcomp(seq);
            scan_5s_on_strand(
                &rc,
                orig_len,
                mag_total_bp,
                true,
                mag_id,
                contig_id,
                &tables.s5,
                use_bac_5s,
                min_completeness,
                max_evalue,
                &mut calls,
            );
        }
    } else {
        let rc = revcomp(seq);
        let run_bac = matches!(kingdom, ScanKingdom::All | ScanKingdom::Bac);
        let run_arc = matches!(kingdom, ScanKingdom::All | ScanKingdom::Arc);
        let run_euk = matches!(kingdom, ScanKingdom::All | ScanKingdom::Euk);

        for (strand_seq, is_rev) in [(seq, false), (rc.as_slice(), true)] {
            if run_bac {
                scan_blocks_on_strand(
                    strand_seq,
                    orig_len,
                    is_rev,
                    mag_id,
                    contig_id,
                    RrnaType::R16S,
                    Kingdom::Bacteria,
                    BAC_16S_BLOCKS_LEN,
                    BAC_16S_BLOCKS,
                    &tables.bac_16s,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
                scan_blocks_on_strand(
                    strand_seq,
                    orig_len,
                    is_rev,
                    mag_id,
                    contig_id,
                    RrnaType::R23S,
                    Kingdom::Bacteria,
                    BAC_23S_BLOCKS_LEN,
                    BAC_23S_BLOCKS,
                    &tables.bac_23s,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
            }
            if run_arc {
                scan_blocks_on_strand(
                    strand_seq,
                    orig_len,
                    is_rev,
                    mag_id,
                    contig_id,
                    RrnaType::R16S,
                    Kingdom::Archaea,
                    ARC_16S_BLOCKS_LEN,
                    ARC_16S_BLOCKS,
                    &tables.arc_16s,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
                scan_blocks_on_strand(
                    strand_seq,
                    orig_len,
                    is_rev,
                    mag_id,
                    contig_id,
                    RrnaType::R23S,
                    Kingdom::Archaea,
                    ARC_23S_BLOCKS_LEN,
                    ARC_23S_BLOCKS,
                    &tables.arc_23s,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
            }
            if run_euk {
                scan_blocks_on_strand(
                    strand_seq,
                    orig_len,
                    is_rev,
                    mag_id,
                    contig_id,
                    RrnaType::R18S,
                    Kingdom::Eukaryota,
                    EUK_18S_BLOCKS_LEN,
                    EUK_18S_BLOCKS,
                    &tables.euk_18s,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
                scan_blocks_on_strand(
                    strand_seq,
                    orig_len,
                    is_rev,
                    mag_id,
                    contig_id,
                    RrnaType::R28S,
                    Kingdom::Eukaryota,
                    EUK_28S_BLOCKS_LEN,
                    EUK_28S_BLOCKS,
                    &tables.euk_28s,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
            }
            if builtin_5s {
                scan_5s_on_strand(
                    strand_seq,
                    orig_len,
                    mag_total_bp,
                    is_rev,
                    mag_id,
                    contig_id,
                    &tables.s5,
                    run_bac,
                    min_completeness,
                    max_evalue,
                    &mut calls,
                );
            }
        }
    }

    deduplicate_calls(calls)
}

fn mag_id_from_path(p: &Path) -> String {
    let fname = p
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "mag".to_string());
    let mut s = fname.as_str();
    for ext in [".gz", ".fasta", ".fna", ".fa"] {
        if let Some(stripped) = s.strip_suffix(ext) {
            s = stripped;
        }
    }
    s.to_string()
}

/// Execute rRNA gene scanning across one or more assembly/MAG FASTAs.
pub fn run_scan(cfg: &ScanConfig) -> io::Result<ScanReport> {
    let t0 = Instant::now();
    let fasta_paths = collect_fasta_paths(&cfg.inputs)?;
    if fasta_paths.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no FASTA files provided to scan",
        ));
    }

    let mut inputs_check: Vec<&Path> = fasta_paths.iter().map(|p| p.as_path()).collect();
    if let Some(ref idx_p) = cfg.index_path {
        inputs_check.push(idx_p.as_path());
    }
    let mut outputs_check: Vec<(&str, &Path)> = Vec::new();
    if let Some(ref p) = cfg.outseq {
        outputs_check.push(("--outseq", p.as_path()));
    }
    if let Some(ref p) = cfg.gff_out {
        outputs_check.push(("--gff", p.as_path()));
    }
    if let Some(ref p) = cfg.summary_out {
        outputs_check.push(("--summary", p.as_path()));
    }
    if let Some(ref p) = cfg.summary_json_out {
        outputs_check.push(("--summary-json", p.as_path()));
    }
    if let Some(ref p) = cfg.genes_tsv {
        outputs_check.push(("--genes-tsv", p.as_path()));
    }
    if let Some(ref p) = cfg.contigs_tsv {
        outputs_check.push(("--contigs-tsv", p.as_path()));
    }
    validate_no_io_collisions(&inputs_check, &outputs_check)?;

    let index = match &cfg.index_path {
        Some(p) => Some(RrnaIndex::load(p)?),
        None => None,
    };
    let tables = BuiltinTables::new();
    let threads = cfg.threads.max(1);

    let mut all_calls: Vec<RrnaCall> = Vec::new();
    let mut summaries: Vec<MagMimagSummary> = Vec::new();
    let mut outseq_writer = match &cfg.outseq {
        Some(p) => Some(BufWriter::new(File::create(p)?)),
        None => None,
    };

    for path in &fasta_paths {
        let mag_id = mag_id_from_path(path);
        let mut reader = FastxReader::open(path)?;
        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut total_bp = 0u64;
        while let Some(rec) = reader.next_record()? {
            total_bp += rec.seq.len() as u64;
            contigs.push((rec.id_str().to_string(), rec.seq));
        }

        let n_contigs = contigs.len();
        let mag_calls: Vec<RrnaCall> = if threads <= 1 || contigs.len() <= 1 {
            let mut v = Vec::new();
            for (cid, seq) in &contigs {
                v.extend(scan_one_contig(
                    seq,
                    total_bp,
                    &mag_id,
                    cid,
                    index.as_ref(),
                    &tables,
                    cfg.kingdom,
                    cfg.builtin_5s,
                    cfg.min_completeness,
                    cfg.max_evalue,
                ));
            }
            v
        } else {
            let chunk_size = (contigs.len() + threads - 1) / threads;
            let mut per_thread: Vec<Vec<RrnaCall>> = vec![Vec::new(); threads];
            let idx_ref = index.as_ref();
            let tab_ref = &tables;
            let mag_ref = mag_id.as_str();
            let king = cfg.kingdom;
            let b5s = cfg.builtin_5s;
            let mc = cfg.min_completeness;
            let me = cfg.max_evalue;
            std::thread::scope(|s| {
                for (chunk, slot) in contigs.chunks(chunk_size).zip(per_thread.iter_mut()) {
                    s.spawn(move || {
                        for (cid, seq) in chunk {
                            slot.extend(scan_one_contig(
                                seq, total_bp, mag_ref, cid, idx_ref, tab_ref, king, b5s, mc, me,
                            ));
                        }
                    });
                }
            });
            per_thread.into_iter().flatten().collect()
        };

        let mut mag_calls = deduplicate_calls(mag_calls);
        mag_calls.sort_by(|a, b| a.contig_id.cmp(&b.contig_id).then_with(|| a.start.cmp(&b.start)));

        // Write extracted rRNA sequences if requested.
        if let Some(ref mut w) = outseq_writer {
            let cmap: HashMap<&str, &[u8]> =
                contigs.iter().map(|(c, s)| (c.as_str(), s.as_slice())).collect();
            for call in &mag_calls {
                if let Some(&cseq) = cmap.get(call.contig_id.as_str()) {
                    let s0 = call.start.saturating_sub(1).min(cseq.len());
                    let e0 = call.end.min(cseq.len());
                    let raw = &cseq[s0..e0];
                    let oriented = if call.strand == '-' {
                        revcomp(raw)
                    } else {
                        raw.to_vec()
                    };
                    writeln!(w, ">{}", call.gene_id())?;
                    w.write_all(&oriented)?;
                    writeln!(w)?;
                }
            }
        }

        let mut n_16s = 0usize;
        let mut n_23s = 0usize;
        let mut n_5s = 0usize;
        let mut n_18s = 0usize;
        let mut n_28s = 0usize;
        let mut n_5_8s = 0usize;
        let mut has_16s = false;
        let mut has_23s = false;
        let mut has_5s = false;
        for c in &mag_calls {
            match c.rrna_type {
                RrnaType::R16S => {
                    n_16s += 1;
                    if !c.partial {
                        has_16s = true;
                    }
                }
                RrnaType::R23S => {
                    n_23s += 1;
                    if !c.partial {
                        has_23s = true;
                    }
                }
                RrnaType::R5S => {
                    n_5s += 1;
                    if !c.partial {
                        has_5s = true;
                    }
                }
                RrnaType::R18S => n_18s += 1,
                RrnaType::R28S => n_28s += 1,
                RrnaType::R5_8S => n_5_8s += 1,
                RrnaType::Unknown => {}
            }
        }

        summaries.push(MagMimagSummary {
            mag_id,
            n_contigs,
            total_bp,
            has_16s,
            has_23s,
            has_5s,
            n_16s,
            n_23s,
            n_5s,
            n_18s,
            n_28s,
            n_5_8s,
            n_rrna: mag_calls.len(),
            mimag_rrna_complete: has_16s && has_23s && has_5s,
        });
        all_calls.extend(mag_calls);
    }

    if let Some(mut w) = outseq_writer {
        w.flush()?;
    }

    let wall_seconds = t0.elapsed().as_secs_f64();

    // Write GFF3 output (file or stdout if no file outputs were requested).
    if let Some(ref p) = cfg.gff_out {
        write_gff3(p, &all_calls)?;
    } else if cfg.summary_out.is_none()
        && cfg.summary_json_out.is_none()
        && cfg.genes_tsv.is_none()
    {
        let stdout = io::stdout();
        let mut w = BufWriter::new(stdout.lock());
        writeln!(w, "##gff-version 3")?;
        for c in &all_calls {
            writeln!(w, "{}", c.gff3_line())?;
        }
        w.flush()?;
    }

    if let Some(ref p) = cfg.summary_out {
        if p.extension().and_then(|e| e.to_str()) == Some("json") {
            write_summary_json(p, &summaries, &all_calls, wall_seconds)?;
        } else {
            write_summary_tsv(p, &summaries)?;
        }
    }
    if let Some(ref p) = cfg.summary_json_out {
        write_summary_json(p, &summaries, &all_calls, wall_seconds)?;
    }
    if let Some(ref p) = cfg.genes_tsv {
        write_danaseq_genes_tsv(p, &all_calls)?;
    }
    if let Some(ref p) = cfg.contigs_tsv {
        write_danaseq_contigs_tsv(p, &all_calls)?;
    }

    Ok(ScanReport {
        calls: all_calls,
        summaries,
        wall_seconds,
    })
}

fn write_gff3<P: AsRef<Path>>(path: P, calls: &[RrnaCall]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "##gff-version 3")?;
    for c in calls {
        writeln!(w, "{}", c.gff3_line())?;
    }
    w.flush()
}

fn write_summary_tsv<P: AsRef<Path>>(path: P, summaries: &[MagMimagSummary]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "mag_id\tn_contigs\ttotal_bp\thas_16s\thas_23s\thas_5s\tn_16s\tn_23s\tn_5s\tn_18s\tn_28s\tn_5_8s\tn_rrna\tmimag_rrna_complete"
    )?;
    for s in summaries {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.mag_id,
            s.n_contigs,
            s.total_bp,
            s.has_16s,
            s.has_23s,
            s.has_5s,
            s.n_16s,
            s.n_23s,
            s.n_5s,
            s.n_18s,
            s.n_28s,
            s.n_5_8s,
            s.n_rrna,
            s.mimag_rrna_complete
        )?;
    }
    w.flush()
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

fn write_summary_json<P: AsRef<Path>>(
    path: P,
    summaries: &[MagMimagSummary],
    calls: &[RrnaCall],
    wall_seconds: f64,
) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"wall_seconds\": {:.6},", wall_seconds)?;
    writeln!(w, "  \"n_mags\": {},", summaries.len())?;
    writeln!(w, "  \"n_rrna_total\": {},", calls.len())?;
    writeln!(w, "  \"mags\": [")?;
    for (i, s) in summaries.iter().enumerate() {
        let comma = if i + 1 < summaries.len() { "," } else { "" };
        writeln!(
            w,
            "    {{\"mag_id\": \"{}\", \"n_contigs\": {}, \"total_bp\": {}, \"has_16s\": {}, \"has_23s\": {}, \"has_5s\": {}, \"n_16s\": {}, \"n_23s\": {}, \"n_5s\": {}, \"n_18s\": {}, \"n_28s\": {}, \"n_5_8s\": {}, \"n_rrna\": {}, \"mimag_rrna_complete\": {}}}{}",
            json_escape(&s.mag_id),
            s.n_contigs,
            s.total_bp,
            s.has_16s,
            s.has_23s,
            s.has_5s,
            s.n_16s,
            s.n_23s,
            s.n_5s,
            s.n_18s,
            s.n_28s,
            s.n_5_8s,
            s.n_rrna,
            s.mimag_rrna_complete,
            comma
        )?;
    }
    writeln!(w, "  ],")?;
    writeln!(w, "  \"calls\": [")?;
    for (i, c) in calls.iter().enumerate() {
        let comma = if i + 1 < calls.len() { "," } else { "" };
        writeln!(
            w,
            "    {{\"mag_id\": \"{}\", \"contig_id\": \"{}\", \"start\": {}, \"end\": {}, \"length\": {}, \"strand\": \"{}\", \"rrna_type\": \"{}\", \"kingdom\": \"{}\", \"completeness\": {:.4}, \"score\": {:.2}, \"evalue\": {:.3e}, \"best_match\": \"{}\", \"identity_pct\": {:.2}, \"taxonomy\": \"{}\"}}{}",
            json_escape(&c.mag_id),
            json_escape(&c.contig_id),
            c.start,
            c.end,
            c.gene_len(),
            c.strand,
            c.rrna_type.name(),
            c.kingdom.name(),
            c.completeness,
            c.score,
            c.evalue,
            json_escape(&c.best_match),
            c.identity_pct,
            json_escape(&c.taxonomy),
            comma
        )?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}

fn write_danaseq_genes_tsv<P: AsRef<Path>>(path: P, calls: &[RrnaCall]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "gene_id\tcontig_id\tstart\tend\tstrand\trrna_type\tkingdom\tgene_length\tgene_completeness\tbarrnap_score\tbest_match\tvsearch_identity\tvsearch_coverage\ttaxonomy\tbest"
    )?;
    for c in calls {
        let cov = if c.identity_pct > 0.0 { 1.0 } else { 0.0 };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.2e}\t{}\t{:.1}\t{:.3}\t{}\tTrue",
            c.gene_id(),
            c.contig_id,
            c.start,
            c.end,
            c.strand,
            c.rrna_type.name(),
            c.kingdom.name(),
            c.gene_len(),
            c.completeness,
            c.evalue,
            c.best_match,
            c.identity_pct,
            cov,
            c.taxonomy
        )?;
    }
    w.flush()
}

fn write_danaseq_contigs_tsv<P: AsRef<Path>>(path: P, calls: &[RrnaCall]) -> io::Result<()> {
    let mut by_contig: BTreeMap<&str, Vec<&RrnaCall>> = BTreeMap::new();
    for c in calls {
        by_contig.entry(c.contig_id.as_str()).or_default().push(c);
    }
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "contig_id\tn_rrna_genes\trrna_types\tkingdoms\tbest_ssu_taxonomy\tbest_ssu_identity\tbest_lsu_taxonomy\tbest_lsu_identity"
    )?;
    for (cid, grp) in by_contig {
        let mut types: Vec<&str> = grp.iter().map(|c| c.rrna_type.name()).collect();
        types.sort_unstable();
        types.dedup();
        let mut kings: Vec<&str> = grp.iter().map(|c| c.kingdom.name()).collect();
        kings.sort_unstable();
        kings.dedup();
        let best_ssu = grp
            .iter()
            .filter(|c| c.rrna_type.is_ssu() && c.identity_pct > 0.0)
            .max_by(|a, b| {
                a.identity_pct
                    .partial_cmp(&b.identity_pct)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        let best_lsu = grp
            .iter()
            .filter(|c| c.rrna_type.is_lsu() && c.identity_pct > 0.0)
            .max_by(|a, b| {
                a.identity_pct
                    .partial_cmp(&b.identity_pct)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.1}",
            cid,
            grp.len(),
            types.join(","),
            kings.join(","),
            best_ssu.map(|c| c.taxonomy.as_str()).unwrap_or(""),
            best_ssu.map(|c| c.identity_pct).unwrap_or(0.0),
            best_lsu.map(|c| c.taxonomy.as_str()).unwrap_or(""),
            best_lsu.map(|c| c.identity_pct).unwrap_or(0.0),
        )?;
    }
    w.flush()
}
