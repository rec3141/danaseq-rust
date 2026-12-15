//! Built-in bacterial and archaeal 16S, 23S, and 5S rRNA gene detector.
//! Uses Rfam-derived conserved PWM motif blocks with collinear DP chaining for 16S/23S
//! and a 3-segment indel-tolerant PWM scanner for 5S (RF00001).

use crate::fasta::Contig;
use crate::rrna_motifs::{
    MotifBlock, ARC_16S_BLOCKS, ARC_16S_BLOCKS_LEN, ARC_23S_BLOCKS, ARC_23S_BLOCKS_LEN,
    BAC_16S_BLOCKS, BAC_16S_BLOCKS_LEN, BAC_23S_BLOCKS, BAC_23S_BLOCKS_LEN, RF00001_5S_CORES,
    RF00001_5S_LEN, RF00001_5S_PWM,
};

/// Subunit type of a detected ribosomal RNA gene.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub enum RrnaType {
    R16S,
    R23S,
    R5S,
}

impl RrnaType {
    pub fn name(self) -> &'static str {
        match self {
            RrnaType::R16S => "16S_rRNA",
            RrnaType::R23S => "23S_rRNA",
            RrnaType::R5S => "5S_rRNA",
        }
    }

    pub fn gene_symbol(self) -> &'static str {
        match self {
            RrnaType::R16S => "rrs",
            RrnaType::R23S => "rrl",
            RrnaType::R5S => "rrf",
        }
    }

    pub fn product(self) -> &'static str {
        match self {
            RrnaType::R16S => "16S ribosomal RNA",
            RrnaType::R23S => "23S ribosomal RNA",
            RrnaType::R5S => "5S ribosomal RNA",
        }
    }

    pub fn expected_len(self) -> usize {
        match self {
            RrnaType::R16S => 1533,
            RrnaType::R23S => 2925,
            RrnaType::R5S => 120,
        }
    }

    pub fn rfam_xref(self, kingdom: RrnaKingdom) -> &'static str {
        match (self, kingdom) {
            (RrnaType::R16S, RrnaKingdom::Bacteria) => "RFAM:RF00177",
            (RrnaType::R16S, RrnaKingdom::Archaea) => "RFAM:RF01959",
            (RrnaType::R23S, RrnaKingdom::Bacteria) => "RFAM:RF02541",
            (RrnaType::R23S, RrnaKingdom::Archaea) => "RFAM:RF02540",
            (RrnaType::R5S, _) => "RFAM:RF00001",
        }
    }

    pub fn so_xref(self) -> &'static str {
        match self {
            RrnaType::R16S => "SO:0001000",
            RrnaType::R23S => "SO:0001001",
            RrnaType::R5S => "SO:0000652",
        }
    }
}

/// Prokaryotic domain assigned to an rRNA call.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum RrnaKingdom {
    Bacteria,
    Archaea,
}

impl RrnaKingdom {
    pub fn as_str(self) -> &'static str {
        match self {
            RrnaKingdom::Bacteria => "Bacteria",
            RrnaKingdom::Archaea => "Archaea",
        }
    }
}

/// A single detected rRNA gene in 0-based half-open genomic coordinates `[start, end)`.
#[derive(Clone, Debug)]
pub struct RrnaCall {
    pub contig_index: usize,
    /// 0-based inclusive start coordinate.
    pub start: usize,
    /// 0-based exclusive end coordinate.
    pub end: usize,
    /// `+1` for forward strand, `-1` for reverse strand.
    pub strand: i8,
    pub rrna_type: RrnaType,
    pub kingdom: RrnaKingdom,
    pub score: f64,
    pub evalue: f64,
    pub completeness: f64,
    pub partial: bool,
}

/// Precomputed 6-mer seed lookup tables for all built-in rRNA models.
pub struct RrnaScanner {
    bac_16s_tbl: [u32; 4096],
    bac_23s_tbl: [u32; 4096],
    arc_16s_tbl: [u32; 4096],
    arc_23s_tbl: [u32; 4096],
    r5s_tbl: [u8; 4096],
    pub min_completeness: f64,
    pub max_evalue: f64,
}

impl RrnaScanner {
    pub fn new() -> Self {
        Self {
            bac_16s_tbl: build_block_core_table(BAC_16S_BLOCKS),
            bac_23s_tbl: build_block_core_table(BAC_23S_BLOCKS),
            arc_16s_tbl: build_block_core_table(ARC_16S_BLOCKS),
            arc_23s_tbl: build_block_core_table(ARC_23S_BLOCKS),
            r5s_tbl: build_5s_core_table(),
            min_completeness: 0.15,
            max_evalue: 1e-6,
        }
    }

    /// Scan both strands of a contig for bacterial/archaeal 16S, 23S, and 5S rRNA genes.
    pub fn scan_contig(&self, contig: &Contig, rc: &[u8]) -> Vec<RrnaCall> {
        let len = contig.len();
        if len < 80 {
            return Vec::new();
        }
        let mut raw = Vec::new();

        for (seq, is_rev) in [(&contig.seq[..], false), (rc, true)] {
            scan_blocks_on_strand(
                seq,
                len,
                is_rev,
                contig.index,
                RrnaType::R16S,
                RrnaKingdom::Bacteria,
                BAC_16S_BLOCKS_LEN,
                BAC_16S_BLOCKS,
                &self.bac_16s_tbl,
                self.min_completeness,
                self.max_evalue,
                &mut raw,
            );
            scan_blocks_on_strand(
                seq,
                len,
                is_rev,
                contig.index,
                RrnaType::R23S,
                RrnaKingdom::Bacteria,
                BAC_23S_BLOCKS_LEN,
                BAC_23S_BLOCKS,
                &self.bac_23s_tbl,
                self.min_completeness,
                self.max_evalue,
                &mut raw,
            );
            scan_blocks_on_strand(
                seq,
                len,
                is_rev,
                contig.index,
                RrnaType::R16S,
                RrnaKingdom::Archaea,
                ARC_16S_BLOCKS_LEN,
                ARC_16S_BLOCKS,
                &self.arc_16s_tbl,
                self.min_completeness,
                self.max_evalue,
                &mut raw,
            );
            scan_blocks_on_strand(
                seq,
                len,
                is_rev,
                contig.index,
                RrnaType::R23S,
                RrnaKingdom::Archaea,
                ARC_23S_BLOCKS_LEN,
                ARC_23S_BLOCKS,
                &self.arc_23s_tbl,
                self.min_completeness,
                self.max_evalue,
                &mut raw,
            );
            scan_5s_on_strand(
                seq,
                len,
                is_rev,
                contig.index,
                &self.r5s_tbl,
                self.max_evalue,
                &mut raw,
            );
        }

        // Deduplicate overlapping calls across bacterial/archaeal models, keeping highest bit score.
        raw.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut kept: Vec<RrnaCall> = Vec::new();
        for call in raw {
            let overlaps = kept.iter().any(|k| {
                let ov_s = call.start.max(k.start);
                let ov_e = call.end.min(k.end);
                ov_e > ov_s && (ov_e - ov_s) * 4 >= (call.end - call.start).min(k.end - k.start)
            });
            if !overlaps {
                kept.push(call);
            }
        }
        kept.sort_by_key(|c| (c.start, c.end));
        kept
    }
}

impl Default for RrnaScanner {
    fn default() -> Self {
        Self::new()
    }
}

#[inline(always)]
fn encode_6mer(seq: &[u8; 6]) -> usize {
    let mut v = 0usize;
    for &b in seq {
        v = (v << 2) | (b as usize & 3);
    }
    v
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
fn score_block_pwm(seq: &[u8], start: usize, blk: &MotifBlock) -> i32 {
    let mut s = 0i32;
    for j in 0..16 {
        let code = seq[start + j];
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

#[allow(clippy::too_many_arguments)]
fn scan_blocks_on_strand(
    seq: &[u8],
    orig_len: usize,
    is_rev: bool,
    contig_index: usize,
    rrna_type: RrnaType,
    kingdom: RrnaKingdom,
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

    for (i, &code) in seq.iter().enumerate() {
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

        let first = dedup[chain_idxs[0]];
        let last = dedup[*chain_idxs.last().unwrap()];
        let near_edge = first.contig_pos < 400 || last.contig_pos + 400 > orig_len;
        let min_blocks = if near_edge { 3 } else { 4 };
        let min_total_score = if rrna_type == RrnaType::R23S { 460 } else { 420 };

        if chain_idxs.len() < min_blocks || best_sc < min_total_score {
            if chain_idxs.len() < 3 {
                break;
            }
            continue;
        }

        // Only project terminal overhangs when the outermost model block itself matched;
        // partial fragments stop at the matched block boundaries so adjacent CDSs are not masked.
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

        let (start, end, strand) = if !is_rev {
            (est_start_0, est_end_excl, 1i8)
        } else {
            (orig_len - est_end_excl, orig_len - est_start_0, -1i8)
        };

        out.push(RrnaCall {
            contig_index,
            start,
            end,
            strand,
            rrna_type,
            kingdom,
            score: bit_score,
            evalue,
            completeness,
            partial: completeness < 0.80,
        });
    }
}

fn score_5s_segmented(seq: &[u8], s0: isize) -> (i32, usize, usize, usize) {
    let slen = seq.len() as isize;
    let mut best_s2 = i32::MIN;
    let mut best_sh2 = 0isize;
    for sh2 in -2isize..=2 {
        let base = s0 + sh2;
        if base + 32 < 0 || base + 68 > slen {
            continue;
        }
        let mut sc = 0i32;
        for c in 32..68 {
            let b = seq[(base + c as isize) as usize];
            sc += if b < 4 {
                RF00001_5S_PWM[c][b as usize] as i32
            } else {
                -4
            };
        }
        if sc > best_s2 {
            best_s2 = sc;
            best_sh2 = sh2;
        }
    }
    if best_s2 == i32::MIN {
        return (i32::MIN, 0, 0, 0);
    }

    let mut best_s1 = i32::MIN;
    let mut best_sh1 = best_sh2;
    let mut best_n1 = 0usize;
    for rel in -8isize..=8 {
        let sh1 = best_sh2 + rel;
        let base = s0 + sh1;
        if base + 32 > slen || base + 32 < 10 {
            continue;
        }
        let c_start = if base < 0 { (-base) as usize } else { 0 };
        if c_start >= 32 || 32 - c_start < 10 {
            continue;
        }
        let mut sc = -((rel.abs() as i32) * 5);
        for c in c_start..32 {
            let b = seq[(base + c as isize) as usize];
            sc += if b < 4 {
                RF00001_5S_PWM[c][b as usize] as i32
            } else {
                -4
            };
        }
        if sc > best_s1 {
            best_s1 = sc;
            best_sh1 = sh1;
            best_n1 = 32 - c_start;
        }
    }

    let mut best_s3 = i32::MIN;
    let mut best_sh3 = best_sh2;
    let mut best_n3 = 0usize;
    for rel in -8isize..=8 {
        let sh3 = best_sh2 + rel;
        let base = s0 + sh3;
        if base + 68 < 0 || base + 68 + 10 > slen {
            continue;
        }
        let c_end = ((slen - base) as usize).min(RF00001_5S_LEN);
        if c_end <= 68 || c_end - 68 < 10 {
            continue;
        }
        let mut sc = -((rel.abs() as i32) * 5);
        for c in 68..c_end {
            let b = seq[(base + c as isize) as usize];
            sc += if b < 4 {
                RF00001_5S_PWM[c][b as usize] as i32
            } else {
                -4
            };
        }
        if sc > best_s3 {
            best_s3 = sc;
            best_sh3 = sh3;
            best_n3 = c_end - 68;
        }
    }

    if best_s1 == i32::MIN || best_s3 == i32::MIN {
        return (i32::MIN, 0, 0, 0);
    }
    let start_0 = (s0 + best_sh1).max(0) as usize;
    let end_excl = ((s0 + best_sh3 + RF00001_5S_LEN as isize).max(0) as usize).min(seq.len());
    let n_scored = best_n1 + 36 + best_n3;
    (best_s1 + best_s2 + best_s3, start_0, end_excl, n_scored)
}

#[allow(clippy::too_many_arguments)]
fn scan_5s_on_strand(
    seq: &[u8],
    orig_len: usize,
    is_rev: bool,
    contig_index: usize,
    core_table: &[u8; 4096],
    max_evalue: f64,
    out: &mut Vec<RrnaCall>,
) {
    if seq.len() < 85 {
        return;
    }
    let mut candidates: Vec<(i32, usize, usize)> = Vec::new();
    let mut kmer6 = 0usize;
    let mut valid = 0usize;
    let mut last_eval_s0 = isize::MIN;

    for (i, &code) in seq.iter().enumerate() {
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
        let core_start = (i + 1 - 6) as isize;
        while mask != 0 {
            let c_idx = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let (coff, _) = RF00001_5S_CORES[c_idx];
            let s0 = core_start - (coff as isize);
            if s0 >= -25 && s0 + 85 <= seq.len() as isize {
                if s0 != last_eval_s0 {
                    last_eval_s0 = s0;
                    let (sc, st, en, n_scored) = score_5s_segmented(seq, s0);
                    let min_sc = (360.0 * (n_scored as f64 / RF00001_5S_LEN as f64)) as i32;
                    if n_scored >= 85 && sc >= min_sc && en > st + 80 {
                        candidates.push((sc, st, en));
                    }
                }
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

    for (sc, st, en) in kept {
        let gene_len = en - st;
        let completeness = ((gene_len as f64) / (RF00001_5S_LEN as f64)).min(1.0);
        let bit_score = (sc as f64) / 10.0;
        let evalue = ((orig_len.max(1000) as f64) * 2.0_f64.powf(-bit_score * 0.85)).max(1e-180);
        if evalue > max_evalue {
            continue;
        }
        let (start, end, strand) = if !is_rev {
            (st, en, 1i8)
        } else {
            (orig_len - en, orig_len - st, -1i8)
        };
        out.push(RrnaCall {
            contig_index,
            start,
            end,
            strand,
            rrna_type: RrnaType::R5S,
            kingdom: RrnaKingdom::Bacteria,
            score: bit_score,
            evalue,
            completeness,
            partial: completeness < 0.80,
        });
    }
}
