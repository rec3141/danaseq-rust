//! Polypolish + Pilon short-read hybrid consensus polisher.
//!
//! Supports multi-mapped (`ambig=all` / secondary) alignments, Polypolish empirical
//! insert-size filtering with `1/N` fractional pileup weighting, CIGAR indel
//! left-normalization, and constant-memory streaming for coordinate-sorted BAMs.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use crate::align::{
    collect_primary_seq_cache, detect_format, for_each_alignment_raw, resolve_secondary_seq,
    scan_alignment_metadata, AlignFormat, Alignment, CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M, CIGAR_N,
    CIGAR_S, CIGAR_X,
};
use crate::fasta::{base_to_2bit, bit2_to_base, contig_index_map, Contig};
use crate::insert_filter::{compute_alignment_weights, FilterSummary, WEIGHT_SCALE};

/// Configuration for the `polish` subcommand.
#[derive(Clone, Debug)]
pub struct PolishConfig {
    pub min_depth: f64,
    pub min_frac: f64,
    /// Maximum fraction of depth still supporting the draft base/state to allow an edit
    /// (Polypolish `fraction_invalid`, prevents 50/50 repeat-copy homogenization).
    pub max_ref_frac: f64,
    pub max_indel: usize,
    pub min_base_qual: u8,
    pub insert_filter: bool,
    pub low_percentile: f64,
    pub high_percentile: f64,
    pub threads: usize,
    pub quiet: bool,
}

impl Default for PolishConfig {
    fn default() -> Self {
        Self {
            min_depth: 5.0,
            min_frac: 0.5,
            max_ref_frac: 0.2,
            max_indel: 50,
            min_base_qual: 10,
            insert_filter: true,
            low_percentile: 0.1,
            high_percentile: 99.9,
            threads: 2,
            quiet: false,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EditKind {
    Snp,
    Ins,
    Del,
}

impl EditKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            EditKind::Snp => "SNP",
            EditKind::Ins => "INS",
            EditKind::Del => "DEL",
        }
    }
}

/// Single applied sequence edit recorded for audit output (`--changes`).
#[derive(Clone, Debug)]
pub struct PolishEdit {
    pub contig_idx: usize,
    pub pos0: usize, // 0-based reference position (for INS: insertion before pos0)
    pub kind: EditKind,
    pub ref_seq: Vec<u8>,
    pub alt_seq: Vec<u8>,
    pub depth: f64,
    pub alt_weight: f64,
    pub alt_frac: f64,
    pub is_homopolymer: bool,
    pub vcf_anchor_base: u8,
}

/// Aggregated statistics for a polishing run.
#[derive(Clone, Debug, Default)]
pub struct PolishStats {
    pub contigs: usize,
    pub draft_bp: usize,
    pub polished_bp: usize,
    pub positions_covered_min_depth: usize,
    pub alignments_mapped_seen: u64,
    pub secondary_alignments_seen: u64,
    pub filter: FilterSummary,
    pub total_edits: usize,
    pub snps_fixed: usize,
    pub ins_events_fixed: usize,
    pub ins_bp_added: usize,
    pub del_events_fixed: usize,
    pub del_bp_removed: usize,
    pub homopolymer_indels_fixed: usize,
    pub wall_s: f64,
    pub throughput_mbp_per_s: f64,
    pub streamed_sorted: bool,
}

#[derive(Clone, Default)]
struct PileupCol {
    /// Fixed-point weights (`WEIGHT_SCALE = 1000`) for A, C, G, T, DEL.
    counts: [u32; 5],
    /// Weight of reads spanning the junction immediately before this position.
    span_w: u32,
}

impl PileupCol {
    #[inline]
    fn clear(&mut self) {
        self.counts = [0; 5];
        self.span_w = 0;
    }

    #[inline]
    fn total_depth_w(&self) -> u32 {
        self.counts[0]
            .saturating_add(self.counts[1])
            .saturating_add(self.counts[2])
            .saturating_add(self.counts[3])
            .saturating_add(self.counts[4])
    }
}

/// Insertion allele tally at a single reference junction.
#[derive(Clone, Default)]
struct InsBucket {
    alleles: Vec<(Vec<u8>, u32)>,
}

impl InsBucket {
    #[inline]
    fn add(&mut self, seq: &[u8], weight: u32) {
        for (s, w) in &mut self.alleles {
            if s.as_slice() == seq {
                *w = w.saturating_add(weight);
                return;
            }
        }
        if self.alleles.len() < 16 {
            self.alleles.push((seq.to_vec(), weight));
        }
    }

    fn best(&self) -> Option<(&[u8], u32)> {
        let mut best_i: Option<usize> = None;
        let mut best_w = 0u32;
        for (i, (s, w)) in self.alleles.iter().enumerate() {
            if *w > best_w || (*w == best_w && best_i.map_or(true, |bi| s < &self.alleles[bi].0)) {
                best_w = *w;
                best_i = Some(i);
            }
        }
        best_i.map(|i| (self.alleles[i].0.as_slice(), best_w))
    }
}

/// Returns true if all bytes in `s` equal a single ACGT base.
#[inline]
fn homopolymer_base(s: &[u8]) -> Option<u8> {
    let &first = s.first()?;
    if base_to_2bit(first).is_none() {
        return None;
    }
    if s.iter().all(|&b| b == first) {
        Some(first)
    } else {
        None
    }
}

#[inline]
fn is_homopolymer_ins(ref_seq: &[u8], pos: usize, ins: &[u8]) -> bool {
    let Some(b) = homopolymer_base(ins) else {
        return false;
    };
    (pos > 0 && ref_seq[pos - 1] == b) || (pos < ref_seq.len() && ref_seq[pos] == b)
}

#[inline]
fn is_homopolymer_del(ref_seq: &[u8], start: usize, end: usize) -> bool {
    let Some(b) = homopolymer_base(&ref_seq[start..end]) else {
        return false;
    };
    let mut run = end - start;
    if start > 0 && ref_seq[start - 1] == b {
        run += 1;
    }
    if end < ref_seq.len() && ref_seq[end] == b {
        run += 1;
    }
    run >= 2
}

/// Normalized alignment event produced from a single read CIGAR.
struct NormAln {
    /// Reference positions with base calls `(rpos, base_idx_0..4)` after edge/qual filtering.
    bases: Vec<(usize, u8)>,
    /// Reference positions with deletion calls.
    dels: Vec<usize>,
    /// Left-normalized insertions `(junction_rpos, seq)`.
    ins: Vec<(usize, Vec<u8>)>,
    /// Effective covered reference interval `[eff_start, eff_end)` for insertion spanning depth.
    eff_start: usize,
    eff_end: usize,
}

/// Extracts left-normalized base, deletion, and insertion events from an alignment.
fn extract_normalized_events(
    aln: &Alignment,
    ref_seq: &[u8],
    max_indel: usize,
    min_base_qual: u8,
    out: &mut NormAln,
) {
    out.bases.clear();
    out.dels.clear();
    out.ins.clear();
    out.eff_start = usize::MAX;
    out.eff_end = 0;

    if aln.seq.is_empty() || aln.cigar.is_empty() {
        return;
    }
    let ref_len = ref_seq.len();
    let seq_len = aln.seq.len();
    let has_qual = aln.qual.len() == seq_len;

    // Detect leading/trailing soft clips to guard 2 bp next to clipped ends.
    let mut lead_s = 0usize;
    let mut trail_s = 0usize;
    for &c in &aln.cigar {
        let op = (c & 0xF) as u8;
        let n = (c >> 4) as usize;
        if op == CIGAR_S {
            lead_s = n;
            break;
        } else if op != 5 {
            // not H
            break;
        }
    }
    for &c in aln.cigar.iter().rev() {
        let op = (c & 0xF) as u8;
        let n = (c >> 4) as usize;
        if op == CIGAR_S {
            trail_s = n;
            break;
        } else if op != 5 {
            break;
        }
    }
    let q_min = if lead_s > 0 { lead_s + 2 } else { 0 };
    let q_max = if trail_s > 0 {
        seq_len.saturating_sub(trail_s + 2)
    } else {
        seq_len
    };

    // Represent match runs and indels explicitly so we can left-normalize indels safely.
    let align_start = aln.pos as usize;
    let mut rpos = align_start;
    let mut qpos = 0usize;

    // Track exact match positions on the read for left-normalization checks.
    // We store `(rpos, qpos, len)` segments of M/=/X plus pending indels.
    #[derive(Clone)]
    enum Seg {
        Match { rpos: usize, qpos: usize, len: usize },
        Del { rpos: usize, len: usize },
        Ins { rpos: usize, seq: Vec<u8>, qpos: usize },
    }
    let mut segs: Vec<Seg> = Vec::with_capacity(aln.cigar.len());

    for &c in &aln.cigar {
        let op = (c & 0xF) as u8;
        let n = (c >> 4) as usize;
        match op {
            CIGAR_M | CIGAR_EQ | CIGAR_X => {
                if rpos < ref_len && qpos < seq_len {
                    let take = n.min(ref_len - rpos).min(seq_len - qpos);
                    if take > 0 {
                        segs.push(Seg::Match { rpos, qpos, len: take });
                    }
                }
                rpos += n;
                qpos += n;
            }
            CIGAR_I => {
                if qpos + n <= seq_len && n > 0 && n <= max_indel && rpos <= ref_len {
                    segs.push(Seg::Ins {
                        rpos,
                        seq: aln.seq[qpos..qpos + n].to_vec(),
                        qpos,
                    });
                }
                qpos += n;
            }
            CIGAR_D => {
                if rpos + n <= ref_len && n > 0 && n <= max_indel {
                    segs.push(Seg::Del { rpos, len: n });
                }
                rpos += n;
            }
            CIGAR_N => {
                rpos += n;
            }
            CIGAR_S => {
                qpos += n;
            }
            _ => {}
        }
    }

    // Left-normalize every Del and Ins across its immediately preceding Match segment.
    for idx in 1..segs.len() {
        let can_shift = matches!(segs[idx - 1], Seg::Match { .. });
        if !can_shift {
            continue;
        }
        match segs[idx].clone() {
            Seg::Del { rpos: mut d_rpos, len: d_len } => {
                let (m_rpos, m_qpos, mut m_len) = match segs[idx - 1] {
                    Seg::Match { rpos, qpos, len } => (rpos, qpos, len),
                    _ => unreachable!(),
                };
                let mut shifted = 0usize;
                while m_len > 0 && d_rpos > m_rpos {
                    let prev_r = d_rpos - 1;
                    let prev_q = m_qpos + m_len - 1;
                    let tail_r = d_rpos + d_len - 1;
                    if tail_r < ref_len
                        && prev_q < seq_len
                        && ref_seq[prev_r] == ref_seq[tail_r]
                        && aln.seq[prev_q] == ref_seq[prev_r]
                    {
                        d_rpos -= 1;
                        m_len -= 1;
                        shifted += 1;
                    } else {
                        break;
                    }
                }
                if shifted > 0 {
                    segs[idx - 1] = Seg::Match {
                        rpos: m_rpos,
                        qpos: m_qpos,
                        len: m_len,
                    };
                    segs[idx] = Seg::Del { rpos: d_rpos, len: d_len };
                    // Append the shifted match bases after the deletion via direct recording below.
                    // The shifted match bases match `ref_seq[d_rpos + d_len .. d_rpos + d_len + shifted]`.
                    for k in 0..shifted {
                        let rr = d_rpos + d_len + k;
                        let qq = m_qpos + m_len + k;
                        if qq >= q_min && qq < q_max {
                            if !has_qual || aln.qual[qq] >= min_base_qual {
                                if let Some(b2) = base_to_2bit(aln.seq[qq]) {
                                    out.bases.push((rr, b2));
                                }
                            }
                            out.eff_start = out.eff_start.min(rr);
                            out.eff_end = out.eff_end.max(rr + 1);
                        }
                    }
                }
            }
            Seg::Ins {
                rpos: mut i_rpos,
                mut seq,
                qpos: i_qpos,
            } => {
                let (m_rpos, m_qpos, mut m_len) = match segs[idx - 1] {
                    Seg::Match { rpos, qpos, len } => (rpos, qpos, len),
                    _ => unreachable!(),
                };
                let mut shifted = 0usize;
                while m_len > 0 && i_rpos > m_rpos {
                    let prev_r = i_rpos - 1;
                    let prev_q = m_qpos + m_len - 1;
                    if prev_q < seq_len
                        && aln.seq[prev_q] == ref_seq[prev_r]
                        && *seq.last().unwrap() == ref_seq[prev_r]
                    {
                        let last = seq.pop().unwrap();
                        seq.insert(0, last);
                        i_rpos -= 1;
                        m_len -= 1;
                        shifted += 1;
                    } else {
                        break;
                    }
                }
                if shifted > 0 {
                    segs[idx - 1] = Seg::Match {
                        rpos: m_rpos,
                        qpos: m_qpos,
                        len: m_len,
                    };
                    segs[idx] = Seg::Ins {
                        rpos: i_rpos,
                        seq,
                        qpos: i_qpos.saturating_sub(shifted),
                    };
                    for k in 0..shifted {
                        let rr = i_rpos + k;
                        let qq = m_qpos + m_len + k;
                        if qq >= q_min && qq < q_max {
                            if !has_qual || aln.qual[qq] >= min_base_qual {
                                if let Some(b2) = base_to_2bit(aln.seq[qq]) {
                                    out.bases.push((rr, b2));
                                }
                            }
                            out.eff_start = out.eff_start.min(rr);
                            out.eff_end = out.eff_end.max(rr + 1);
                        }
                    }
                }
            }
            Seg::Match { .. } => {}
        }
    }

    // Materialize normalized segments into base/del/ins events.
    for seg in segs {
        match seg {
            Seg::Match { rpos, qpos, len } => {
                for k in 0..len {
                    let qq = qpos + k;
                    let rr = rpos + k;
                    if qq < q_min || qq >= q_max {
                        continue;
                    }
                    out.eff_start = out.eff_start.min(rr);
                    out.eff_end = out.eff_end.max(rr + 1);
                    if has_qual && aln.qual[qq] < min_base_qual {
                        continue;
                    }
                    if let Some(b2) = base_to_2bit(aln.seq[qq]) {
                        out.bases.push((rr, b2));
                    }
                }
            }
            Seg::Del { rpos, len } => {
                out.eff_start = out.eff_start.min(rpos);
                out.eff_end = out.eff_end.max(rpos + len);
                for k in 0..len {
                    out.dels.push(rpos + k);
                }
            }
            Seg::Ins { rpos, seq, qpos } => {
                if qpos >= q_min && qpos + seq.len() <= q_max && !seq.contains(&b'N') {
                    out.ins.push((rpos, seq));
                }
            }
        }
    }
}

/// Calls consensus sequentially across a finalized range of positions, coalescing deletions.
struct ConsensusBuilder<'a> {
    contig_idx: usize,
    ref_seq: &'a [u8],
    min_depth_w: u32,
    min_frac: f64,
    max_ref_frac: f64,
    out_seq: Vec<u8>,
    edits: Vec<PolishEdit>,
    covered_positions: usize,
    pending_del_start: Option<usize>,
    pending_del_depth_sum: f64,
    pending_del_weight_sum: f64,
}

impl<'a> ConsensusBuilder<'a> {
    fn new(contig_idx: usize, ref_seq: &'a [u8], cfg: &PolishConfig) -> Self {
        Self {
            contig_idx,
            ref_seq,
            min_depth_w: (cfg.min_depth * WEIGHT_SCALE as f64).round() as u32,
            min_frac: cfg.min_frac,
            max_ref_frac: cfg.max_ref_frac,
            out_seq: Vec::with_capacity(ref_seq.len() + ref_seq.len() / 64),
            edits: Vec::new(),
            covered_positions: 0,
            pending_del_start: None,
            pending_del_depth_sum: 0.0,
            pending_del_weight_sum: 0.0,
        }
    }

    fn flush_pending_del(&mut self, end_pos: usize) {
        let Some(start) = self.pending_del_start.take() else {
            return;
        };
        let len = end_pos - start;
        if len == 0 {
            return;
        }
        let avg_depth = self.pending_del_depth_sum / len as f64;
        let avg_w = self.pending_del_weight_sum / len as f64;
        let frac = if avg_depth > 0.0 { avg_w / avg_depth } else { 0.0 };
        let anchor = if start > 0 {
            self.ref_seq[start - 1]
        } else if end_pos < self.ref_seq.len() {
            self.ref_seq[end_pos]
        } else {
            b'N'
        };
        self.edits.push(PolishEdit {
            contig_idx: self.contig_idx,
            pos0: start,
            kind: EditKind::Del,
            ref_seq: self.ref_seq[start..end_pos].to_vec(),
            alt_seq: Vec::new(),
            depth: avg_depth,
            alt_weight: avg_w,
            alt_frac: frac,
            is_homopolymer: is_homopolymer_del(self.ref_seq, start, end_pos),
            vcf_anchor_base: anchor,
        });
        self.pending_del_depth_sum = 0.0;
        self.pending_del_weight_sum = 0.0;
    }

    #[inline]
    fn process_pos(&mut self, pos: usize, col: &PileupCol, ins_bucket: Option<&InsBucket>) {
        // 1. Check insertion immediately before `pos`.
        if let Some(bucket) = ins_bucket {
            if col.span_w >= self.min_depth_w {
                if let Some((best_seq, best_w)) = bucket.best() {
                    let total_ins_w: u32 = bucket.alleles.iter().map(|(_, w)| *w).sum();
                    let no_ins_w = col.span_w.saturating_sub(total_ins_w);
                    let no_ins_frac = no_ins_w as f64 / col.span_w as f64;
                    let frac = best_w as f64 / col.span_w as f64;
                    if best_w > no_ins_w && frac >= self.min_frac && no_ins_frac <= self.max_ref_frac
                    {
                        self.flush_pending_del(pos);
                        let anchor = if pos > 0 {
                            self.ref_seq[pos - 1]
                        } else if pos < self.ref_seq.len() {
                            self.ref_seq[pos]
                        } else {
                            b'N'
                        };
                        self.out_seq.extend_from_slice(best_seq);
                        self.edits.push(PolishEdit {
                            contig_idx: self.contig_idx,
                            pos0: pos,
                            kind: EditKind::Ins,
                            ref_seq: Vec::new(),
                            alt_seq: best_seq.to_vec(),
                            depth: col.span_w as f64 / WEIGHT_SCALE as f64,
                            alt_weight: best_w as f64 / WEIGHT_SCALE as f64,
                            alt_frac: frac,
                            is_homopolymer: is_homopolymer_ins(self.ref_seq, pos, best_seq),
                            vcf_anchor_base: anchor,
                        });
                    }
                }
            }
        }

        // 2. Check substitution or deletion at `pos`.
        let depth_w = col.total_depth_w();
        let ref_base = self.ref_seq[pos];
        if depth_w < self.min_depth_w {
            self.flush_pending_del(pos);
            self.out_seq.push(ref_base);
            return;
        }
        self.covered_positions += 1;

        let mut best_state = 0usize;
        let mut best_w = col.counts[0];
        for s in 1..5 {
            if col.counts[s] > best_w {
                best_w = col.counts[s];
                best_state = s;
            }
        }
        let frac = best_w as f64 / depth_w as f64;
        let ref_w = base_to_2bit(ref_base).map(|b2| col.counts[b2 as usize]).unwrap_or(0);
        let ref_frac = ref_w as f64 / depth_w as f64;

        if best_state == 4
            && best_w > ref_w
            && frac >= self.min_frac
            && ref_frac <= self.max_ref_frac
        {
            if self.pending_del_start.is_none() {
                self.pending_del_start = Some(pos);
            }
            self.pending_del_depth_sum += depth_w as f64 / WEIGHT_SCALE as f64;
            self.pending_del_weight_sum += best_w as f64 / WEIGHT_SCALE as f64;
        } else {
            self.flush_pending_del(pos);
            if best_state < 4 {
                let alt_base = bit2_to_base(best_state as u8);
                if alt_base != ref_base
                    && best_w > ref_w
                    && frac >= self.min_frac
                    && ref_frac <= self.max_ref_frac
                {
                    self.out_seq.push(alt_base);
                    self.edits.push(PolishEdit {
                        contig_idx: self.contig_idx,
                        pos0: pos,
                        kind: EditKind::Snp,
                        ref_seq: vec![ref_base],
                        alt_seq: vec![alt_base],
                        depth: depth_w as f64 / WEIGHT_SCALE as f64,
                        alt_weight: best_w as f64 / WEIGHT_SCALE as f64,
                        alt_frac: frac,
                        is_homopolymer: false,
                        vcf_anchor_base: ref_base,
                    });
                } else {
                    self.out_seq.push(ref_base);
                }
            } else {
                self.out_seq.push(ref_base);
            }
        }
    }

    fn finish(mut self, trailing_ins: Option<(&InsBucket, u32)>) -> (Vec<u8>, Vec<PolishEdit>, usize) {
        let len = self.ref_seq.len();
        self.flush_pending_del(len);
        if let Some((bucket, span_w)) = trailing_ins {
            if span_w >= self.min_depth_w {
                if let Some((best_seq, best_w)) = bucket.best() {
                    let total_ins_w: u32 = bucket.alleles.iter().map(|(_, w)| *w).sum();
                    let no_ins_w = span_w.saturating_sub(total_ins_w);
                    let no_ins_frac = no_ins_w as f64 / span_w as f64;
                    let frac = best_w as f64 / span_w as f64;
                    if best_w > no_ins_w && frac >= self.min_frac && no_ins_frac <= self.max_ref_frac
                    {
                        let anchor = self.ref_seq.last().copied().unwrap_or(b'N');
                        self.out_seq.extend_from_slice(best_seq);
                        self.edits.push(PolishEdit {
                            contig_idx: self.contig_idx,
                            pos0: len,
                            kind: EditKind::Ins,
                            ref_seq: Vec::new(),
                            alt_seq: best_seq.to_vec(),
                            depth: span_w as f64 / WEIGHT_SCALE as f64,
                            alt_weight: best_w as f64 / WEIGHT_SCALE as f64,
                            alt_frac: frac,
                            is_homopolymer: is_homopolymer_ins(self.ref_seq, len, best_seq),
                            vcf_anchor_base: anchor,
                        });
                    }
                }
            }
        }
        (self.out_seq, self.edits, self.covered_positions)
    }
}

/// Checks if metadata appears strictly contig-grouped and coordinate-sorted.
fn is_coordinate_sorted(metas: &[crate::align::CompactAlnMeta]) -> bool {
    let mut seen_contigs: HashSet<u32> = HashSet::new();
    let mut prev_cid: Option<u32> = None;
    let mut prev_pos: u32 = 0;
    for m in metas {
        match prev_cid {
            None => {
                prev_cid = Some(m.contig_idx);
                prev_pos = m.pos;
            }
            Some(pc) if pc == m.contig_idx => {
                if m.pos < prev_pos {
                    return false;
                }
                prev_pos = m.pos;
            }
            Some(pc) => {
                seen_contigs.insert(pc);
                if seen_contigs.contains(&m.contig_idx) {
                    return false;
                }
                prev_cid = Some(m.contig_idx);
                prev_pos = m.pos;
            }
        }
    }
    true
}

/// Runs hybrid short-read polishing on `draft_contigs` using alignments from `align_path`.
pub fn polish_contigs<P: AsRef<Path>>(
    draft_contigs: &[Contig],
    align_path: P,
    explicit_format: Option<AlignFormat>,
    cfg: &PolishConfig,
) -> io::Result<(Vec<Contig>, Vec<PolishEdit>, PolishStats)> {
    let t0 = Instant::now();
    let format = detect_format(&align_path, explicit_format)?;
    let contig_map = contig_index_map(draft_contigs);

    // Pass 1: Compact metadata scan for Polypolish insert-size filtering and sort-order detection.
    let (mut metas, mapped_seen, secondary_seen, raw_need_seq_cache) =
        scan_alignment_metadata(&align_path, format, &contig_map, cfg.threads)?;
    let sorted = is_coordinate_sorted(&metas);
    let total_alns = metas.len();

    let (weights, filter_summary) = compute_alignment_weights(
        &mut metas,
        total_alns,
        cfg.insert_filter,
        cfg.low_percentile,
        cfg.high_percentile,
        cfg.max_indel,
    );

    // Only fetch primary SEQ for empty-SEQ secondary alignments that survived filtering.
    let mut need_seq_cache: HashSet<(u64, bool)> = HashSet::new();
    if !raw_need_seq_cache.is_empty() {
        for m in &metas {
            if m.empty_seq && weights[m.aln_idx as usize] > 0 {
                need_seq_cache.insert((m.qname_hash, (m.flag & 0x80) != 0));
            }
        }
    }
    drop(metas);

    let seq_cache = collect_primary_seq_cache(
        &align_path,
        format,
        &contig_map,
        cfg.threads,
        &need_seq_cache,
    )?;

    let (polished, all_edits, total_covered) = if sorted {
        polish_streaming_sorted(
            draft_contigs,
            &align_path,
            format,
            &contig_map,
            &weights,
            &seq_cache,
            cfg,
        )?
    } else {
        polish_unsorted_batched(
            draft_contigs,
            &align_path,
            format,
            &contig_map,
            &weights,
            &seq_cache,
            cfg,
        )?
    };

    let wall_s = t0.elapsed().as_secs_f64();
    let draft_bp: usize = draft_contigs.iter().map(|c| c.seq.len()).sum();
    let polished_bp: usize = polished.iter().map(|c| c.seq.len()).sum();

    let mut stats = PolishStats {
        contigs: draft_contigs.len(),
        draft_bp,
        polished_bp,
        positions_covered_min_depth: total_covered,
        alignments_mapped_seen: mapped_seen,
        secondary_alignments_seen: secondary_seen,
        filter: filter_summary,
        wall_s,
        throughput_mbp_per_s: if wall_s > 0.0 {
            (draft_bp as f64 / 1e6) / wall_s
        } else {
            0.0
        },
        streamed_sorted: sorted,
        ..Default::default()
    };

    for e in &all_edits {
        stats.total_edits += 1;
        match e.kind {
            EditKind::Snp => stats.snps_fixed += 1,
            EditKind::Ins => {
                stats.ins_events_fixed += 1;
                stats.ins_bp_added += e.alt_seq.len();
                if e.is_homopolymer {
                    stats.homopolymer_indels_fixed += 1;
                }
            }
            EditKind::Del => {
                stats.del_events_fixed += 1;
                stats.del_bp_removed += e.ref_seq.len();
                if e.is_homopolymer {
                    stats.homopolymer_indels_fixed += 1;
                }
            }
        }
    }

    Ok((polished, all_edits, stats))
}

/// Constant-memory sliding ring buffer polisher for coordinate-sorted BAM/SAM streams.
fn polish_streaming_sorted<P: AsRef<Path>>(
    draft_contigs: &[Contig],
    align_path: P,
    format: AlignFormat,
    contig_map: &HashMap<String, usize>,
    weights: &[u16],
    seq_cache: &HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)>,
    cfg: &PolishConfig,
) -> io::Result<(Vec<Contig>, Vec<PolishEdit>, usize)> {
    const RING_LEN: usize = 131_072; // 128 kb power-of-2 ring buffer (~3.1 MB RAM)
    const RING_MASK: usize = RING_LEN - 1;
    const SAFETY_LAG: usize = 1024;

    let mut polished: Vec<Contig> = draft_contigs.to_vec();
    let mut all_edits: Vec<PolishEdit> = Vec::new();
    let mut total_covered = 0usize;

    let mut ring: Vec<PileupCol> = vec![PileupCol::default(); RING_LEN];
    let mut ins_map: HashMap<usize, InsBucket> = HashMap::new();
    let mut norm = NormAln {
        bases: Vec::with_capacity(256),
        dels: Vec::with_capacity(32),
        ins: Vec::with_capacity(8),
        eff_start: 0,
        eff_end: 0,
    };

    struct ActiveContig<'a> {
        cid: usize,
        flushed_until: usize,
        trail_span_w: u32,
        builder: ConsensusBuilder<'a>,
    }

    let mut active: Option<ActiveContig<'_>> = None;

    let flush_up_to = |act: &mut ActiveContig<'_>,
                       target: usize,
                       ring: &mut [PileupCol],
                       ins_map: &mut HashMap<usize, InsBucket>| {
        let limit = target.min(act.builder.ref_seq.len());
        while act.flushed_until < limit {
            let p = act.flushed_until;
            let slot = p & RING_MASK;
            let ins_b = ins_map.remove(&p);
            act.builder.process_pos(p, &ring[slot], ins_b.as_ref());
            ring[slot].clear();
            act.flushed_until += 1;
        }
    };

    let mut aln_idx = 0usize;
    for_each_alignment_raw(align_path, format, contig_map, cfg.threads, false, false, |aln| {
        if aln.is_unmapped() || aln.is_qc_or_dup() || aln.is_supplementary() {
            return;
        }
        let Some(cid) = aln.contig_idx else {
            return;
        };
        let idx = aln_idx;
        aln_idx += 1;
        let w = *weights.get(idx).unwrap_or(&0) as u32;
        if w == 0 {
            return;
        }
        if aln.seq.is_empty() && !resolve_secondary_seq(aln, seq_cache) {
            return;
        }

        // Switch active contig if needed.
        let switching = active.as_ref().map_or(true, |a| a.cid != cid);
        if switching {
            if let Some(mut prev) = active.take() {
                let len = prev.builder.ref_seq.len();
                flush_up_to(&mut prev, len, &mut ring, &mut ins_map);
                let trail_ins = ins_map.remove(&len);
                let (seq, edits, cov) =
                    prev.builder.finish(trail_ins.as_ref().map(|b| (b, prev.trail_span_w)));
                polished[prev.cid].seq = seq;
                all_edits.extend(edits);
                total_covered += cov;
                ins_map.clear();
            }
            active = Some(ActiveContig {
                cid,
                flushed_until: 0,
                trail_span_w: 0,
                builder: ConsensusBuilder::new(cid, &draft_contigs[cid].seq, cfg),
            });
        }

        let act = active.as_mut().unwrap();
        let ref_seq = &draft_contigs[cid].seq;

        // Flush finalized positions behind `aln.pos - SAFETY_LAG`.
        let safe_target = (aln.pos as usize).saturating_sub(SAFETY_LAG);
        if safe_target > act.flushed_until {
            flush_up_to(act, safe_target, &mut ring, &mut ins_map);
        }

        // Fast path for pure single-op M/=/X alignments (~90%+ of short reads): zero allocation.
        if aln.cigar.len() == 1 {
            let op_val = aln.cigar[0];
            let op = (op_val & 0xF) as u8;
            if matches!(op, CIGAR_M | CIGAR_EQ | CIGAR_X) {
                let rstart = aln.pos as usize;
                let n = ((op_val >> 4) as usize)
                    .min(aln.seq.len())
                    .min(ref_seq.len().saturating_sub(rstart));
                let rend = rstart + n;
                if rend > act.flushed_until + RING_LEN - 4 {
                    let needed_flush = rend.saturating_sub(RING_LEN - 4);
                    flush_up_to(act, needed_flush, &mut ring, &mut ins_map);
                }
                let has_qual = aln.qual.len() == aln.seq.len();
                let min_q = cfg.min_base_qual;
                let start_k = act.flushed_until.saturating_sub(rstart);
                let end_k = n.min((act.flushed_until + RING_LEN).saturating_sub(rstart));
                for k in start_k..end_k {
                    let rpos = rstart + k;
                    let c = &mut ring[rpos & RING_MASK];
                    if k > 0 {
                        c.span_w = c.span_w.saturating_add(w);
                    }
                    if has_qual && aln.qual[k] < min_q {
                        continue;
                    }
                    if let Some(b2) = base_to_2bit(aln.seq[k]) {
                        c.counts[b2 as usize] = c.counts[b2 as usize].saturating_add(w);
                    }
                }
                if n > 0 && rend == ref_seq.len() {
                    act.trail_span_w = act.trail_span_w.saturating_add(w);
                }
                return;
            }
        }

        extract_normalized_events(aln, ref_seq, cfg.max_indel, cfg.min_base_qual, &mut norm);

        // Guard against any alignment wider than the ring buffer.
        if norm.eff_end > act.flushed_until + RING_LEN - 4 {
            let needed_flush = norm.eff_end.saturating_sub(RING_LEN - 4);
            flush_up_to(act, needed_flush, &mut ring, &mut ins_map);
        }

        for &(rpos, b2) in &norm.bases {
            if rpos >= act.flushed_until && rpos < act.flushed_until + RING_LEN {
                let c = &mut ring[rpos & RING_MASK];
                c.counts[b2 as usize] = c.counts[b2 as usize].saturating_add(w);
            }
        }
        for &rpos in &norm.dels {
            if rpos >= act.flushed_until && rpos < act.flushed_until + RING_LEN {
                let c = &mut ring[rpos & RING_MASK];
                c.counts[4] = c.counts[4].saturating_add(w);
            }
        }
        if norm.eff_start < norm.eff_end {
            let j_start = (norm.eff_start + 1).max(act.flushed_until);
            let j_end = norm.eff_end.min(ref_seq.len()).min(act.flushed_until + RING_LEN);
            for j in j_start..j_end {
                let c = &mut ring[j & RING_MASK];
                c.span_w = c.span_w.saturating_add(w);
            }
            if norm.eff_end == ref_seq.len() {
                act.trail_span_w = act.trail_span_w.saturating_add(w);
            }
        }
        for (jpos, iseq) in &norm.ins {
            if *jpos >= act.flushed_until && *jpos <= ref_seq.len() {
                ins_map.entry(*jpos).or_default().add(iseq, w);
            }
        }
    })?;

    if let Some(mut prev) = active.take() {
        let len = prev.builder.ref_seq.len();
        flush_up_to(&mut prev, len, &mut ring, &mut ins_map);
        let trail_ins = ins_map.remove(&len);
        let (seq, edits, cov) =
            prev.builder.finish(trail_ins.as_ref().map(|b| (b, prev.trail_span_w)));
        polished[prev.cid].seq = seq;
        all_edits.extend(edits);
        total_covered += cov;
    }

    // Keep edits sorted by contig index then position.
    all_edits.sort_by_key(|e| (e.contig_idx, e.pos0));
    Ok((polished, all_edits, total_covered))
}

/// Batched pileup polisher for unsorted SAM/BAM streams (caps pileup RAM at ~15 Mbp per batch).
fn polish_unsorted_batched<P: AsRef<Path>>(
    draft_contigs: &[Contig],
    align_path: P,
    format: AlignFormat,
    contig_map: &HashMap<String, usize>,
    weights: &[u16],
    seq_cache: &HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)>,
    cfg: &PolishConfig,
) -> io::Result<(Vec<Contig>, Vec<PolishEdit>, usize)> {
    const BATCH_BP_CAP: usize = 15_000_000;

    let mut polished: Vec<Contig> = draft_contigs.to_vec();
    let mut all_edits: Vec<PolishEdit> = Vec::new();
    let mut total_covered = 0usize;

    let mut batch_start = 0usize;
    while batch_start < draft_contigs.len() {
        let mut batch_end = batch_start;
        let mut batch_bp = 0usize;
        while batch_end < draft_contigs.len() {
            let l = draft_contigs[batch_end].seq.len();
            if batch_end > batch_start && batch_bp + l > BATCH_BP_CAP {
                break;
            }
            batch_bp += l;
            batch_end += 1;
        }

        let mut cols: Vec<Vec<PileupCol>> = (batch_start..batch_end)
            .map(|cid| vec![PileupCol::default(); draft_contigs[cid].seq.len()])
            .collect();
        let mut ins_maps: Vec<HashMap<usize, InsBucket>> =
            (batch_start..batch_end).map(|_| HashMap::new()).collect();
        let mut trail_span_ws: Vec<u32> = vec![0u32; batch_end - batch_start];
        let mut norm = NormAln {
            bases: Vec::with_capacity(256),
            dels: Vec::with_capacity(32),
            ins: Vec::with_capacity(8),
            eff_start: 0,
            eff_end: 0,
        };

        let mut aln_idx = 0usize;
        for_each_alignment_raw(&align_path, format, contig_map, cfg.threads, false, false, |aln| {
            if aln.is_unmapped() || aln.is_qc_or_dup() || aln.is_supplementary() {
                return;
            }
            let Some(cid) = aln.contig_idx else {
                return;
            };
            let idx = aln_idx;
            aln_idx += 1;
            if cid < batch_start || cid >= batch_end {
                return;
            }
            let w = *weights.get(idx).unwrap_or(&0) as u32;
            if w == 0 {
                return;
            }
            if aln.seq.is_empty() && !resolve_secondary_seq(aln, seq_cache) {
                return;
            }
            let local_i = cid - batch_start;
            let ref_seq = &draft_contigs[cid].seq;
            extract_normalized_events(aln, ref_seq, cfg.max_indel, cfg.min_base_qual, &mut norm);

            let cvec = &mut cols[local_i];
            for &(rpos, b2) in &norm.bases {
                if rpos < cvec.len() {
                    cvec[rpos].counts[b2 as usize] =
                        cvec[rpos].counts[b2 as usize].saturating_add(w);
                }
            }
            for &rpos in &norm.dels {
                if rpos < cvec.len() {
                    cvec[rpos].counts[4] = cvec[rpos].counts[4].saturating_add(w);
                }
            }
            if norm.eff_start < norm.eff_end {
                let j_start = norm.eff_start + 1;
                let j_end = norm.eff_end.min(cvec.len());
                for j in j_start..j_end {
                    cvec[j].span_w = cvec[j].span_w.saturating_add(w);
                }
                if norm.eff_end == ref_seq.len() {
                    trail_span_ws[local_i] = trail_span_ws[local_i].saturating_add(w);
                }
            }
            let imap = &mut ins_maps[local_i];
            for (jpos, iseq) in &norm.ins {
                if *jpos <= ref_seq.len() {
                    imap.entry(*jpos).or_default().add(iseq, w);
                }
            }
        })?;

        for local_i in 0..(batch_end - batch_start) {
            let cid = batch_start + local_i;
            let ref_seq = &draft_contigs[cid].seq;
            let cvec = &cols[local_i];
            let imap = &ins_maps[local_i];
            let mut builder = ConsensusBuilder::new(cid, ref_seq, cfg);
            for pos in 0..ref_seq.len() {
                builder.process_pos(pos, &cvec[pos], imap.get(&pos));
            }
            let (seq, edits, cov) =
                builder.finish(imap.get(&ref_seq.len()).map(|b| (b, trail_span_ws[local_i])));
            polished[cid].seq = seq;
            all_edits.extend(edits);
            total_covered += cov;
        }

        batch_start = batch_end;
    }

    Ok((polished, all_edits, total_covered))
}

/// Writes edit audit log in VCF v4.2 (if path ends with `.vcf`) or TSV format.
pub fn write_changes<P: AsRef<Path>>(
    path: P,
    contigs: &[Contig],
    edits: &[PolishEdit],
) -> io::Result<()> {
    let is_vcf = path
        .as_ref()
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.eq_ignore_ascii_case("vcf"))
        .unwrap_or(false);
    let file = File::create(path)?;
    let mut w = BufWriter::with_capacity(131_072, file);

    if is_vcf {
        writeln!(w, "##fileformat=VCFv4.2")?;
        writeln!(w, "##source=hyb-asm-rs")?;
        for c in contigs {
            writeln!(w, "##contig=<ID={},length={}>", c.name, c.seq.len())?;
        }
        writeln!(
            w,
            "##INFO=<ID=DP,Number=1,Type=Float,Description=\"Effective fractional pileup depth\">"
        )?;
        writeln!(
            w,
            "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Alternative allele fraction\">"
        )?;
        writeln!(
            w,
            "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"Edit type (SNP, INS, DEL)\">"
        )?;
        writeln!(
            w,
            "##INFO=<ID=HP,Number=1,Type=Integer,Description=\"Homopolymer indel flag (1=yes, 0=no)\">"
        )?;
        writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
        for e in edits {
            let cname = &contigs[e.contig_idx].name;
            let hp = if e.is_homopolymer { 1 } else { 0 };
            match e.kind {
                EditKind::Snp => {
                    writeln!(
                        w,
                        "{}\t{}\t.\t{}\t{}\t.\tPASS\tDP={:.2};AF={:.4};TYPE=SNP;HP=0",
                        cname,
                        e.pos0 + 1,
                        String::from_utf8_lossy(&e.ref_seq),
                        String::from_utf8_lossy(&e.alt_seq),
                        e.depth,
                        e.alt_frac
                    )?;
                }
                EditKind::Ins => {
                    let pos1 = if e.pos0 > 0 { e.pos0 } else { 1 };
                    let mut alt = Vec::with_capacity(1 + e.alt_seq.len());
                    if e.pos0 > 0 {
                        alt.push(e.vcf_anchor_base);
                        alt.extend_from_slice(&e.alt_seq);
                    } else {
                        alt.extend_from_slice(&e.alt_seq);
                        alt.push(e.vcf_anchor_base);
                    }
                    writeln!(
                        w,
                        "{}\t{}\t.\t{}\t{}\t.\tPASS\tDP={:.2};AF={:.4};TYPE=INS;HP={}",
                        cname,
                        pos1,
                        e.vcf_anchor_base as char,
                        String::from_utf8_lossy(&alt),
                        e.depth,
                        e.alt_frac,
                        hp
                    )?;
                }
                EditKind::Del => {
                    let pos1 = if e.pos0 > 0 { e.pos0 } else { 1 };
                    let mut r = Vec::with_capacity(1 + e.ref_seq.len());
                    if e.pos0 > 0 {
                        r.push(e.vcf_anchor_base);
                        r.extend_from_slice(&e.ref_seq);
                    } else {
                        r.extend_from_slice(&e.ref_seq);
                        r.push(e.vcf_anchor_base);
                    }
                    writeln!(
                        w,
                        "{}\t{}\t.\t{}\t{}\t.\tPASS\tDP={:.2};AF={:.4};TYPE=DEL;HP={}",
                        cname,
                        pos1,
                        String::from_utf8_lossy(&r),
                        e.vcf_anchor_base as char,
                        e.depth,
                        e.alt_frac,
                        hp
                    )?;
                }
            }
        }
    } else {
        writeln!(
            w,
            "contig\tpos_1based\ttype\tref\talt\tdepth\talt_weight\talt_frac\thomopolymer"
        )?;
        for e in edits {
            let cname = &contigs[e.contig_idx].name;
            let ref_s = if e.ref_seq.is_empty() {
                "-"
            } else {
                std::str::from_utf8(&e.ref_seq).unwrap_or("-")
            };
            let alt_s = if e.alt_seq.is_empty() {
                "-"
            } else {
                std::str::from_utf8(&e.alt_seq).unwrap_or("-")
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.4}\t{}",
                cname,
                e.pos0 + 1,
                e.kind.as_str(),
                ref_s,
                alt_s,
                e.depth,
                e.alt_weight,
                e.alt_frac,
                if e.is_homopolymer { 1 } else { 0 }
            )?;
        }
    }
    w.flush()
}

/// Writes polishing summary statistics as JSON.
pub fn write_polish_stats_json<P: AsRef<Path>>(path: P, stats: &PolishStats) -> io::Result<()> {
    let edits_per_kb = if stats.draft_bp > 0 {
        (stats.total_edits as f64) / (stats.draft_bp as f64 / 1000.0)
    } else {
        0.0
    };
    let covered_pct = if stats.draft_bp > 0 {
        100.0 * (stats.positions_covered_min_depth as f64) / (stats.draft_bp as f64)
    } else {
        0.0
    };
    let json = format!(
        "{{\n  \"tool\": \"hyb-asm-rs\",\n  \"command\": \"polish\",\n  \"contigs\": {},\n  \"draft_bp\": {},\n  \"polished_bp\": {},\n  \"delta_bp\": {},\n  \"positions_covered_min_depth\": {},\n  \"covered_pct\": {:.4},\n  \"alignments_mapped_seen\": {},\n  \"secondary_alignments_seen\": {},\n  \"streamed_sorted\": {},\n  \"insert_filter\": {{\n    \"enabled\": {},\n    \"unique_concordant_pairs\": {},\n    \"insert_low\": {},\n    \"insert_high\": {},\n    \"insert_median\": {},\n    \"alignments_kept\": {},\n    \"alignments_discarded\": {},\n    \"pairs_filtered_to_concordant\": {}\n  }},\n  \"edits\": {{\n    \"total\": {},\n    \"edits_per_kb\": {:.4},\n    \"snps\": {},\n    \"ins_events\": {},\n    \"ins_bp\": {},\n    \"del_events\": {},\n    \"del_bp\": {},\n    \"homopolymer_indels\": {}\n  }},\n  \"wall_s\": {:.4},\n  \"throughput_mbp_per_s\": {:.4}\n}}\n",
        stats.contigs,
        stats.draft_bp,
        stats.polished_bp,
        stats.polished_bp as i64 - stats.draft_bp as i64,
        stats.positions_covered_min_depth,
        covered_pct,
        stats.alignments_mapped_seen,
        stats.secondary_alignments_seen,
        stats.streamed_sorted,
        stats.filter.insert_filter_enabled,
        stats.filter.unique_concordant_pairs,
        stats.filter.insert_low,
        stats.filter.insert_high,
        stats.filter.insert_median,
        stats.filter.alignments_kept,
        stats.filter.alignments_discarded,
        stats.filter.pairs_filtered_to_concordant,
        stats.total_edits,
        edits_per_kb,
        stats.snps_fixed,
        stats.ins_events_fixed,
        stats.ins_bp_added,
        stats.del_events_fixed,
        stats.del_bp_removed,
        stats.homopolymer_indels_fixed,
        stats.wall_s,
        stats.throughput_mbp_per_s
    );
    std::fs::write(path, json)
}
