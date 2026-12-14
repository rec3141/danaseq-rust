//! Fast built-in prokaryotic (translation table 11) 6-frame ORF finder.
//!
//! Scores candidate ORFs by length, start codon preference (ATG > GTG > TTG),
//! upstream Shine-Dalgarno RBS motif, and RNY/GC-frame coding periodicity, then
//! selects a non-overlapping gene set via 1D weighted interval dynamic programming.

use crate::fasta::{base_to_idx, revcomp};
use crate::gff::GeneRecord;

#[derive(Debug, Clone)]
pub struct CalledOrf {
    /// 1-based inclusive start coordinate on forward strand.
    pub start: usize,
    /// 1-based inclusive end coordinate on forward strand.
    pub end: usize,
    /// `+1` for forward strand, `-1` for reverse strand.
    pub strand: i8,
    pub start_is_atg: bool,
    pub is_partial: bool,
    pub score: f64,
}

impl CalledOrf {
    pub fn to_gene_record(&self, idx: usize) -> GeneRecord {
        GeneRecord {
            start: self.start,
            end: self.end,
            strand: self.strand,
            id: format!("orf_{}", idx + 1),
            gene: String::new(),
            product: String::new(),
            ftype: "CDS".to_string(),
        }
    }
}

/// Calls prokaryotic non-overlapping ORFs across all 6 frames using translation table 11.
#[allow(dead_code)]
pub fn call_orfs(seq: &[u8]) -> Vec<CalledOrf> {
    call_orfs_with_code(seq, 11)
}

/// Calls non-overlapping ORFs across all 6 frames under genetic code `11` (standard),
/// `4` (TGA -> W), or `15` (TAG -> Q).
pub fn call_orfs_with_code(seq: &[u8], genetic_code: u8) -> Vec<CalledOrf> {
    let n = seq.len();
    if n < 150 {
        return Vec::new();
    }

    let mut gc_count = 0usize;
    let mut acgt_count = 0usize;
    for &b in seq {
        match b {
            b'G' | b'C' | b'g' | b'c' => {
                gc_count += 1;
                acgt_count += 1;
            }
            b'A' | b'T' | b'a' | b't' => {
                acgt_count += 1;
            }
            _ => {}
        }
    }
    let contig_gc = if acgt_count > 0 {
        gc_count as f64 / acgt_count as f64
    } else {
        0.5
    };

    let mut candidates = Vec::with_capacity((n / 300).max(16));
    scan_strand(seq, 1, n, contig_gc, genetic_code, &mut candidates);
    let rc = revcomp(seq);
    scan_strand(&rc, -1, n, contig_gc, genetic_code, &mut candidates);

    select_non_overlapping(candidates)
}

/// Computes merged coding fraction for a sorted list of ORFs on a contig of length `n`.
fn orf_coding_stats(orfs: &[CalledOrf], n: usize) -> (f64, f64) {
    if orfs.is_empty() || n == 0 {
        return (0.0, 0.0);
    }
    let mut covered = 0usize;
    let mut cur_s = orfs[0].start;
    let mut cur_e = orfs[0].end.min(n);
    let mut sum_len = 0usize;
    for (i, o) in orfs.iter().enumerate() {
        sum_len += o.end.saturating_sub(o.start) + 1;
        if i > 0 {
            let s = o.start;
            let e = o.end.min(n);
            if s <= cur_e + 1 {
                if e > cur_e {
                    cur_e = e;
                }
            } else {
                covered += cur_e.saturating_sub(cur_s) + 1;
                cur_s = s;
                cur_e = e;
            }
        }
    }
    covered += cur_e.saturating_sub(cur_s) + 1;
    (covered as f64 / n as f64, sum_len as f64 / orfs.len() as f64)
}

/// Calls ORFs with automatic alternative genetic-code detection (`11`, `4`, or `15`)
/// for stop-codon-recoded phages (Crassvirales, Lak megaphages, etc.).
pub fn call_orfs_auto(seq: &[u8]) -> (Vec<CalledOrf>, u8) {
    let orfs11 = call_orfs_with_code(seq, 11);
    let n = seq.len();
    if n < 5_000 {
        return (orfs11, 11);
    }
    let (cd11, mean11) = orf_coding_stats(&orfs11, n);
    if cd11 >= 0.70 && mean11 >= 480.0 {
        return (orfs11, 11);
    }
    let mut best_orfs = orfs11;
    let mut best_code = 11u8;
    let mut best_cd = cd11;
    let mut best_mean = mean11;
    for &code in &[15u8, 4u8] {
        let cand = call_orfs_with_code(seq, code);
        let (cd, mean_len) = orf_coding_stats(&cand, n);
        if cd >= 0.72
            && (cd - cd11 >= 0.12 || (cd - cd11 >= 0.08 && mean_len > mean11 * 1.45))
            && (cd > best_cd + 0.02 || (cd >= best_cd - 0.01 && mean_len > best_mean * 1.10))
        {
            best_orfs = cand;
            best_code = code;
            best_cd = cd;
            best_mean = mean_len;
        }
    }
    (best_orfs, best_code)
}

#[inline]
fn is_stop(c0: u8, c1: u8, c2: u8, genetic_code: u8) -> bool {
    if c0 != b'T' {
        return false;
    }
    match (c1, c2) {
        (b'A', b'A') => true,
        (b'A', b'G') => genetic_code != 15,
        (b'G', b'A') => genetic_code != 4,
        _ => false,
    }
}

/// 64-entry standard bacterial (table 11) codon translation table indexed by `(b0<<4)|(b1<<2)|b2`
/// where A=0, C=1, G=2, T=3.
const CODON_TABLE_11: [u8; 64] = [
    b'K', b'N', b'K', b'N', // AAA AAC AAG AAT
    b'T', b'T', b'T', b'T', // ACA ACC ACG ACT
    b'R', b'S', b'R', b'S', // AGA AGC AGG AGT
    b'I', b'I', b'M', b'I', // ATA ATC ATG ATT
    b'Q', b'H', b'Q', b'H', // CAA CAC CAG CAT
    b'P', b'P', b'P', b'P', // CCA CCC CCG CCT
    b'R', b'R', b'R', b'R', // CGA CGC CGG CGT
    b'L', b'L', b'L', b'L', // CTA CTC CTG CTT
    b'E', b'D', b'E', b'D', // GAA GAC GAG GAT
    b'A', b'A', b'A', b'A', // GCA GCC GCG GCT
    b'G', b'G', b'G', b'G', // GGA GGC GGG GGT
    b'V', b'V', b'V', b'V', // GTA GTC GTG GTT
    b'*', b'Y', b'*', b'Y', // TAA TAC TAG TAT
    b'S', b'S', b'S', b'S', // TCA TCC TCG TCT
    b'*', b'C', b'W', b'C', // TGA TGC TGG TGT
    b'L', b'F', b'L', b'F', // TTA TTC TTG TTT
];

#[inline]
fn translate_codon(b0: u8, b1: u8, b2: u8, genetic_code: u8) -> u8 {
    let i0 = base_to_idx(b0);
    let i1 = base_to_idx(b1);
    let i2 = base_to_idx(b2);
    if i0 >= 4 || i1 >= 4 || i2 >= 4 {
        return b'X';
    }
    let idx = (i0 << 4) | (i1 << 2) | i2;
    if genetic_code == 4 && idx == 0b111000 {
        return b'W'; // TGA -> Trp
    }
    if genetic_code == 15 && idx == 0b110010 {
        return b'Q'; // TAG -> Gln
    }
    CODON_TABLE_11[idx]
}

/// Translates a 1-based inclusive `[start, end]` CDS on `strand` (`+1` or `-1`) into uppercase
/// amino-acid bytes (omitting trailing stop codon).
pub fn translate_gene(
    seq: &[u8],
    start: usize,
    end: usize,
    strand: i8,
    genetic_code: u8,
) -> Vec<u8> {
    if start == 0 || end > seq.len() || end < start + 2 {
        return Vec::new();
    }
    let sub = &seq[start - 1..end];
    let n_codons = sub.len() / 3;
    let mut aa = Vec::with_capacity(n_codons);
    if strand >= 0 {
        for c in 0..n_codons {
            let p = c * 3;
            let res = translate_codon(sub[p], sub[p + 1], sub[p + 2], genetic_code);
            if res == b'*' {
                if c + 1 == n_codons {
                    break;
                }
                aa.push(b'X');
            } else {
                aa.push(res);
            }
        }
        // Alternative bacterial start codons (GTG/TTG) translate as M at residue 0.
        if !aa.is_empty() && (sub[0..3] == *b"GTG" || sub[0..3] == *b"TTG") {
            aa[0] = b'M';
        }
    } else {
        let len = sub.len();
        for c in 0..n_codons {
            let p = len - c * 3;
            let b0 = crate::fasta::comp_base(sub[p - 1]);
            let b1 = crate::fasta::comp_base(sub[p - 2]);
            let b2 = crate::fasta::comp_base(sub[p - 3]);
            let res = translate_codon(b0, b1, b2, genetic_code);
            if res == b'*' {
                if c + 1 == n_codons {
                    break;
                }
                aa.push(b'X');
            } else {
                aa.push(res);
            }
        }
        if !aa.is_empty() && len >= 3 {
            let b0 = crate::fasta::comp_base(sub[len - 1]);
            let b1 = crate::fasta::comp_base(sub[len - 2]);
            let b2 = crate::fasta::comp_base(sub[len - 3]);
            if (b0 == b'G' || b0 == b'T') && b1 == b'T' && b2 == b'G' {
                aa[0] = b'M';
            }
        }
    }
    aa
}

#[inline]
fn start_codon_bonus(c0: u8, c1: u8, c2: u8) -> Option<(f64, bool)> {
    if c1 == b'T' && c2 == b'G' {
        match c0 {
            b'A' => Some((32.0, true)),
            b'G' => Some((12.0, false)),
            b'T' => Some((2.0, false)),
            _ => None,
        }
    } else {
        None
    }
}

/// Scores Shine-Dalgarno RBS motifs 4..=16 bp upstream of `start_pos`.
fn rbs_bonus(seq: &[u8], start_pos: usize) -> f64 {
    if start_pos < 8 {
        return 0.0;
    }
    let win_start = start_pos.saturating_sub(18);
    let win_end = start_pos.saturating_sub(3);
    if win_end <= win_start + 3 {
        return 0.0;
    }
    let w = &seq[win_start..win_end];
    if contains_subslice(w, b"AGGAGG") {
        42.0
    } else if contains_subslice(w, b"GGAGG") || contains_subslice(w, b"AGGAG") {
        32.0
    } else if contains_subslice(w, b"GAGG")
        || contains_subslice(w, b"AGGA")
        || contains_subslice(w, b"GGAG")
        || contains_subslice(w, b"AAGG")
    {
        20.0
    } else if contains_subslice(w, b"AGG") || contains_subslice(w, b"GAG") {
        8.0
    } else {
        0.0
    }
}

#[inline]
fn contains_subslice(haystack: &[u8], needle: &[u8]) -> bool {
    if needle.len() > haystack.len() {
        return false;
    }
    haystack.windows(needle.len()).any(|w| w == needle)
}

/// Computes positional RNY + GC-frame coding bias for a candidate ORF slice.
fn coding_frame_score(orf_seq: &[u8], contig_gc: f64) -> f64 {
    let n_codons = orf_seq.len() / 3;
    if n_codons < 20 {
        return 0.0;
    }
    let mut r1 = 0usize;
    let mut gc1 = 0usize;
    let mut gc2 = 0usize;
    let mut gc3 = 0usize;
    let mut valid = 0usize;

    let mut i = 0;
    while i + 2 < orf_seq.len() {
        let b0 = base_to_idx(orf_seq[i]);
        let b1 = base_to_idx(orf_seq[i + 1]);
        let b2 = base_to_idx(orf_seq[i + 2]);
        if b0 < 4 && b1 < 4 && b2 < 4 {
            valid += 1;
            if b0 == 0 || b0 == 2 {
                r1 += 1;
            }
            if b0 == 1 || b0 == 2 {
                gc1 += 1;
            }
            if b1 == 1 || b1 == 2 {
                gc2 += 1;
            }
            if b2 == 1 || b2 == 2 {
                gc3 += 1;
            }
        }
        i += 3;
    }
    if valid < 20 {
        return 0.0;
    }
    let vf = valid as f64;
    let f_r1 = r1 as f64 / vf;
    let f_gc1 = gc1 as f64 / vf;
    let f_gc2 = gc2 as f64 / vf;
    let f_gc3 = gc3 as f64 / vf;

    // Bacterial coding frames show elevated purine at codon pos 1 (RNY) and GC1/GC3 > GC2.
    let gc3_weight = if contig_gc > 0.54 { 1.15 } else { 0.35 };
    let bias = (f_r1 - 0.50) * 1.6 + (f_gc1 - f_gc2) * 0.9 + (f_gc3 - f_gc2) * gc3_weight;
    let scale = (orf_seq.len().min(1200) as f64) * 0.40;
    bias * scale
}

fn scan_strand(
    seq: &[u8],
    strand: i8,
    contig_len: usize,
    contig_gc: f64,
    genetic_code: u8,
    out: &mut Vec<CalledOrf>,
) {
    let n = seq.len();
    for frame in 0..3 {
        let mut seg_start = frame;
        let mut has_upstream_stop = false;
        let mut pos = frame;

        while pos + 2 < n {
            if is_stop(seq[pos], seq[pos + 1], seq[pos + 2], genetic_code) {
                let stop_end = pos + 3; // exclusive
                emit_best_in_segment(
                    seq,
                    seg_start,
                    stop_end,
                    !has_upstream_stop,
                    false,
                    strand,
                    contig_len,
                    contig_gc,
                    out,
                );
                seg_start = stop_end;
                has_upstream_stop = true;
            }
            pos += 3;
        }
        // Trailing 3'-partial segment running off contig end.
        let tail_end = seg_start + ((n - seg_start) / 3) * 3;
        if tail_end > seg_start {
            emit_best_in_segment(
                seq,
                seg_start,
                tail_end,
                !has_upstream_stop,
                true,
                strand,
                contig_len,
                contig_gc,
                out,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_best_in_segment(
    seq: &[u8],
    seg_start: usize,
    seg_end: usize,
    allow_5p_partial: bool,
    is_3p_partial: bool,
    strand: i8,
    contig_len: usize,
    contig_gc: f64,
    out: &mut Vec<CalledOrf>,
) {
    let min_len = if allow_5p_partial || is_3p_partial {
        150
    } else {
        180
    };
    if seg_end.saturating_sub(seg_start) < min_len {
        return;
    }

    let mut best: Option<(usize, f64, bool, bool)> = None;

    if allow_5p_partial {
        let len = seg_end - seg_start;
        if len >= 150 {
            let s = len as f64 + 18.0 + coding_frame_score(&seq[seg_start..seg_end], contig_gc);
            best = Some((seg_start, s, false, true));
        }
    }

    // Evaluate internal start codons (longest + strong RBS candidates in this stop-to-stop span).
    let mut pos = seg_start;
    let mut starts_checked = 0usize;
    while pos + min_len <= seg_end && starts_checked < 12 {
        if let Some((start_bonus, is_atg)) = start_codon_bonus(seq[pos], seq[pos + 1], seq[pos + 2])
        {
            starts_checked += 1;
            let len = seg_end - pos;
            let rbs = rbs_bonus(seq, pos);
            let frame_s = coding_frame_score(&seq[pos..seg_end], contig_gc);
            // Penalize excessive N bases inside ORF.
            let n_ambig = seq[pos..seg_end]
                .iter()
                .filter(|&&b| base_to_idx(b) == 4)
                .count();
            if n_ambig * 10 > len {
                pos += 3;
                continue;
            }
            let total_score = len as f64 + start_bonus + rbs + frame_s;
            if best.map(|b| total_score > b.1).unwrap_or(true) {
                best = Some((pos, total_score, is_atg, is_3p_partial));
            }
        }
        pos += 3;
    }

    if let Some((orf_start, score, is_atg, is_partial)) = best {
        // High-GC genomes have fewer random stop codons, so raise minimum score gently with GC.
        let gc_adj = if contig_gc > 0.58 {
            (contig_gc - 0.58) * 320.0
        } else {
            0.0
        };
        if score < 165.0 + gc_adj {
            return;
        }
        // Convert 0-based [orf_start, seg_end) to 1-based inclusive forward coordinates.
        let (fwd_start, fwd_end) = if strand == 1 {
            (orf_start + 1, seg_end)
        } else {
            (contig_len - seg_end + 1, contig_len - orf_start)
        };
        out.push(CalledOrf {
            start: fwd_start,
            end: fwd_end,
            strand,
            start_is_atg: is_atg,
            is_partial,
            score,
        });
    }
}

/// 1D weighted interval scheduling allowing modest bacterial operon overlaps (up to 45 bp).
fn select_non_overlapping(mut cands: Vec<CalledOrf>) -> Vec<CalledOrf> {
    if cands.is_empty() {
        return cands;
    }
    cands.sort_by_key(|c| (c.end, c.start));
    let m = cands.len();
    let max_overlap = 45usize;
    let gene_cost = 120.0f64;

    let mut dp = vec![0.0f64; m + 1];
    let mut take = vec![false; m];
    let mut prev_idx = vec![0usize; m];

    for i in 0..m {
        let cutoff = cands[i].start + max_overlap;
        // Binary search for largest j < i with cands[j].end <= cutoff.
        let mut lo = 0usize;
        let mut hi = i;
        while lo < hi {
            let mid = (lo + hi) / 2;
            if cands[mid].end <= cutoff {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let p = lo; // 0 means no compatible predecessor, else p-1 is index
        prev_idx[i] = p;

        let mut val_take = dp[p] + (cands[i].score - gene_cost);
        if p > 0 {
            let prev_orf = &cands[p - 1];
            let gap = cands[i].start as isize - prev_orf.end as isize;
            if prev_orf.strand == cands[i].strand && (-12..=30).contains(&gap) {
                // Modest operon coupling bonus for tight same-strand spacing.
                val_take += 12.0;
            }
            if gap < 0 {
                // Penalize overlaps proportionally so clean non-overlapping calls are preferred.
                val_take -= (-gap) as f64 * 1.2;
            }
        }

        if val_take > dp[i] {
            dp[i + 1] = val_take;
            take[i] = true;
        } else {
            dp[i + 1] = dp[i];
        }
    }

    let mut selected = Vec::new();
    let mut cur = m;
    while cur > 0 {
        let i = cur - 1;
        if take[i] {
            selected.push(cands[i].clone());
            cur = prev_idx[i];
        } else {
            cur -= 1;
        }
    }
    selected.reverse();
    selected.sort_by_key(|c| (c.start, c.end));
    selected
}
