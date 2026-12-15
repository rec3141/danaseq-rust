//! Linear-time 6-frame prokaryotic gene-structure, operon, RBS, alternative-code, and rRNA scanner.
//! Separates streamlined bacteria with unusual k-mer composition from nuclear eukaryotes
//! while preserving intron-poor yeasts and high-GC spliced eukaryotes.

/// Conserved SSU rRNA domain signature detected by exact anchor matching.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RrnaSignal {
    None,
    Euk18S,
    Prok16S,
}

/// Lightweight per-ORF summary shared between `features.rs` and `prok_structure.rs`.
#[derive(Debug, Clone, Copy)]
pub struct SelectedOrfSummary {
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    pub has_internal_start: bool,
    pub has_sd4: bool,
    pub has_sd5: bool,
    pub rbs_purine_frac: f64,
    pub gc1_count: u32,
    pub gc2_count: u32,
    pub codons: u32,
}

/// Prokaryotic structural profile for a single contig.
#[derive(Debug, Clone, Copy)]
pub struct ProkStructure {
    pub prok_coding_density: f64,
    pub coding_density_450: f64,
    pub coding_density_600: f64,
    pub n_orfs: usize,
    pub mean_orf_bp: f64,
    pub operon_frac: f64,
    pub n_operon_pairs: usize,
    pub max_operon_run: usize,
    pub same_strand_frac: f64,
    pub rbs_frac: f64,
    pub rbs_strong_frac: f64,
    pub rbs_purine_excess: f64,
    pub mean_intergenic_bp: f64,
    pub longest_orf_bp: usize,
    pub gc1_minus_gc2: f64,
    pub period3_power: f64,
    pub alt_code_used: u8,
    pub rrna_signal: RrnaSignal,
    pub prok_structure_score: f64,
}

impl Default for ProkStructure {
    fn default() -> Self {
        Self {
            prok_coding_density: 0.0,
            coding_density_450: 0.0,
            coding_density_600: 0.0,
            n_orfs: 0,
            mean_orf_bp: 0.0,
            operon_frac: 0.0,
            n_operon_pairs: 0,
            max_operon_run: 0,
            same_strand_frac: 0.5,
            rbs_frac: 0.0,
            rbs_strong_frac: 0.0,
            rbs_purine_excess: 0.0,
            mean_intergenic_bp: 1000.0,
            longest_orf_bp: 0,
            gc1_minus_gc2: 0.0,
            period3_power: 0.0,
            alt_code_used: 11,
            rrna_signal: RrnaSignal::None,
            prok_structure_score: 0.0,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct AltCandidate {
    start: usize,
    end: usize,
    strand: i8,
    weight: f64,
    has_internal_start: bool,
    has_sd4: bool,
    has_sd5: bool,
    rbs_purine_frac: f64,
    gc1_count: u32,
    gc2_count: u32,
    codons: u32,
    in_frame_recoded: u32,
}

#[derive(Debug, Clone, Copy)]
struct EncodedMotif {
    bits: u64,
    mask: u64,
    len: usize,
}

const fn encode_motif(seq: &[u8]) -> EncodedMotif {
    let mut bits = 0u64;
    let mut i = 0usize;
    while i < seq.len() {
        let b = match seq[i] {
            b'A' => 0u64,
            b'C' => 1u64,
            b'G' => 2u64,
            b'T' => 3u64,
            _ => 0u64,
        };
        bits = (bits << 2) | b;
        i += 1;
    }
    let mask = if seq.len() >= 32 {
        u64::MAX
    } else {
        (1u64 << (seq.len() * 2)) - 1
    };
    EncodedMotif {
        bits,
        mask,
        len: seq.len(),
    }
}

// Conserved 20-22 bp eukaryotic 18S rRNA anchors (absent from prokaryotic 16S rRNA).
const EUK_18S_MOTIFS: [EncodedMotif; 5] = [
    encode_motif(b"TTGGAGGGCAAGTCTGGTGCC"),
    encode_motif(b"CGGTAATTCCAGCTCCAATAG"),
    encode_motif(b"AAACGGCTACCACATCCAAG"),
    encode_motif(b"GCATGGCCGTTCTTAGTTGG"),
    encode_motif(b"GGAAGTAAAAGTCGTAACAAGG"),
];

// Conserved 19-21 bp bacterial 16S rRNA anchors (absent from eukaryotic 18S rRNA).
const PROK_16S_MOTIFS: [EncodedMotif; 5] = [
    encode_motif(b"ATTAGATACCCTGGTAGTCC"),
    encode_motif(b"GTCGTAACAAGGTAGCCGT"),
    encode_motif(b"TAACACATGCAAGTCGAACG"),
    encode_motif(b"GGAATTACTGGGCGTAAAG"),
    encode_motif(b"TGCCAGCAGCCGCGGTAATAC"),
];

const fn build_rrna_suffix_lut() -> [u16; 256] {
    let mut lut = [0u16; 256];
    let mut i = 0usize;
    while i < EUK_18S_MOTIFS.len() {
        let idx = (EUK_18S_MOTIFS[i].bits & 0xFF) as usize;
        lut[idx] |= 1u16 << i;
        i += 1;
    }
    let mut j = 0usize;
    while j < PROK_16S_MOTIFS.len() {
        let idx = (PROK_16S_MOTIFS[j].bits & 0xFF) as usize;
        lut[idx] |= 1u16 << (8 + j);
        j += 1;
    }
    lut
}

const RRNA_SUFFIX_LUT: [u16; 256] = build_rrna_suffix_lut();

fn scan_rrna_strand(bases: &[u8]) -> (u32, u32) {
    let mut rolling = 0u64;
    let mut streak = 0usize;
    let mut euk_mask = 0u32;
    let mut prok_mask = 0u32;

    for &b in bases {
        if b < 4 {
            rolling = (rolling << 2) | (b as u64);
            streak += 1;
            if streak >= 19 {
                let hits = RRNA_SUFFIX_LUT[(rolling & 0xFF) as usize];
                if hits != 0 {
                    let mut em = hits & 0xFF;
                    while em != 0 {
                        let i = em.trailing_zeros() as usize;
                        em &= em - 1;
                        let m = EUK_18S_MOTIFS[i];
                        if streak >= m.len && (rolling & m.mask) == m.bits {
                            euk_mask |= 1u32 << i;
                        }
                    }
                    let mut pm = hits >> 8;
                    while pm != 0 {
                        let i = pm.trailing_zeros() as usize;
                        pm &= pm - 1;
                        let m = PROK_16S_MOTIFS[i];
                        if streak >= m.len && (rolling & m.mask) == m.bits {
                            prok_mask |= 1u32 << i;
                        }
                    }
                }
            }
        } else {
            rolling = 0;
            streak = 0;
        }
    }
    (euk_mask, prok_mask)
}

/// Detects strand-invariant conserved 18S (eukaryotic) or 16S (bacterial) rRNA motifs in O(L).
pub fn detect_rrna_signal(bases: &[u8], rc_bases: &[u8]) -> RrnaSignal {
    let (e1, p1) = scan_rrna_strand(bases);
    let (e2, p2) = scan_rrna_strand(rc_bases);
    let n_euk = (e1 | e2).count_ones();
    let n_prok = (p1 | p2).count_ones();
    if n_euk > 0 && n_euk >= n_prok {
        RrnaSignal::Euk18S
    } else if n_prok > 0 && n_euk == 0 {
        RrnaSignal::Prok16S
    } else {
        RrnaSignal::None
    }
}

#[inline]
fn is_stop_alt(b0: u8, b1: u8, b2: u8, code: u8) -> bool {
    if b0 != 3 {
        return false;
    }
    match code {
        // Code 4/25 (Patescibacteria / Absconditabacteria / Gracilibacteria / Mycoplasmatota):
        // TGA encodes Trp/Gly; only TAA and TAG terminate translation.
        25 => b1 == 0 && (b2 == 0 || b2 == 2),
        // Code 15: TAG is reassigned; only TAA and TGA terminate translation.
        15 => (b1 == 0 && b2 == 0) || (b1 == 2 && b2 == 0),
        // Standard bacterial code 11: TAA, TAG, TGA.
        _ => (b1 == 0 && (b2 == 0 || b2 == 2)) || (b1 == 2 && b2 == 0),
    }
}

#[inline]
fn is_recoded_codon(b0: u8, b1: u8, b2: u8, code: u8) -> bool {
    match code {
        25 => b0 == 3 && b1 == 2 && b2 == 0, // TGA
        15 => b0 == 3 && b1 == 0 && b2 == 2, // TAG
        _ => false,
    }
}

#[inline]
fn start_codon_kind(b0: u8, b1: u8, b2: u8) -> u8 {
    if b1 == 3 && b2 == 2 {
        match b0 {
            0 => 1, // ATG
            2 => 2, // GTG
            3 => 3, // TTG
            _ => 0,
        }
    } else {
        0
    }
}

/// Evaluates prokaryotic Shine-Dalgarno RBS motifs in `[-18, -4]` upstream of `start_pos`.
/// Returns `(bonus_score, has_sd4, has_sd5_or_6, purine_frac_m15_m5)`.
pub fn score_upstream_rbs_detailed(bases: &[u8], start_pos: usize) -> (f64, bool, bool, f64) {
    if start_pos < 6 {
        return (0.0, false, false, 0.5);
    }
    let win_start = start_pos.saturating_sub(18);
    let win_end = start_pos.saturating_sub(4);
    if win_end <= win_start {
        return (0.0, false, false, 0.5);
    }

    let pur_start = start_pos.saturating_sub(15);
    let pur_end = start_pos.saturating_sub(5);
    let mut pur = 0usize;
    let mut valid = 0usize;
    for &b in &bases[pur_start..pur_end] {
        if b < 4 {
            valid += 1;
            if b == 0 || b == 2 {
                pur += 1;
            }
        }
    }
    let pur_frac = if valid > 0 {
        pur as f64 / valid as f64
    } else {
        0.5
    };

    let mut best_score = 0.0f64;
    let mut has_sd4 = false;
    let mut has_sd5 = false;
    let w = &bases[win_start..win_end];
    if w.len() >= 4 {
        for i in 0..=w.len() - 4 {
            let (b0, b1, b2, b3) = (w[i], w[i + 1], w[i + 2], w[i + 3]);
            if b0 >= 4 || b1 >= 4 || b2 >= 4 || b3 >= 4 {
                continue;
            }
            // Core bacterial SD tetramers: GGAG, GAGG, AGGA, AAGG.
            let is_core4 = (b0 == 2 && b1 == 2 && b2 == 0 && b3 == 2)
                || (b0 == 2 && b1 == 0 && b2 == 2 && b3 == 2)
                || (b0 == 0 && b1 == 2 && b2 == 2 && b3 == 0)
                || (b0 == 0 && b1 == 0 && b2 == 2 && b3 == 2);
            if is_core4 {
                has_sd4 = true;
                if best_score < 55.0 {
                    best_score = 55.0;
                }
                if i + 4 < w.len() && w[i + 4] < 4 {
                    let b4 = w[i + 4];
                    let is_sd5_score = (b0 == 2 && b1 == 2 && b2 == 0 && b3 == 2 && b4 == 2)
                        || (b0 == 0 && b1 == 2 && b2 == 2 && b3 == 0 && b4 == 2);
                    let is_sd5 = is_sd5_score
                        || (b0 == 2 && b1 == 0 && b2 == 0 && b3 == 2 && b4 == 2);
                    if is_sd5 {
                        has_sd5 = true;
                    }
                    if is_sd5_score {
                        if best_score < 75.0 {
                            best_score = 75.0;
                        }
                        // Canonical 6-mer AGGAGG.
                        if i + 5 < w.len()
                            && b0 == 0
                            && b1 == 2
                            && b2 == 2
                            && b3 == 0
                            && b4 == 2
                            && w[i + 5] == 2
                        {
                            best_score = 95.0;
                        }
                    }
                }
            }
        }
    }

    (best_score, has_sd4, has_sd5, pur_frac)
}

fn scan_alt_strand(bases: &[u8], strand: i8, code: u8, min_orf_bp: usize, out: &mut Vec<AltCandidate>) {
    let n = bases.len();
    if n < min_orf_bp {
        return;
    }
    for frame in 0..3 {
        let mut span_start = frame;
        let mut is_5prime = true;
        let mut pos = frame;
        while pos + 3 <= n {
            let (b0, b1, b2) = (bases[pos], bases[pos + 1], bases[pos + 2]);
            if b0 < 4 && b1 < 4 && b2 < 4 && is_stop_alt(b0, b1, b2, code) {
                let span_end = pos + 3;
                if span_end - span_start >= min_orf_bp {
                    emit_alt_orf(bases, span_start, span_end, is_5prime, strand, code, min_orf_bp, out);
                }
                span_start = span_end;
                is_5prime = false;
            }
            pos += 3;
        }
        let span_end = frame + ((n - frame) / 3) * 3;
        if span_end > span_start && span_end - span_start >= min_orf_bp {
            emit_alt_orf(bases, span_start, span_end, is_5prime, strand, code, min_orf_bp, out);
        }
    }
}

fn emit_alt_orf(
    bases: &[u8],
    span_start: usize,
    span_end: usize,
    allow_5prime: bool,
    strand: i8,
    code: u8,
    min_orf_bp: usize,
    out: &mut Vec<AltCandidate>,
) {
    let n = bases.len();
    let mut best_start: Option<usize> = None;
    let mut best_score = f64::NEG_INFINITY;
    let mut best_internal = false;
    let mut best_sd4 = false;
    let mut best_sd5 = false;
    let mut best_pur = 0.5;

    if allow_5prime && span_end - span_start >= min_orf_bp {
        best_start = Some(span_start);
        best_score = (span_end - span_start) as f64 - 15.0;
    }

    let mut p = span_start;
    while p + min_orf_bp <= span_end {
        let sk = start_codon_kind(bases[p], bases[p + 1], bases[p + 2]);
        if sk != 0 {
            let len = span_end - p;
            let (rbs_bonus, sd4, sd5, pur) = score_upstream_rbs_detailed(bases, p);
            let start_bonus = match sk {
                1 => 35.0,
                2 => 15.0,
                _ => 5.0,
            };
            let sc = len as f64 + rbs_bonus + start_bonus;
            if sc > best_score {
                best_score = sc;
                best_start = Some(p);
                best_internal = true;
                best_sd4 = sd4;
                best_sd5 = sd5;
                best_pur = pur;
            }
        }
        p += 3;
    }

    let start = match best_start {
        Some(s) => s,
        None => return,
    };

    let mut gc1 = 0u32;
    let mut gc2 = 0u32;
    let mut codons = 0u32;
    let mut recoded = 0u32;
    let mut cpos = start;
    while cpos + 3 <= span_end {
        let (b0, b1, b2) = (bases[cpos], bases[cpos + 1], bases[cpos + 2]);
        if b0 < 4 && b1 < 4 && b2 < 4 {
            codons += 1;
            if b0 == 1 || b0 == 2 {
                gc1 += 1;
            }
            if b1 == 1 || b1 == 2 {
                gc2 += 1;
            }
            if is_recoded_codon(b0, b1, b2, code) {
                recoded += 1;
            }
        }
        cpos += 3;
    }
    if codons == 0 {
        return;
    }

    let gc1_f = gc1 as f64 / codons as f64;
    let gc2_f = gc2 as f64 / codons as f64;
    let weight = best_score.max(1.0) * (1.0 + 0.35 * (gc1_f - gc2_f).clamp(-0.30, 0.40));
    let (fwd_start, fwd_end) = if strand > 0 {
        (start, span_end)
    } else {
        (n - span_end, n - start)
    };

    out.push(AltCandidate {
        start: fwd_start,
        end: fwd_end,
        strand,
        weight,
        has_internal_start: best_internal,
        has_sd4: best_sd4,
        has_sd5: best_sd5,
        rbs_purine_frac: best_pur,
        gc1_count: gc1,
        gc2_count: gc2,
        codons,
        in_frame_recoded: recoded,
    });
}

fn select_alt_orfs(mut candidates: Vec<AltCandidate>, max_overlap: usize) -> (Vec<SelectedOrfSummary>, u32) {
    if candidates.is_empty() {
        return (Vec::new(), 0);
    }
    candidates.sort_by(|a, b| {
        a.end
            .cmp(&b.end)
            .then(a.start.cmp(&b.start))
            .then(b.weight.partial_cmp(&a.weight).unwrap_or(std::cmp::Ordering::Equal))
    });
    let m = candidates.len();
    let mut dp = vec![0.0f64; m + 1];
    let mut take = vec![false; m];
    let mut pred = vec![0usize; m];

    for i in 0..m {
        let s_i = candidates[i].start;
        let e_i = candidates[i].end;
        let limit_end = (s_i + max_overlap).min(e_i.saturating_sub(120));
        let mut lo = 0usize;
        let mut hi = i;
        while lo < hi {
            let mid = (lo + hi) / 2;
            if candidates[mid].end <= limit_end {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let mut p_idx = lo;
        while p_idx > 0 && candidates[p_idx - 1].start >= s_i {
            p_idx -= 1;
        }
        pred[i] = p_idx;
        let inc = candidates[i].weight + dp[p_idx];
        if inc > dp[i] {
            dp[i + 1] = inc;
            take[i] = true;
        } else {
            dp[i + 1] = dp[i];
        }
    }

    let mut sel = Vec::new();
    let mut total_recoded = 0u32;
    let mut cur = m;
    while cur > 0 {
        if take[cur - 1] {
            let c = candidates[cur - 1];
            total_recoded += c.in_frame_recoded;
            sel.push(SelectedOrfSummary {
                start: c.start,
                end: c.end,
                strand: c.strand,
                has_internal_start: c.has_internal_start,
                has_sd4: c.has_sd4,
                has_sd5: c.has_sd5,
                rbs_purine_frac: c.rbs_purine_frac,
                gc1_count: c.gc1_count,
                gc2_count: c.gc2_count,
                codons: c.codons,
            });
            cur = pred[cur - 1];
        } else {
            cur -= 1;
        }
    }
    sel.reverse();
    (sel, total_recoded)
}

/// Measures boundary-truncated partial ORF bases (120..299 bp) touching either contig end
/// in any of the 6 reading frames, recovering coding density lost to contig fragmentation.
fn edge_partial_coding_bp(bases: &[u8], rc_bases: &[u8], orfs: &[SelectedOrfSummary], code: u8) -> usize {
    let n = bases.len();
    if n < 1000 || orfs.is_empty() {
        return 0;
    }
    let left_uncov = orfs.first().map(|o| o.start).unwrap_or(0);
    let right_uncov = orfs.last().map(|o| n.saturating_sub(o.end)).unwrap_or(0);

    let best_prefix_orf = |seq: &[u8], limit: usize| -> usize {
        if limit < 120 || limit >= 300 {
            return 0;
        }
        let max_scan = limit.min(seq.len());
        let mut best = 0usize;
        for frame in 0..3 {
            let mut pos = frame;
            let mut gc1 = 0u32;
            let mut gc2 = 0u32;
            let mut codons = 0u32;
            while pos + 3 <= max_scan {
                let (b0, b1, b2) = (seq[pos], seq[pos + 1], seq[pos + 2]);
                if b0 < 4 && b1 < 4 && b2 < 4 {
                    if is_stop_alt(b0, b1, b2, code) {
                        break;
                    }
                    codons += 1;
                    if b0 == 1 || b0 == 2 {
                        gc1 += 1;
                    }
                    if b1 == 1 || b1 == 2 {
                        gc2 += 1;
                    }
                }
                pos += 3;
            }
            let len = pos.saturating_sub(frame);
            if len >= 120 && codons >= 40 && gc1 >= gc2 && len > best {
                best = len;
            }
        }
        best
    };

    // Left contig end corresponds to a prefix of `bases` (forward) or suffix of `rc_bases` (reverse).
    // Right contig end corresponds to a prefix of `rc_bases` (reverse) or suffix of `bases` (forward).
    let left_fwd = best_prefix_orf(bases, left_uncov);
    let left_rev = if left_uncov >= 120 && left_uncov < 300 {
        best_prefix_orf(&rc_bases[n.saturating_sub(left_uncov)..], left_uncov)
    } else {
        0
    };
    let right_rev = best_prefix_orf(rc_bases, right_uncov);
    let right_fwd = if right_uncov >= 120 && right_uncov < 300 {
        best_prefix_orf(&bases[n.saturating_sub(right_uncov)..], right_uncov)
    } else {
        0
    };

    left_fwd.max(left_rev) + right_fwd.max(right_rev)
}

fn summarize_selected(
    bases: &[u8],
    rc_bases: &[u8],
    orfs: &[SelectedOrfSummary],
    seq_len: usize,
    gc: f64,
    period3_power: f64,
    alt_code_used: u8,
    rrna_signal: RrnaSignal,
) -> ProkStructure {
    let cov_bp = |min_bp: usize| -> usize {
        let mut cov = 0usize;
        let mut cur_s = 0usize;
        let mut cur_e = 0usize;
        let mut active = false;
        for o in orfs {
            if o.end - o.start < min_bp {
                continue;
            }
            if !active {
                cur_s = o.start;
                cur_e = o.end;
                active = true;
            } else if o.start <= cur_e {
                cur_e = cur_e.max(o.end);
            } else {
                cov += cur_e - cur_s;
                cur_s = o.start;
                cur_e = o.end;
            }
        }
        if active {
            cov += cur_e - cur_s;
        }
        cov
    };

    let edge_bp = edge_partial_coding_bp(bases, rc_bases, orfs, alt_code_used);
    let denom = seq_len.max(1) as f64;
    let prok_coding_density = ((cov_bp(300) + edge_bp) as f64 / denom).min(1.0);
    let coding_density_450 = (cov_bp(450) as f64 / denom).min(1.0);
    let coding_density_600 = (cov_bp(600) as f64 / denom).min(1.0);
    let n_orfs = orfs.len();
    let mean_orf_bp = if n_orfs > 0 {
        orfs.iter().map(|o| (o.end - o.start) as f64).sum::<f64>() / n_orfs as f64
    } else {
        0.0
    };
    let longest_orf_bp = orfs.iter().map(|o| o.end - o.start).max().unwrap_or(0);

    let mut gap_sum = 0.0f64;
    let mut n_pairs = 0usize;
    let mut same_strand = 0usize;
    let mut n_operon_pairs = 0usize;
    let mut cur_run = if n_orfs > 0 { 1usize } else { 0usize };
    let mut max_operon_run = cur_run;

    for i in 1..n_orfs {
        let gap = orfs[i].start as isize - orfs[i - 1].end as isize;
        let clamped_gap = (gap.max(-60) as f64).min(10_000.0);
        gap_sum += clamped_gap;
        n_pairs += 1;
        if orfs[i].strand == orfs[i - 1].strand {
            same_strand += 1;
            if (-20..=60).contains(&gap) {
                n_operon_pairs += 1;
                cur_run += 1;
                if cur_run > max_operon_run {
                    max_operon_run = cur_run;
                }
            } else {
                cur_run = 1;
            }
        } else {
            cur_run = 1;
        }
    }

    let operon_frac = if n_pairs > 0 {
        n_operon_pairs as f64 / n_pairs as f64
    } else {
        0.0
    };
    let same_strand_frac = if n_pairs > 0 {
        same_strand as f64 / n_pairs as f64
    } else {
        0.5
    };
    let mean_intergenic_bp = if n_pairs > 0 {
        gap_sum / n_pairs as f64
    } else {
        (seq_len as f64 * (1.0 - prok_coding_density)).min(10_000.0)
    };

    let mut n_internal = 0u32;
    let mut n_sd4 = 0u32;
    let mut n_sd5 = 0u32;
    let mut pur_sum = 0.0f64;
    let mut gc1_sum = 0u64;
    let mut gc2_sum = 0u64;
    let mut codon_sum = 0u64;

    for o in orfs {
        if o.has_internal_start {
            n_internal += 1;
            if o.has_sd4 {
                n_sd4 += 1;
            }
            if o.has_sd5 {
                n_sd5 += 1;
            }
            pur_sum += o.rbs_purine_frac - 0.5;
        }
        gc1_sum += o.gc1_count as u64;
        gc2_sum += o.gc2_count as u64;
        codon_sum += o.codons as u64;
    }

    let rbs_frac = if n_internal > 0 {
        n_sd4 as f64 / n_internal as f64
    } else {
        0.0
    };
    let rbs_strong_frac = if n_internal > 0 {
        n_sd5 as f64 / n_internal as f64
    } else {
        0.0
    };
    let rbs_purine_excess = if n_internal > 0 {
        pur_sum / n_internal as f64
    } else {
        0.0
    };
    let gc1_minus_gc2 = if codon_sum > 0 {
        (gc1_sum as f64 - gc2_sum as f64) / codon_sum as f64
    } else {
        0.0
    };

    let prok_structure_score = compute_prok_structure_score(
        seq_len,
        gc,
        prok_coding_density,
        coding_density_450,
        coding_density_600,
        n_orfs,
        mean_orf_bp,
        operon_frac,
        n_operon_pairs,
        max_operon_run,
        rbs_frac,
        rbs_strong_frac,
        rbs_purine_excess,
        mean_intergenic_bp,
        gc1_minus_gc2,
        period3_power,
        rrna_signal,
    );

    ProkStructure {
        prok_coding_density,
        coding_density_450,
        coding_density_600,
        n_orfs,
        mean_orf_bp,
        operon_frac,
        n_operon_pairs,
        max_operon_run,
        same_strand_frac,
        rbs_frac,
        rbs_strong_frac,
        rbs_purine_excess,
        mean_intergenic_bp,
        longest_orf_bp,
        gc1_minus_gc2,
        period3_power,
        alt_code_used,
        rrna_signal,
        prok_structure_score,
    }
}

#[allow(clippy::too_many_arguments)]
fn compute_prok_structure_score(
    seq_len: usize,
    gc: f64,
    cd300: f64,
    cd450: f64,
    cd600: f64,
    n_orfs: usize,
    mean_orf_bp: f64,
    operon_frac: f64,
    n_operon_pairs: usize,
    max_operon_run: usize,
    rbs_frac: f64,
    rbs_strong_frac: f64,
    rbs_purine_excess: f64,
    mean_intergenic_bp: f64,
    gc1_minus_gc2: f64,
    period3_power: f64,
    rrna_signal: RrnaSignal,
) -> f64 {
    if rrna_signal == RrnaSignal::Euk18S {
        return 0.0;
    }
    if rrna_signal == RrnaSignal::Prok16S && gc >= 0.36 && seq_len >= 1000 {
        return 0.92;
    }
    if seq_len < 1000 || n_orfs < 2 {
        return 0.0;
    }
    // Two-ORF contigs require direct operonic linkage and high uninterrupted coding density
    // so single- or two-gene yeast contigs are never scored as bacterial operons.
    if n_orfs == 2 && (n_operon_pairs == 0 || cd300 < 0.84 || cd600 < 0.65) {
        return 0.0;
    }

    let s_cd300 = ((cd300 - 0.72) / 0.16).clamp(0.0, 1.0);
    let s_cd450 = ((cd450 - 0.52) / 0.28).clamp(0.0, 1.0);
    let s_cd600 = ((cd600 - 0.36) / 0.34).clamp(0.0, 1.0);
    if s_cd300 <= 0.0 || s_cd600 <= 0.0 {
        return 0.0;
    }
    let density = (0.45 * s_cd300 + 0.30 * s_cd450 + 0.25 * s_cd600).clamp(0.0, 1.0);

    let s_op = (operon_frac / 0.36).clamp(0.0, 1.0);
    let s_run = ((max_operon_run.saturating_sub(1)) as f64 / 3.0).clamp(0.0, 1.0);
    let s_ig = ((230.0 - mean_intergenic_bp) / 145.0).clamp(0.0, 1.0);
    let s_operon = (0.45 * s_op + 0.15 * s_run + 0.40 * s_ig).clamp(0.0, 1.0);

    // Adjust SD 4-mer background upward at higher GC content.
    let sd_bg = 0.12 + 0.24 * (gc - 0.40).clamp(0.0, 0.30);
    let s_sd4 = ((rbs_frac - sd_bg) / 0.30).clamp(0.0, 1.0);
    let s_sd5 = (rbs_strong_frac / 0.15).clamp(0.0, 1.0);
    let s_pur = ((rbs_purine_excess - 0.02) / 0.10).clamp(0.0, 1.0);
    let s_rbs = (0.50 * s_sd4 + 0.25 * s_sd5 + 0.25 * s_pur).clamp(0.0, 1.0);

    let s_gc12 = ((gc1_minus_gc2 - 0.09) / 0.075).clamp(0.0, 1.0);
    let s_p3 = ((period3_power - 3.0) / 8.0).clamp(0.0, 1.0);
    let s_frame = (0.78 * s_gc12 + 0.22 * s_p3).clamp(0.0, 1.0);

    // Standard bacterial architecture combines operon packing, SD RBS, and RNY coding-frame bias.
    let arch_std = 0.40 * s_operon + 0.28 * s_rbs + 0.32 * s_frame;
    // Leaderless or Planctomycetota bacteria can have lower SD RBS while retaining dense coding,
    // tight intergenic spacing, and strong universal RNY coding-frame bias (GC1 - GC2 >= 0.13).
    let arch_leaderless = if cd300 >= 0.82 && cd600 >= 0.54 && mean_intergenic_bp <= 175.0 && gc1_minus_gc2 >= 0.13 {
        0.48 * s_operon + 0.52 * s_frame
    } else {
        0.0
    };
    let arch = arch_std.max(arch_leaderless);

    // Compact intron-poor yeasts have long eukaryotic genes (>1.35 kb) with wide promoters and rare operons.
    let yeast_damp = if mean_orf_bp > 1350.0 && operon_frac < 0.35 && mean_intergenic_bp > 150.0 {
        0.45
    } else {
        1.0
    };

    (density * (0.20 + 0.80 * arch) * yeast_damp).clamp(0.0, 1.0)
}

/// Computes the prokaryotic structure profile from already-encoded strands and code-11 ORFs.
/// Evaluates alternative genetic codes (code 25/4 for Patescibacteria/Mycoplasmatota, code 15 for TAG-recoded clades)
/// only when code-11 coding density is low despite strong 3-bp coding periodicity.
pub fn analyze_prok_structure(
    bases: &[u8],
    rc_bases: &[u8],
    gc: f64,
    period3_power: f64,
    stop_tga_frac: f64,
    code11_orfs: &[SelectedOrfSummary],
) -> ProkStructure {
    let seq_len = bases.len();
    let rrna_signal = detect_rrna_signal(bases, rc_bases);
    let base_struct = summarize_selected(
        bases,
        rc_bases,
        code11_orfs,
        seq_len,
        gc,
        period3_power,
        11,
        rrna_signal,
    );

    // Check alternative genetic codes only on moderate/low-GC contigs with low code-11 density
    // and strong 3-bp coding periodicity (which persists independently of stop codon reassignment).
    if rrna_signal == RrnaSignal::None
        && seq_len >= 1500
        && gc <= 0.52
        && base_struct.prok_coding_density < 0.78
        && period3_power >= 3.0
    {
        let mut best = base_struct;
        let try_codes: &[u8] = if stop_tga_frac >= 0.25 {
            &[25u8]
        } else {
            &[15u8]
        };
        for &code in try_codes {
            let mut cands = Vec::new();
            scan_alt_strand(bases, 1, code, 300, &mut cands);
            scan_alt_strand(rc_bases, -1, code, 300, &mut cands);
            let (sel, recoded_cnt) = select_alt_orfs(cands, 60);
            if sel.len() < 3 || recoded_cnt < 3 {
                continue;
            }
            let cand_s = summarize_selected(
                bases,
                rc_bases,
                &sel,
                seq_len,
                gc,
                period3_power,
                code,
                rrna_signal,
            );
            let recoded_per_kb = recoded_cnt as f64 / (seq_len as f64 / 1000.0);
            let genuine_recode = cand_s.prok_coding_density >= 0.84
                && (cand_s.prok_coding_density - base_struct.prok_coding_density) >= 0.20
                && cand_s.coding_density_600 >= 0.60
                && cand_s.gc1_minus_gc2 >= 0.10
                && cand_s.operon_frac >= 0.20
                && cand_s.rbs_frac >= 0.30
                && recoded_per_kb >= 1.5;
            if genuine_recode && cand_s.prok_structure_score > best.prok_structure_score {
                best = cand_s;
            }
        }
        return best;
    }

    base_struct
}

/// Applies the prokaryotic structure gate to a raw non-prokaryotic ensemble logit.
/// Returns `(adjusted_logit, gate_triggered)`.
pub fn apply_prok_structure_gate(raw_logit: f64, gc: f64, s: &ProkStructure) -> (f64, bool) {
    if raw_logit <= 0.0 || s.rrna_signal == RrnaSignal::Euk18S {
        return (raw_logit, false);
    }

    // Confirmed bacterial 16S rRNA anchor overrides false eukaryotic calls on bacterial rRNA contigs.
    if s.rrna_signal == RrnaSignal::Prok16S && gc >= 0.36 {
        return (raw_logit.min(0.0) - 4.0, true);
    }

    // Protect compact intron-poor yeasts (long single-exon genes with wide promoters and rare operons).
    if s.mean_orf_bp > 1380.0 && s.mean_intergenic_bp > 150.0 && s.operon_frac < 0.35 {
        return (raw_logit, false);
    }

    // Structural prokaryotic gate requires both dense uninterrupted coding frames and
    // bacterial operon/intergenic + RBS or strong RNY coding-frame evidence.
    let multi_gene_ok = s.n_orfs >= 3
        || (s.n_orfs == 2
            && s.n_operon_pairs >= 1
            && s.prok_coding_density >= 0.84
            && s.coding_density_600 >= 0.65);

    let density_ok = s.prok_coding_density >= 0.79
        && s.coding_density_450 >= 0.62
        && s.coding_density_600 >= 0.48
        && s.longest_orf_bp >= 600
        && s.mean_intergenic_bp <= 195.0;

    let operonic_ok = if gc > 0.56 {
        // High-GC genomes have naturally sparse AT-rich stop codons and purine-rich spacers,
        // so require strong polycistronic operon + Shine-Dalgarno RBS evidence.
        (s.operon_frac >= 0.35 || s.max_operon_run >= 3)
            && s.rbs_frac >= 0.45
            && (s.rbs_strong_frac >= 0.15 || s.rbs_purine_excess >= 0.04)
    } else {
        (s.operon_frac >= 0.20 || s.max_operon_run >= 3)
            && (s.rbs_frac >= 0.35
                || s.rbs_strong_frac >= 0.12
                || (s.rbs_frac >= 0.25 && s.rbs_purine_excess >= 0.04))
    };

    // Leaderless prokaryotic frame evidence is only specific below high-GC stop-codon depletion.
    let leaderless_frame_ok = gc <= 0.55
        && s.prok_coding_density >= 0.85
        && s.coding_density_600 >= 0.60
        && s.mean_intergenic_bp <= 150.0
        && s.gc1_minus_gc2 >= 0.14
        && s.mean_orf_bp <= 1250.0
        && s.operon_frac >= 0.25
        && (s.same_strand_frac >= 0.55 || s.period3_power >= 3.5);

    let alt_code_boost = if s.alt_code_used != 11 { 0.05 } else { 0.0 };
    let effective_score = (s.prok_structure_score + alt_code_boost).min(1.0);

    if multi_gene_ok && density_ok && (operonic_ok || leaderless_frame_ok) && effective_score >= 0.58 {
        // Bounded additive log-odds penalty proportional to structural evidence strength,
        // so ambiguous prokaryotic contigs are corrected without overriding high-confidence
        // eukaryotic sequence calls.
        let excess = ((effective_score - 0.58) / 0.32).clamp(0.0, 1.0);
        let strong_operon_bonus = if (s.operon_frac >= 0.50 && s.rbs_frac >= 0.50)
            || s.alt_code_used != 11
        {
            1.2
        } else {
            0.0
        };
        let penalty = 1.6 + 2.8 * excess + strong_operon_bonus;
        let adjusted = raw_logit - penalty;
        return (adjusted, adjusted < 0.0);
    }

    (raw_logit, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn encode(seq: &[u8]) -> (Vec<u8>, Vec<u8>, f64) {
        let n = seq.len();
        let mut bases = Vec::with_capacity(n);
        let mut rc = vec![4u8; n];
        let mut gc_cnt = 0usize;
        let mut valid = 0usize;
        for (i, &ch) in seq.iter().enumerate() {
            let b = match ch {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 4,
            };
            bases.push(b);
            if b < 4 {
                valid += 1;
                if b == 1 || b == 2 {
                    gc_cnt += 1;
                }
                rc[n - 1 - i] = 3 - b;
            }
        }
        (bases, rc, gc_cnt as f64 / valid.max(1) as f64)
    }

    fn scan_standalone(seq: &[u8]) -> ProkStructure {
        let (bases, rc, gc) = encode(seq);
        let mut cands = Vec::new();
        scan_alt_strand(&bases, 1, 11, 300, &mut cands);
        scan_alt_strand(&rc, -1, 11, 300, &mut cands);
        let (sel, _) = select_alt_orfs(cands, 60);
        analyze_prok_structure(&bases, &rc, gc, 6.0, 0.35, &sel)
    }

    #[test]
    fn streamlined_bacterial_operon_scores_high_and_gates() {
        let codons: [&[u8; 3]; 12] = [
            b"GCG", b"CTG", b"GAA", b"AAA", b"ATC", b"CCG", b"GTG", b"ACC", b"GAT", b"TTC", b"GGC",
            b"CAG",
        ];
        let mut seq = Vec::new();
        for g in 0..5 {
            seq.extend_from_slice(b"TTTAAAGGAGGTTAAC");
            seq.extend_from_slice(b"ATG");
            for c in 0..280 {
                seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
            }
            seq.extend_from_slice(b"TAA");
        }
        let s = scan_standalone(&seq);
        assert!(s.prok_coding_density > 0.90, "cd={}", s.prok_coding_density);
        assert!(s.operon_frac > 0.90, "op={}", s.operon_frac);
        assert!(s.rbs_frac > 0.90, "rbs={}", s.rbs_frac);
        assert!(s.prok_structure_score > 0.75, "score={}", s.prok_structure_score);
        let (adj, triggered) = apply_prok_structure_gate(4.0, 0.52, &s);
        assert!(triggered && adj < 0.0, "expected override, adj={}", adj);
    }

    #[test]
    fn compact_yeast_structure_is_never_overridden() {
        // Synthetic compact yeast contig (~72% coding density, wide 450 bp AT-rich intergenic spacers,
        // alternating strands, Kozak ATGs without Shine-Dalgarno RBS).
        let yeast_codons: [&[u8; 3]; 12] = [
            b"GCT", b"ACT", b"ATT", b"GAT", b"GAA", b"AAA", b"TTA", b"CCA", b"TCT", b"GTT", b"CAA",
            b"TTT",
        ];
        let mut seq = Vec::new();
        let mut st: u64 = 0xCAFEBABE12345678;
        let at_lut = [b'A', b'T', b'A', b'T', b'C', b'T', b'A', b'C'];
        for g in 0..4 {
            // 450 bp AT-rich intergenic promoter spacer without SD motifs.
            for _ in 0..450 {
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
                seq.push(at_lut[((st >> 32) as usize) % at_lut.len()]);
            }
            let mut gene = Vec::new();
            gene.extend_from_slice(b"AAAATG");
            for c in 0..380 {
                gene.extend_from_slice(yeast_codons[(c + g * 5) % yeast_codons.len()]);
            }
            gene.extend_from_slice(b"TAA");
            if g % 2 == 1 {
                // Reverse complement alternating genes (yeasts lack polycistronic operons).
                let rc_gene: Vec<u8> = gene
                    .iter()
                    .rev()
                    .map(|&b| match b {
                        b'A' => b'T',
                        b'T' => b'A',
                        b'C' => b'G',
                        b'G' => b'C',
                        _ => b'N',
                    })
                    .collect();
                seq.extend_from_slice(&rc_gene);
            } else {
                seq.extend_from_slice(&gene);
            }
        }
        let s = scan_standalone(&seq);
        assert!(s.prok_coding_density > 0.65 && s.prok_coding_density < 0.78, "cd={}", s.prok_coding_density);
        assert!(s.operon_frac < 0.05, "op={}", s.operon_frac);
        assert!(s.mean_intergenic_bp > 350.0, "ig={}", s.mean_intergenic_bp);
        let (adj, triggered) = apply_prok_structure_gate(4.0, 0.36, &s);
        assert!(!triggered && adj > 0.0, "yeast must not be overridden: adj={}, s={:?}", adj, s);
    }

    #[test]
    fn code25_patescibacteria_operon_detected_and_gated() {
        // Synthetic Patescibacteria contig where internal TGA encodes Trp/Gly (code 25)
        // and alternative reading frames carry normal out-of-frame stops (TTA/CTA/TCA on reverse, etc.).
        let codons: [&[u8; 3]; 12] = [
            b"TTA", b"GCT", b"AAT", b"CTA", b"GAA", b"ATT", b"GAT", b"ACT", b"TTA", b"GTT", b"CAA",
            b"TAT",
        ];
        let mut seq = Vec::new();
        for g in 0..4 {
            seq.extend_from_slice(b"TTTAAAGGAGGTTAAC");
            seq.extend_from_slice(b"ATG");
            for c in 0..300 {
                if c % 50 == 25 {
                    seq.extend_from_slice(b"TGA"); // Internal recoded TGA every 150 bp breaks code-11 ORFs.
                } else {
                    seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
                }
            }
            seq.extend_from_slice(b"TAA");
        }
        let s = scan_standalone(&seq);
        assert_eq!(s.alt_code_used, 25, "expected code 25 adoption: {:?}", s);
        assert!(s.prok_coding_density > 0.90, "cd25={}", s.prok_coding_density);
        let (adj, triggered) = apply_prok_structure_gate(3.5, 0.38, &s);
        assert!(triggered && adj < 0.0, "code25 patescibacteria should gate to prokarya");
    }

    #[test]
    fn rrna_anchors_separate_18s_and_16s_on_both_strands() {
        let mut euk = vec![b'A'; 1000];
        euk.extend_from_slice(b"TTGGAGGGCAAGTCTGGTGCC");
        euk.extend_from_slice(&vec![b'C'; 1000]);
        let (b1, rc1, _) = encode(&euk);
        assert_eq!(detect_rrna_signal(&b1, &rc1), RrnaSignal::Euk18S);
        assert_eq!(detect_rrna_signal(&rc1, &b1), RrnaSignal::Euk18S);

        let mut prok = vec![b'A'; 1000];
        prok.extend_from_slice(b"TGCCAGCAGCCGCGGTAATAC");
        prok.extend_from_slice(&vec![b'G'; 1000]);
        let (b2, rc2, _) = encode(&prok);
        assert_eq!(detect_rrna_signal(&b2, &rc2), RrnaSignal::Prok16S);
        assert_eq!(detect_rrna_signal(&rc2, &b2), RrnaSignal::Prok16S);
    }

    #[test]
    fn prok_structure_is_reverse_complement_invariant() {
        let codons: [&[u8; 3]; 12] = [
            b"GCG", b"CTG", b"GAA", b"AAA", b"ATC", b"CCG", b"GTG", b"ACC", b"GAT", b"TTC", b"GGC",
            b"CAG",
        ];
        let mut seq = Vec::new();
        for g in 0..4 {
            seq.extend_from_slice(b"TTTAAAGGAGGTTAACATG");
            for c in 0..260 {
                seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
            }
            seq.extend_from_slice(b"TAA");
        }
        let rc: Vec<u8> = seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect();
        let s1 = scan_standalone(&seq);
        let s2 = scan_standalone(&rc);
        assert!((s1.prok_coding_density - s2.prok_coding_density).abs() < 1e-6);
        assert!((s1.operon_frac - s2.operon_frac).abs() < 1e-6);
        assert!((s1.rbs_frac - s2.rbs_frac).abs() < 1e-6);
        assert!((s1.prok_structure_score - s2.prok_structure_score).abs() < 1e-6);
    }

    #[test]
    fn high_gc_compact_eukaryote_and_high_confidence_euk_not_falsely_gated() {
        // High-GC compact eukaryote (e.g. pico-eukaryote/haptophyte): high coding density
        // due to AT-rich stop codon depletion, no Shine-Dalgarno RBS enrichment.
        let s = ProkStructure {
            prok_coding_density: 0.89,
            coding_density_450: 0.78,
            coding_density_600: 0.68,
            n_orfs: 5,
            mean_orf_bp: 950.0,
            operon_frac: 0.25,
            n_operon_pairs: 1,
            max_operon_run: 2,
            same_strand_frac: 0.60,
            rbs_frac: 0.20,
            rbs_strong_frac: 0.0,
            rbs_purine_excess: 0.01,
            mean_intergenic_bp: 120.0,
            longest_orf_bp: 1300,
            gc1_minus_gc2: 0.16,
            period3_power: 4.0,
            alt_code_used: 11,
            rrna_signal: RrnaSignal::None,
            prok_structure_score: 0.72,
        };
        let (adj_hi_gc, trig_hi_gc) = apply_prok_structure_gate(2.5, 0.64, &s);
        assert!(
            !trig_hi_gc && adj_hi_gc > 0.0,
            "high-GC compact eukaryote without strong SD-RBS must not be gated: adj={}",
            adj_hi_gc
        );

        // Even with strong prokaryotic structure at moderate GC, a very high-confidence
        // eukaryotic sequence call receives a bounded log-odds penalty rather than an unbounded override.
        let strong_s = ProkStructure {
            operon_frac: 0.80,
            rbs_frac: 0.75,
            rbs_strong_frac: 0.40,
            rbs_purine_excess: 0.10,
            prok_structure_score: 0.88,
            ..s
        };
        let (adj_conf, trig_conf) = apply_prok_structure_gate(8.0, 0.50, &strong_s);
        assert!(
            !trig_conf && adj_conf > 0.0 && adj_conf < 8.0,
            "high-confidence eukaryote must only receive bounded penalty: adj={}",
            adj_conf
        );
    }
}
