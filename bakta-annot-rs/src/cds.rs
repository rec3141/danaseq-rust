//! 6-frame ORF enumeration, exact global Viterbi dynamic programming,
//! and automatic stop-codon reassignment detection (`11` / `4` / `15` / `111`).

use crate::fasta::{Contig, BASE_C, BASE_G};
use crate::genetic_code::{
    codon_index, GeneticCode, StartType, CODON_TAG, CODON_TGA, CODON_TTA,
};
use crate::cds_model::{score_rbs, score_tir, BinModel, RbsHit, ScoringModel};

/// Gene-calling configuration parameters.
#[derive(Debug, Clone, Copy)]
pub struct CallConfig {
    /// Minimum complete gene length in bp (including stop codon; default 90).
    pub min_gene_bp: usize,
    /// Minimum edge-truncated partial gene length in bp (default 60).
    pub min_edge_gene_bp: usize,
    /// Disallow partial genes truncated at contig edges (`-c` / `--closed-ends`).
    pub closed_ends: bool,
    /// Number of worker threads.
    pub threads: usize,
    /// Enable unsupervised assembly EM refinement over long confident ORFs.
    pub use_em: bool,
}

impl Default for CallConfig {
    fn default() -> Self {
        Self {
            min_gene_bp: 90,
            min_edge_gene_bp: 60,
            closed_ends: false,
            threads: 2,
            use_em: true,
        }
    }
}

/// A predicted prokaryotic CDS in 0-based half-open genomic coordinates `[start, end)`.
#[derive(Debug, Clone)]
pub struct PredictedGene {
    pub contig_index: usize,
    pub gene_index: usize,
    /// 0-based inclusive genomic start coordinate.
    pub start: usize,
    /// 0-based exclusive genomic end coordinate (`(end - start) % 3 == 0`).
    pub end: usize,
    /// `+1` for forward strand, `-1` for reverse strand.
    pub strand: i8,
    pub partial_left: bool,
    pub partial_right: bool,
    pub start_type: StartType,
    pub rbs_motif: &'static str,
    pub rbs_spacer: &'static str,
    pub gc_content: f64,
    pub coding_score: f64,
    pub start_score: f64,
    pub rbs_score: f64,
    pub type_score: f64,
    pub total_score: f64,
    pub confidence: f64,
    pub code: GeneticCode,
}

impl PredictedGene {
    /// 1-based inclusive start coordinate (Prodigal / GFF3 convention).
    #[inline]
    pub fn start_1based(&self) -> usize {
        self.start + 1
    }

    /// 1-based inclusive end coordinate (Prodigal / GFF3 convention).
    #[inline]
    pub fn end_1based(&self) -> usize {
        self.end
    }

    /// Whether the 5' start is truncated at a contig boundary (`Edge`).
    #[inline]
    pub fn is_5p_partial(&self) -> bool {
        if self.strand > 0 {
            self.partial_left
        } else {
            self.partial_right
        }
    }

    /// Whether the 3' stop is truncated at a contig boundary (no stop codon).
    #[inline]
    pub fn is_3p_partial(&self) -> bool {
        if self.strand > 0 {
            self.partial_right
        } else {
            self.partial_left
        }
    }

    /// Prodigal-format 2-character partial flag (`"00"`, `"10"`, `"01"`, `"11"`).
    #[inline]
    pub fn partial_str(&self) -> &'static str {
        match (self.partial_left, self.partial_right) {
            (false, false) => "00",
            (true, false) => "10",
            (false, true) => "01",
            (true, true) => "11",
        }
    }
}

/// Result of gene calling on a single contig.
#[derive(Debug, Clone)]
pub struct ContigResult {
    pub contig_index: usize,
    pub code: GeneticCode,
    pub uses_sd: bool,
    pub dp_score: f64,
    pub genes: Vec<PredictedGene>,
}

/// Internal candidate ORF representation used in the contig DP.
#[derive(Debug, Clone)]
struct CandidateOrf {
    g_start: usize,
    g_end: usize,
    strand: i8,
    partial_left: bool,
    partial_right: bool,
    start_type: StartType,
    rbs: RbsHit,
    coding_score: f64,
    start_score: f64,
    type_score: f64,
    total_score: f64,
}

/// Gene initiation baseline penalties (calibrated on natural-log-odds coding scale).
const GENE_INIT_PENALTY: f64 = 10.3;
/// Start score assigned to a 5'-edge-truncated ORF (replaces absent ATG + RBS off the contig end).
const EDGE_5P_START_SCORE: f64 = 6.2;
/// Bonus compensating for truncated length when a gene runs off the 3' contig boundary.
const EDGE_3P_BONUS: f64 = 3.0;
const MIN_CODING_SCORE: f64 = 3.5;
const MIN_EDGE_CODING_SCORE: f64 = 1.8;
const MAX_STARTS_PER_STOP: usize = 12;
const OPERON_WINDOW_BP: usize = 60;
const MAX_SAME_OVERLAP: usize = 180;
const MAX_OPP_OVERLAP: usize = 60;

/// Call genes on a single contig using a fixed `ScoringModel` and optional masked loci
/// (`[start, end)` 0-based half-open intervals for rRNA, tRNA, tmRNA, and CRISPR arrays).
pub fn call_contig_masked(
    contig: &Contig,
    model: &ScoringModel,
    cfg: &CallConfig,
    masked: &[(usize, usize)],
) -> ContigResult {
    let bin = model.bin_for_gc(contig.gc_fraction());
    call_contig_with_bin(contig, model, bin, cfg, masked)
}

/// Call genes on a single contig using a fixed `ScoringModel` with no masked loci.
pub fn call_contig(contig: &Contig, model: &ScoringModel, cfg: &CallConfig) -> ContigResult {
    call_contig_masked(contig, model, cfg, &[])
}

#[inline]
fn overlaps_any_masked(start: usize, end: usize, masked: &[(usize, usize)]) -> bool {
    if masked.is_empty() {
        return false;
    }
    // `masked` is sorted by start; scan intervals that could intersect `[start, end)`.
    for &(ms, me) in masked {
        if ms >= end {
            break;
        }
        if me > start {
            return true;
        }
    }
    false
}

fn call_contig_with_bin(
    contig: &Contig,
    model: &ScoringModel,
    bin: &BinModel,
    cfg: &CallConfig,
    masked: &[(usize, usize)],
) -> ContigResult {
    let code = model.code;
    let len = contig.len();
    let min_any = if cfg.closed_ends {
        cfg.min_gene_bp
    } else {
        cfg.min_edge_gene_bp.min(cfg.min_gene_bp)
    };
    if len < min_any {
        return ContigResult {
            contig_index: contig.index,
            code,
            uses_sd: bin.uses_sd,
            dp_score: 0.0,
            genes: Vec::new(),
        };
    }

    let rc = contig.revcomp();
    let mut cands = Vec::with_capacity((len / 90).max(16));
    enumerate_strand_candidates(&contig.seq, false, len, model, bin, cfg, &mut cands);
    enumerate_strand_candidates(&rc, true, len, model, bin, cfg, &mut cands);

    // Mask out any candidate ORF overlapping a Stage 1 rRNA, tRNA, tmRNA, or CRISPR locus
    // before Viterbi DP so CDS calls never overwrite structural RNAs or CRISPR arrays.
    if !masked.is_empty() {
        cands.retain(|c| !overlaps_any_masked(c.g_start, c.g_end, masked));
    }

    let (dp_score, chosen) = solve_viterbi_dp(&cands);

    let mut genes = Vec::with_capacity(chosen.len());
    for (idx, c_idx) in chosen.into_iter().enumerate() {
        let c = &cands[c_idx];
        let gc_content = slice_gc(&contig.seq[c.g_start..c.g_end]);
        let conf = score_to_confidence(c.total_score);
        genes.push(PredictedGene {
            contig_index: contig.index,
            gene_index: idx + 1,
            start: c.g_start,
            end: c.g_end,
            strand: c.strand,
            partial_left: c.partial_left,
            partial_right: c.partial_right,
            start_type: c.start_type,
            rbs_motif: c.rbs.motif,
            rbs_spacer: c.rbs.spacer,
            gc_content,
            coding_score: c.coding_score,
            start_score: c.start_score,
            rbs_score: c.rbs.score * bin.rbs_weight,
            type_score: c.type_score,
            total_score: c.total_score,
            confidence: conf,
            code,
        });
    }

    ContigResult {
        contig_index: contig.index,
        code,
        uses_sd: bin.uses_sd,
        dp_score,
        genes,
    }
}

/// Enumerate scored candidate ORFs across all 3 reading frames of one strand.
fn enumerate_strand_candidates(
    seq: &[u8],
    is_rev: bool,
    contig_len: usize,
    model: &ScoringModel,
    bin: &BinModel,
    cfg: &CallConfig,
    out: &mut Vec<CandidateOrf>,
) {
    let code = model.code;
    let n = seq.len();
    let strand: i8 = if is_rev { -1 } else { 1 };
    // Universal stop-free run likelihood bonus scaled by the genetic code's stop frequency.
    let stop_bonus_per_codon = 1.35 * (-code.no_stop_prob(bin.gc).ln());

    let mut suffix_cscore: Vec<f64> = Vec::new();
    let mut alt_suffix_cscore: Vec<f64> = Vec::new();
    let mut stop_cands: Vec<CandidateOrf> = Vec::new();

    for frame in 0..3 {
        let mut pos = frame;
        let mut seg_start = frame;
        let mut has_upstream_stop = false;

        while pos + 3 <= n {
            let stop_here = code.is_stop(seq, pos);
            let at_end = pos + 6 > n;
            if stop_here || at_end {
                let partial_3p = !stop_here;
                if !(partial_3p && cfg.closed_ends) {
                    let coding_end = if stop_here { pos } else { pos + 3 };
                    let strand_end_excl = if stop_here { pos + 3 } else { pos + 3 };
                    let min_req = if partial_3p {
                        cfg.min_edge_gene_bp
                    } else {
                        cfg.min_gene_bp
                    };

                    if strand_end_excl >= seg_start + min_req && coding_end > seg_start {
                        let n_cod = (coding_end - seg_start) / 3;
                        suffix_cscore.clear();
                        suffix_cscore.resize(n_cod + 1, 0.0);

                        // Compute suffix coding score using in-frame dicodon log-odds.
                        for k in (0..n_cod).rev() {
                            let p = seg_start + k * 3;
                            let step_score = if k + 1 < n_cod {
                                match (
                                    codon_index(seq[p], seq[p + 1], seq[p + 2]),
                                    codon_index(seq[p + 3], seq[p + 4], seq[p + 5]),
                                ) {
                                    (Some(c1), Some(c2)) => {
                                        bin.dicodon_score[(c1 << 6) | c2] as f64
                                            + stop_bonus_per_codon
                                    }
                                    // Penalize ambiguous N codons so genes do not bridge scaffolding gaps.
                                    _ => -1.25,
                                }
                            } else {
                                match codon_index(seq[p], seq[p + 1], seq[p + 2]) {
                                    Some(c1) => {
                                        0.5 * (bin.codon_score[c1] as f64) + stop_bonus_per_codon
                                    }
                                    None => -1.25,
                                }
                            };
                            suffix_cscore[k] = suffix_cscore[k + 1] + step_score;
                        }

                        // Evaluate a local GC-matched bin for long segments whose GC deviates
                        // substantially from the contig average (e.g. horizontally transferred islands).
                        if n_cod >= 50 {
                            let seg_gc = slice_gc(&seq[seg_start..coding_end]);
                            if (seg_gc - bin.gc).abs() > 0.05 {
                                let alt_bin = model.bin_for_gc(seg_gc);
                                let alt_stop_bonus = 1.35 * (-code.no_stop_prob(alt_bin.gc).ln());
                                alt_suffix_cscore.clear();
                                alt_suffix_cscore.resize(n_cod + 1, 0.0);
                                for k in (0..n_cod).rev() {
                                    let p = seg_start + k * 3;
                                    let step_score = if k + 1 < n_cod {
                                        match (
                                            codon_index(seq[p], seq[p + 1], seq[p + 2]),
                                            codon_index(seq[p + 3], seq[p + 4], seq[p + 5]),
                                        ) {
                                            (Some(c1), Some(c2)) => {
                                                alt_bin.dicodon_score[(c1 << 6) | c2] as f64
                                                    + alt_stop_bonus
                                            }
                                            _ => -1.25,
                                        }
                                    } else {
                                        match codon_index(seq[p], seq[p + 1], seq[p + 2]) {
                                            Some(c1) => {
                                                0.5 * (alt_bin.codon_score[c1] as f64) + alt_stop_bonus
                                            }
                                            None => -1.25,
                                        }
                                    };
                                    alt_suffix_cscore[k] = alt_suffix_cscore[k + 1] + step_score;
                                }
                                // Apply a small mixture prior penalty when switching from the core genome bin.
                                const ISLAND_SWITCH_PENALTY: f64 = 2.0;
                                for k in 0..n_cod {
                                    let alt_s = alt_suffix_cscore[k] - ISLAND_SWITCH_PENALTY;
                                    if alt_s > suffix_cscore[k] {
                                        suffix_cscore[k] = alt_s;
                                    }
                                }
                            }
                        }

                        stop_cands.clear();

                        // 1. Optional 5'-edge truncated candidate when no upstream in-frame stop exists.
                        if !cfg.closed_ends && !has_upstream_stop {
                            let gene_len = strand_end_excl - seg_start;
                            if gene_len >= cfg.min_edge_gene_bp {
                                let cscore = suffix_cscore[0];
                                let sscore = EDGE_5P_START_SCORE
                                    + if partial_3p { EDGE_3P_BONUS } else { 0.0 };
                                let total = cscore + sscore - GENE_INIT_PENALTY;
                                if total > -1.5 && cscore > MIN_EDGE_CODING_SCORE {
                                    let (g_start, g_end, partial_left, partial_right) = if is_rev {
                                        (
                                            contig_len - strand_end_excl,
                                            contig_len - seg_start,
                                            partial_3p,
                                            true,
                                        )
                                    } else {
                                        (seg_start, strand_end_excl, true, partial_3p)
                                    };
                                    stop_cands.push(CandidateOrf {
                                        g_start,
                                        g_end,
                                        strand,
                                        partial_left,
                                        partial_right,
                                        start_type: StartType::Edge,
                                        rbs: RbsHit::NONE,
                                        coding_score: cscore,
                                        start_score: sscore,
                                        type_score: 0.0,
                                        total_score: total,
                                    });
                                }
                            }
                        }

                        // 2. Enumerate internal valid start codons in-frame.
                        for k in 0..n_cod {
                            let p = seg_start + k * 3;
                            let gene_len = strand_end_excl - p;
                            if gene_len < min_req {
                                break;
                            }
                            if let Some(st) = code.start_type(seq, p) {
                                let type_score = match st {
                                    StartType::Atg => bin.start_prior[0],
                                    StartType::Gtg => bin.start_prior[1],
                                    StartType::Ttg => bin.start_prior[2],
                                    StartType::Edge => 0.0,
                                };
                                let rbs = score_rbs(seq, p);
                                let tir = score_tir(seq, p);
                                let edge_3p = if partial_3p { EDGE_3P_BONUS } else { 0.0 };
                                let start_score = type_score + rbs.score * bin.rbs_weight + tir + edge_3p;
                                let cscore = suffix_cscore[k];
                                let total = cscore + start_score - GENE_INIT_PENALTY;
                                let min_cs = if partial_3p {
                                    MIN_EDGE_CODING_SCORE
                                } else {
                                    MIN_CODING_SCORE
                                };

                                if total > -2.5 && cscore > min_cs {
                                    let (g_start, g_end, partial_left, partial_right) = if is_rev {
                                        (
                                            contig_len - strand_end_excl,
                                            contig_len - p,
                                            partial_3p,
                                            false,
                                        )
                                    } else {
                                        (p, strand_end_excl, false, partial_3p)
                                    };
                                    stop_cands.push(CandidateOrf {
                                        g_start,
                                        g_end,
                                        strand,
                                        partial_left,
                                        partial_right,
                                        start_type: st,
                                        rbs,
                                        coding_score: cscore,
                                        start_score,
                                        type_score,
                                        total_score: total,
                                    });
                                }
                            }
                        }

                        // Keep the top-scoring starts per stop plus the two most 5'-extended starts
                        // so operon-coupled upstream starts remain visible to the DP.
                        if stop_cands.len() > MAX_STARTS_PER_STOP {
                            let keep_left = 2.min(stop_cands.len());
                            let tail = &mut stop_cands[keep_left..];
                            tail.sort_unstable_by(|a, b| {
                                b.total_score
                                    .partial_cmp(&a.total_score)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                            });
                            stop_cands.truncate(MAX_STARTS_PER_STOP);
                        }

                        out.extend(stop_cands.drain(..));
                    }
                }
                seg_start = pos + 3;
                has_upstream_stop = stop_here;
            }
            pos += 3;
        }
    }
}

/// Transition bonus / overlap penalty between predecessor `prev` and successor `curr`
/// with `gap = curr.g_start - prev.g_end`. Returns `None` if the overlap is forbidden.
#[inline]
fn transition_score(prev: &CandidateOrf, curr: &CandidateOrf, gap: isize) -> Option<f64> {
    let min_len = (prev.g_end - prev.g_start).min(curr.g_end - curr.g_start) as isize;
    let same_strand = prev.strand == curr.strand;

    if same_strand {
        if gap >= 0 {
            if gap <= 25 {
                // Tight bacterial operon spacing bonus.
                Some(1.60 * (1.0 - (gap as f64) / 30.0))
            } else if gap < OPERON_WINDOW_BP as isize {
                Some(0.25)
            } else {
                Some(0.0)
            }
        } else {
            let ov = -gap;
            if ov as usize > MAX_SAME_OVERLAP || ov * 3 > min_len {
                return None;
            }
            // Prefer exact 1-bp (TAATG/TGATG) and 4-bp (ATGA/GTGA) bacterial operon overlaps.
            if ov == 4 {
                Some(3.80)
            } else if ov == 1 {
                Some(3.20)
            } else if ov <= 15 {
                Some(-0.12 * (ov as f64))
            } else if ov <= 60 {
                Some(-1.80 - 0.35 * ((ov - 15) as f64))
            } else {
                Some(-17.55 - 0.70 * ((ov - 60) as f64))
            }
        }
    } else if gap >= 0 {
        Some(0.0)
    } else {
        let ov = -gap;
        if ov as usize > MAX_OPP_OVERLAP || ov * 4 > min_len {
            return None;
        }
        // Convergent (+ followed by -) 3'-3' overlaps are more tolerated than divergent (- followed by +) 5'-5'.
        if prev.strand > 0 && curr.strand < 0 {
            if ov <= 15 {
                Some(-0.15 * (ov as f64))
            } else {
                Some(-2.25 - 0.50 * ((ov - 15) as f64))
            }
        } else if ov <= 15 {
            Some(-0.40 * (ov as f64))
        } else {
            Some(-6.00 - 0.75 * ((ov - 15) as f64))
        }
    }
}

/// Exact global Viterbi dynamic programming over all 6-frame candidates on a contig.
/// Uses prefix-max for non-overlapping distant predecessors (`O(log N)`) and an exact local window
/// for operon spacing and overlaps (`O(W)`).
fn solve_viterbi_dp(cands: &[CandidateOrf]) -> (f64, Vec<usize>) {
    let m = cands.len();
    if m == 0 {
        return (0.0, Vec::new());
    }

    // Sort candidate indices by (g_end, g_start) ascending.
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_unstable_by_key(|&i| (cands[i].g_end, cands[i].g_start));

    let mut dp = vec![0.0f64; m];
    let mut prev_idx = vec![-1i32; m];
    let mut pref_max_val = vec![0.0f64; m];
    let mut pref_max_pos = vec![-1i32; m];

    let mut global_best_val = 0.0f64;
    let mut global_best_pos = -1i32;

    for i in 0..m {
        let ci = &cands[order[i]];
        let s_i = ci.g_start;
        let e_i = ci.g_end;

        // Option 1: start a new chain at candidate i.
        let mut best_val = ci.total_score;
        let mut best_p = -1i32;

        // Option 2: best distant non-overlapping predecessor with e_j <= s_i - OPERON_WINDOW_BP.
        let far_limit = s_i.saturating_sub(OPERON_WINDOW_BP);
        let k = order[..i].partition_point(|&idx| cands[idx].g_end <= far_limit);
        if k > 0 && pref_max_val[k - 1] > 0.0 {
            let v = pref_max_val[k - 1] + ci.total_score;
            if v > best_val {
                best_val = v;
                best_p = pref_max_pos[k - 1];
            }
        }

        // Option 3: exact local window for operon spacing and allowed overlaps.
        for j in k..i {
            let cj = &cands[order[j]];
            if cj.g_start >= s_i || cj.g_end >= e_i {
                continue;
            }
            if dp[j] <= 0.0 {
                continue;
            }
            let gap = (s_i as isize) - (cj.g_end as isize);
            if let Some(trans) = transition_score(cj, ci, gap) {
                let v = dp[j] + trans + ci.total_score;
                if v > best_val {
                    best_val = v;
                    best_p = j as i32;
                }
            }
        }

        dp[i] = best_val;
        prev_idx[i] = best_p;

        if i == 0 {
            if best_val > 0.0 {
                pref_max_val[0] = best_val;
                pref_max_pos[0] = 0;
            }
        } else if best_val > pref_max_val[i - 1] {
            pref_max_val[i] = best_val;
            pref_max_pos[i] = i as i32;
        } else {
            pref_max_val[i] = pref_max_val[i - 1];
            pref_max_pos[i] = pref_max_pos[i - 1];
        }

        if best_val > global_best_val {
            global_best_val = best_val;
            global_best_pos = i as i32;
        }
    }

    if global_best_pos < 0 {
        return (0.0, Vec::new());
    }

    // Backtrack optimal chain.
    let mut chain = Vec::new();
    let mut cur = global_best_pos;
    while cur >= 0 {
        let u = cur as usize;
        chain.push(order[u]);
        cur = prev_idx[u];
    }
    chain.reverse();

    (global_best_val, chain)
}

#[inline]
fn slice_gc(slice: &[u8]) -> f64 {
    let mut gc = 0usize;
    let mut acgt = 0usize;
    for &b in slice {
        if b < 4 {
            acgt += 1;
            if b == BASE_C || b == BASE_G {
                gc += 1;
            }
        }
    }
    if acgt == 0 {
        0.5
    } else {
        gc as f64 / acgt as f64
    }
}

#[inline]
fn score_to_confidence(total_score: f64) -> f64 {
    if total_score <= 0.0 {
        50.0
    } else {
        let p = 1.0 / (1.0 + (-0.18 * total_score).exp());
        (p * 100.0).min(99.99)
    }
}

/// Statistics collected for a single genetic code during `--auto-code` selection.
#[derive(Debug, Clone)]
pub struct AutoCodeEval {
    pub code: GeneticCode,
    pub dp_score: f64,
    /// Pure coding + start/RBS score (excludes code-dependent stop-avoidance length bonus
    /// so tables with 2, 3, and 4 stops are compared on an unbiased log-odds scale).
    pub unbiased_score: f64,
    pub n_genes: usize,
    pub coding_bp: usize,
    pub coding_density: f64,
    pub mean_orf_bp: f64,
    pub internal_tga_genes: usize,
    pub internal_tag_genes: usize,
    pub tta_stop_genes: usize,
    pub complete_genes: usize,
    pub tta_internal_coding_continued: usize,
    pub tta_internal_total: usize,
}

pub fn evaluate_code_on_contig(
    contig: &Contig,
    model: &ScoringModel,
    cfg: &CallConfig,
) -> (ContigResult, AutoCodeEval) {
    let res = call_contig(contig, model, cfg);
    let len = contig.len().max(1);
    let rc = contig.revcomp();
    let bin = model.bin_for_gc(contig.gc_fraction());
    let stop_bonus_per_codon = 1.35 * (-model.code.no_stop_prob(bin.gc).ln());

    let mut coding_bp = 0usize;
    let mut unbiased_score = 0.0f64;
    let mut internal_tga_genes = 0usize;
    let mut internal_tag_genes = 0usize;
    let mut tta_stop_genes = 0usize;
    let mut complete_genes = 0usize;
    let mut tta_internal_total = 0usize;
    let mut tta_internal_coding_continued = 0usize;

    for g in &res.genes {
        coding_bp += g.end - g.start;
        let is_complete_3p = !g.is_3p_partial();
        if is_complete_3p {
            complete_genes += 1;
        }
        let strand_seq: &[u8] = if g.strand > 0 {
            &contig.seq[g.start..g.end]
        } else {
            &rc[contig.len() - g.end..contig.len() - g.start]
        };
        let n_cod = strand_seq.len() / 3;
        let sense_codons = if is_complete_3p {
            n_cod.saturating_sub(1)
        } else {
            n_cod
        };
        // Strip the code-dependent stop-avoidance length term so 2-stop, 3-stop, and 4-stop
        // tables are evaluated on pure dicodon coding + start/RBS evidence.
        unbiased_score += g.total_score - stop_bonus_per_codon * (sense_codons as f64);

        // Check stop codon identity.
        if is_complete_3p && n_cod >= 1 {
            let sp = (n_cod - 1) * 3;
            if codon_index(strand_seq[sp], strand_seq[sp + 1], strand_seq[sp + 2]) == Some(CODON_TTA) {
                tta_stop_genes += 1;
            }
        }

        let mut has_tga = false;
        let mut has_tag = false;
        for k in 0..sense_codons {
            let p = k * 3;
            if let Some(ci) = codon_index(strand_seq[p], strand_seq[p + 1], strand_seq[p + 2]) {
                if ci == CODON_TGA {
                    has_tga = true;
                } else if ci == CODON_TAG {
                    has_tag = true;
                } else if ci == CODON_TTA {
                    tta_internal_total += 1;
                    // Measure coding potential downstream of this internal TTA.
                    let rem = sense_codons.saturating_sub(k + 1);
                    if rem >= 20 {
                        let mut down_score = 0.0f64;
                        let end_k = (k + 1 + 40).min(sense_codons);
                        for m in (k + 1)..end_k {
                            let mp = m * 3;
                            if let Some(mc) =
                                codon_index(strand_seq[mp], strand_seq[mp + 1], strand_seq[mp + 2])
                            {
                                down_score += bin.codon_score[mc] as f64;
                            }
                        }
                        if down_score > 3.0 {
                            tta_internal_coding_continued += 1;
                        }
                    }
                }
            }
        }
        if has_tga {
            internal_tga_genes += 1;
        }
        if has_tag {
            internal_tag_genes += 1;
        }
    }

    let n_genes = res.genes.len();
    let eval = AutoCodeEval {
        code: model.code,
        dp_score: res.dp_score,
        unbiased_score,
        n_genes,
        coding_bp,
        coding_density: coding_bp as f64 / len as f64,
        mean_orf_bp: if n_genes > 0 {
            coding_bp as f64 / n_genes as f64
        } else {
            0.0
        },
        internal_tga_genes,
        internal_tag_genes,
        tta_stop_genes,
        complete_genes,
        tta_internal_coding_continued,
        tta_internal_total,
    };

    (res, eval)
}

/// Select the best genetic code among `(11, 4, 15, 111)` from their 4 evaluation summaries.
pub fn choose_best_code(
    e11: &AutoCodeEval,
    e4: &AutoCodeEval,
    e15: &AutoCodeEval,
    e111: &AutoCodeEval,
) -> GeneticCode {
    let mut best_reassigned: Option<(GeneticCode, f64)> = None;

    // 1. Check stop-to-sense reassignment: Code 4 (TGA -> W).
    let tga_frac = if e4.n_genes > 0 {
        e4.internal_tga_genes as f64 / e4.n_genes as f64
    } else {
        0.0
    };
    let score_gain_4 = e4.unbiased_score - e11.unbiased_score;
    if e4.internal_tga_genes >= 2
        && tga_frac >= 0.20
        && score_gain_4 > 15.0
        && (e4.unbiased_score > e11.unbiased_score * 1.12 + 10.0
            || e4.coding_density > e11.coding_density + 0.05
            || e4.mean_orf_bp > e11.mean_orf_bp * 1.25)
    {
        best_reassigned = Some((GeneticCode::Code4, e4.unbiased_score));
    }

    // 2. Check stop-to-sense reassignment: Code 15 (TAG -> Q).
    let tag_frac = if e15.n_genes > 0 {
        e15.internal_tag_genes as f64 / e15.n_genes as f64
    } else {
        0.0
    };
    let score_gain_15 = e15.unbiased_score - e11.unbiased_score;
    if e15.internal_tag_genes >= 2
        && tag_frac >= 0.20
        && score_gain_15 > 15.0
        && (e15.unbiased_score > e11.unbiased_score * 1.12 + 10.0
            || e15.coding_density > e11.coding_density + 0.05
            || e15.mean_orf_bp > e11.mean_orf_bp * 1.25)
    {
        let take = match best_reassigned {
            Some((_, prev_sc)) => e15.unbiased_score > prev_sc,
            None => true,
        };
        if take {
            best_reassigned = Some((GeneticCode::Code15, e15.unbiased_score));
        }
    }

    if let Some((code, _)) = best_reassigned {
        return code;
    }

    // 3. Check 4th stop codon reassignment: Code 111 (TTA -> *).
    // On a true code-111 genome, terminating genes at TTA avoids negative-scoring run-on tails
    // or gene-collision losses, yielding strictly higher unbiased coding+start score than table 11,
    // high TTA-stop usage (>= 12% of complete genes), and near-zero internal TTA continuation.
    let tta_stop_frac = if e111.complete_genes > 0 {
        e111.tta_stop_genes as f64 / e111.complete_genes as f64
    } else {
        0.0
    };
    let cont_frac = if e11.tta_internal_total > 0 {
        e11.tta_internal_coding_continued as f64 / e11.tta_internal_total as f64
    } else {
        0.0
    };
    let min_tta_stops = if e111.complete_genes >= 8 { 3 } else { 2 };
    if e111.tta_stop_genes >= min_tta_stops
        && tta_stop_frac >= 0.14
        && e111.unbiased_score > e11.unbiased_score + 9.0
        && e111.coding_density >= e11.coding_density * 0.85
        && cont_frac <= 0.12
    {
        return GeneticCode::Code111;
    }

    GeneticCode::Code11
}

/// Run gene calling across all contigs in parallel using a fixed genetic code.
pub fn call_all_fixed(
    contigs: &[Contig],
    code: GeneticCode,
    cfg: &CallConfig,
) -> Vec<ContigResult> {
    let empty: Vec<Vec<(usize, usize)>> = vec![Vec::new(); contigs.len()];
    call_all_fixed_masked(contigs, code, cfg, &empty)
}

pub fn call_all_fixed_masked(
    contigs: &[Contig],
    code: GeneticCode,
    cfg: &CallConfig,
    masked_per_contig: &[Vec<(usize, usize)>],
) -> Vec<ContigResult> {
    let model = if cfg.use_em {
        ScoringModel::train_em(code, contigs, cfg.threads)
    } else {
        ScoringModel::analytical(code)
    };
    run_parallel_with_model(contigs, &model, cfg, masked_per_contig)
}

fn run_parallel_with_model(
    contigs: &[Contig],
    model: &ScoringModel,
    cfg: &CallConfig,
    masked_per_contig: &[Vec<(usize, usize)>],
) -> Vec<ContigResult> {
    let n = contigs.len();
    if n == 0 {
        return Vec::new();
    }
    let n_threads = cfg.threads.max(1).min(n);
    if n_threads == 1 {
        return contigs
            .iter()
            .enumerate()
            .map(|(i, c)| call_contig_masked(c, model, cfg, &masked_per_contig[i]))
            .collect();
    }

    // Dynamic work-stealing via atomic index so long contigs do not stall one thread.
    let next_idx = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<Option<ContigResult>> = (0..n).map(|_| None).collect();

    let chunk_results: Vec<Vec<(usize, ContigResult)>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            handles.push(scope.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let res = call_contig_masked(&contigs[i], model, cfg, &masked_per_contig[i]);
                    local.push((i, res));
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    for batch in chunk_results {
        for (i, res) in batch {
            results[i] = Some(res);
        }
    }

    results.into_iter().map(|r| r.unwrap()).collect()
}

/// Run gene calling with `--auto-code` across all contigs in parallel without masking.
pub fn call_all_auto(contigs: &[Contig], cfg: &CallConfig) -> Vec<ContigResult> {
    let empty: Vec<Vec<(usize, usize)>> = vec![Vec::new(); contigs.len()];
    call_all_auto_masked(contigs, cfg, &empty)
}

/// Run gene calling with `--auto-code` across all contigs in parallel, masking out
/// Stage 1 rRNA/tRNA/tmRNA/CRISPR intervals during final CDS calling.
pub fn call_all_auto_masked(
    contigs: &[Contig],
    cfg: &CallConfig,
    masked_per_contig: &[Vec<(usize, usize)>],
) -> Vec<ContigResult> {
    let n = contigs.len();
    if n == 0 {
        return Vec::new();
    }

    // Use unbiased analytical models for code detection so code-4/15/111 are never suppressed
    // by a code-11 EM prior.
    let m11 = ScoringModel::analytical(GeneticCode::Code11);
    let m4 = ScoringModel::analytical(GeneticCode::Code4);
    let m15 = ScoringModel::analytical(GeneticCode::Code15);
    let m111 = ScoringModel::analytical(GeneticCode::Code111);

    // Evaluate all 4 codes in parallel across contigs.
    let n_threads = cfg.threads.max(1).min(n);
    let next_idx = std::sync::atomic::AtomicUsize::new(0);
    let mut per_contig_evals: Vec<Option<(AutoCodeEval, AutoCodeEval, AutoCodeEval, AutoCodeEval)>> =
        (0..n).map(|_| None).collect();

    let batches: Vec<Vec<(usize, AutoCodeEval, AutoCodeEval, AutoCodeEval, AutoCodeEval)>> =
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(n_threads);
            for _ in 0..n_threads {
                let next_ref = &next_idx;
                let (m11_r, m4_r, m15_r, m111_r) = (&m11, &m4, &m15, &m111);
                handles.push(scope.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let i = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= n {
                            break;
                        }
                        let (_, e11) = evaluate_code_on_contig(&contigs[i], m11_r, cfg);
                        let (_, e4) = evaluate_code_on_contig(&contigs[i], m4_r, cfg);
                        let (_, e15) = evaluate_code_on_contig(&contigs[i], m15_r, cfg);
                        let (_, e111) = evaluate_code_on_contig(&contigs[i], m111_r, cfg);
                        local.push((i, e11, e4, e15, e111));
                    }
                    local
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

    for batch in batches {
        for (i, e11, e4, e15, e111) in batch {
            per_contig_evals[i] = Some((e11, e4, e15, e111));
        }
    }

    // Aggregate global stats to determine fallback consensus code for short contigs (< 2500 bp).
    let total_bp: usize = contigs.iter().map(|c| c.len()).sum::<usize>().max(1);
    let mut sum11 = empty_eval(GeneticCode::Code11);
    let mut sum4 = empty_eval(GeneticCode::Code4);
    let mut sum15 = empty_eval(GeneticCode::Code15);
    let mut sum111 = empty_eval(GeneticCode::Code111);

    for slot in &per_contig_evals {
        let (e11, e4, e15, e111) = slot.as_ref().unwrap();
        add_eval(&mut sum11, e11);
        add_eval(&mut sum4, e4);
        add_eval(&mut sum15, e15);
        add_eval(&mut sum111, e111);
    }
    finalize_eval(&mut sum11, total_bp);
    finalize_eval(&mut sum4, total_bp);
    finalize_eval(&mut sum15, total_bp);
    finalize_eval(&mut sum111, total_bp);
    let global_code = choose_best_code(&sum11, &sum4, &sum15, &sum111);

    // Assign each contig its selected genetic code.
    let mut chosen_codes = Vec::with_capacity(n);
    for i in 0..n {
        let (e11, e4, e15, e111) = per_contig_evals[i].as_ref().unwrap();
        let code = if contigs[i].len() >= 2500 {
            choose_best_code(e11, e4, e15, e111)
        } else {
            global_code
        };
        chosen_codes.push(code);
    }

    // Train EM models per active genetic code on the subset of contigs assigned to that code.
    let codes_used: [GeneticCode; 4] = [
        GeneticCode::Code11,
        GeneticCode::Code4,
        GeneticCode::Code15,
        GeneticCode::Code111,
    ];
    let mut trained_models: Vec<Option<ScoringModel>> = vec![None; 4];
    for (ci, &code) in codes_used.iter().enumerate() {
        let subset: Vec<Contig> = contigs
            .iter()
            .zip(chosen_codes.iter())
            .filter_map(|(c, &cc)| if cc == code { Some(c.clone()) } else { None })
            .collect();
        if !subset.is_empty() {
            let m = if cfg.use_em {
                ScoringModel::train_em(code, &subset, cfg.threads)
            } else {
                ScoringModel::analytical(code)
            };
            trained_models[ci] = Some(m);
        }
    }

    // Final parallel calling pass using each contig's selected code & EM-refined model.
    let next_idx2 = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<Option<ContigResult>> = (0..n).map(|_| None).collect();

    let final_batches: Vec<Vec<(usize, ContigResult)>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx2;
            let codes_ref = &chosen_codes;
            let models_ref = &trained_models;
            handles.push(scope.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let mi = match codes_ref[i] {
                        GeneticCode::Code11 => 0,
                        GeneticCode::Code4 => 1,
                        GeneticCode::Code15 => 2,
                        GeneticCode::Code111 => 3,
                        GeneticCode::Code25 => 0,
                    };
                    let model = models_ref[mi].as_ref().unwrap();
                    let res = call_contig_masked(&contigs[i], model, cfg, &masked_per_contig[i]);
                    local.push((i, res));
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    for batch in final_batches {
        for (i, res) in batch {
            results[i] = Some(res);
        }
    }

    results.into_iter().map(|r| r.unwrap()).collect()
}

fn empty_eval(code: GeneticCode) -> AutoCodeEval {
    AutoCodeEval {
        code,
        dp_score: 0.0,
        unbiased_score: 0.0,
        n_genes: 0,
        coding_bp: 0,
        coding_density: 0.0,
        mean_orf_bp: 0.0,
        internal_tga_genes: 0,
        internal_tag_genes: 0,
        tta_stop_genes: 0,
        complete_genes: 0,
        tta_internal_coding_continued: 0,
        tta_internal_total: 0,
    }
}

fn add_eval(acc: &mut AutoCodeEval, e: &AutoCodeEval) {
    acc.dp_score += e.dp_score;
    acc.unbiased_score += e.unbiased_score;
    acc.n_genes += e.n_genes;
    acc.coding_bp += e.coding_bp;
    acc.internal_tga_genes += e.internal_tga_genes;
    acc.internal_tag_genes += e.internal_tag_genes;
    acc.tta_stop_genes += e.tta_stop_genes;
    acc.complete_genes += e.complete_genes;
    acc.tta_internal_coding_continued += e.tta_internal_coding_continued;
    acc.tta_internal_total += e.tta_internal_total;
}

fn finalize_eval(acc: &mut AutoCodeEval, total_bp: usize) {
    acc.coding_density = acc.coding_bp as f64 / total_bp as f64;
    acc.mean_orf_bp = if acc.n_genes > 0 {
        acc.coding_bp as f64 / acc.n_genes as f64
    } else {
        0.0
    };
}
