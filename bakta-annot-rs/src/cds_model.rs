//! GC-stratified prokaryotic coding potential, Shine-Dalgarno RBS scorer,
//! and unsupervised assembly EM dicodon trainer.

use crate::fasta::{Contig, BASE_A, BASE_C, BASE_G, BASE_T};
use crate::genetic_code::{codon_index, GeneticCode, StartType};

pub const NUM_GC_BINS: usize = 10;

/// Center GC fraction for each of the 10 GC bins.
pub const GC_BIN_CENTERS: [f64; NUM_GC_BINS] = [
    0.27, 0.325, 0.375, 0.425, 0.475, 0.525, 0.575, 0.625, 0.675, 0.74,
];

/// Map a contig GC fraction in `[0, 1]` to a bin index `0..NUM_GC_BINS`.
#[inline(always)]
pub fn gc_to_bin(gc: f64) -> usize {
    if gc < 0.30 {
        0
    } else if gc >= 0.70 {
        NUM_GC_BINS - 1
    } else {
        (((gc - 0.30) / 0.05) as usize + 1).min(NUM_GC_BINS - 1)
    }
}

/// Reverse-complement a 12-bit hexamer index `0..4096`.
#[inline(always)]
pub const fn revcomp_hex(mut h: usize) -> usize {
    let mut rc = 0usize;
    let mut i = 0;
    while i < 6 {
        let base = h & 3;
        rc = (rc << 2) | (3 - base);
        h >>= 2;
        i += 1;
    }
    rc
}

/// Detected Shine-Dalgarno RBS motif and spacer category.
#[derive(Debug, Clone, Copy)]
pub struct RbsHit {
    pub motif: &'static str,
    pub spacer: &'static str,
    pub score: f64,
}

impl RbsHit {
    pub const NONE: Self = Self {
        motif: "None",
        spacer: "None",
        score: -0.45,
    };
}

/// Per-GC-bin scoring parameters.
#[derive(Clone)]
pub struct BinModel {
    pub gc: f64,
    /// Per-codon single-codon analytical log-odds (64 entries).
    pub codon_score: [f32; 64],
    /// Per-dicodon (12-bit hexamer `c1<<6 | c2`) log-odds (4096 entries), scaled per codon step.
    pub dicodon_score: Vec<f32>,
    /// Start codon priors `[ATG, GTG, TTG]`.
    pub start_prior: [f64; 3],
    /// Multiplier for Shine-Dalgarno RBS motif score (adapts to SD-poor clades).
    pub rbs_weight: f64,
    /// Whether Shine-Dalgarno motif is actively used in this bin.
    pub uses_sd: bool,
    /// Training dicodon count observed during EM.
    pub train_dicodons: u64,
}

/// Complete metagenomic scoring model across all 10 GC bins for a given genetic code.
#[derive(Clone)]
pub struct ScoringModel {
    pub code: GeneticCode,
    pub bins: Vec<BinModel>,
}

/// Universal prokaryotic amino acid frequency adjusted smoothly by genomic GC.
fn analytical_aa_freq(aa: u8, gc: f64) -> f64 {
    let d = (gc - 0.50).clamp(-0.25, 0.25);
    let raw = match aa {
        b'A' => 0.095 + 0.16 * d,
        b'G' => 0.074 + 0.09 * d,
        b'R' => 0.056 + 0.10 * d,
        b'P' => 0.045 + 0.07 * d,
        b'V' => 0.071 + 0.04 * d,
        b'L' => 0.099 + 0.01 * d,
        b'T' => 0.054 + 0.01 * d,
        b'D' => 0.054 + 0.01 * d,
        b'H' => 0.022 + 0.005 * d,
        b'W' => 0.012 + 0.01 * d,
        b'S' => 0.059 - 0.02 * d,
        b'E' => 0.062 - 0.02 * d,
        b'Q' => 0.039 - 0.01 * d,
        b'C' => 0.010 - 0.005 * d,
        b'M' => 0.023 - 0.01 * d,
        b'Y' => 0.031 - 0.04 * d,
        b'F' => 0.039 - 0.05 * d,
        b'N' => 0.041 - 0.07 * d,
        b'I' => 0.064 - 0.10 * d,
        b'K' => 0.054 - 0.12 * d,
        _ => 0.0,
    };
    raw.max(0.004)
}

/// Build analytical coding and GC-matched background codon probabilities for `(code, gc)`.
fn analytical_codon_probs(code: GeneticCode, gc: f64) -> ([f64; 64], [f64; 64]) {
    let g = gc.clamp(0.20, 0.80);
    let at = 1.0 - g;
    let table = code.aa_table();

    // Universal bacterial positional GC trends (Muto & Osawa): GC3 absorbs most genomic GC shift
    // while keeping the overall coding GC centered near the target genome GC `g`.
    let gc1 = (0.30 + 0.54 * g).clamp(0.25, 0.82);
    let gc3 = (-0.36 + 1.76 * g).clamp(0.06, 0.95);

    // Compute unnormalized amino acid totals and synonymous codon weights.
    let mut aa_group_sum = [0.0f64; 26];
    let mut syn_w = [0.0f64; 64];

    for c in 0..64 {
        let aa = table[c];
        if aa == b'*' {
            continue;
        }
        let b0 = ((c >> 4) & 3) as u8;
        let b2 = (c & 3) as u8;
        let w0 = if b0 == BASE_C || b0 == BASE_G { gc1 } else { 1.0 - gc1 };
        let w2 = if b2 == BASE_C || b2 == BASE_G { gc3 } else { 1.0 - gc3 };
        // Mild RNY preference: purines at pos 1, slight pyrimidine preference at pos 3.
        let rny0 = if b0 == BASE_G {
            1.15
        } else if b0 == BASE_A {
            1.05
        } else if b0 == BASE_T {
            0.85
        } else {
            0.95
        };
        let w = w0 * w2 * rny0;
        syn_w[c] = w;
        aa_group_sum[(aa - b'A') as usize] += w;
    }

    let mut p_cod = [0.0f64; 64];
    let mut cod_total = 0.0f64;
    for c in 0..64 {
        let aa = table[c];
        if aa == b'*' {
            continue;
        }
        let ai = (aa - b'A') as usize;
        if aa_group_sum[ai] > 0.0 {
            p_cod[c] = analytical_aa_freq(aa, g) * (syn_w[c] / aa_group_sum[ai]);
            cod_total += p_cod[c];
        }
    }
    if cod_total > 0.0 {
        for p in &mut p_cod {
            *p /= cod_total;
        }
    }

    let p_base = [at * 0.5, g * 0.5, g * 0.5, at * 0.5];
    let mut p_bg = [0.0f64; 64];
    for c in 0..64 {
        let b0 = (c >> 4) & 3;
        let b1 = (c >> 2) & 3;
        let b2 = c & 3;
        p_bg[c] = p_base[b0] * p_base[b1] * p_base[b2];
    }

    (p_cod, p_bg)
}

impl ScoringModel {
    /// Construct the analytical Pass-0 metagenomic model for `code` (no training data needed).
    pub fn analytical(code: GeneticCode) -> Self {
        let mut bins = Vec::with_capacity(NUM_GC_BINS);
        let n_sense = (0..64).filter(|&c| !code.is_stop_codon(c)).count() as f64;
        let flat_codon = 1.0 / n_sense;
        let flat_hex = flat_codon * flat_codon;

        for &gc in &GC_BIN_CENTERS {
            let (p_cod, p_bg) = analytical_codon_probs(code, gc);
            let mut codon_score = [0.0f32; 64];
            for c in 0..64 {
                if code.is_stop_codon(c) {
                    codon_score[c] = -5.0;
                } else {
                    let pc = 0.85 * p_cod[c] + 0.15 * flat_codon;
                    let lo = (pc / p_bg[c]).ln().clamp(-2.8, 2.4);
                    codon_score[c] = lo as f32;
                }
            }
            let mut dicodon_score = vec![0.0f32; 4096];
            for c1 in 0..64 {
                for c2 in 0..64 {
                    let h = (c1 << 6) | c2;
                    if code.is_stop_codon(c1) || code.is_stop_codon(c2) {
                        dicodon_score[h] = -5.0;
                    } else {
                        let pc = 0.85 * (p_cod[c1] * p_cod[c2]) + 0.15 * flat_hex;
                        let pb = p_bg[c1] * p_bg[c2];
                        let lo = 0.72 * (pc / pb).ln();
                        dicodon_score[h] = lo.clamp(-3.0, 2.6) as f32;
                    }
                }
            }
            bins.push(BinModel {
                gc,
                codon_score,
                dicodon_score,
                start_prior: default_start_priors(gc),
                rbs_weight: 1.0,
                uses_sd: true,
                train_dicodons: 0,
            });
        }
        Self { code, bins }
    }

    /// Refine the analytical model via a fast parallel unsupervised EM pass over long confident ORFs
    /// (`>= 450 bp`) across the input contigs, stratified into 10 GC bins.
    pub fn train_em(code: GeneticCode, contigs: &[Contig], threads: usize) -> Self {
        let base = Self::analytical(code);
        let total_bp: usize = contigs.iter().map(|c| c.len()).sum();
        if total_bp < 4000 {
            return base;
        }

        let n_threads = threads.max(1).min(contigs.len().max(1));
        let chunk_size = (contigs.len() + n_threads - 1) / n_threads;

        let partials: Vec<EmAccum> = std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(n_threads);
            for chunk in contigs.chunks(chunk_size) {
                let base_ref = &base;
                handles.push(scope.spawn(move || {
                    let mut acc = EmAccum::new();
                    for contig in chunk {
                        acc.accumulate_contig(contig, base_ref);
                    }
                    acc
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

        let mut merged = EmAccum::new();
        for p in partials {
            merged.merge(&p);
        }

        // Lightly smooth across adjacent GC bins so sparse bins borrow strength.
        let mut cod_smooth = vec![[0.0f64; 4096]; NUM_GC_BINS];
        let mut bg_smooth = vec![[0.0f64; 4096]; NUM_GC_BINS];
        let mut start_smooth = [[0.0f64; 3]; NUM_GC_BINS];
        let mut rbs_pos_smooth = [0.0f64; NUM_GC_BINS];
        let mut rbs_tot_smooth = [0.0f64; NUM_GC_BINS];

        for b in 0..NUM_GC_BINS {
            for h in 0..4096 {
                let mut c_sum = merged.cod_hex[b][h] as f64;
                let mut b_sum = merged.bg_hex[b][h] as f64;
                if b > 0 {
                    c_sum += 0.12 * merged.cod_hex[b - 1][h] as f64;
                    b_sum += 0.12 * merged.bg_hex[b - 1][h] as f64;
                }
                if b + 1 < NUM_GC_BINS {
                    c_sum += 0.12 * merged.cod_hex[b + 1][h] as f64;
                    b_sum += 0.12 * merged.bg_hex[b + 1][h] as f64;
                }
                cod_smooth[b][h] = c_sum;
                bg_smooth[b][h] = b_sum;
            }
            for s in 0..3 {
                let mut v = merged.start_counts[b][s] as f64;
                if b > 0 {
                    v += 0.15 * merged.start_counts[b - 1][s] as f64;
                }
                if b + 1 < NUM_GC_BINS {
                    v += 0.15 * merged.start_counts[b + 1][s] as f64;
                }
                start_smooth[b][s] = v;
            }
            let mut rp = merged.rbs_hits[b] as f64;
            let mut rt = merged.rbs_total[b] as f64;
            if b > 0 {
                rp += 0.15 * merged.rbs_hits[b - 1] as f64;
                rt += 0.15 * merged.rbs_total[b - 1] as f64;
            }
            if b + 1 < NUM_GC_BINS {
                rp += 0.15 * merged.rbs_hits[b + 1] as f64;
                rt += 0.15 * merged.rbs_total[b + 1] as f64;
            }
            rbs_pos_smooth[b] = rp;
            rbs_tot_smooth[b] = rt;
        }

        let n_sense = (0..64).filter(|&c| !code.is_stop_codon(c)).count() as f64;
        let flat_hex = 1.0 / (n_sense * n_sense);

        let mut bins = base.bins;
        for b in 0..NUM_GC_BINS {
            let n_cod: f64 = cod_smooth[b].iter().sum();
            let n_bg: f64 = bg_smooth[b].iter().sum();
            bins[b].train_dicodons = merged.cod_hex[b].iter().sum();
            if n_cod < 300.0 || n_bg < 1000.0 {
                continue;
            }

            let (p_cod_prior, p_bg_prior) = analytical_codon_probs(code, bins[b].gc);
            // Empirical Bayes pseudocount strength: smooth fallback when data is small.
            let prior_cod = 4096.0;
            let prior_bg = 4096.0;

            for c1 in 0..64 {
                for c2 in 0..64 {
                    let h = (c1 << 6) | c2;
                    if code.is_stop_codon(c1) || code.is_stop_codon(c2) {
                        bins[b].dicodon_score[h] = -5.0;
                        continue;
                    }
                    let pc_prior = p_cod_prior[c1] * p_cod_prior[c2];
                    let pb_prior = p_bg_prior[c1] * p_bg_prior[c2];

                    let p_em = (cod_smooth[b][h] + prior_cod * pc_prior) / (n_cod + prior_cod);
                    // Bayesian metagenomic mixture protects divergent clades & phages from single-MAG overfitting.
                    let p_cod = 0.65 * p_em + 0.23 * pc_prior + 0.12 * flat_hex;

                    let p_all6 = (bg_smooth[b][h] + prior_bg * pb_prior) / (n_bg + prior_bg);
                    let p_bg_mix = 0.65 * p_all6 + 0.35 * pb_prior;

                    let lo = 0.72 * (p_cod / p_bg_mix.max(1e-12)).ln();
                    bins[b].dicodon_score[h] = lo.clamp(-3.0, 2.6) as f32;
                }
            }

            // Update start-codon priors mildly with empirical frequencies if well-supported.
            let st_tot: f64 = start_smooth[b].iter().sum();
            if st_tot >= 40.0 {
                let def = default_start_priors(bins[b].gc);
                let p_atg = (start_smooth[b][0] + 16.0) / (st_tot + 20.0);
                let p_gtg = (start_smooth[b][1] + 2.6) / (st_tot + 20.0);
                let p_ttg = (start_smooth[b][2] + 1.4) / (st_tot + 20.0);
                // Convert empirical start probabilities to log-odds scaled to start-score range.
                let emp = [
                    (2.2 * (p_atg * 3.0).ln()).clamp(-1.0, 3.6),
                    (2.2 * (p_gtg * 3.0).ln()).clamp(-2.0, 1.8),
                    (2.2 * (p_ttg * 3.0).ln()).clamp(-3.0, 1.0),
                ];
                for s in 0..3 {
                    bins[b].start_prior[s] = 0.65 * def[s] + 0.35 * emp[s];
                }
            }

            // Detect SD-poor bins (e.g. Bacteroidetes) when enough starts are observed.
            if rbs_tot_smooth[b] >= 50.0 {
                let rbs_frac = rbs_pos_smooth[b] / rbs_tot_smooth[b];
                if rbs_frac < 0.22 {
                    bins[b].uses_sd = false;
                    bins[b].rbs_weight = 0.50;
                } else {
                    bins[b].uses_sd = true;
                    bins[b].rbs_weight = 1.15;
                }
            }
        }

        Self { code, bins }
    }

    #[inline(always)]
    pub fn bin_for_gc(&self, gc: f64) -> &BinModel {
        &self.bins[gc_to_bin(gc)]
    }
}

/// Default GC-aware start-codon priors `[ATG, GTG, TTG]`.
/// High-GC bacteria use GTG starts more frequently than low-GC bacteria.
fn default_start_priors(gc: f64) -> [f64; 3] {
    let g = gc.clamp(0.25, 0.75);
    let d = g - 0.50;
    [3.10, 0.20 + 2.2 * d, -1.30 - 1.2 * d]
}

/// Thread-local accumulator for the unsupervised Pass-1 EM trainer.
struct EmAccum {
    cod_hex: Vec<[u64; 4096]>,
    bg_hex: Vec<[u64; 4096]>,
    start_counts: [[u64; 3]; NUM_GC_BINS],
    rbs_hits: [u64; NUM_GC_BINS],
    rbs_total: [u64; NUM_GC_BINS],
}

impl EmAccum {
    fn new() -> Self {
        Self {
            cod_hex: vec![[0u64; 4096]; NUM_GC_BINS],
            bg_hex: vec![[0u64; 4096]; NUM_GC_BINS],
            start_counts: [[0u64; 3]; NUM_GC_BINS],
            rbs_hits: [0u64; NUM_GC_BINS],
            rbs_total: [0u64; NUM_GC_BINS],
        }
    }

    fn merge(&mut self, other: &Self) {
        for b in 0..NUM_GC_BINS {
            for h in 0..4096 {
                self.cod_hex[b][h] += other.cod_hex[b][h];
                self.bg_hex[b][h] += other.bg_hex[b][h];
            }
            for s in 0..3 {
                self.start_counts[b][s] += other.start_counts[b][s];
            }
            self.rbs_hits[b] += other.rbs_hits[b];
            self.rbs_total[b] += other.rbs_total[b];
        }
    }

    fn accumulate_contig(&mut self, contig: &Contig, base: &ScoringModel) {
        let len = contig.len();
        if len < 300 {
            return;
        }
        let b = gc_to_bin(contig.gc_fraction());
        let bin = &base.bins[b];

        // 1. Single rolling-bit pass for all-6-frame hexamer background.
        let mut hex = 0usize;
        let mut valid_run = 0usize;
        for &base_code in &contig.seq {
            if base_code < 4 {
                hex = ((hex << 2) | (base_code as usize)) & 0xFFF;
                valid_run += 1;
                if valid_run >= 6 {
                    self.bg_hex[b][hex] += 1;
                    self.bg_hex[b][revcomp_hex(hex)] += 1;
                }
            } else {
                hex = 0;
                valid_run = 0;
            }
        }

        // 2. Collect high-confidence long ORFs (>= 450 bp) across all 6 frames.
        // We select greedy non-overlapping top-scoring ORFs to exclude shadow frames.
        let rc = contig.revcomp();
        let mut cands: Vec<TrainOrf> = Vec::new();
        collect_train_orfs(&contig.seq, false, len, base.code, bin, &mut cands);
        collect_train_orfs(&rc, true, len, base.code, bin, &mut cands);

        if cands.is_empty() {
            return;
        }
        cands.sort_unstable_by(|a, b_orf| {
            b_orf
                .total_score
                .partial_cmp(&a.total_score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let mut accepted: Vec<(usize, usize)> = Vec::new();
        for orf in cands {
            let conflicts = accepted
                .iter()
                .any(|&(s, e)| orf.genomic_start < e && s < orf.genomic_end && (orf.genomic_end.min(e) - orf.genomic_start.max(s)) > 60);
            if conflicts {
                continue;
            }
            accepted.push((orf.genomic_start, orf.genomic_end));

            let strand_seq = if orf.is_rev { &rc } else { &contig.seq };
            // Record in-frame dicodons inside the confident coding span.
            let mut pos = orf.strand_start;
            while pos + 6 <= orf.strand_stop {
                if let (Some(c1), Some(c2)) = (
                    codon_index(strand_seq[pos], strand_seq[pos + 1], strand_seq[pos + 2]),
                    codon_index(strand_seq[pos + 3], strand_seq[pos + 4], strand_seq[pos + 5]),
                ) {
                    if !base.code.is_stop_codon(c1) && !base.code.is_stop_codon(c2) {
                        self.cod_hex[b][(c1 << 6) | c2] += 1;
                    }
                }
                pos += 3;
            }

            // Record start-codon and RBS observations for non-edge confident starts.
            if let Some(st) = orf.start_type {
                match st {
                    StartType::Atg => self.start_counts[b][0] += 1,
                    StartType::Gtg => self.start_counts[b][1] += 1,
                    StartType::Ttg => self.start_counts[b][2] += 1,
                    StartType::Edge => {}
                }
                self.rbs_total[b] += 1;
                if score_rbs(strand_seq, orf.strand_start).score > 0.5 {
                    self.rbs_hits[b] += 1;
                }
            }
        }
    }
}

struct TrainOrf {
    genomic_start: usize,
    genomic_end: usize,
    strand_start: usize,
    strand_stop: usize,
    is_rev: bool,
    total_score: f64,
    start_type: Option<StartType>,
}

fn collect_train_orfs(
    seq: &[u8],
    is_rev: bool,
    contig_len: usize,
    code: GeneticCode,
    bin: &BinModel,
    out: &mut Vec<TrainOrf>,
) {
    let n = seq.len();
    for frame in 0..3 {
        let mut pos = frame;
        let mut seg_start = frame;
        while pos + 3 <= n {
            let stop_here = code.is_stop(seq, pos);
            let at_end = pos + 6 > n;
            if stop_here || at_end {
                let stop_end = if stop_here { pos } else { pos + 3 };
                if stop_end >= seg_start + 450 {
                    // Find best internal start codon using Pass-0 analytical score + RBS.
                    let mut best_start = seg_start;
                    let mut best_st: Option<StartType> = None;
                    let mut best_score = f64::NEG_INFINITY;

                    // Precompute suffix coding scores from each codon to `stop_end`.
                    let n_cod = (stop_end - seg_start) / 3;
                    let mut suffix = vec![0.0f64; n_cod + 1];
                    for k in (0..n_cod).rev() {
                        let p = seg_start + k * 3;
                        let cs = codon_index(seq[p], seq[p + 1], seq[p + 2])
                            .map(|ci| bin.codon_score[ci] as f64)
                            .unwrap_or(0.0);
                        suffix[k] = suffix[k + 1] + cs;
                    }

                    // Scan candidate starts in the 5' half (keeping at least 420 bp coding).
                    let max_k = n_cod.saturating_sub(140);
                    for k in 0..=max_k {
                        let p = seg_start + k * 3;
                        if let Some(st) = code.start_type(seq, p) {
                            let st_bonus = match st {
                                StartType::Atg => bin.start_prior[0],
                                StartType::Gtg => bin.start_prior[1],
                                StartType::Ttg => bin.start_prior[2],
                                StartType::Edge => 0.0,
                            };
                            let rbs = score_rbs(seq, p).score;
                            let sc = suffix[k] + st_bonus + rbs;
                            if sc > best_score {
                                best_score = sc;
                                best_start = p;
                                best_st = Some(st);
                            }
                        }
                    }

                    // If no start codon found (e.g., partial edge ORF), skip the first 15 codons
                    // when an upstream stop existed so we train only on pure interior coding DNA.
                    if best_st.is_none() && seg_start == frame {
                        let c_score = suffix[0];
                        if c_score > 0.0 {
                            best_score = c_score;
                            best_start = seg_start;
                        }
                    }

                    let coding_len = stop_end.saturating_sub(best_start);
                    if coding_len >= 420 && best_score > 0.0 {
                        let cod_only = suffix[(best_start - seg_start) / 3];
                        let avg_per_codon = cod_only / (coding_len as f64 / 3.0);
                        if avg_per_codon > 0.10 {
                            let stop_coord_end = if stop_here { stop_end + 3 } else { stop_end };
                            let (gs, ge) = if is_rev {
                                (contig_len - stop_coord_end, contig_len - best_start)
                            } else {
                                (best_start, stop_coord_end)
                            };
                            out.push(TrainOrf {
                                genomic_start: gs,
                                genomic_end: ge,
                                strand_start: best_start,
                                strand_stop: stop_end,
                                is_rev,
                                total_score: cod_only,
                                start_type: best_st,
                            });
                        }
                    }
                }
                seg_start = pos + 3;
            }
            pos += 3;
        }
    }
}

/// Score Shine-Dalgarno RBS motifs in the upstream window `[-20 .. -3]` relative to `start_pos`.
/// Spacer is defined as the number of nucleotides between the end of the motif and `start_pos`.
#[inline]
pub fn score_rbs(seq: &[u8], start_pos: usize) -> RbsHit {
    if start_pos < 6 {
        return RbsHit::NONE;
    }
    let mut best = RbsHit::NONE;

    // Examine all motif end positions `end` such that spacer = `start_pos - end` is in `3..=15`.
    let min_end = start_pos.saturating_sub(15);
    let max_end = start_pos.saturating_sub(3);

    for end in min_end..=max_end {
        let spacer = start_pos - end;
        let (sp_mult, sp_str) = match spacer {
            5..=10 => (1.00, "5-10bp"),
            3..=4 => (0.62, "3-4bp"),
            11..=12 => (0.60, "11-12bp"),
            13..=15 => (0.35, "13-15bp"),
            _ => continue,
        };

        // Check 6-mer: AGGAGG
        if end >= 6 {
            let s = &seq[end - 6..end];
            if s == [BASE_A, BASE_G, BASE_G, BASE_A, BASE_G, BASE_G] {
                let sc = 3.60 * sp_mult;
                if sc > best.score {
                    best = RbsHit {
                        motif: "AGGAGG",
                        spacer: sp_str,
                        score: sc,
                    };
                }
            }
        }

        // Check 5-mers: GGAGG, AGGAG, AAGGA, GGxGG
        if end >= 5 {
            let s = &seq[end - 5..end];
            if s == [BASE_G, BASE_G, BASE_A, BASE_G, BASE_G] {
                let sc = 3.25 * sp_mult;
                if sc > best.score {
                    best = RbsHit {
                        motif: "GGAGG",
                        spacer: sp_str,
                        score: sc,
                    };
                }
            } else if s == [BASE_A, BASE_G, BASE_G, BASE_A, BASE_G] {
                let sc = 3.15 * sp_mult;
                if sc > best.score {
                    best = RbsHit {
                        motif: "AGGAG",
                        spacer: sp_str,
                        score: sc,
                    };
                }
            } else if s == [BASE_A, BASE_A, BASE_G, BASE_G, BASE_A] {
                let sc = 2.45 * sp_mult;
                if sc > best.score {
                    best = RbsHit {
                        motif: "AAGGA",
                        spacer: sp_str,
                        score: sc,
                    };
                }
            } else if s[0] == BASE_G && s[1] == BASE_G && s[3] == BASE_G && s[4] == BASE_G {
                let sc = 1.75 * sp_mult;
                if sc > best.score {
                    best = RbsHit {
                        motif: "GGxGG",
                        spacer: sp_str,
                        score: sc,
                    };
                }
            }
        }

        // Check 4-mers: GGAG, GAGG, AGGA, AAGG, GGTG
        if end >= 4 {
            let s = &seq[end - 4..end];
            let hit = if s == [BASE_G, BASE_G, BASE_A, BASE_G]
                || s == [BASE_G, BASE_A, BASE_G, BASE_G]
            {
                Some(("GGAG/GAGG", 2.65 * sp_mult))
            } else if s == [BASE_A, BASE_G, BASE_G, BASE_A] {
                Some(("AGGA", 2.00 * sp_mult))
            } else if s == [BASE_A, BASE_A, BASE_G, BASE_G] {
                Some(("AAGG", 1.75 * sp_mult))
            } else if s == [BASE_G, BASE_G, BASE_T, BASE_G] {
                Some(("GGTG", 1.55 * sp_mult))
            } else {
                None
            };
            if let Some((motif, sc)) = hit {
                if sc > best.score {
                    best = RbsHit {
                        motif,
                        spacer: sp_str,
                        score: sc,
                    };
                }
            }
        }

        // Check 3-mers: AGG, GAG, GGA
        if end >= 3 {
            let s = &seq[end - 3..end];
            if s == [BASE_A, BASE_G, BASE_G]
                || s == [BASE_G, BASE_A, BASE_G]
                || s == [BASE_G, BASE_G, BASE_A]
            {
                let sc = 0.95 * sp_mult;
                if sc > best.score {
                    best = RbsHit {
                        motif: "AGG/GAG/GGA",
                        spacer: sp_str,
                        score: sc,
                    };
                }
            }
        }
    }

    best
}

/// Small upstream/downstream translation initiation region (TIR) signal around bacterial starts.
#[inline]
pub fn score_tir(seq: &[u8], start_pos: usize) -> f64 {
    let mut s = 0.0;
    // Position -3 is strongly purine-enriched (especially A) in prokaryotes.
    if start_pos >= 3 {
        match seq[start_pos - 3] {
            BASE_A => s += 0.35,
            BASE_G => s += 0.10,
            BASE_C => s -= 0.15,
            _ => {}
        }
    }
    // Positions -2 and -1 favor A/T over G.
    if start_pos >= 2 {
        if seq[start_pos - 2] == BASE_A || seq[start_pos - 2] == BASE_T {
            s += 0.15;
        } else if seq[start_pos - 2] == BASE_G {
            s -= 0.15;
        }
    }
    if start_pos >= 1 {
        if seq[start_pos - 1] == BASE_A || seq[start_pos - 1] == BASE_T {
            s += 0.15;
        } else if seq[start_pos - 1] == BASE_G {
            s -= 0.20;
        }
    }
    // Position +3 (first base of 2nd codon) favors A/G in bacterial genes.
    if start_pos + 3 < seq.len() {
        if seq[start_pos + 3] == BASE_A || seq[start_pos + 3] == BASE_G {
            s += 0.20;
        }
    }
    s
}
