//! Zero-dependency pure-Rust progressive and iterative multiple sequence aligner.

pub mod concat;
pub mod dp;
pub mod io;
pub mod kmer;
pub mod profile;
pub mod progressive;
pub mod refine;
pub mod scoring;
pub mod tree;

#[cfg(test)]
mod tests;

use std::time::Instant;

use crate::dp::BandConfig;
use crate::io::{detect_alphabet, FastaRecord};
use crate::kmer::build_sketches;
use crate::profile::{materialize_ascii_alignment, trim_gap_columns_ascii};
use crate::progressive::progressive_align;
use crate::refine::{refine_alignment_parallel, RefineStats};
use crate::scoring::{compute_alignment_metrics, Alphabet, AlignmentMetrics, ScoringParams};
use crate::tree::{GuideTree, GuideTreeMethod};

/// Alignment execution mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignMode {
    /// Progressive alignment only (no iterative refinement).
    Progressive,
    /// Progressive alignment followed by tree-dependent iterative refinement.
    Iterative,
    /// Marker concatenation / profile-trimmed supermatrix workflow.
    HmmConcat,
}

impl AlignMode {
    pub fn as_str(self) -> &'static str {
        match self {
            AlignMode::Progressive => "progressive",
            AlignMode::Iterative => "iterative",
            AlignMode::HmmConcat => "hmm-concat",
        }
    }
}

/// Configuration for running multiple sequence alignment.
#[derive(Clone, Debug)]
pub struct AlignConfig {
    pub alphabet: Option<Alphabet>,
    pub mode: AlignMode,
    pub refine_iters: usize,
    pub trim_gap: Option<f64>,
    pub threads: usize,
    pub band_cfg: BandConfig,
    pub gap_open: Option<f32>,
    pub gap_extend: Option<f32>,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            alphabet: None,
            mode: AlignMode::Iterative,
            refine_iters: 2,
            trim_gap: None,
            threads: 2,
            band_cfg: BandConfig::Auto,
            gap_open: None,
            gap_extend: None,
        }
    }
}

/// Output and telemetry from a single MSA run.
#[derive(Clone, Debug)]
pub struct AlignOutput {
    pub alphabet: Alphabet,
    pub mode: AlignMode,
    pub guide_tree_method: GuideTreeMethod,
    pub headers: Vec<String>,
    pub aligned_ascii: Vec<Vec<u8>>,
    pub pre_trim_len: usize,
    pub post_trim_len: usize,
    pub refine_stats: RefineStats,
    pub metrics: AlignmentMetrics,
    pub tree_secs: f64,
    pub progressive_secs: f64,
    pub refine_secs: f64,
    pub total_secs: f64,
}

/// Aligns a set of FASTA records using k-mer UPGMA/PartTree, parallel affine-gap profile DP,
/// optional tree-dependent iterative refinement, and optional gap-column trimming.
pub fn align_records(records: &[FastaRecord], cfg: &AlignConfig) -> AlignOutput {
    let t_total = Instant::now();
    let alphabet = cfg.alphabet.unwrap_or_else(|| detect_alphabet(records));
    let mut scoring = ScoringParams::default_for(alphabet);
    if let Some(go) = cfg.gap_open {
        scoring.gap_open = if go > 0.0 { -go } else { go };
    }
    if let Some(ge) = cfg.gap_extend {
        scoring.gap_extend = if ge > 0.0 { -ge } else { ge };
    }

    let headers: Vec<String> = records.iter().map(|r| r.header.clone()).collect();
    let orig_seqs: Vec<Vec<u8>> = records.iter().map(|r| r.seq.clone()).collect();
    let encoded_seqs: Vec<Vec<u8>> = records
        .iter()
        .map(|r| r.seq.iter().map(|&b| alphabet.encode(b)).collect())
        .collect();

    let t_tree = Instant::now();
    let sketches = build_sketches(&encoded_seqs, alphabet, cfg.threads);
    let tree = GuideTree::build(&sketches, cfg.threads);
    let tree_secs = t_tree.elapsed().as_secs_f64();

    let t_prog = Instant::now();
    let mut aligned_codes =
        progressive_align(&encoded_seqs, &tree, &scoring, cfg.threads, cfg.band_cfg);
    let progressive_secs = t_prog.elapsed().as_secs_f64();

    let effective_iters = match cfg.mode {
        AlignMode::Progressive => 0,
        AlignMode::Iterative | AlignMode::HmmConcat => cfg.refine_iters,
    };

    let t_ref = Instant::now();
    let refine_stats = refine_alignment_parallel(
        &mut aligned_codes,
        &tree,
        &scoring,
        effective_iters,
        cfg.band_cfg,
        cfg.threads,
    );
    let refine_secs = t_ref.elapsed().as_secs_f64();

    let pre_trim_len = aligned_codes.first().map(|s| s.len()).unwrap_or(0);
    let mut aligned_ascii = materialize_ascii_alignment(&aligned_codes, &orig_seqs);

    let (post_trim_len, metrics) = if let Some(max_gap) = cfg.trim_gap {
        let (trimmed_ascii, kept) = trim_gap_columns_ascii(&aligned_ascii, max_gap);
        aligned_ascii = trimmed_ascii;
        // Re-encode trimmed alignment to compute post-trim metrics.
        let trimmed_codes: Vec<Vec<u8>> = aligned_ascii
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&b| {
                        if b == b'-' {
                            crate::scoring::GAP_CODE
                        } else {
                            alphabet.encode(b)
                        }
                    })
                    .collect()
            })
            .collect();
        (kept, compute_alignment_metrics(&trimmed_codes, &scoring))
    } else {
        (pre_trim_len, compute_alignment_metrics(&aligned_codes, &scoring))
    };

    let total_secs = t_total.elapsed().as_secs_f64();

    AlignOutput {
        alphabet,
        mode: cfg.mode,
        guide_tree_method: tree.method,
        headers,
        aligned_ascii,
        pre_trim_len,
        post_trim_len,
        refine_stats,
        metrics,
        tree_secs,
        progressive_secs,
        refine_secs,
        total_secs,
    }
}
