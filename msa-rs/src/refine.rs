//! Tree-dependent iterative refinement (MUSCLE / MAFFT FFT-NS-i style) maximizing exact Sum-of-Pairs score.

use crate::dp::{align_subalignments, BandConfig};
use crate::profile::strip_all_gap_columns;
use crate::scoring::{compute_sp_score, ScoringParams};
use crate::tree::GuideTree;

/// Maximum number of branch splits tested per refinement iteration on large alignments.
const MAX_SPLITS_PER_ITER: usize = 120;

/// Statistics collected during iterative refinement.
#[derive(Clone, Debug)]
pub struct RefineStats {
    pub initial_sp: f64,
    pub final_sp: f64,
    pub iterations_run: usize,
    pub splits_evaluated: usize,
    pub splits_accepted: usize,
}

/// Refines an existing alignment by splitting along guide-tree branches, stripping all-gap columns
/// from each sub-profile, re-aligning with affine-gap profile-profile DP, and accepting moves
/// that strictly increase the exact Sum-of-Pairs (SP) score.
pub fn refine_alignment(
    aligned_codes: &mut Vec<Vec<u8>>,
    tree: &GuideTree,
    scoring: &ScoringParams,
    refine_iters: usize,
    band_cfg: BandConfig,
) -> RefineStats {
    let n = aligned_codes.len();
    let initial_sp = compute_sp_score(aligned_codes, scoring);
    if n < 3 || refine_iters == 0 {
        return RefineStats {
            initial_sp,
            final_sp: initial_sp,
            iterations_run: 0,
            splits_evaluated: 0,
            splits_accepted: 0,
        };
    }

    let mut splits = tree.extract_refinement_splits();
    if splits.len() > MAX_SPLITS_PER_ITER {
        splits.truncate(MAX_SPLITS_PER_ITER);
    }

    let mut best_sp = initial_sp;
    let mut iterations_run = 0usize;
    let mut splits_evaluated = 0usize;
    let mut splits_accepted = 0usize;

    for _iter in 0..refine_iters {
        iterations_run += 1;
        let mut iter_accepted = 0usize;

        for (group_a, group_b) in &splits {
            splits_evaluated += 1;

            let raw_a: Vec<Vec<u8>> = group_a.iter().map(|&i| aligned_codes[i].clone()).collect();
            let raw_b: Vec<Vec<u8>> = group_b.iter().map(|&i| aligned_codes[i].clone()).collect();

            let sub_a = strip_all_gap_columns(&raw_a);
            let sub_b = strip_all_gap_columns(&raw_b);

            // Sub-profiles are already aligned in the current MSA, so banded DP around the diagonal
            // (with automatic widening and full-DP fallback on boundary contact) is accurate and fast.
            let max_sub_len = sub_a
                .first()
                .map(|s| s.len())
                .unwrap_or(0)
                .max(sub_b.first().map(|s| s.len()).unwrap_or(0));
            let split_band = match band_cfg {
                BandConfig::Auto if max_sub_len > 512 => BandConfig::Fixed(160),
                other => other,
            };

            let merged = align_subalignments(&sub_a, &sub_b, scoring, 0.25, split_band);

            // Reassemble candidate alignment in original sequence order `0..n`.
            let mut candidate = vec![Vec::new(); n];
            for (pos, &seq_idx) in group_a.iter().enumerate() {
                candidate[seq_idx] = merged[pos].clone();
            }
            let offset_b = group_a.len();
            for (pos, &seq_idx) in group_b.iter().enumerate() {
                candidate[seq_idx] = merged[offset_b + pos].clone();
            }

            let cand_sp = compute_sp_score(&candidate, scoring);
            if cand_sp > best_sp + 1e-4 {
                *aligned_codes = candidate;
                best_sp = cand_sp;
                splits_accepted += 1;
                iter_accepted += 1;
            }
        }

        if iter_accepted == 0 {
            break;
        }
    }

    RefineStats {
        initial_sp,
        final_sp: best_sp,
        iterations_run,
        splits_evaluated,
        splits_accepted,
    }
}
