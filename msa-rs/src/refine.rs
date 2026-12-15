//! Tree-dependent iterative refinement (MUSCLE / MAFFT FFT-NS-i style) maximizing exact Sum-of-Pairs score.

use std::sync::{Arc, Condvar, Mutex};

use crate::dp::{align_profiles_with_ws, AlignOp, BandConfig, DpWorkspace};
use crate::profile::Profile;
use crate::scoring::{compute_sp_score, ScoringParams, GAP_CODE};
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

#[derive(Default)]
struct RefineWorkspace {
    dp: DpWorkspace,
    counts_a: Vec<u32>,
    counts_b: Vec<u32>,
    cols_a: Vec<usize>,
    cols_b: Vec<usize>,
    current_ops: Vec<AlignOp>,
}

/// Evaluates a single bipartition split `(group_a, group_b)` against `aligned_codes`.
/// Returns `Some((cand_sp, candidate))` iff the re-aligned candidate strictly improves SP above `best_sp`.
fn evaluate_split(
    aligned_codes: &[Vec<u8>],
    group_a: &[usize],
    group_b: &[usize],
    scoring: &ScoringParams,
    band_cfg: BandConfig,
    best_sp: f64,
    ws: &mut RefineWorkspace,
) -> Option<(f64, Vec<Vec<u8>>)> {
    let n_seqs = aligned_codes.len();
    let full_len = aligned_codes.first().map(|s| s.len()).unwrap_or(0);
    let k = scoring.alphabet.size();

    ws.counts_a.clear();
    ws.counts_a.resize(full_len * k, 0);
    ws.counts_b.clear();
    ws.counts_b.resize(full_len * k, 0);

    for &seq_idx in group_a {
        let seq = &aligned_codes[seq_idx];
        for (c, &code) in seq.iter().enumerate() {
            if code != GAP_CODE {
                ws.counts_a[c * k + code as usize] += 1;
            }
        }
    }
    for &seq_idx in group_b {
        let seq = &aligned_codes[seq_idx];
        for (c, &code) in seq.iter().enumerate() {
            if code != GAP_CODE {
                ws.counts_b[c * k + code as usize] += 1;
            }
        }
    }

    ws.cols_a.clear();
    ws.cols_b.clear();
    ws.current_ops.clear();
    for c in 0..full_len {
        let has_a = ws.counts_a[c * k..(c + 1) * k].iter().any(|&v| v > 0);
        let has_b = ws.counts_b[c * k..(c + 1) * k].iter().any(|&v| v > 0);
        if has_a {
            ws.cols_a.push(c);
        }
        if has_b {
            ws.cols_b.push(c);
        }
        match (has_a, has_b) {
            (true, true) => ws.current_ops.push(AlignOp::Match),
            (true, false) => ws.current_ops.push(AlignOp::GapInB),
            (false, true) => ws.current_ops.push(AlignOp::GapInA),
            (false, false) => {}
        }
    }

    let prof_a = Profile::from_subset(
        aligned_codes,
        group_a,
        &ws.cols_a,
        &ws.counts_a,
        scoring,
        true,
    );
    let prof_b = Profile::from_subset(
        aligned_codes,
        group_b,
        &ws.cols_b,
        &ws.counts_b,
        scoring,
        false,
    );

    let m = prof_a.len;
    let n = prof_b.len;
    let split_band = match band_cfg {
        BandConfig::Auto if m.max(n) > 192 => {
            // Compute maximum deviation of the current alignment path from the proportional diagonal
            // so the band strictly encloses the existing alignment with generous slack on both sides.
            let mut max_dev = 0usize;
            if m > 0 && n > 0 {
                let mut i = 0usize;
                let mut j = 0usize;
                for &op in &ws.current_ops {
                    match op {
                        AlignOp::Match => {
                            i += 1;
                            j += 1;
                        }
                        AlignOp::GapInB => {
                            i += 1;
                        }
                        AlignOp::GapInA => {
                            j += 1;
                        }
                    }
                    let center = ((i as u64 * n as u64) / m as u64) as usize;
                    max_dev = max_dev.max(j.abs_diff(center));
                }
            }
            let w = (max_dev + 48).max(64);
            if w * 2 >= n {
                BandConfig::Full
            } else {
                BandConfig::Fixed(w)
            }
        }
        other => other,
    };

    let ops = align_profiles_with_ws(&prof_a, &prof_b, scoring, 0.25, split_band, &mut ws.dp);

    // Identical edit script reproduces the current MSA verbatim; skip materialization and SP scoring.
    if ops == ws.current_ops {
        return None;
    }

    let out_len = ops.len();
    let mut candidate = vec![Vec::new(); n_seqs];
    for &seq_idx in group_a {
        let src = &aligned_codes[seq_idx];
        let mut row = Vec::with_capacity(out_len);
        let mut ia = 0usize;
        for &op in &ops {
            match op {
                AlignOp::Match | AlignOp::GapInB => {
                    row.push(src[ws.cols_a[ia]]);
                    ia += 1;
                }
                AlignOp::GapInA => {
                    row.push(GAP_CODE);
                }
            }
        }
        debug_assert_eq!(ia, ws.cols_a.len());
        candidate[seq_idx] = row;
    }
    for &seq_idx in group_b {
        let src = &aligned_codes[seq_idx];
        let mut row = Vec::with_capacity(out_len);
        let mut ib = 0usize;
        for &op in &ops {
            match op {
                AlignOp::Match | AlignOp::GapInA => {
                    row.push(src[ws.cols_b[ib]]);
                    ib += 1;
                }
                AlignOp::GapInB => {
                    row.push(GAP_CODE);
                }
            }
        }
        debug_assert_eq!(ib, ws.cols_b.len());
        candidate[seq_idx] = row;
    }

    let cand_sp = compute_sp_score(&candidate, scoring);
    if cand_sp > best_sp + 1e-4 {
        Some((cand_sp, candidate))
    } else {
        None
    }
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
    refine_alignment_parallel(aligned_codes, tree, scoring, refine_iters, band_cfg, 1)
}

struct WaveState {
    wave_id: u64,
    msa: Arc<Vec<Vec<u8>>>,
    best_sp: f64,
    batch_start: usize,
    batch_len: usize,
    pending_workers: usize,
    results: Vec<Option<(f64, Vec<Vec<u8>>)>>,
    shutdown: bool,
}

/// Tree-dependent iterative refinement with deterministic speculative parallel split evaluation.
/// Produces bit-identical results across any thread count by accepting the earliest improving split
/// in each wave in canonical split order.
pub fn refine_alignment_parallel(
    aligned_codes: &mut Vec<Vec<u8>>,
    tree: &GuideTree,
    scoring: &ScoringParams,
    refine_iters: usize,
    band_cfg: BandConfig,
    threads: usize,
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

    let num_workers = threads.max(1).min(splits.len());
    if num_workers <= 1 || splits.len() < 4 {
        let mut best_sp = initial_sp;
        let mut iterations_run = 0usize;
        let mut splits_evaluated = 0usize;
        let mut splits_accepted = 0usize;
        let mut ws = RefineWorkspace::default();

        for _iter in 0..refine_iters {
            iterations_run += 1;
            let mut iter_accepted = 0usize;
            for (group_a, group_b) in &splits {
                splits_evaluated += 1;
                if let Some((cand_sp, candidate)) = evaluate_split(
                    aligned_codes,
                    group_a,
                    group_b,
                    scoring,
                    band_cfg,
                    best_sp,
                    &mut ws,
                ) {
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

        return RefineStats {
            initial_sp,
            final_sp: best_sp,
            iterations_run,
            splits_evaluated,
            splits_accepted,
        };
    }

    let mut current_msa = Arc::new(std::mem::take(aligned_codes));
    let mut best_sp = initial_sp;
    let mut iterations_run = 0usize;
    let mut splits_evaluated = 0usize;
    let mut splits_accepted = 0usize;

    let shared = (
        Mutex::new(WaveState {
            wave_id: 0,
            msa: Arc::clone(&current_msa),
            best_sp,
            batch_start: 0,
            batch_len: 0,
            pending_workers: 0,
            results: (0..num_workers).map(|_| None).collect(),
            shutdown: false,
        }),
        Condvar::new(),
        Condvar::new(),
    );

    let splits_ref = &splits;
    std::thread::scope(|s| {
        // Spawn `num_workers - 1` persistent background workers; caller thread handles slot 0.
        let mut handles = Vec::with_capacity(num_workers - 1);
        for tid in 1..num_workers {
            let shared_ref = &shared;
            handles.push(s.spawn(move || {
                let (lock, work_cv, done_cv) = shared_ref;
                let mut ws = RefineWorkspace::default();
                let mut last_wave = 0u64;
                loop {
                    let job = {
                        let mut st = lock.lock().expect("refine wave mutex poisoned");
                        while st.wave_id == last_wave && !st.shutdown {
                            st = work_cv.wait(st).expect("refine work condvar failed");
                        }
                        if st.shutdown {
                            break;
                        }
                        last_wave = st.wave_id;
                        if tid < st.batch_len {
                            Some((Arc::clone(&st.msa), st.best_sp, st.batch_start + tid))
                        } else {
                            None
                        }
                    };

                    if let Some((msa, cur_best_sp, split_idx)) = job {
                        let (group_a, group_b) = &splits_ref[split_idx];
                        let res = evaluate_split(
                            &msa,
                            group_a,
                            group_b,
                            scoring,
                            band_cfg,
                            cur_best_sp,
                            &mut ws,
                        );
                        let mut st = lock.lock().expect("refine wave mutex poisoned");
                        st.results[tid] = res;
                        st.pending_workers -= 1;
                        if st.pending_workers == 0 {
                            done_cv.notify_one();
                        }
                    }
                }
            }));
        }

        let (lock, work_cv, done_cv) = &shared;
        let mut main_ws = RefineWorkspace::default();

        for _iter in 0..refine_iters {
            iterations_run += 1;
            let mut iter_accepted = 0usize;
            let mut cursor = 0usize;

            while cursor < splits_ref.len() {
                let batch_len = (splits_ref.len() - cursor).min(num_workers);
                if batch_len == 1 {
                    splits_evaluated += 1;
                    let (group_a, group_b) = &splits_ref[cursor];
                    if let Some((cand_sp, candidate)) = evaluate_split(
                        &current_msa,
                        group_a,
                        group_b,
                        scoring,
                        band_cfg,
                        best_sp,
                        &mut main_ws,
                    ) {
                        current_msa = Arc::new(candidate);
                        best_sp = cand_sp;
                        splits_accepted += 1;
                        iter_accepted += 1;
                    }
                    cursor += 1;
                    continue;
                }

                {
                    let mut st = lock.lock().expect("refine wave mutex poisoned");
                    st.msa = Arc::clone(&current_msa);
                    st.best_sp = best_sp;
                    st.batch_start = cursor;
                    st.batch_len = batch_len;
                    st.pending_workers = batch_len - 1;
                    for slot in st.results.iter_mut().take(batch_len) {
                        *slot = None;
                    }
                    st.wave_id += 1;
                    work_cv.notify_all();
                }

                let (group_a0, group_b0) = &splits_ref[cursor];
                let res0 = evaluate_split(
                    &current_msa,
                    group_a0,
                    group_b0,
                    scoring,
                    band_cfg,
                    best_sp,
                    &mut main_ws,
                );

                let first_accept = {
                    let mut st = lock.lock().expect("refine wave mutex poisoned");
                    while st.pending_workers > 0 {
                        st = done_cv.wait(st).expect("refine done condvar failed");
                    }
                    st.results[0] = res0;
                    let mut found: Option<(usize, f64, Vec<Vec<u8>>)> = None;
                    for slot_idx in 0..batch_len {
                        if let Some((cand_sp, candidate)) = st.results[slot_idx].take() {
                            found = Some((slot_idx, cand_sp, candidate));
                            break;
                        }
                    }
                    // Drop any remaining speculative candidates before releasing lock.
                    for slot in st.results.iter_mut().take(batch_len) {
                        *slot = None;
                    }
                    found
                };

                if let Some((slot_idx, cand_sp, candidate)) = first_accept {
                    splits_evaluated += slot_idx + 1;
                    current_msa = Arc::new(candidate);
                    best_sp = cand_sp;
                    splits_accepted += 1;
                    iter_accepted += 1;
                    cursor += slot_idx + 1;
                } else {
                    splits_evaluated += batch_len;
                    cursor += batch_len;
                }
            }

            if iter_accepted == 0 {
                break;
            }
        }

        {
            let mut st = lock.lock().expect("refine wave mutex poisoned");
            st.shutdown = true;
            work_cv.notify_all();
        }
        for h in handles {
            h.join().expect("refine worker panicked");
        }
    });

    // Drop the wave state's Arc reference so `current_msa` has refcount 1.
    drop(shared);
    *aligned_codes = Arc::try_unwrap(current_msa).unwrap_or_else(|arc| (*arc).clone());

    RefineStats {
        initial_sp,
        final_sp: best_sp,
        iterations_run,
        splits_evaluated,
        splits_accepted,
    }
}
