//! MaxBin2 Expectation-Maximization engine:
//! - Deterministic zero-DB density-peak + k-means++ seeding when markers are absent
//! - Parallel E-step (`std::thread::scope`) with exact log-likelihood upper-bound pruning
//! - Deterministic sequential M-step guaranteeing bit-exact parity across thread counts
//! - Empty-bin pruning, over-similar bin merging, and posterior probability gating.

use crate::io::Dataset;
use crate::markers::{select_marker_seeds, split_chimeric_bins, MarkerIndex};
use crate::math::{
    depth_profile_similarity, estimate_nb_dispersion, multi_sample_background_ll,
    multi_sample_ll_scale, multi_sample_log_likelihood, negbin_background_ll, negbin_log_pmf,
    Rng64, MULTI_VAR_MAX, MULTI_VAR_MIN, MULTI_VAR_PRIOR, MULTI_VAR_PRIOR_WEIGHT,
};
use crate::tnf::{
    centroid_merge_tnf_threshold, seed_radius_tnf, tnf_block8_summary, tnf_l2_dist,
    tnf_l2_lower_bound, TNF_DIM,
};

use std::thread;

/// Parameters controlling MaxBin2 EM execution.
#[derive(Clone, Debug)]
pub struct EmConfig {
    pub max_iterations: usize,
    pub prob_threshold: f64,
    pub min_bin_bp: usize,
    pub min_depth: f32,
    pub threads: usize,
    pub seed: u64,
    pub split_dup_threshold: f64,
}

/// Summary metrics emitted by `run_em`.
#[derive(Clone, Debug)]
pub struct EmResult {
    pub assignments: Vec<Option<usize>>,
    pub n_bins: usize,
    pub initial_k: usize,
    pub marker_k_est: Option<usize>,
    pub iterations_run: usize,
    pub converged: bool,
    pub n_merges: usize,
    pub n_chimera_splits: usize,
}

#[derive(Clone)]
struct BinModel {
    tnf: [f32; TNF_DIM],
    /// 1-sample raw mean depth & Negative Binomial dispersion.
    raw_mean: f64,
    nb_r: f64,
    /// Multi-sample `log1p(depth)` means, variances, precomputed `1 / (2*var)`, and log normalizer.
    log_means: Vec<f32>,
    log_vars: Vec<f64>,
    inv_2var: Vec<f32>,
    log_norm: f64,
    /// Mixture weight prior and precomputed `ln(pi)`.
    pi: f64,
    log_pi: f64,
    /// Total effective length (bp) accumulated in the M-step.
    eff_len: f64,
}

impl BinModel {
    fn from_seed(dataset: &Dataset, seed_idx: usize, k_init: usize) -> Self {
        let s = dataset.n_samples;
        let pi = 1.0 / (k_init.max(1) as f64);
        let raw_mean = if s == 1 {
            (dataset.depths[seed_idx] as f64).max(0.05)
        } else {
            1.0
        };
        let nb_r = estimate_nb_dispersion(raw_mean, raw_mean + 0.08 * raw_mean * raw_mean);
        let log_means = if s >= 2 {
            dataset.log_depth_row(seed_idx).to_vec()
        } else {
            Vec::new()
        };
        let log_vars = if s >= 2 {
            vec![MULTI_VAR_PRIOR; s]
        } else {
            Vec::new()
        };
        let mut model = Self {
            tnf: dataset.tnf[seed_idx],
            raw_mean,
            nb_r,
            log_means,
            log_vars,
            inv_2var: vec![0.0f32; if s >= 2 { s } else { 0 }],
            log_norm: 0.0,
            pi,
            log_pi: pi.ln(),
            eff_len: dataset.lengths[seed_idx] as f64,
        };
        model.refresh_cached_terms();
        model
    }

    fn from_contig_subset(dataset: &Dataset, contigs: &[usize], k_total: usize) -> Self {
        let s = dataset.n_samples;
        let mut w_sum = 0.0f64;
        let mut tnf_acc = [0.0f64; TNF_DIM];
        let mut raw_acc = 0.0f64;
        let mut raw_sq = 0.0f64;
        let mut log_acc = vec![0.0f64; if s >= 2 { s } else { 0 }];

        for &c in contigs {
            let w = dataset.lengths[c] as f64;
            w_sum += w;
            for d in 0..TNF_DIM {
                tnf_acc[d] += w * (dataset.tnf[c][d] as f64);
            }
            if s == 1 {
                let v = dataset.depths[c] as f64;
                raw_acc += w * v;
                raw_sq += w * v * v;
            } else if s >= 2 {
                let ld = dataset.log_depth_row(c);
                for j in 0..s {
                    log_acc[j] += w * (ld[j] as f64);
                }
            }
        }
        let inv_w = if w_sum > 0.0 { 1.0 / w_sum } else { 1.0 };
        let mut tnf = [0.0f32; TNF_DIM];
        for d in 0..TNF_DIM {
            tnf[d] = (tnf_acc[d] * inv_w) as f32;
        }
        let (raw_mean, nb_r) = if s == 1 {
            let mu = (raw_acc * inv_w).max(0.05);
            let var = (raw_sq * inv_w - mu * mu).max(0.0);
            (mu, estimate_nb_dispersion(mu, var))
        } else {
            (1.0, 12.0)
        };
        let mut log_means = Vec::new();
        let mut log_vars = Vec::new();
        if s >= 2 {
            log_means.resize(s, 0.0);
            for j in 0..s {
                log_means[j] = (log_acc[j] * inv_w) as f32;
            }
            let mut var_acc = vec![0.0f64; s];
            for &c in contigs {
                let w = dataset.lengths[c] as f64;
                let ld = dataset.log_depth_row(c);
                for j in 0..s {
                    let diff = (ld[j] - log_means[j]) as f64;
                    var_acc[j] += w * diff * diff;
                }
            }
            log_vars.resize(s, MULTI_VAR_PRIOR);
            for j in 0..s {
                let emp = var_acc[j] * inv_w;
                log_vars[j] = ((w_sum * emp + MULTI_VAR_PRIOR_WEIGHT * MULTI_VAR_PRIOR)
                    / (w_sum + MULTI_VAR_PRIOR_WEIGHT))
                    .clamp(MULTI_VAR_MIN, MULTI_VAR_MAX);
            }
        }

        let pi = 1.0 / (k_total.max(1) as f64);
        let mut model = Self {
            tnf,
            raw_mean,
            nb_r,
            log_means,
            log_vars,
            inv_2var: vec![0.0f32; if s >= 2 { s } else { 0 }],
            log_norm: 0.0,
            pi,
            log_pi: pi.ln(),
            eff_len: w_sum,
        };
        model.refresh_cached_terms();
        model
    }

    fn refresh_cached_terms(&mut self) {
        self.log_pi = self.pi.max(1e-9).ln();
        if !self.log_vars.is_empty() {
            let mut ln_sum = 0.0f64;
            for j in 0..self.log_vars.len() {
                let v = self.log_vars[j].clamp(MULTI_VAR_MIN, MULTI_VAR_MAX);
                self.log_vars[j] = v;
                ln_sum += (2.0 * std::f64::consts::PI * v).ln();
                self.inv_2var[j] = (0.5 / v) as f32;
            }
            self.log_norm = -0.5 * ln_sum;
        }
    }
}

/// Sparse per-contig E-step output: only bins with posterior `> 1e-6` are retained.
struct ContigPosterior {
    best_bin: Option<usize>,
    best_prob: f64,
    entries: Vec<(u32, f64)>,
}

/// Runs the complete MaxBin2 EM pipeline (seeding, EM iterations, merging, optional marker-guided
/// chimera splitting, polishing, posterior gating, and minimum bin size filtering).
pub fn run_em(
    dataset: &Dataset,
    markers: Option<&MarkerIndex>,
    cfg: &EmConfig,
) -> EmResult {
    let n = dataset.len();
    if n == 0 {
        return EmResult {
            assignments: Vec::new(),
            n_bins: 0,
            initial_k: 0,
            marker_k_est: None,
            iterations_run: 0,
            converged: true,
            n_merges: 0,
            n_chimera_splits: 0,
        };
    }

    let eligible: Vec<bool> = (0..n)
        .map(|i| {
            dataset.n_samples == 0
                || cfg.min_depth <= 0.0
                || dataset.total_depth(i) >= cfg.min_depth
        })
        .collect();

    // 1. Seed initialization (marker-guided when markers are provided, else deterministic density-peak + k-means++).
    let (marker_k_est, seeds) = match markers {
        Some(mk) if mk.n_markers > 0 => {
            let (k_med, s) = select_marker_seeds(dataset, mk);
            let s: Vec<usize> = s.into_iter().filter(|&i| eligible[i]).collect();
            if s.is_empty() {
                (Some(k_med), select_unseeded_peaks(dataset, cfg, &eligible))
            } else {
                (Some(k_med), s)
            }
        }
        _ => (None, select_unseeded_peaks(dataset, cfg, &eligible)),
    };

    if seeds.is_empty() {
        return EmResult {
            assignments: vec![None; n],
            n_bins: 0,
            initial_k: 0,
            marker_k_est,
            iterations_run: 0,
            converged: true,
            n_merges: 0,
            n_chimera_splits: 0,
        };
    }

    let initial_k = seeds.len();
    let mut bins: Vec<BinModel> = seeds
        .iter()
        .map(|&s| BinModel::from_seed(dataset, s, initial_k))
        .collect();

    let abund_bg_ll: Vec<f64> = precompute_abund_bg(dataset);
    let tnf_block8: Vec<[f32; 8]> = dataset.tnf.iter().map(tnf_block8_summary).collect();
    let ll_scale = multi_sample_ll_scale(dataset.n_samples);

    // 2. Main Expectation-Maximization loop.
    let mut prev_best: Vec<Option<usize>> = vec![None; n];
    let mut iterations_run = 0usize;
    let mut converged = false;
    let mut n_merges = 0usize;

    for iter in 0..cfg.max_iterations {
        iterations_run = iter + 1;
        let posteriors = e_step_parallel(
            dataset,
            &eligible,
            &tnf_block8,
            &bins,
            &prev_best,
            &abund_bg_ll,
            ll_scale,
            cfg.threads,
        );

        let mut changed_hard = 0usize;
        for i in 0..n {
            if posteriors[i].best_bin != prev_best[i] {
                changed_hard += 1;
                prev_best[i] = posteriors[i].best_bin;
            }
        }

        let (mean_delta, max_delta, dropped) =
            m_step_deterministic(dataset, &posteriors, &mut bins, &mut prev_best);

        // Periodically merge over-similar bins while respecting single-copy marker guards.
        let merged_now = if iter == 4 || iter == 11 || iter == 21 {
            let m = merge_similar_bins(dataset, &mut bins, &mut prev_best, markers);
            n_merges += m;
            m
        } else {
            0
        };

        if bins.is_empty() {
            converged = true;
            break;
        }

        let flip_rate = (changed_hard as f64) / (n as f64);
        if iter >= 2
            && dropped == 0
            && merged_now == 0
            && (max_delta < 1e-4
                || (iter >= 4 && mean_delta < 1e-4 && flip_rate < 1e-3)
                || (iter >= 8 && mean_delta < 5e-4 && flip_rate < 5e-4))
        {
            converged = true;
            break;
        }
    }

    // Final post-convergence merge check.
    if !bins.is_empty() {
        let m = merge_similar_bins(dataset, &mut bins, &mut prev_best, markers);
        if m > 0 {
            n_merges += m;
            for _ in 0..5 {
                let posteriors = e_step_parallel(
                    dataset,
                    &eligible,
                    &tnf_block8,
                    &bins,
                    &prev_best,
                    &abund_bg_ll,
                    ll_scale,
                    cfg.threads,
                );
                for i in 0..n {
                    prev_best[i] = posteriors[i].best_bin;
                }
                let (mean_delta, max_delta, dropped) =
                    m_step_deterministic(dataset, &posteriors, &mut bins, &mut prev_best);
                if dropped == 0 && (max_delta < 1e-4 || mean_delta < 2e-4) {
                    break;
                }
            }
        }
    }

    // 3. Initial posterior probability gating.
    let final_post = e_step_parallel(
        dataset,
        &eligible,
        &tnf_block8,
        &bins,
        &prev_best,
        &abund_bg_ll,
        ll_scale,
        cfg.threads,
    );
    let mut assignments: Vec<Option<usize>> = final_post
        .iter()
        .map(|p| {
            if p.best_prob >= cfg.prob_threshold {
                p.best_bin
            } else {
                None
            }
        })
        .collect();
    let mut n_bins = bins.len();

    // 4. Optional post-EM marker-guided chimera splitting + polishing pass.
    let mut n_chimera_splits = 0usize;
    if let Some(mk) = markers {
        if mk.n_markers > 0 && n_bins > 0 {
            let (new_n, splits) = split_chimeric_bins(
                dataset,
                mk,
                &mut assignments,
                n_bins,
                cfg.split_dup_threshold,
            );
            n_bins = new_n;
            n_chimera_splits = splits;

            if splits > 0 && n_bins > 0 {
                // Rebuild bin models from split assignments and run a short polishing E/M pass
                // so boundary contigs are reassigned cleanly under the exact prob_threshold.
                let mut bin_ctgs: Vec<Vec<usize>> = vec![Vec::new(); n_bins];
                for (i, &opt_b) in assignments.iter().enumerate() {
                    if let Some(b) = opt_b {
                        if b < n_bins {
                            bin_ctgs[b].push(i);
                        }
                    }
                }
                let mut split_bins: Vec<BinModel> = bin_ctgs
                    .iter()
                    .filter(|v| !v.is_empty())
                    .map(|v| BinModel::from_contig_subset(dataset, v, n_bins))
                    .collect();
                let mut polish_prev = assignments.clone();
                for _ in 0..4 {
                    let post = e_step_parallel(
                        dataset,
                        &eligible,
                        &tnf_block8,
                        &split_bins,
                        &polish_prev,
                        &abund_bg_ll,
                        ll_scale,
                        cfg.threads,
                    );
                    for i in 0..n {
                        polish_prev[i] = post[i].best_bin;
                    }
                    let (mean_d, max_d, dropped) =
                        m_step_deterministic(dataset, &post, &mut split_bins, &mut polish_prev);
                    if dropped == 0 && (max_d < 1e-4 || mean_d < 2e-4) {
                        break;
                    }
                }
                let post = e_step_parallel(
                    dataset,
                    &eligible,
                    &tnf_block8,
                    &split_bins,
                    &polish_prev,
                    &abund_bg_ll,
                    ll_scale,
                    cfg.threads,
                );
                assignments = post
                    .iter()
                    .map(|p| {
                        if p.best_prob >= cfg.prob_threshold {
                            p.best_bin
                        } else {
                            None
                        }
                    })
                    .collect();
                n_bins = split_bins.len();
            }
        }
    }

    // 5. Compact, filter by `--min-bin-bp`, and sort bins deterministically by descending total bp.
    let n_final = compact_and_sort_bins(dataset, &mut assignments, n_bins, cfg.min_bin_bp);

    EmResult {
        assignments,
        n_bins: n_final,
        initial_k,
        marker_k_est,
        iterations_run,
        converged,
        n_merges,
        n_chimera_splits,
    }
}

fn precompute_abund_bg(dataset: &Dataset) -> Vec<f64> {
    let n = dataset.len();
    if dataset.n_samples == 0 {
        vec![0.0; n]
    } else if dataset.n_samples == 1 {
        (0..n)
            .map(|i| negbin_background_ll(dataset.depths[i] as f64))
            .collect()
    } else {
        let bg = multi_sample_background_ll(dataset.n_samples);
        vec![bg; n]
    }
}

/// Contiguous Structure-of-Arrays bin parameters for cache-resident E-step evaluation.
struct FlatBinTables {
    k: usize,
    n_samples: usize,
    tnf: Vec<[f32; TNF_DIM]>,
    tnf_block8: Vec<[f32; 8]>,
    log_pi: Vec<f64>,
    raw_mean: Vec<f64>,
    nb_r: Vec<f64>,
    log_means: Vec<f32>,
    inv_2var: Vec<f32>,
    log_norm: Vec<f64>,
}

impl FlatBinTables {
    fn from_bins(bins: &[BinModel], n_samples: usize) -> Self {
        let k = bins.len();
        let mut tnf = Vec::with_capacity(k);
        let mut tnf_block8 = Vec::with_capacity(k);
        let mut log_pi = Vec::with_capacity(k);
        let mut raw_mean = Vec::with_capacity(if n_samples == 1 { k } else { 0 });
        let mut nb_r = Vec::with_capacity(if n_samples == 1 { k } else { 0 });
        let mut log_means = Vec::with_capacity(if n_samples >= 2 { k * n_samples } else { 0 });
        let mut inv_2var = Vec::with_capacity(if n_samples >= 2 { k * n_samples } else { 0 });
        let mut log_norm = Vec::with_capacity(if n_samples >= 2 { k } else { 0 });

        for b in bins {
            tnf.push(b.tnf);
            tnf_block8.push(tnf_block8_summary(&b.tnf));
            log_pi.push(b.log_pi);
            if n_samples == 1 {
                raw_mean.push(b.raw_mean);
                nb_r.push(b.nb_r);
            } else if n_samples >= 2 {
                log_means.extend_from_slice(&b.log_means);
                inv_2var.extend_from_slice(&b.inv_2var);
                log_norm.push(b.log_norm);
            }
        }

        Self {
            k,
            n_samples,
            tnf,
            tnf_block8,
            log_pi,
            raw_mean,
            nb_r,
            log_means,
            inv_2var,
            log_norm,
        }
    }
}

/// Parallel E-step computing sparse posteriors per contig using `std::thread::scope`.
/// Output for every contig `i` depends solely on contig `i` and `bins`, ensuring exact
/// bit-for-bit determinism across any thread count.
fn e_step_parallel(
    dataset: &Dataset,
    eligible: &[bool],
    tnf_block8: &[[f32; 8]],
    bins: &[BinModel],
    prev_best: &[Option<usize>],
    abund_bg_ll: &[f64],
    ll_scale: f64,
    threads: usize,
) -> Vec<ContigPosterior> {
    let n = dataset.len();
    let k = bins.len();
    if n == 0 || k == 0 {
        return (0..n)
            .map(|_| ContigPosterior {
                best_bin: None,
                best_prob: 0.0,
                entries: Vec::new(),
            })
            .collect();
    }

    let flat = FlatBinTables::from_bins(bins, dataset.n_samples);
    let n_threads = threads.max(1).min(n);
    let chunk_size = (n + n_threads - 1) / n_threads;
    // Background prior weight scales inversely with K so a uniform outlier class stays well-calibrated.
    let log_pi_bg = (0.05f64 / (k as f64).max(1.0)).max(1e-6).ln();

    if n_threads == 1 {
        return eval_e_chunk(
            dataset,
            eligible,
            tnf_block8,
            &flat,
            prev_best,
            abund_bg_ll,
            ll_scale,
            log_pi_bg,
            0,
            n,
        );
    }

    let flat_ref = &flat;
    let mut chunks: Vec<Vec<ContigPosterior>> = Vec::with_capacity(n_threads);
    thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for t in 0..n_threads {
            let start = t * chunk_size;
            if start >= n {
                break;
            }
            let end = (start + chunk_size).min(n);
            handles.push(scope.spawn(move || {
                eval_e_chunk(
                    dataset,
                    eligible,
                    tnf_block8,
                    flat_ref,
                    prev_best,
                    abund_bg_ll,
                    ll_scale,
                    log_pi_bg,
                    start,
                    end,
                )
            }));
        }
        for h in handles {
            chunks.push(h.join().expect("E-step worker panicked"));
        }
    });

    let mut out = Vec::with_capacity(n);
    for mut c in chunks {
        out.append(&mut c);
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn eval_e_chunk(
    dataset: &Dataset,
    eligible: &[bool],
    tnf_block8: &[[f32; 8]],
    flat: &FlatBinTables,
    prev_best: &[Option<usize>],
    abund_bg_ll: &[f64],
    ll_scale: f64,
    log_pi_bg: f64,
    start: usize,
    end: usize,
) -> Vec<ContigPosterior> {
    let k = flat.k;
    let s = flat.n_samples;
    let mut out = Vec::with_capacity(end - start);
    let mut ab_plus_pi = vec![0.0f64; k];
    let mut cand: Vec<(u32, f64)> = Vec::with_capacity(16);

    for i in start..end {
        if !eligible[i] {
            out.push(ContigPosterior {
                best_bin: None,
                best_prob: 0.0,
                entries: Vec::new(),
            });
            continue;
        }
        let tm = dataset.tnf_models[i];
        let max_tnf_ll = tm.max_ll();
        let bg_ll = log_pi_bg + tm.bg_ll + abund_bg_ll[i];
        let mut max_ll = bg_ll;
        cand.clear();

        // Pass 1: Evaluate flat cache-resident abundance log-likelihood + log(pi) across all K bins
        // and locate the best abundance bin to tighten `max_ll` before scanning TNF distances.
        let mut best_ab_bin = 0usize;
        let mut best_ab_val = f64::NEG_INFINITY;
        if s == 0 {
            for b in 0..k {
                let v = flat.log_pi[b];
                ab_plus_pi[b] = v;
                if v > best_ab_val {
                    best_ab_val = v;
                    best_ab_bin = b;
                }
            }
        } else if s == 1 {
            let d_val = dataset.depths[i] as f64;
            for b in 0..k {
                let v = flat.log_pi[b] + negbin_log_pmf(d_val, flat.raw_mean[b], flat.nb_r[b]);
                ab_plus_pi[b] = v;
                if v > best_ab_val {
                    best_ab_val = v;
                    best_ab_bin = b;
                }
            }
        } else {
            let ld = dataset.log_depth_row(i);
            for b in 0..k {
                let base = b * s;
                let ll_ab = multi_sample_log_likelihood(
                    ld,
                    &flat.log_means[base..base + s],
                    &flat.inv_2var[base..base + s],
                    flat.log_norm[b],
                    ll_scale,
                );
                let v = flat.log_pi[b] + ll_ab;
                ab_plus_pi[b] = v;
                if v > best_ab_val {
                    best_ab_val = v;
                    best_ab_bin = b;
                }
            }
        }

        // Seed `max_ll` with previous best bin and best abundance bin so Pass 2 prunes aggressively.
        let hinted = prev_best[i].filter(|&b| b < k);
        if let Some(hb) = hinted {
            let d_tnf = tnf_l2_dist(&dataset.tnf[i], &flat.tnf[hb]);
            let ll = ab_plus_pi[hb] + tm.intra_log_likelihood(d_tnf);
            if ll > max_ll {
                max_ll = ll;
            }
            if ll >= max_ll - 32.0 {
                cand.push((hb as u32, ll));
            }
        }
        if Some(best_ab_bin) != hinted {
            let d_tnf = tnf_l2_dist(&dataset.tnf[i], &flat.tnf[best_ab_bin]);
            let ll = ab_plus_pi[best_ab_bin] + tm.intra_log_likelihood(d_tnf);
            if ll > max_ll {
                max_ll = ll;
            }
            if ll >= max_ll - 32.0 {
                cand.push((best_ab_bin as u32, ll));
            }
        }

        // Pass 2: Exact two-level upper-bound pruning (abundance bound + 8-block Cauchy-Schwarz TNF bound).
        let c_blk8 = &tnf_block8[i];
        let c_tnf = &dataset.tnf[i];
        for b in 0..k {
            if Some(b) == hinted || b == best_ab_bin {
                continue;
            }
            let ab_v = ab_plus_pi[b];
            if ab_v + max_tnf_ll < max_ll - 32.0 {
                continue;
            }
            let d_lb = tnf_l2_lower_bound(c_blk8, &flat.tnf_block8[b]);
            if ab_v + tm.intra_log_likelihood(d_lb) < max_ll - 32.0 {
                continue;
            }
            let d_tnf = tnf_l2_dist(c_tnf, &flat.tnf[b]);
            let ll = ab_v + tm.intra_log_likelihood(d_tnf);
            if ll > max_ll {
                max_ll = ll;
            }
            if ll >= max_ll - 32.0 {
                cand.push((b as u32, ll));
            }
        }

        // Log-sum-exp over retained candidate bins plus background component.
        let mut denom = if bg_ll >= max_ll - 32.0 {
            (bg_ll - max_ll).exp()
        } else {
            0.0
        };
        for &(_, ll) in &cand {
            if ll >= max_ll - 32.0 {
                denom += (ll - max_ll).exp();
            }
        }
        let inv_denom = if denom > 0.0 { 1.0 / denom } else { 0.0 };

        let mut entries = Vec::new();
        let mut best_bin: Option<usize> = None;
        let mut best_prob = 0.0f64;

        // Sort candidate bin indices so the sparse vector order is strictly canonical.
        cand.sort_unstable_by_key(|&(b, _)| b);
        for &(b_idx, ll) in &cand {
            if ll < max_ll - 32.0 {
                continue;
            }
            let prob = (ll - max_ll).exp() * inv_denom;
            if prob > 1e-6 {
                entries.push((b_idx, prob));
            }
            if prob > best_prob {
                best_prob = prob;
                best_bin = Some(b_idx as usize);
            }
        }

        out.push(ContigPosterior {
            best_bin,
            best_prob,
            entries,
        });
    }

    out
}

/// Deterministic sequential length-weighted M-step over contigs `0..N`, dropping empty bins.
fn m_step_deterministic(
    dataset: &Dataset,
    posteriors: &[ContigPosterior],
    bins: &mut Vec<BinModel>,
    prev_best: &mut [Option<usize>],
) -> (f64, f64, usize) {
    let k = bins.len();
    let s = dataset.n_samples;
    if k == 0 {
        return (0.0, 0.0, 0);
    }

    let mut w_sum = vec![0.0f64; k];
    let mut hard_counts = vec![0usize; k];
    let mut tnf_acc = vec![[0.0f64; TNF_DIM]; k];
    let mut raw_acc = vec![0.0f64; if s == 1 { k } else { 0 }];
    let mut raw_sq_acc = vec![0.0f64; if s == 1 { k } else { 0 }];
    let mut log_acc = vec![0.0f64; if s >= 2 { k * s } else { 0 }];

    for (i, post) in posteriors.iter().enumerate() {
        if let Some(b) = post.best_bin {
            if b < k {
                hard_counts[b] += 1;
            }
        }
        let l = dataset.lengths[i] as f64;
        for &(b_u32, prob) in &post.entries {
            let b = b_u32 as usize;
            let w = l * prob;
            w_sum[b] += w;
            let t_row = &dataset.tnf[i];
            let acc = &mut tnf_acc[b];
            for d in 0..TNF_DIM {
                acc[d] += w * (t_row[d] as f64);
            }
            if s == 1 {
                let v = dataset.depths[i] as f64;
                raw_acc[b] += w * v;
                raw_sq_acc[b] += w * v * v;
            } else if s >= 2 {
                let ld = dataset.log_depth_row(i);
                let base = b * s;
                for j in 0..s {
                    log_acc[base + j] += w * (ld[j] as f64);
                }
            }
        }
    }

    // Update active bins and drop empty/collapsed bins.
    let mut keep_map: Vec<Option<usize>> = vec![None; k];
    let mut new_bins: Vec<BinModel> = Vec::with_capacity(k);
    let mut total_eff_len = 0.0f64;
    let mut max_delta = 0.0f64;
    let mut weighted_delta_sum = 0.0f64;

    for b in 0..k {
        if hard_counts[b] == 0 || w_sum[b] < 1.0 {
            continue;
        }
        total_eff_len += w_sum[b];
    }
    let denom_pi = total_eff_len.max(1.0);

    for b in 0..k {
        if hard_counts[b] == 0 || w_sum[b] < 1.0 {
            continue;
        }
        let inv_w = 1.0 / w_sum[b];
        let mut new_tnf = [0.0f32; TNF_DIM];
        for d in 0..TNF_DIM {
            new_tnf[d] = (tnf_acc[b][d] * inv_w) as f32;
        }
        let mut bin_delta = tnf_l2_dist(&bins[b].tnf, &new_tnf);

        let (raw_mean, nb_r) = if s == 1 {
            let mu = (raw_acc[b] * inv_w).max(0.05);
            let var = (raw_sq_acc[b] * inv_w - mu * mu).max(0.0);
            let d_mu = ((1.0 + mu).ln() - (1.0 + bins[b].raw_mean).ln()).abs();
            if d_mu > bin_delta {
                bin_delta = d_mu;
            }
            (mu, estimate_nb_dispersion(mu, var))
        } else {
            (1.0, 12.0)
        };

        let mut log_means = Vec::new();
        if s >= 2 {
            log_means.resize(s, 0.0);
            let base = b * s;
            let mut sum_sq = 0.0f64;
            for j in 0..s {
                let m = (log_acc[base + j] * inv_w) as f32;
                let diff = (m - bins[b].log_means[j]) as f64;
                sum_sq += diff * diff;
                log_means[j] = m;
            }
            let rms = (sum_sq / (s as f64)).sqrt();
            if rms > bin_delta {
                bin_delta = rms;
            }
        }
        if bin_delta > max_delta {
            max_delta = bin_delta;
        }
        weighted_delta_sum += w_sum[b] * bin_delta;

        let new_idx = new_bins.len();
        keep_map[b] = Some(new_idx);
        let pi = (w_sum[b] / denom_pi).max(1e-6);
        new_bins.push(BinModel {
            tnf: new_tnf,
            raw_mean,
            nb_r,
            log_means,
            log_vars: vec![MULTI_VAR_PRIOR; if s >= 2 { s } else { 0 }],
            inv_2var: vec![0.0f32; if s >= 2 { s } else { 0 }],
            log_norm: 0.0,
            pi,
            log_pi: pi.ln(),
            eff_len: w_sum[b],
        });
    }

    // Second pass for multi-sample empirical variances around updated means.
    if s >= 2 && !new_bins.is_empty() {
        let kn = new_bins.len();
        let mut var_acc = vec![0.0f64; kn * s];
        for (i, post) in posteriors.iter().enumerate() {
            let l = dataset.lengths[i] as f64;
            let ld = dataset.log_depth_row(i);
            for &(b_u32, prob) in &post.entries {
                if let Some(nb) = keep_map[b_u32 as usize] {
                    let w = l * prob;
                    let base = nb * s;
                    let means = &new_bins[nb].log_means;
                    for j in 0..s {
                        let diff = (ld[j] - means[j]) as f64;
                        var_acc[base + j] += w * diff * diff;
                    }
                }
            }
        }
        for nb in 0..kn {
            let w_k = new_bins[nb].eff_len;
            let inv_w = 1.0 / w_k.max(1.0);
            let base = nb * s;
            for j in 0..s {
                let emp = var_acc[base + j] * inv_w;
                new_bins[nb].log_vars[j] = ((w_k * emp + MULTI_VAR_PRIOR_WEIGHT * MULTI_VAR_PRIOR)
                    / (w_k + MULTI_VAR_PRIOR_WEIGHT))
                    .clamp(MULTI_VAR_MIN, MULTI_VAR_MAX);
            }
        }
    }

    // Re-normalize mixture priors and refresh cached normalizers.
    let pi_sum: f64 = new_bins.iter().map(|b| b.pi).sum();
    if pi_sum > 0.0 {
        for b in &mut new_bins {
            b.pi /= pi_sum;
            b.refresh_cached_terms();
        }
    }

    let dropped = k - new_bins.len();
    if dropped > 0 {
        for slot in prev_best.iter_mut() {
            *slot = slot.and_then(|old_b| keep_map.get(old_b).copied().flatten());
        }
    }
    *bins = new_bins;
    let mean_delta = weighted_delta_sum / denom_pi;
    (mean_delta, max_delta, dropped)
}

/// Merges pairs of bins whose TNF centroids and abundance profiles are indistinguishable
/// without violating single-copy marker constraints.
fn merge_similar_bins(
    dataset: &Dataset,
    bins: &mut Vec<BinModel>,
    prev_best: &mut [Option<usize>],
    markers: Option<&MarkerIndex>,
) -> usize {
    let k = bins.len();
    if k < 2 {
        return 0;
    }

    let mut bin_contigs: Vec<Vec<usize>> = vec![Vec::new(); k];
    for (i, &opt_b) in prev_best.iter().enumerate() {
        if let Some(b) = opt_b {
            if b < k {
                bin_contigs[b].push(i);
            }
        }
    }

    let tnf_thresh = centroid_merge_tnf_threshold(dataset.metric);
    let s = dataset.n_samples;

    // Sort bin indices descending by effective length so smaller bins merge into larger bins.
    let mut order: Vec<usize> = (0..k).collect();
    order.sort_by(|&a, &b| {
        bins[b]
            .eff_len
            .total_cmp(&bins[a].eff_len)
            .then_with(|| a.cmp(&b))
    });

    let mut parent: Vec<usize> = (0..k).collect();
    let mut merged_count = 0usize;

    for idx_a in 0..k {
        let a = order[idx_a];
        if parent[a] != a {
            continue;
        }
        for idx_b in (idx_a + 1)..k {
            let b = order[idx_b];
            if parent[b] != b {
                continue;
            }
            let dt = tnf_l2_dist(&bins[a].tnf, &bins[b].tnf);
            if dt > tnf_thresh {
                continue;
            }
            let abund_close = if s == 0 {
                true
            } else if s == 1 {
                ((1.0 + bins[a].raw_mean).ln() - (1.0 + bins[b].raw_mean).ln()).abs() < 0.22
            } else {
                let (cos, rms) = depth_profile_similarity(&bins[a].log_means, &bins[b].log_means);
                rms < 0.24 && cos > 0.975
            };
            if !abund_close {
                continue;
            }
            if let Some(mk) = markers {
                if mk.merge_violates_markers(&bin_contigs[a], &bin_contigs[b]) {
                    continue;
                }
            }

            // Merge b into a (length-weighted parameter update).
            let wa = bins[a].eff_len.max(1.0);
            let wb = bins[b].eff_len.max(1.0);
            let wt = wa + wb;
            for d in 0..TNF_DIM {
                bins[a].tnf[d] = ((wa * bins[a].tnf[d] as f64 + wb * bins[b].tnf[d] as f64) / wt) as f32;
            }
            if s == 1 {
                bins[a].raw_mean = (wa * bins[a].raw_mean + wb * bins[b].raw_mean) / wt;
                bins[a].nb_r = 0.5 * (bins[a].nb_r + bins[b].nb_r);
            } else if s >= 2 {
                for j in 0..s {
                    bins[a].log_means[j] = ((wa * bins[a].log_means[j] as f64
                        + wb * bins[b].log_means[j] as f64)
                        / wt) as f32;
                    bins[a].log_vars[j] = (wa * bins[a].log_vars[j] + wb * bins[b].log_vars[j]) / wt;
                }
            }
            bins[a].eff_len = wt;
            bins[a].pi += bins[b].pi;
            bins[a].refresh_cached_terms();

            let mut moved = std::mem::take(&mut bin_contigs[b]);
            bin_contigs[a].append(&mut moved);
            parent[b] = a;
            merged_count += 1;
        }
    }

    if merged_count == 0 {
        return 0;
    }

    let mut remap: Vec<Option<usize>> = vec![None; k];
    let mut compacted = Vec::with_capacity(k - merged_count);
    for b in 0..k {
        if parent[b] == b {
            let new_id = compacted.len();
            remap[b] = Some(new_id);
            compacted.push(bins[b].clone());
        }
    }
    for b in 0..k {
        if parent[b] != b {
            let root = parent[b];
            remap[b] = remap[root];
        }
    }
    for slot in prev_best.iter_mut() {
        *slot = slot.and_then(|old_b| remap.get(old_b).copied().flatten());
    }
    *bins = compacted;
    merged_count
}

/// Standalone zero-DB deterministic density-peak + k-means++ seed initialization over TNF+depth.
fn select_unseeded_peaks(dataset: &Dataset, cfg: &EmConfig, eligible: &[bool]) -> Vec<usize> {
    let n = dataset.len();
    let eligible_indices: Vec<usize> = (0..n).filter(|&i| eligible[i]).collect();
    if eligible_indices.is_empty() {
        return Vec::new();
    }
    if eligible_indices.len() <= 2 {
        return eligible_indices;
    }

    let total_bp: usize = eligible_indices.iter().map(|&i| dataset.lengths[i]).sum();
    let long_cut = if eligible_indices
        .iter()
        .filter(|&&i| dataset.lengths[i] >= 2500)
        .count()
        >= 20
    {
        2500
    } else {
        0
    };

    let mut elig: Vec<usize> = eligible_indices
        .into_iter()
        .filter(|&i| dataset.lengths[i] >= long_cut)
        .collect();
    elig.sort_by(|&a, &b| {
        dataset.lengths[b]
            .cmp(&dataset.lengths[a])
            .then_with(|| a.cmp(&b))
    });
    let scan_cap = elig.len().min(20_000);
    let scan = &elig[..scan_cap];

    let max_seeds = 900usize.min(scan.len());
    let mut seeds: Vec<usize> = Vec::with_capacity(256);

    // Pass 1: Deterministic length-prioritized density-peak cover.
    for &c in scan {
        if seeds.len() >= max_seeds {
            break;
        }
        let r_tnf = seed_radius_tnf(dataset.lengths[c], dataset.metric);
        let lc = dataset.log_depth_row(c);
        let mut covered = false;
        for &s_idx in &seeds {
            let dt = tnf_l2_dist(&dataset.tnf[c], &dataset.tnf[s_idx]);
            if dt <= r_tnf {
                if dataset.n_samples == 0 {
                    covered = true;
                    break;
                }
                let ls = dataset.log_depth_row(s_idx);
                let (cos, rms) = depth_profile_similarity(lc, ls);
                if dataset.n_samples == 1 {
                    if rms <= 0.42 {
                        covered = true;
                        break;
                    }
                } else if rms <= 0.42 && cos >= 0.92 {
                    covered = true;
                    break;
                }
            }
        }
        if !covered {
            seeds.push(c);
        }
    }

    // Pass 2: Deterministic k-means++ fallback if only 1 seed was discovered on a multi-contig dataset.
    if seeds.len() == 1 && scan.len() >= 4 {
        let mut rng = Rng64::new(cfg.seed);
        let s0 = seeds[0];
        let mut weights = Vec::with_capacity(scan.len());
        let mut sum_w = 0.0f64;
        for &c in scan {
            let d = combined_seed_dist_sq(dataset, c, s0);
            weights.push(d);
            sum_w += d;
        }
        if sum_w > 1.0 {
            let target = rng.next_f64() * sum_w;
            let mut acc = 0.0f64;
            for (idx, &w) in weights.iter().enumerate() {
                acc += w;
                if acc >= target && scan[idx] != s0 {
                    seeds.push(scan[idx]);
                    break;
                }
            }
        }
    }

    // Pass 3: Local Voronoi bp-support filter on large assemblies to drop isolated outlier seeds.
    // Scale the minimum bp support with total assembly size (up to 150 kb, below standard 200 kb
    // MAG floor) so multi-Mb metagenomes do not over-seed tiny outlier clusters that steal EM mass.
    if total_bp >= 500_000 && seeds.len() > 4 {
        let support_bp = compute_seed_support_bp(dataset, eligible, &seeds, cfg.threads);
        let min_support = (total_bp / 40).clamp(25_000, 150_000);
        let filtered: Vec<usize> = seeds
            .iter()
            .enumerate()
            .filter(|&(idx, &c)| support_bp[idx] >= min_support || dataset.lengths[c] >= min_support)
            .map(|(_, &c)| c)
            .collect();
        if !filtered.is_empty() {
            seeds = filtered;
        }
    }

    seeds
}

fn combined_seed_dist_sq(dataset: &Dataset, a: usize, b: usize) -> f64 {
    let dt = tnf_l2_dist(&dataset.tnf[a], &dataset.tnf[b]);
    let r_tnf = seed_radius_tnf(dataset.lengths[a].min(dataset.lengths[b]), dataset.metric).max(1e-6);
    let tn = dt / r_tnf;
    let ab = if dataset.n_samples == 0 {
        0.0
    } else {
        let (_, rms) = depth_profile_similarity(dataset.log_depth_row(a), dataset.log_depth_row(b));
        rms / 0.40
    };
    tn * tn + ab * ab
}

fn compute_seed_support_bp(
    dataset: &Dataset,
    eligible: &[bool],
    seeds: &[usize],
    threads: usize,
) -> Vec<usize> {
    let n = dataset.len();
    let k = seeds.len();
    let n_threads = threads.max(1).min(n.max(1));
    let chunk_size = (n + n_threads - 1) / n_threads;

    let eval_chunk = |start: usize, end: usize| -> Vec<usize> {
        let mut local = vec![0usize; k];
        for i in start..end {
            if !eligible[i] {
                continue;
            }
            let mut best_k = 0usize;
            let mut best_d = f64::INFINITY;
            let lc = dataset.log_depth_row(i);
            let r_tnf = seed_radius_tnf(dataset.lengths[i], dataset.metric).max(1e-6);
            let inv_r = 1.0 / r_tnf;
            for (si, &s_idx) in seeds.iter().enumerate() {
                let ab = if dataset.n_samples == 0 {
                    0.0
                } else {
                    let (_, rms) = depth_profile_similarity(lc, dataset.log_depth_row(s_idx));
                    let x = rms / 0.40;
                    x * x
                };
                if ab >= best_d {
                    continue;
                }
                let dt = tnf_l2_dist(&dataset.tnf[i], &dataset.tnf[s_idx]) * inv_r;
                let d = dt * dt + ab;
                if d < best_d {
                    best_d = d;
                    best_k = si;
                }
            }
            if best_d <= 2.5 {
                local[best_k] += dataset.lengths[i];
            }
        }
        local
    };

    if n_threads == 1 {
        return eval_chunk(0, n);
    }

    let mut total = vec![0usize; k];
    thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for t in 0..n_threads {
            let start = t * chunk_size;
            if start >= n {
                break;
            }
            let end = (start + chunk_size).min(n);
            handles.push(scope.spawn(move || eval_chunk(start, end)));
        }
        for h in handles {
            let part = h.join().expect("Seed support worker panicked");
            for idx in 0..k {
                total[idx] += part[idx];
            }
        }
    });
    total
}

fn compact_and_sort_bins(
    dataset: &Dataset,
    assignments: &mut [Option<usize>],
    n_bins: usize,
    min_bin_bp: usize,
) -> usize {
    let mut bin_bp = vec![0usize; n_bins];
    let mut bin_first = vec![usize::MAX; n_bins];
    let mut bin_cnt = vec![0usize; n_bins];

    for (i, &opt_b) in assignments.iter().enumerate() {
        if let Some(b) = opt_b {
            if b < n_bins {
                bin_bp[b] += dataset.lengths[i];
                bin_cnt[b] += 1;
                if i < bin_first[b] {
                    bin_first[b] = i;
                }
            }
        }
    }

    let mut kept: Vec<usize> = (0..n_bins)
        .filter(|&b| bin_cnt[b] > 0 && bin_bp[b] >= min_bin_bp)
        .collect();
    kept.sort_by(|&a, &b| {
        bin_bp[b]
            .cmp(&bin_bp[a])
            .then_with(|| bin_first[a].cmp(&bin_first[b]))
    });

    let mut remap: Vec<Option<usize>> = vec![None; n_bins];
    for (new_id, &old_id) in kept.iter().enumerate() {
        remap[old_id] = Some(new_id);
    }

    for slot in assignments.iter_mut() {
        *slot = slot.and_then(|old_b| remap.get(old_b).copied().flatten());
    }
    kept.len()
}
