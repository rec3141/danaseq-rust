//! Weighted asynchronous Label Propagation, connected-component splitting,
//! core-bin centroid polishing, and iterative small-contig recruitment.

use crate::graph::{abd_weight_exponent, GraphParams, SparseGraph};
use crate::io::Dataset;
use crate::math::{abundance_similarity_precomp, Rng};
use crate::tnf::{freqs_to_hellinger, tnf_len_var_term, tnf_similarity, TNF_DIM};
use std::collections::VecDeque;
use std::thread;

/// Runs MetaBAT2-style weighted asynchronous Label Propagation on the core graph.
/// Returns a cluster ID per core node (`0..n_clusters`) where every cluster is a connected component.
pub fn run_weighted_lpa(
    graph: &SparseGraph,
    core_lengths: &[usize],
    seed: u64,
    max_iter: usize,
) -> (Vec<u32>, usize) {
    let n = graph.n_nodes;
    if n == 0 {
        return (Vec::new(), 0);
    }

    // Length-weighted node importance (longer contigs act as stronger anchors, capped to prevent dominance).
    let mut len_w = vec![0.0f64; n];
    for i in 0..n {
        len_w[i] = ((core_lengths[i] as f64) / 1000.0).sqrt().min(10.0);
    }

    // Degree-normalized factor suppresses high-degree chimeric hubs so large bins do not swallow small ones.
    let mut inv_sqrt_deg = vec![1.0f64; n];
    for u in 0..n {
        let (nbrs, wts) = graph.adj(u);
        let mut wdeg = 0.0f64;
        for (&v, &w) in nbrs.iter().zip(wts.iter()) {
            let wf = w as f64;
            wdeg += wf * wf * wf * len_w[v as usize];
        }
        if wdeg > 1e-6 {
            inv_sqrt_deg[u] = 1.0 / wdeg.sqrt();
        }
    }

    let mut labels: Vec<u32> = (0..n as u32).collect();
    let mut order: Vec<usize> = (0..n).collect();
    let mut rng = Rng::new(seed ^ 0xA076_1D64_78BD_642F);
    let mut votes: Vec<(u32, f64)> = Vec::with_capacity(256);

    let mut iters_done = 0usize;
    for iter in 0..max_iter {
        iters_done = iter + 1;
        rng.shuffle(&mut order);
        let mut changed = 0usize;

        for &u in &order {
            let (nbrs, wts) = graph.adj(u);
            if nbrs.is_empty() {
                continue;
            }
            votes.clear();
            for (&v_u32, &w) in nbrs.iter().zip(wts.iter()) {
                let v = v_u32 as usize;
                let wf = w as f64;
                let contrib = wf * wf * wf * len_w[v] * inv_sqrt_deg[v];
                votes.push((labels[v], contrib));
            }
            votes.sort_unstable_by_key(|&(lbl, _)| lbl);

            let cur_lbl = labels[u];
            let mut best_lbl = cur_lbl;
            let mut best_score = -1.0f64;

            let mut idx = 0usize;
            while idx < votes.len() {
                let lbl = votes[idx].0;
                let mut sum = votes[idx].1;
                idx += 1;
                while idx < votes.len() && votes[idx].0 == lbl {
                    sum += votes[idx].1;
                    idx += 1;
                }
                let better = if (sum - best_score).abs() <= 1e-12 {
                    (lbl == cur_lbl) || (best_lbl != cur_lbl && lbl < best_lbl)
                } else {
                    sum > best_score
                };
                if better {
                    best_score = sum;
                    best_lbl = lbl;
                }
            }

            if best_lbl != cur_lbl {
                labels[u] = best_lbl;
                changed += 1;
            }
        }

        if changed == 0 || (iter >= 12 && changed * 10_000 < n) {
            break;
        }
    }

    // Split any disconnected same-label pockets into separate connected components.
    let mut comp_id = vec![u32::MAX; n];
    let mut next_comp = 0u32;
    let mut queue = VecDeque::new();
    for start in 0..n {
        if comp_id[start] != u32::MAX {
            continue;
        }
        let target_lbl = labels[start];
        comp_id[start] = next_comp;
        queue.push_back(start);
        while let Some(u) = queue.pop_front() {
            let (nbrs, _) = graph.adj(u);
            for &v_u32 in nbrs {
                let v = v_u32 as usize;
                if comp_id[v] == u32::MAX && labels[v] == target_lbl {
                    comp_id[v] = next_comp;
                    queue.push_back(v);
                }
            }
        }
        next_comp += 1;
    }

    (comp_id, iters_done)
}

/// Length-weighted TNF and precomputed abundance centroid for a core bin.
struct BinProfile {
    bin_idx: usize,
    tnf_hellinger: [f32; TNF_DIM],
    len_var: f64,
    mean_depth: Vec<f32>,
    eff_var: Vec<f32>,
    eff_std: Vec<f32>,
    log_eff_std: Vec<f32>,
}

fn build_bin_profile(ds: &Dataset, bin_idx: usize, members: &[usize]) -> BinProfile {
    let m = ds.n_samples;
    let mut total_bp = 0usize;
    let mut tnf_acc = [0.0f64; TNF_DIM];
    let mut depth_acc = vec![0.0f64; m];
    let mut mean_var_acc = vec![0.0f64; m];

    for &cid in members {
        let l = ds.lengths[cid];
        let lf = l as f64;
        total_bp += l;
        let f = &ds.tnf_freqs[cid];
        for k in 0..TNF_DIM {
            tnf_acc[k] += lf * (f[k] as f64);
        }
        if m > 0 {
            let drow = ds.depth_row(cid);
            let vrow = ds.eff_var_row(cid);
            for s in 0..m {
                depth_acc[s] += lf * (drow[s] as f64);
                mean_var_acc[s] += lf * (vrow[s] as f64);
            }
        }
    }

    let inv_bp = 1.0 / (total_bp.max(1) as f64);
    let mut mean_freqs = [0.0f32; TNF_DIM];
    for k in 0..TNF_DIM {
        mean_freqs[k] = (tnf_acc[k] * inv_bp) as f32;
    }
    let tnf_hellinger = freqs_to_hellinger(&mean_freqs);
    let len_var = tnf_len_var_term(total_bp);

    let mut mean_depth = vec![0.0f32; m];
    let mut eff_var = vec![1.0f32; m];
    let mut eff_std = vec![1.0f32; m];
    let mut log_eff_std = vec![0.0f32; m];

    if m > 0 {
        for s in 0..m {
            mean_depth[s] = (depth_acc[s] * inv_bp) as f32;
        }
        // Cap empirical contig-to-contig variance at 1.5x mean contig variance so outlier
        // contigs inside a bin do not inflate bin variance during recruitment.
        let mut emp_var = vec![0.0f64; m];
        if members.len() >= 2 {
            for &cid in members {
                let lf = ds.lengths[cid] as f64;
                let drow = ds.depth_row(cid);
                for s in 0..m {
                    let diff = (drow[s] as f64) - (mean_depth[s] as f64);
                    emp_var[s] += lf * diff * diff;
                }
            }
            for s in 0..m {
                emp_var[s] *= inv_bp;
            }
        }
        for s in 0..m {
            let mu = mean_depth[s] as f64;
            let mv = (mean_var_acc[s] * inv_bp).max(mu).max(1.0);
            let ev = mv.max(emp_var[s].min(1.5 * mv)).min((mu * mu).max(4.0));
            let sd = ev.sqrt();
            eff_var[s] = ev as f32;
            eff_std[s] = sd as f32;
            log_eff_std[s] = sd.ln() as f32;
        }
    }

    BinProfile {
        bin_idx,
        tnf_hellinger,
        len_var,
        mean_depth,
        eff_var,
        eff_std,
        log_eff_std,
    }
}

/// Scores a contig against a bin centroid using the MetaBAT2 length-adjusted TNF + abundance model.
#[inline]
fn score_contig_to_bin(
    ds: &Dataset,
    cid: usize,
    bin: &BinProfile,
    min_cv: f32,
    min_s_abd: f64,
    min_s_tnf: f64,
) -> Option<f64> {
    let m = ds.n_samples;
    let s_abd = if m == 0 {
        1.0
    } else {
        let s = abundance_similarity_precomp(
            ds.depth_row(cid),
            ds.eff_var_row(cid),
            ds.eff_std_row(cid),
            ds.log_eff_std_row(cid),
            &bin.mean_depth,
            &bin.eff_var,
            &bin.eff_std,
            &bin.log_eff_std,
            min_cv,
            min_s_abd,
        );
        if s < min_s_abd {
            return None;
        }
        s
    };

    let s_tnf = tnf_similarity(
        &ds.tnf_hellinger[cid],
        ds.len_var[cid],
        &bin.tnf_hellinger,
        bin.len_var,
    );
    if s_tnf < min_s_tnf {
        return None;
    }

    if m == 0 {
        Some(s_tnf)
    } else {
        let alpha = abd_weight_exponent(m);
        Some(s_tnf.powf(1.0 - alpha) * s_abd.powf(alpha))
    }
}

/// Statistics returned by the polishing and recruitment stage.
pub struct PostLpaStats {
    pub n_core_bins_pre_filter: usize,
    pub n_outliers_ejected: usize,
    pub n_recruited_pass1: usize,
    pub n_recruited_pass2: usize,
    pub total_binned_bp: usize,
}

/// Polishes core bins (outlier ejection), iteratively recruits smaller and unbinned contigs
/// to high-confidence core bins, and filters final bins by `min_cls_size`.
pub fn polish_and_recruit(
    ds: &Dataset,
    core_ids: &[usize],
    core_comp: &[u32],
    params: &GraphParams,
    min_cls_size: usize,
    enable_recruitment: bool,
) -> (Vec<Option<usize>>, PostLpaStats) {
    let n_total = ds.len();
    let mut max_comp = 0usize;
    for &c in core_comp {
        if (c as usize) + 1 > max_comp {
            max_comp = (c as usize) + 1;
        }
    }

    let mut clusters: Vec<Vec<usize>> = vec![Vec::new(); max_comp];
    for (local_i, &c) in core_comp.iter().enumerate() {
        clusters[c as usize].push(core_ids[local_i]);
    }

    let mut contig_bin: Vec<Option<usize>> = vec![None; n_total];
    for (b_idx, members) in clusters.iter().enumerate() {
        for &cid in members {
            contig_bin[cid] = Some(b_idx);
        }
    }

    // Step 1: Eject low-affinity outlier contigs from multi-contig core bins.
    let mut n_outliers_ejected = 0usize;
    for b_idx in 0..clusters.len() {
        if clusters[b_idx].len() < 3 {
            continue;
        }
        let prof = build_bin_profile(ds, b_idx, &clusters[b_idx]);
        let mut kept = Vec::with_capacity(clusters[b_idx].len());
        for &cid in &clusters[b_idx] {
            let keep = match score_contig_to_bin(ds, cid, &prof, params.min_cv, 0.25, 0.30) {
                Some(w) => w >= 0.48,
                None => false,
            };
            if keep {
                kept.push(cid);
            } else {
                contig_bin[cid] = None;
                n_outliers_ejected += 1;
            }
        }
        if kept.is_empty() {
            let longest = *clusters[b_idx]
                .iter()
                .max_by_key(|&&cid| ds.lengths[cid])
                .unwrap();
            kept.push(longest);
            contig_bin[longest] = Some(b_idx);
            n_outliers_ejected = n_outliers_ejected.saturating_sub(1);
        }
        clusters[b_idx] = kept;
    }

    // Dissolve tiny core fragments (< seed_min_bp) back into the recruitment pool.
    let seed_min_bp = (min_cls_size / 4).clamp(25_000, 50_000).min(min_cls_size);
    let mut candidate_bins: Vec<usize> = Vec::new();
    for (b_idx, members) in clusters.iter_mut().enumerate() {
        let bp: usize = members.iter().map(|&cid| ds.lengths[cid]).sum();
        if bp >= seed_min_bp {
            candidate_bins.push(b_idx);
        } else {
            for &cid in members.iter() {
                contig_bin[cid] = None;
            }
            members.clear();
        }
    }
    let n_core_bins_pre_filter = candidate_bins.len();

    let mut n_recruited_pass1 = 0usize;
    let mut n_recruited_pass2 = 0usize;

    // Step 2: Two-pass high-precision iterative recruitment of smaller and unbinned contigs.
    if enable_recruitment && !candidate_bins.is_empty() {
        let passes = [
            // Pass 1: strict recruitment before updating bin centroids.
            (
                (params.min_s + 0.16).min(0.84),
                0.05f64,
                if ds.n_samples <= 1 { 0.55 } else { 0.45 },
                if ds.n_samples == 0 { 0.0 } else { 0.50 },
            ),
            // Pass 2: secondary recruitment against refreshed centroids.
            (
                (params.min_s + 0.10).min(0.78),
                0.04f64,
                if ds.n_samples <= 1 { 0.50 } else { 0.40 },
                if ds.n_samples == 0 { 0.0 } else { 0.45 },
            ),
        ];

        for (pass_idx, &(min_w, min_margin, min_tnf, min_abd)) in passes.iter().enumerate() {
            let profiles: Vec<BinProfile> = candidate_bins
                .iter()
                .map(|&b_idx| build_bin_profile(ds, b_idx, &clusters[b_idx]))
                .collect();

            let unbinned: Vec<usize> = (0..n_total)
                .filter(|&cid| contig_bin[cid].is_none())
                .collect();
            if unbinned.is_empty() {
                break;
            }

            let threads = params.threads.min(unbinned.len()).max(1);
            let chunk = (unbinned.len() + threads - 1) / threads;
            let min_cv = params.min_cv;

            let assigned: Vec<Vec<(usize, usize)>> = thread::scope(|s| {
                let mut handles = Vec::with_capacity(threads);
                let prof_ref = &profiles;
                let unb_ref = &unbinned;
                for t in 0..threads {
                    let start = t * chunk;
                    let end = (start + chunk).min(unb_ref.len());
                    if start >= end {
                        continue;
                    }
                    handles.push(s.spawn(move || {
                        let mut local = Vec::new();
                        for &cid in &unb_ref[start..end] {
                            let mut best_bin = usize::MAX;
                            let mut best_w = -1.0f64;
                            let mut second_w = -1.0f64;

                            for prof in prof_ref {
                                if let Some(w) =
                                    score_contig_to_bin(ds, cid, prof, min_cv, min_abd, min_tnf)
                                {
                                    if w > best_w {
                                        second_w = best_w;
                                        best_w = w;
                                        best_bin = prof.bin_idx;
                                    } else if w > second_w {
                                        second_w = w;
                                    }
                                }
                            }

                            if best_bin != usize::MAX
                                && best_w >= min_w
                                && (second_w < 0.0 || best_w - second_w >= min_margin)
                            {
                                local.push((cid, best_bin));
                            }
                        }
                        local
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });

            let mut recruited_now = 0usize;
            for part in assigned {
                for (cid, b_idx) in part {
                    contig_bin[cid] = Some(b_idx);
                    clusters[b_idx].push(cid);
                    recruited_now += 1;
                }
            }
            if pass_idx == 0 {
                n_recruited_pass1 = recruited_now;
            } else {
                n_recruited_pass2 = recruited_now;
            }
            if recruited_now == 0 {
                break;
            }
        }
    }

    // Step 3: Filter bins by `min_cls_size` and assign deterministic 1-based bin IDs.
    let mut final_bins: Vec<(usize, String, Vec<usize>)> = Vec::new();
    for members in clusters {
        if members.is_empty() {
            continue;
        }
        let bp: usize = members.iter().map(|&cid| ds.lengths[cid]).sum();
        if bp >= min_cls_size {
            let min_name = members
                .iter()
                .map(|&cid| ds.names[cid].as_str())
                .min()
                .unwrap_or("")
                .to_string();
            final_bins.push((bp, min_name, members));
        }
    }

    final_bins.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    let mut final_assignments: Vec<Option<usize>> = vec![None; n_total];
    let mut total_binned_bp = 0usize;

    for (rank, (bp, _, members)) in final_bins.iter().enumerate() {
        let bid = rank + 1;
        total_binned_bp += *bp;
        for &cid in members {
            final_assignments[cid] = Some(bid);
        }
    }

    let stats = PostLpaStats {
        n_core_bins_pre_filter,
        n_outliers_ejected,
        n_recruited_pass1,
        n_recruited_pass2,
        total_binned_bp,
    };

    (final_assignments, stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::build_core_graph;
    use crate::tnf::CanonicalTnfMap;

    fn make_synthetic_contig(rng: &mut Rng, len: usize, probs: [f64; 4]) -> Vec<u8> {
        let mut seq = Vec::with_capacity(len);
        let bases = [b'A', b'C', b'G', b'T'];
        for _ in 0..len {
            let u = rng.next_f64();
            let mut acc = 0.0;
            let mut chosen = bases[3];
            for k in 0..4 {
                acc += probs[k];
                if u <= acc {
                    chosen = bases[k];
                    break;
                }
            }
            seq.push(chosen);
        }
        seq
    }

    fn build_synthetic_dataset() -> (Dataset, Vec<usize>) {
        let mut rng = Rng::new(12345);
        let tnf_map = CanonicalTnfMap::new();

        let mut names = Vec::new();
        let mut lengths = Vec::new();
        let mut tnf_freqs = Vec::new();
        let mut tnf_hellinger = Vec::new();
        let mut len_var = Vec::new();
        let mut depths = Vec::new();
        let mut vars = Vec::new();
        let mut true_genome = Vec::new();

        let specs = [
            ("g1", [0.35, 0.15, 0.15, 0.35], [15.0f32, 2.0f32]),
            ("g2", [0.175, 0.325, 0.325, 0.175], [2.0f32, 20.0f32]),
        ];

        for (g_idx, (prefix, probs, base_d)) in specs.iter().enumerate() {
            for k in 0..16 {
                let len = if k < 10 { 12_000 } else { 1_800 };
                let seq = make_synthetic_contig(&mut rng, len, *probs);
                let f = tnf_map.compute_freqs(&seq);
                let h = freqs_to_hellinger(&f);
                names.push(format!("{}_c{:02}", prefix, k));
                lengths.push(len);
                tnf_freqs.push(f);
                tnf_hellinger.push(h);
                len_var.push(tnf_len_var_term(len));
                for &d in base_d {
                    let jitter = 1.0 + (rng.next_f32() - 0.5) * 0.12;
                    let m = (d * jitter).max(0.1);
                    depths.push(m);
                    vars.push(2.0 * m);
                }
                true_genome.push(g_idx);
            }
        }

        let (eff_vars, eff_stds, log_eff_stds) = Dataset::build_depth_stats(&depths, &vars, true);
        (
            Dataset {
                names,
                lengths,
                tnf_freqs,
                tnf_hellinger,
                len_var,
                n_samples: 2,
                has_var: true,
                depths,
                eff_vars,
                eff_stds,
                log_eff_stds,
            },
            true_genome,
        )
    }

    #[test]
    fn test_end_to_end_two_genomes_with_small_contig_recruitment() {
        let (ds, true_genome) = build_synthetic_dataset();
        let core_ids: Vec<usize> = (0..ds.len()).filter(|&i| ds.lengths[i] >= 2500).collect();
        let core_lengths: Vec<usize> = core_ids.iter().map(|&i| ds.lengths[i]).collect();
        let params = GraphParams::from_cli(60.0, 200, ds.n_samples, 2, 42);
        let graph = build_core_graph(&ds, &core_ids, &params);
        let (comp, _) = run_weighted_lpa(&graph, &core_lengths, 42, 100);
        let (assign, stats) = polish_and_recruit(&ds, &core_ids, &comp, &params, 50_000, true);

        assert!(
            stats.n_recruited_pass1 + stats.n_recruited_pass2 >= 10,
            "expected small 1.8kb contigs to be recruited"
        );

        let mut bin_to_genome = std::collections::HashMap::new();
        for (i, &bid_opt) in assign.iter().enumerate() {
            if let Some(bid) = bid_opt {
                if let Some(&prev_g) = bin_to_genome.get(&bid) {
                    assert_eq!(prev_g, true_genome[i], "bin {} mixed genomes", bid);
                } else {
                    bin_to_genome.insert(bid, true_genome[i]);
                }
            }
        }
        assert_eq!(bin_to_genome.len(), 2);
    }

    #[test]
    fn test_thread_count_determinism() {
        use crate::graph::build_core_graph_with_exact_limit;

        let (ds, _) = build_synthetic_dataset();
        let core_ids: Vec<usize> = (0..ds.len()).filter(|&i| ds.lengths[i] >= 2500).collect();
        let core_lengths: Vec<usize> = core_ids.iter().map(|&i| ds.lengths[i]).collect();

        // 1. Exact all-pairs path (n <= 2000): threads=1 vs threads=4.
        let p1 = GraphParams::from_cli(60.0, 200, ds.n_samples, 1, 42);
        let g1 = build_core_graph(&ds, &core_ids, &p1);
        let (c1, _) = run_weighted_lpa(&g1, &core_lengths, 42, 100);
        let (a1, _) = polish_and_recruit(&ds, &core_ids, &c1, &p1, 50_000, true);

        let p4 = GraphParams::from_cli(60.0, 200, ds.n_samples, 4, 42);
        let g4 = build_core_graph(&ds, &core_ids, &p4);
        let (c4, _) = run_weighted_lpa(&g4, &core_lengths, 42, 100);
        let (a4, _) = polish_and_recruit(&ds, &core_ids, &c4, &p4, 50_000, true);

        assert_eq!(g1.offsets, g4.offsets);
        assert_eq!(g1.neighbors, g4.neighbors);
        assert_eq!(
            g1.weights.iter().map(|w| w.to_bits()).collect::<Vec<_>>(),
            g4.weights.iter().map(|w| w.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(g1.n_undirected_edges, g4.n_undirected_edges);
        assert_eq!(a1, a4);

        // 2. Approximate PCA + RP-Tree + NN-Descent path (n > exact_limit): threads=1 vs threads=4.
        let ga1 = build_core_graph_with_exact_limit(&ds, &core_ids, &p1, 0);
        let (ca1, _) = run_weighted_lpa(&ga1, &core_lengths, 42, 100);
        let (aa1, _) = polish_and_recruit(&ds, &core_ids, &ca1, &p1, 50_000, true);

        let ga4 = build_core_graph_with_exact_limit(&ds, &core_ids, &p4, 0);
        let (ca4, _) = run_weighted_lpa(&ga4, &core_lengths, 42, 100);
        let (aa4, _) = polish_and_recruit(&ds, &core_ids, &ca4, &p4, 50_000, true);

        assert!(ga1.n_undirected_edges > 0);
        assert_eq!(ga1.offsets, ga4.offsets);
        assert_eq!(ga1.neighbors, ga4.neighbors);
        assert_eq!(
            ga1.weights.iter().map(|w| w.to_bits()).collect::<Vec<_>>(),
            ga4.weights.iter().map(|w| w.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(ga1.n_undirected_edges, ga4.n_undirected_edges);
        assert_eq!(aa1, aa4);
    }

    #[test]
    fn test_csr_symmetry_and_exact_undirected_count_under_max_edges_truncation() {
        let (ds, _) = build_synthetic_dataset();
        let core_ids: Vec<usize> = (0..ds.len()).filter(|&i| ds.lengths[i] >= 2500).collect();

        // Force aggressive max_edges truncation (4 < 9 within-genome neighbors) to verify
        // mutual-retention symmetry and exact n_undirected_edges accounting.
        let params = GraphParams::from_cli(60.0, 4, ds.n_samples, 2, 42);
        let g = build_core_graph(&ds, &core_ids, &params);
        assert_eq!(g.neighbors.len() % 2, 0);
        assert_eq!(g.n_undirected_edges * 2, g.neighbors.len());

        for u in 0..g.n_nodes {
            let (nbrs_u, wts_u) = g.adj(u);
            assert!(nbrs_u.len() <= 4, "node {} exceeded max_edges=4: {}", u, nbrs_u.len());
            for (&v_u32, &w_uv) in nbrs_u.iter().zip(wts_u.iter()) {
                let v = v_u32 as usize;
                let (nbrs_v, wts_v) = g.adj(v);
                let pos = nbrs_v
                    .iter()
                    .position(|&x| x == u as u32)
                    .unwrap_or_else(|| panic!("asymmetric edge {} -> {} missing reverse", u, v));
                assert_eq!(
                    w_uv.to_bits(),
                    wts_v[pos].to_bits(),
                    "edge weight mismatch between ({}, {}) and ({}, {})",
                    u,
                    v,
                    v,
                    u
                );
            }
        }
    }

    #[test]
    fn test_zero_depth_contigs_never_binned_together() {
        let (mut ds, _) = build_synthetic_dataset();
        let n_orig = ds.len();
        // Append 10 zero-coverage contigs with identical genome-1 TNF composition.
        let mut rng = Rng::new(99999);
        let tnf_map = CanonicalTnfMap::new();
        let probs = [0.35, 0.15, 0.15, 0.35];
        let mut raw_vars = vec![0.0f32; ds.depths.len()];
        for k in 0..10 {
            let len = 12_000;
            let seq = make_synthetic_contig(&mut rng, len, probs);
            let f = tnf_map.compute_freqs(&seq);
            let h = freqs_to_hellinger(&f);
            ds.names.push(format!("zero_c{:02}", k));
            ds.lengths.push(len);
            ds.tnf_freqs.push(f);
            ds.tnf_hellinger.push(h);
            ds.len_var.push(tnf_len_var_term(len));
            ds.depths.extend_from_slice(&[0.0f32, 0.0f32]);
            raw_vars.extend_from_slice(&[0.0f32, 0.0f32]);
        }
        let (ev, es, les) = Dataset::build_depth_stats(&ds.depths, &raw_vars, false);
        ds.has_var = false;
        ds.eff_vars = ev;
        ds.eff_stds = es;
        ds.log_eff_stds = les;

        // Even without filter_min_cv, zero-depth contigs must not form edges or bins.
        let core_all: Vec<usize> = (0..ds.len()).filter(|&i| ds.lengths[i] >= 2500).collect();
        let core_len_all: Vec<usize> = core_all.iter().map(|&i| ds.lengths[i]).collect();
        let params = GraphParams::from_cli(60.0, 200, ds.n_samples, 2, 42).with_min_cv(1.0);
        let graph = build_core_graph(&ds, &core_all, &params);
        let (comp, _) = run_weighted_lpa(&graph, &core_len_all, 42, 100);
        let (assign, _) = polish_and_recruit(&ds, &core_all, &comp, &params, 50_000, true);
        for i in n_orig..ds.len() {
            assert!(
                assign[i].is_none(),
                "zero-depth contig {} was binned into {:?}",
                ds.names[i],
                assign[i]
            );
        }

        // With default minCV=1.0 / minCVSum=1.0 filtering, all 10 zero-depth contigs are dropped.
        let (filtered, dropped) = ds.filter_min_cv(1.0, 1.0);
        assert_eq!(dropped, 10);
        assert_eq!(filtered.len(), n_orig);
    }
}
