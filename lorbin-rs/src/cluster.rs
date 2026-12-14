//! Stage 2: Iterative Leiden/CPM clustering over remaining contigs, marker-guided
//! recursive splitting, and adaptive cosine-distance recruitment.

use crate::features::FeatureDataset;
use crate::graph::{build_knn_graph, CsrGraph};
use crate::leiden::{run_leiden, LeidenMode};
use crate::markers::MarkerIndex;
use crate::seeds::{BinCentroid, SeedStageResult};
use std::thread;

pub struct BinningSummary {
    /// Final per-contig bin assignment (`Some(0..n_bins)` or `None` if unbinned).
    pub assignments: Vec<Option<usize>>,
    pub n_bins: usize,
    pub n_stage2_splits: usize,
    pub n_stage2_recruited: usize,
    pub selected_mode: &'static str,
    pub selected_resolution: f64,
}

/// Runs Stage 2 on contigs not assigned in Stage 1, then performs marker-guided splitting,
/// adaptive cosine-distance recruitment, and minimum bin-length filtering.
pub fn run_stage2_and_finalize(
    ds: &FeatureDataset,
    markers: &MarkerIndex,
    stage1: SeedStageResult,
    min_bin_len: usize,
    threads: usize,
    seed: u64,
) -> BinningSummary {
    let n = ds.n_contigs;

    let rem_nodes: Vec<usize> = (0..n)
        .filter(|&i| !stage1.assigned[i] && ds.valid_kmer[i])
        .collect();
    let m = rem_nodes.len();

    let mut stage2_bins: Vec<BinCentroid> = Vec::new();
    let mut selected_mode: &'static str = "none";
    let mut selected_resolution = 0.0f64;
    let mut n_stage2_splits = 0usize;

    if m >= 1 {
        let k_neighbors = if m > 5_000 {
            28
        } else if m > 1_000 {
            20
        } else {
            15
        };

        let graph = build_knn_graph(ds, &rem_nodes, k_neighbors, markers, seed, threads);

        // Candidate (mode, resolution) grid spanning scale-invariant CPM and N-scaled RB objectives.
        // Low CPM resolutions allow large fragmented eukaryotic/prokaryotic clouds (>500 contigs)
        // to coalesce; N-scaled RB matches the expected community count across 10^2..10^5 contigs.
        let rb_scale = ((m as f64) / 500.0).sqrt().max(1.0);
        let grid: Vec<(LeidenMode, f64)> = vec![
            (LeidenMode::Cpm, 0.002),
            (LeidenMode::Cpm, 0.01),
            (LeidenMode::Cpm, 0.04),
            (LeidenMode::Cpm, 0.12),
            (LeidenMode::Cpm, 0.25),
            (LeidenMode::RbConfiguration, 0.5 * rb_scale),
            (LeidenMode::RbConfiguration, 1.5 * rb_scale),
            (LeidenMode::RbConfiguration, 4.0 * rb_scale),
        ];

        // Run resolution sweep in parallel across threads.
        let n_grid = grid.len();
        let mut partitions: Vec<Vec<usize>> = vec![Vec::new(); n_grid];
        let n_workers = threads.max(1).min(n_grid);
        let chunk = (n_grid + n_workers - 1) / n_workers;

        thread::scope(|sc| {
            let mut rem_parts = partitions.as_mut_slice();
            let g_ref = &graph;
            let grid_ref = &grid;
            for t in 0..n_workers {
                let start = t * chunk;
                if start >= n_grid {
                    break;
                }
                let end = (start + chunk).min(n_grid);
                let (sl, rest) = rem_parts.split_at_mut(end - start);
                rem_parts = rest;
                sc.spawn(move || {
                    for (li, gi) in (start..end).enumerate() {
                        let (mode, res) = grid_ref[gi];
                        let s = seed ^ ((gi as u64 + 1).wrapping_mul(0x632b_e59b_d9b4_e019));
                        sl[li] = run_leiden(g_ref, res, mode, s);
                    }
                });
            }
        });

        // Select best partition:
        // - With markers: run marker-guided recursive splitting on top candidate partitions
        //   (selected by pre-split quality plus coarse-to-medium diversity) and pick the partition
        //   maximizing TRUE post-split CheckM HQ/MQ quality.
        // - Without markers: pick the partition maximizing unsupervised silhouette cohesion.
        let mut split_groups: Vec<Vec<usize>> = Vec::new();
        if !markers.is_empty() {
            let mut pre_ranked: Vec<(f64, usize)> = partitions
                .iter()
                .enumerate()
                .map(|(gi, labels)| {
                    (
                        score_partition(ds, &rem_nodes, labels, markers, min_bin_len),
                        gi,
                    )
                })
                .collect();
            pre_ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

            // Evaluate top 4 partitions by pre-split score plus coarse CPM (0.01, 0.04) if not already included.
            let mut cand_indices: Vec<usize> = pre_ranked.iter().take(4).map(|&(_, gi)| gi).collect();
            for extra_gi in [1usize, 2usize] {
                if extra_gi < n_grid && !cand_indices.contains(&extra_gi) {
                    cand_indices.push(extra_gi);
                }
            }

            let mut best_post_score = f64::NEG_INFINITY;
            let mut best_gi = cand_indices[0];
            let mut best_groups: Vec<Vec<usize>> = Vec::new();
            let mut best_splits = 0usize;

            for &gi in &cand_indices {
                let labels = &partitions[gi];
                let (groups_g, n_sp) = split_partition_with_markers(
                    ds,
                    &graph,
                    &rem_nodes,
                    labels,
                    markers,
                    min_bin_len,
                    seed,
                );
                let post_sc = score_post_split_groups(ds, &groups_g, markers, min_bin_len);
                if post_sc > best_post_score {
                    best_post_score = post_sc;
                    best_gi = gi;
                    best_groups = groups_g;
                    best_splits = n_sp;
                }
            }

            selected_mode = match grid[best_gi].0 {
                LeidenMode::Cpm => "cpm",
                LeidenMode::RbConfiguration => "rb",
            };
            selected_resolution = grid[best_gi].1;
            n_stage2_splits = best_splits;
            split_groups = best_groups;
        } else {
            let mut best_idx = 0usize;
            let mut best_score = f64::NEG_INFINITY;
            for (gi, labels) in partitions.iter().enumerate() {
                let sc = score_partition(ds, &rem_nodes, labels, markers, min_bin_len);
                if sc > best_score {
                    best_score = sc;
                    best_idx = gi;
                }
            }

            selected_mode = match grid[best_idx].0 {
                LeidenMode::Cpm => "cpm",
                LeidenMode::RbConfiguration => "rb",
            };
            selected_resolution = grid[best_idx].1;

            let best_labels = &partitions[best_idx];
            let n_comms = best_labels.iter().copied().max().map_or(0, |v| v + 1);
            let mut comm_local: Vec<Vec<usize>> = vec![Vec::new(); n_comms];
            for (loc, &c) in best_labels.iter().enumerate() {
                comm_local[c].push(loc);
            }
            for local_members in comm_local {
                if local_members.is_empty() {
                    continue;
                }
                let global_members: Vec<usize> =
                    local_members.iter().map(|&l| rem_nodes[l]).collect();
                let bp: usize = global_members.iter().map(|&g| ds.lengths[g]).sum();
                if bp >= min_bin_len {
                    split_groups.push(global_members);
                }
            }
        }

        for grp in split_groups {
            let bp: usize = grp.iter().map(|&g| ds.lengths[g]).sum();
            if bp >= min_bin_len {
                stage2_bins.push(BinCentroid::from_members(ds, markers, &grp, false));
            }
        }
    }

    // Merge Stage 1 seed bins and qualifying Stage 2 bins.
    let mut all_bins: Vec<BinCentroid> = stage1.seed_bins;
    all_bins.extend(stage2_bins);

    // Track assigned contigs.
    let mut assigned = vec![false; n];
    for b in &all_bins {
        for &cid in &b.members {
            assigned[cid] = true;
        }
    }

    // Adaptive cosine-distance recruitment of remaining unbinned contigs into qualifying bins.
    let n_stage2_recruited = if !all_bins.is_empty() {
        adaptive_cosine_recruitment(ds, markers, &mut all_bins, &mut assigned)
    } else {
        0
    };

    // Keep bins >= min_bin_len and sort deterministically by descending total_bp then min contig name.
    all_bins.retain(|b| b.total_bp >= min_bin_len && !b.members.is_empty());
    all_bins.sort_by(|a, b| {
        b.total_bp.cmp(&a.total_bp).then_with(|| {
            let min_a = a
                .members
                .iter()
                .map(|&i| ds.names[i].as_str())
                .min()
                .unwrap_or("");
            let min_b = b
                .members
                .iter()
                .map(|&i| ds.names[i].as_str())
                .min()
                .unwrap_or("");
            min_a.cmp(min_b)
        })
    });

    let n_bins = all_bins.len();
    let mut assignments: Vec<Option<usize>> = vec![None; n];
    for (bin_id, b) in all_bins.iter().enumerate() {
        for &cid in &b.members {
            assignments[cid] = Some(bin_id);
        }
    }

    BinningSummary {
        assignments,
        n_bins,
        n_stage2_splits,
        n_stage2_recruited,
        selected_mode,
        selected_resolution,
    }
}

/// Runs marker-guided recursive splitting on every contaminated community in `labels`.
fn split_partition_with_markers(
    ds: &FeatureDataset,
    graph: &CsrGraph,
    rem_nodes: &[usize],
    labels: &[usize],
    markers: &MarkerIndex,
    min_bin_len: usize,
    seed: u64,
) -> (Vec<Vec<usize>>, usize) {
    let n_comms = labels.iter().copied().max().map_or(0, |v| v + 1);
    let mut comm_local: Vec<Vec<usize>> = vec![Vec::new(); n_comms];
    for (loc, &c) in labels.iter().enumerate() {
        comm_local[c].push(loc);
    }

    let mut scratch = vec![0u16; markers.n_unique_markers];
    let mut out_groups: Vec<Vec<usize>> = Vec::new();
    let mut n_splits = 0usize;

    for local_members in comm_local {
        if local_members.is_empty() {
            continue;
        }
        let global_members: Vec<usize> = local_members.iter().map(|&l| rem_nodes[l]).collect();
        let bp: usize = global_members.iter().map(|&g| ds.lengths[g]).sum();
        if bp < min_bin_len {
            continue;
        }
        let st = markers.eval_bin(&global_members, &mut scratch);
        if st.contamination > 0.05 && st.cross_contig_dups >= 2 && local_members.len() >= 2 {
            let mut out_sub: Vec<Vec<usize>> = Vec::new();
            let splits = recursive_marker_split(
                ds,
                graph,
                rem_nodes,
                &local_members,
                markers,
                min_bin_len,
                seed,
                0,
                &mut out_sub,
            );
            n_splits += splits;
            for sub in out_sub {
                let g_sub: Vec<usize> = sub.into_iter().map(|l| rem_nodes[l]).collect();
                let sub_bp: usize = g_sub.iter().map(|&g| ds.lengths[g]).sum();
                if sub_bp >= min_bin_len {
                    out_groups.push(g_sub);
                }
            }
        } else {
            out_groups.push(global_members);
        }
    }

    (out_groups, n_splits)
}

/// Evaluates post-split CheckM HQ/MQ quality plus a modest unmarked-bin cohesion tie-breaker.
fn score_post_split_groups(
    ds: &FeatureDataset,
    groups: &[Vec<usize>],
    markers: &MarkerIndex,
    min_bin_len: usize,
) -> f64 {
    let mut scratch = vec![0u16; markers.n_unique_markers];
    let mut total = 0.0f64;
    let mut unmarked_groups: Vec<&Vec<usize>> = Vec::new();
    for g in groups {
        if g.is_empty() {
            continue;
        }
        let bp: usize = g.iter().map(|&i| ds.lengths[i]).sum();
        if bp < min_bin_len {
            continue;
        }
        let st = markers.eval_bin(g, &mut scratch);
        if st.completeness > 0.0 {
            total += MarkerIndex::bin_quality_score(&st);
            if st.contamination <= 0.05 && st.completeness >= 0.50 {
                total += (bp as f64 / 5e8).min(0.05);
            }
        } else {
            unmarked_groups.push(g);
        }
    }
    if !unmarked_groups.is_empty() {
        let mut u_centroids: Vec<BinCentroid> = unmarked_groups
            .iter()
            .map(|g| BinCentroid::from_members(ds, markers, g, false))
            .collect();
        if u_centroids.len() > 64 {
            u_centroids.sort_by(|a, b| b.total_bp.cmp(&a.total_bp));
            u_centroids.truncate(64);
        }
        total += 0.08 * unsupervised_silhouette_score(ds, &u_centroids);
    }
    total
}

/// Evaluates a candidate Stage 2 Leiden partition:
/// - With `--markers`: maximizes CheckM-style HQ/MQ composite bin quality score.
/// - Without `--markers`: maximizes length-weighted bin silhouette (internal cohesion minus
///   similarity to the nearest competing bin), penalizing both over-splitting and chimeric merges.
fn score_partition(
    ds: &FeatureDataset,
    rem_nodes: &[usize],
    labels: &[usize],
    markers: &MarkerIndex,
    min_bin_len: usize,
) -> f64 {
    let n_comms = labels.iter().copied().max().map_or(0, |v| v + 1);
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_comms];
    for (loc, &c) in labels.iter().enumerate() {
        groups[c].push(rem_nodes[loc]);
    }

    if !markers.is_empty() {
        let mut scratch = vec![0u16; markers.n_unique_markers];
        let mut total = 0.0f64;
        let mut unmarked_groups: Vec<&Vec<usize>> = Vec::new();
        for g in &groups {
            if g.is_empty() {
                continue;
            }
            let bp: usize = g.iter().map(|&i| ds.lengths[i]).sum();
            if bp < min_bin_len {
                continue;
            }
            let st = markers.eval_bin(g, &mut scratch);
            if st.completeness > 0.0 {
                total += MarkerIndex::pre_split_quality_score(&st);
                if st.contamination <= 0.05 && st.completeness >= 0.50 {
                    total += (bp as f64 / 5e8).min(0.05);
                }
            } else {
                unmarked_groups.push(g);
            }
        }
        // Small silhouette tie-breaker on unmarked (e.g. eukaryotic) bins keeps them cohesive
        // when prokaryotic marker quality is tied across resolutions.
        if !unmarked_groups.is_empty() {
            let mut u_centroids: Vec<BinCentroid> = unmarked_groups
                .iter()
                .map(|g| BinCentroid::from_members(ds, markers, g, false))
                .collect();
            if u_centroids.len() > 64 {
                u_centroids.sort_by(|a, b| b.total_bp.cmp(&a.total_bp));
                u_centroids.truncate(64);
            }
            total += 0.08 * unsupervised_silhouette_score(ds, &u_centroids);
        }
        return total;
    }

    // Unsupervised silhouette-weighted cohesion across qualifying bins.
    let mut centroids: Vec<BinCentroid> = Vec::new();
    for g in &groups {
        if g.is_empty() {
            continue;
        }
        let bp: usize = g.iter().map(|&i| ds.lengths[i]).sum();
        if bp >= min_bin_len {
            centroids.push(BinCentroid::from_members(ds, markers, g, false));
        }
    }
    if centroids.is_empty() {
        return -1e9;
    }

    if centroids.len() > 256 {
        centroids.sort_by(|a, b| b.total_bp.cmp(&a.total_bp));
        centroids.truncate(256);
    }

    unsupervised_silhouette_score(ds, &centroids)
}

fn unsupervised_silhouette_score(ds: &FeatureDataset, centroids: &[BinCentroid]) -> f64 {
    let k = centroids.len();
    let mut total_score = 0.0f64;
    let w_d = if ds.has_depth_signal {
        if ds.n_samples > 1 { 0.45f64 } else { 0.35f64 }
    } else {
        0.0f64
    };

    for i in 0..k {
        let ci = &centroids[i];
        let mut own_sum = 0.0f64;
        let mut w_sum = 0.0f64;
        for &cid in &ci.members {
            let w = ds.lengths[cid] as f64;
            let s_c = ci.comp_sim(ds, cid).clamp(0.0, 1.0) as f64;
            let s_d = ci.depth_sim(ds, cid) as f64;
            let sim = (1.0 - w_d) * s_c + w_d * s_d;
            own_sum += w * sim;
            w_sum += w;
        }
        let own_sim = if w_sum > 0.0 { own_sum / w_sum } else { 0.0 };

        let mut max_other = 0.0f64;
        for j in 0..k {
            if j == i {
                continue;
            }
            let cj = &centroids[j];
            let s_c = ci.centroid_comp_sim(cj, ds.has_5mer) as f64;
            let s_d = if ds.has_depth_signal && ds.n_samples > 0 {
                if ds.n_samples == 1 {
                    let dl = (ci.c_log_depth[0] - cj.c_log_depth[0]).abs();
                    (-0.5 * (dl / 0.50) * (dl / 0.50)).exp() as f64
                } else {
                    let mut h_dot = 0.0f32;
                    let mut sq = 0.0f32;
                    let mut n_act = 0usize;
                    for s in 0..ds.n_samples {
                        h_dot += ci.c_hellinger[s] * cj.c_hellinger[s];
                        if ci.c_depth_mean[s] > 0.05 || cj.c_depth_mean[s] > 0.05 {
                            let d = ci.c_log_depth[s] - cj.c_log_depth[s];
                            sq += d * d;
                            n_act += 1;
                        }
                    }
                    let h = h_dot.clamp(0.0, 1.0);
                    let lvl = (-0.5 * (sq / n_act.max(1) as f32) / (0.42 * 0.42)).exp();
                    ((h * h * h) * lvl) as f64
                }
            } else {
                1.0f64
            };
            let sim_other = (1.0 - w_d) * s_c + w_d * s_d;
            if sim_other > max_other {
                max_other = sim_other;
            }
        }

        let cohesion_quality = (own_sim - 0.72).max(-0.5);
        let sep_margin = (own_sim - max_other).clamp(-0.5, 0.5);
        let bin_val = 0.50 * cohesion_quality + 0.50 * sep_margin;
        total_score += (ci.total_bp as f64 / 1e6) * bin_val;
    }

    total_score
}

/// Recursively splits a contaminated cluster using both conflict-anchor EM partitioning
/// and sharpened conflict-free Leiden, keeping the highest-scoring split.
#[allow(clippy::too_many_arguments)]
fn recursive_marker_split(
    ds: &FeatureDataset,
    graph: &CsrGraph,
    rem_nodes: &[usize],
    local_members: &[usize],
    markers: &MarkerIndex,
    min_bin_len: usize,
    seed: u64,
    depth: usize,
    out_bins: &mut Vec<Vec<usize>>,
) -> usize {
    if depth >= 4 || local_members.len() < 2 {
        out_bins.push(local_members.to_vec());
        return 0;
    }

    let mut scratch = vec![0u16; markers.n_unique_markers];
    let global_members: Vec<usize> = local_members.iter().map(|&l| rem_nodes[l]).collect();
    let orig_st = markers.eval_bin(&global_members, &mut scratch);
    let orig_score = MarkerIndex::bin_quality_score(&orig_st);

    if orig_st.contamination <= 0.05 || orig_st.cross_contig_dups < 2 {
        out_bins.push(local_members.to_vec());
        return 0;
    }

    let mut best_groups: Option<Vec<Vec<usize>>> = None;
    let mut best_score = orig_score;
    let mut best_max_contam = orig_st.contamination;

    let eval_candidate = |groups: &[Vec<usize>], scratch: &mut [u16]| -> (f64, f64, usize) {
        let mut sc = 0.0f64;
        let mut max_x = 0.0f64;
        let mut n_valid = 0usize;
        for grp in groups {
            let bp: usize = grp.iter().map(|&l| ds.lengths[rem_nodes[l]]).sum();
            if bp < min_bin_len {
                continue;
            }
            let g_ids: Vec<usize> = grp.iter().map(|&l| rem_nodes[l]).collect();
            let st = markers.eval_bin(&g_ids, scratch);
            sc += MarkerIndex::bin_quality_score(&st);
            if st.contamination > max_x {
                max_x = st.contamination;
            }
            n_valid += 1;
        }
        (sc, max_x, n_valid)
    };

    // Method A: Conflict-anchor seeded EM splitting.
    if let Some(anchor_groups) = split_by_conflict_anchors(ds, rem_nodes, local_members, markers) {
        if anchor_groups.len() >= 2 {
            let (sc, mx, nv) = eval_candidate(&anchor_groups, &mut scratch);
            if nv >= 1
                && (sc > best_score + 0.02
                    || (sc >= best_score - 0.02 && mx + 0.05 < best_max_contam))
            {
                best_score = sc;
                best_max_contam = mx;
                best_groups = Some(anchor_groups);
            }
        }
    }

    // Method B: Sharpened marker-conflict-free induced subgraph Leiden sweep.
    let sub_g = graph.induced_subgraph(local_members, rem_nodes, true, true, markers);
    if sub_g.total_weight > 0.0 {
        let split_grid = [
            (LeidenMode::Cpm, 0.15),
            (LeidenMode::Cpm, 0.35),
            (LeidenMode::Cpm, 0.60),
            (LeidenMode::RbConfiguration, 1.5),
            (LeidenMode::RbConfiguration, 3.0),
            (LeidenMode::RbConfiguration, 6.0),
        ];
        for (gi, &(mode, res)) in split_grid.iter().enumerate() {
            let s = seed
                ^ ((depth as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15))
                ^ ((gi as u64 + 7).wrapping_mul(0x517c_c1b7_2722_0a95));
            let labs = run_leiden(&sub_g, res, mode, s);
            let nc = labs.iter().copied().max().map_or(0, |v| v + 1);
            if nc < 2 {
                continue;
            }
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); nc];
            for (sub_i, &c) in labs.iter().enumerate() {
                groups[c].push(local_members[sub_i]);
            }
            groups.retain(|g| !g.is_empty());
            let (sc, mx, nv) = eval_candidate(&groups, &mut scratch);
            if nv >= 1
                && (sc > best_score + 0.02
                    || (sc >= best_score - 0.02 && mx + 0.05 < best_max_contam))
            {
                best_score = sc;
                best_max_contam = mx;
                best_groups = Some(groups);
            }
        }
    }

    if let Some(groups) = best_groups {
        let mut total_splits = 1usize;
        for grp in groups {
            let bp: usize = grp.iter().map(|&l| ds.lengths[rem_nodes[l]]).sum();
            if bp < min_bin_len {
                continue;
            }
            total_splits += recursive_marker_split(
                ds,
                graph,
                rem_nodes,
                &grp,
                markers,
                min_bin_len,
                seed ^ 0x1234_5678_9abc_def0,
                depth + 1,
                out_bins,
            );
        }
        total_splits
    } else {
        out_bins.push(local_members.to_vec());
        0
    }
}

/// Identifies mutually marker-conflicting anchor contigs inside a contaminated cluster
/// and partitions the cluster around them with 2 rounds of centroid refinement.
fn split_by_conflict_anchors(
    ds: &FeatureDataset,
    rem_nodes: &[usize],
    local_members: &[usize],
    markers: &MarkerIndex,
) -> Option<Vec<Vec<usize>>> {
    // Sort marked members by descending (marker_count, length).
    let mut marked: Vec<usize> = local_members
        .iter()
        .copied()
        .filter(|&l| !markers.contig_markers[rem_nodes[l]].is_empty())
        .collect();
    if marked.len() < 2 {
        return None;
    }
    marked.sort_by(|&a, &b| {
        let ga = rem_nodes[a];
        let gb = rem_nodes[b];
        markers.contig_markers[gb]
            .len()
            .cmp(&markers.contig_markers[ga].len())
            .then_with(|| ds.lengths[gb].cmp(&ds.lengths[ga]))
            .then_with(|| ga.cmp(&gb))
    });

    // Greedily pick mutually conflicting anchor contigs (up to 6).
    let mut anchors: Vec<usize> = Vec::new();
    for &cand in &marked {
        let gc = rem_nodes[cand];
        if anchors.is_empty() {
            anchors.push(cand);
            continue;
        }
        let conflicts_all = anchors
            .iter()
            .all(|&a| markers.has_any_conflict(gc, rem_nodes[a]));
        if conflicts_all {
            anchors.push(cand);
            if anchors.len() >= 6 {
                break;
            }
        }
    }
    if anchors.len() < 2 {
        return None;
    }

    let k = anchors.len();
    let mut bins: Vec<BinCentroid> = anchors
        .iter()
        .map(|&a| BinCentroid::from_members(ds, markers, &[rem_nodes[a]], false))
        .collect();

    let mut ordered_local = local_members.to_vec();
    ordered_local.sort_by(|&a, &b| {
        ds.lengths[rem_nodes[b]]
            .cmp(&ds.lengths[rem_nodes[a]])
            .then_with(|| a.cmp(&b))
    });

    let anchor_set: Vec<bool> = {
        let mut v = vec![false; rem_nodes.len()];
        for &a in &anchors {
            v[a] = true;
        }
        v
    };

    let mut assign_local: Vec<Vec<usize>> = anchors.iter().map(|&a| vec![a]).collect();

    for &loc in &ordered_local {
        if anchor_set[loc] {
            continue;
        }
        let g = rem_nodes[loc];
        let mut best_bi: Option<usize> = None;
        let mut best_sc = f32::NEG_INFINITY;
        for bi in 0..k {
            if !bins[bi].tracker.can_recruit(markers, g, 0.05) {
                continue;
            }
            let csim = bins[bi].comp_sim(ds, g);
            let dsim = bins[bi].depth_sim(ds, g);
            let sc = if ds.has_depth_signal {
                0.60 * csim + 0.40 * dsim
            } else {
                csim
            };
            if sc > best_sc {
                best_sc = sc;
                best_bi = Some(bi);
            }
        }
        if let Some(bi) = best_bi {
            bins[bi].add_member(ds, markers, g);
            bins[bi].recompute_centroid(ds);
            assign_local[bi].push(loc);
        }
    }

    // One EM refinement pass over non-anchor contigs using stabilized centroids.
    let mut final_local: Vec<Vec<usize>> = anchors.iter().map(|&a| vec![a]).collect();
    let mut final_bins: Vec<BinCentroid> = anchors
        .iter()
        .map(|&a| BinCentroid::from_members(ds, markers, &[rem_nodes[a]], false))
        .collect();
    for bi in 0..k {
        final_bins[bi].c4 = bins[bi].c4.clone();
        final_bins[bi].c4_norm2 = bins[bi].c4_norm2;
        final_bins[bi].c4_noise = bins[bi].c4_noise;
        final_bins[bi].c5 = bins[bi].c5.clone();
        final_bins[bi].c5_norm2 = bins[bi].c5_norm2;
        final_bins[bi].c5_noise = bins[bi].c5_noise;
        final_bins[bi].w5_c = bins[bi].w5_c;
        final_bins[bi].c_depth_mean = bins[bi].c_depth_mean.clone();
        final_bins[bi].c_log_depth = bins[bi].c_log_depth.clone();
        final_bins[bi].c_hellinger = bins[bi].c_hellinger.clone();
        final_bins[bi].c_tot_log_depth = bins[bi].c_tot_log_depth;
    }

    for &loc in &ordered_local {
        if anchor_set[loc] {
            continue;
        }
        let g = rem_nodes[loc];
        let mut best_bi: Option<usize> = None;
        let mut best_sc = f32::NEG_INFINITY;
        for bi in 0..k {
            if !final_bins[bi].tracker.can_recruit(markers, g, 0.05) {
                continue;
            }
            let csim = final_bins[bi].comp_sim(ds, g);
            let dsim = final_bins[bi].depth_sim(ds, g);
            let sc = if ds.has_depth_signal {
                0.60 * csim + 0.40 * dsim
            } else {
                csim
            };
            if sc > best_sc {
                best_sc = sc;
                best_bi = Some(bi);
            }
        }
        if let Some(bi) = best_bi {
            final_bins[bi].add_member(ds, markers, g);
            final_local[bi].push(loc);
        }
    }

    final_local.retain(|v| !v.is_empty());
    Some(final_local)
}

/// Adaptive cosine-distance recruitment of remaining unbinned contigs into qualifying bins,
/// using per-bin adaptive similarity thresholds and strict marker/complete-seed protection.
fn adaptive_cosine_recruitment(
    ds: &FeatureDataset,
    markers: &MarkerIndex,
    bins: &mut [BinCentroid],
    assigned: &mut [bool],
) -> usize {
    let n = ds.n_contigs;
    let mut unbinned: Vec<usize> = (0..n)
        .filter(|&i| !assigned[i] && ds.valid_kmer[i])
        .collect();
    if unbinned.is_empty() || bins.is_empty() {
        return 0;
    }
    unbinned.sort_by(|&a, &b| ds.lengths[b].cmp(&ds.lengths[a]).then_with(|| a.cmp(&b)));

    let mut total_recruited = 0usize;
    let min_dsim = if ds.n_samples > 1 { 0.55f32 } else { 0.58f32 };
    let (thr_lo, thr_hi) = if ds.n_samples > 1 {
        (0.74f32, 0.90f32)
    } else {
        (0.84f32, 0.94f32)
    };

    for _pass in 0..2 {
        // Compute adaptive per-bin cosine similarity threshold: clamp(mean - 2*std, thr_lo, thr_hi).
        let mut bin_thr = vec![0.90f32; bins.len()];
        for (bi, b) in bins.iter().enumerate() {
            if b.members.len() <= 1 {
                bin_thr[bi] = if ds.n_samples > 1 { 0.86 } else { 0.92 };
                continue;
            }
            let mut mean = 0.0f64;
            let mut wsum = 0.0f64;
            for &cid in &b.members {
                let w = ds.lengths[cid] as f64;
                mean += w * (b.comp_sim(ds, cid) as f64);
                wsum += w;
            }
            mean /= wsum.max(1.0);
            let mut var = 0.0f64;
            for &cid in &b.members {
                let w = ds.lengths[cid] as f64;
                let diff = (b.comp_sim(ds, cid) as f64) - mean;
                var += w * diff * diff;
            }
            let sd = (var / wsum.max(1.0)).sqrt();
            bin_thr[bi] = ((mean - 2.0 * sd) as f32).clamp(thr_lo, thr_hi);
        }

        let mut dirty = vec![false; bins.len()];
        let mut added_this_pass = 0usize;

        for &cid in &unbinned {
            if assigned[cid] {
                continue;
            }
            let c_len = ds.lengths[cid];
            let c_has_mk = !markers.contig_markers[cid].is_empty();

            let mut best_bi: Option<usize> = None;
            let mut best_score = 0.0f32;
            let mut second_score = 0.0f32;

            for (bi, b) in bins.iter().enumerate() {
                // Fast depth prefilter.
                let dsim = b.depth_sim(ds, cid);
                if ds.has_depth_signal && dsim < min_dsim {
                    continue;
                }

                // Protect complete Stage 1 chromosomes during Stage 2 recruitment.
                if b.is_complete_chromosome(ds, markers) {
                    if !markers.is_empty() {
                        if c_has_mk {
                            let (au, ad) = b.tracker.preview_add(markers, cid);
                            if ad > 0 || au == 0 {
                                continue;
                            }
                        } else {
                            let cap = (b.seed_initial_bp / 20).min(200_000);
                            if c_len > 150_000 || b.recruited_unmarked_bp + c_len > cap {
                                continue;
                            }
                        }
                    } else {
                        let cap = (b.seed_initial_bp / 10).min(250_000);
                        if c_len > 200_000 || b.recruited_unmarked_bp + c_len > cap {
                            continue;
                        }
                    }
                } else if !b.tracker.can_recruit(markers, cid, 0.05) {
                    continue;
                }

                let csim = b.comp_sim(ds, cid);
                let req_c = if b.is_complete_chromosome(ds, markers) {
                    bin_thr[bi].max(0.94)
                } else {
                    bin_thr[bi]
                };
                if csim < req_c {
                    continue;
                }

                let sc = if ds.has_depth_signal {
                    0.62 * csim + 0.38 * dsim
                } else {
                    csim
                };
                if sc > best_score {
                    second_score = best_score;
                    best_score = sc;
                    best_bi = Some(bi);
                } else if sc > second_score {
                    second_score = sc;
                }
            }

            if let Some(bi) = best_bi {
                if second_score > 0.0 && (best_score - second_score) < 0.025 {
                    continue;
                }
                bins[bi].add_member(ds, markers, cid);
                dirty[bi] = true;
                assigned[cid] = true;
                added_this_pass += 1;
                total_recruited += 1;
            }
        }

        for (bi, &is_dirty) in dirty.iter().enumerate() {
            if is_dirty {
                bins[bi].recompute_centroid(ds);
            }
        }
        if added_this_pass == 0 {
            break;
        }
    }

    total_recruited
}
