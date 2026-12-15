//! Taxonomy-aware iterative medoid density clustering with adaptive bimodal
//! valley threshold discovery, core consensus taxonomy for unclassified medoids,
//! and strict cross-domain/phylum/class conflict splitting.

use crate::rng::Rng;
use crate::taxonomy::{blend_tax_distance, is_deep_tax_conflict, TaxonTable, N_RANKS};
use std::collections::{BTreeMap, HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct ClusterConfig {
    pub seed: u64,
    pub threads: usize,
    pub tax_weight: f32,
    /// Radius in blended distance space for local medoid density wandering.
    pub medoid_radius: f32,
    /// Maximum hill-climbing steps per seed.
    pub max_wander_steps: usize,
    /// Upper bound on extracted cluster radius.
    pub max_radius: f32,
    /// Histogram bin width for valley detection.
    pub bin_width: f32,
}

impl Default for ClusterConfig {
    fn default() -> Self {
        Self {
            seed: 42,
            threads: 2,
            tax_weight: 0.35,
            medoid_radius: 0.05,
            max_wander_steps: 25,
            max_radius: 0.30,
            bin_width: 0.005,
        }
    }
}

pub struct ClusterStats {
    pub n_raw_clusters: usize,
    pub n_medoid_evals: usize,
    pub n_tax_splits: usize,
}

#[derive(Debug, Clone, Copy)]
struct ValleyEstimate {
    threshold: f32,
    valley_ratio: f32,
    found_valley: bool,
}

/// Compute taxonomy-blended cosine distances in `[0, 2]` from query `q_orig` to all `n` active contigs.
/// When `tax_weight <= 1e-6`, this reduces to pure feature cosine distance `1.0 - dot(q_vec, v_i)`.
fn compute_blended_distances(
    q_orig: usize,
    q_vec: &[f32],
    active_vecs: &[f32],
    active_ids: &[usize],
    n: usize,
    dim: usize,
    tax: &TaxonTable,
    tax_weight: f32,
    threads: usize,
    out: &mut [f32],
) {
    debug_assert_eq!(out.len(), n);
    let use_tax = tax_weight > 1e-6 && (tax.has_tax[q_orig] || tax.lineages[q_orig].ranks[0] != 0);
    let q_lin = &tax.lineages[q_orig];
    let q_has_tax = tax.has_tax[q_orig];
    let tax_dim = tax.tax_dim;
    let q_tax_emb: &[f32] = if use_tax && tax_dim > 0 && q_has_tax {
        &tax.embeddings[q_orig * tax_dim..(q_orig + 1) * tax_dim]
    } else {
        &[]
    };

    if n < 4096 || threads <= 1 {
        for i in 0..n {
            let v = &active_vecs[i * dim..(i + 1) * dim];
            let mut dot = 0.0f32;
            for j in 0..dim {
                dot += q_vec[j] * v[j];
            }
            let d_feat = (1.0 - dot).clamp(0.0, 2.0);
            out[i] = if use_tax {
                let s_orig = active_ids[i];
                let s_has = tax.has_tax[s_orig];
                let s_emb: &[f32] = if tax_dim > 0 && s_has {
                    &tax.embeddings[s_orig * tax_dim..(s_orig + 1) * tax_dim]
                } else {
                    &[]
                };
                blend_tax_distance(
                    d_feat,
                    q_lin,
                    q_has_tax,
                    q_tax_emb,
                    &tax.lineages[s_orig],
                    s_has,
                    s_emb,
                    tax_weight,
                )
            } else {
                d_feat
            };
        }
        return;
    }

    let n_threads = threads.min(n / 1024).max(1);
    let chunk = (n + n_threads - 1) / n_threads;
    std::thread::scope(|s| {
        for (t_idx, out_chunk) in out.chunks_mut(chunk).enumerate() {
            let start = t_idx * chunk;
            let len = out_chunk.len();
            let sub_vecs = &active_vecs[start * dim..(start + len) * dim];
            let sub_ids = &active_ids[start..start + len];
            s.spawn(move || {
                for i in 0..len {
                    let v = &sub_vecs[i * dim..(i + 1) * dim];
                    let mut dot = 0.0f32;
                    for j in 0..dim {
                        dot += q_vec[j] * v[j];
                    }
                    let d_feat = (1.0 - dot).clamp(0.0, 2.0);
                    out_chunk[i] = if use_tax {
                        let s_orig = sub_ids[i];
                        let s_has = tax.has_tax[s_orig];
                        let s_emb: &[f32] = if tax_dim > 0 && s_has {
                            &tax.embeddings[s_orig * tax_dim..(s_orig + 1) * tax_dim]
                        } else {
                            &[]
                        };
                        blend_tax_distance(
                            d_feat,
                            q_lin,
                            q_has_tax,
                            q_tax_emb,
                            &tax.lineages[s_orig],
                            s_has,
                            s_emb,
                            tax_weight,
                        )
                    } else {
                        d_feat
                    };
                }
            });
        }
    });
}

/// Compute length-weighted triangular-kernel local density within `radius`.
fn local_kde_and_neighbors(
    dists: &[f32],
    weights: &[f32],
    radius: f32,
    neighbors: &mut Vec<usize>,
) -> f32 {
    neighbors.clear();
    let inv_r = 1.0 / radius.max(1e-6);
    let mut kde = 0.0f32;
    for (i, &d) in dists.iter().enumerate() {
        if d <= radius {
            neighbors.push(i);
            kde += (1.0 - d * inv_r) * weights[i];
        }
    }
    kde
}

/// Estimate the bimodal valley threshold separating the intra-genome distance peak
/// from the inter-genome background.
fn find_valley_threshold(dists: &[f32], bin_width: f32, max_radius: f32) -> ValleyEstimate {
    let n_bins = ((max_radius / bin_width).ceil() as usize + 6).clamp(16, 120);
    let max_bin = ((max_radius / bin_width).floor() as usize).min(n_bins - 1);
    let mut hist = vec![0u32; n_bins];

    let inv_bw = 1.0 / bin_width;
    for &d in dists {
        let b = (d * inv_bw) as usize;
        if b < n_bins {
            hist[b] += 1;
        }
    }

    let mut shist = vec![0.0f32; n_bins];
    shist[0] = 0.85 * (hist[0] as f32) + 0.15 * (hist[1] as f32);
    for b in 1..(n_bins - 1) {
        shist[b] =
            0.15 * (hist[b - 1] as f32) + 0.70 * (hist[b] as f32) + 0.15 * (hist[b + 1] as f32);
    }
    shist[n_bins - 1] = 0.15 * (hist[n_bins - 2] as f32) + 0.85 * (hist[n_bins - 1] as f32);

    // Phase 1: locate intra-genome peak in [0, min(0.15, max_radius)].
    let peak_limit = ((0.15 * inv_bw) as usize)
        .min(max_bin.saturating_sub(2))
        .max(2);
    let mut peak_idx = 0usize;
    let mut peak_val = shist[0];
    for b in 1..=peak_limit {
        if shist[b] >= peak_val {
            peak_val = shist[b];
            peak_idx = b;
        } else if shist[b] < 0.65 * peak_val && peak_val >= 2.0 {
            break;
        }
    }

    if peak_val < 1.0 {
        return ValleyEstimate {
            threshold: bin_width * 2.0,
            valley_ratio: 0.0,
            found_valley: true,
        };
    }

    // Phase 2: scan right of peak for a clean empty gap or rising inter-genome valley.
    let mut min_idx = peak_idx + 1;
    let mut min_val = shist[min_idx.min(n_bins - 1)];
    let mut consecutive_zeros = 0usize;

    let min_gap_bin = ((0.08 * inv_bw) as usize).max(peak_idx + 2);
    for b in (peak_idx + 1)..=max_bin {
        if hist[b] == 0 {
            consecutive_zeros += 1;
            let req_zeros = if b < min_gap_bin { 4 } else { 3 };
            if consecutive_zeros >= req_zeros && b >= peak_idx + req_zeros {
                let cut_bin = b.saturating_sub(consecutive_zeros - 1);
                return ValleyEstimate {
                    threshold: ((cut_bin as f32) + 0.5) * bin_width,
                    valley_ratio: 0.0,
                    found_valley: true,
                };
            }
        } else {
            consecutive_zeros = 0;
        }

        if shist[b] < min_val {
            min_val = shist[b];
            min_idx = b;
        }

        let rose_significantly = shist[b] > min_val * 1.4 + 1.0
            && (b + 1 >= n_bins || shist[b + 1] >= min_val * 1.15 + 0.6);
        if rose_significantly && b >= min_idx + 1 {
            let ratio = (min_val / peak_val.max(1e-6)).min(1.0);
            let threshold = (((min_idx as f32) + 0.5) * bin_width).min(max_radius);
            return ValleyEstimate {
                threshold,
                valley_ratio: ratio,
                found_valley: true,
            };
        }
    }

    let ratio = (min_val / peak_val.max(1e-6)).min(1.0);
    let threshold = (((min_idx as f32) + 0.5) * bin_width).min(max_radius);
    ValleyEstimate {
        threshold,
        valley_ratio: ratio,
        found_valley: ratio <= 0.25,
    }
}

/// Compactly swap-remove extracted slots from active arrays.
fn remove_slots(
    to_remove: &mut Vec<usize>,
    active_vecs: &mut [f32],
    active_ids: &mut [usize],
    active_weights: &mut [f32],
    n_active: &mut usize,
    dim: usize,
) {
    to_remove.sort_unstable_by(|a, b| b.cmp(a));
    to_remove.dedup();
    for &slot in to_remove.iter() {
        let last = *n_active - 1;
        if slot != last {
            active_ids[slot] = active_ids[last];
            active_weights[slot] = active_weights[last];
            let dst_start = slot * dim;
            let src_start = last * dim;
            for j in 0..dim {
                active_vecs[dst_start + j] = active_vecs[src_start + j];
            }
        }
        *n_active -= 1;
    }
}

/// Run taxonomy-aware iterative medoid density clustering on unit-normalized
/// TNF+abundance embeddings paired with hierarchical taxonomy annotations.
pub fn cluster_tax_medoid(
    embeddings: &[f32],
    lengths: &[usize],
    n_contigs: usize,
    dim: usize,
    tax: &TaxonTable,
    cfg: &ClusterConfig,
) -> (Vec<Vec<usize>>, ClusterStats) {
    if n_contigs == 0 {
        return (
            Vec::new(),
            ClusterStats {
                n_raw_clusters: 0,
                n_medoid_evals: 0,
                n_tax_splits: 0,
            },
        );
    }

    let mut rng = Rng::seed_from_u64(cfg.seed);

    // Order seeds so longer contigs (>= 5 kb) are explored before shorter fragments,
    // shuffling within each tier to eliminate FASTA order bias.
    let mut long_ids: Vec<usize> = Vec::new();
    let mut short_ids: Vec<usize> = Vec::new();
    for i in 0..n_contigs {
        if lengths[i] >= 5000 {
            long_ids.push(i);
        } else {
            short_ids.push(i);
        }
    }
    rng.shuffle(&mut long_ids);
    rng.shuffle(&mut short_ids);
    let mut perm = Vec::with_capacity(n_contigs);
    perm.extend_from_slice(&long_ids);
    perm.extend_from_slice(&short_ids);

    let mut active_vecs = vec![0.0f32; n_contigs * dim];
    let mut active_ids = vec![0usize; n_contigs];
    let mut active_weights = vec![1.0f32; n_contigs];

    for (new_pos, &orig_id) in perm.iter().enumerate() {
        active_ids[new_pos] = orig_id;
        active_weights[new_pos] = ((lengths[orig_id] as f32) / 2000.0).ln_1p().clamp(0.5, 3.5);
        active_vecs[new_pos * dim..(new_pos + 1) * dim]
            .copy_from_slice(&embeddings[orig_id * dim..(orig_id + 1) * dim]);
    }

    let mut n_active = n_contigs;
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut dists = vec![0.0f32; n_contigs];
    let mut cand_dists = vec![0.0f32; n_contigs];
    let mut inner_neighbors: Vec<usize> = Vec::with_capacity(512);
    let mut cand_neighbors: Vec<usize> = Vec::with_capacity(512);
    let mut visited: HashSet<usize> = HashSet::with_capacity(64);
    let mut to_remove: Vec<usize> = Vec::with_capacity(1024);

    let mut max_valley_ratio = 0.10f32;
    let mut consecutive_rejects = 0usize;
    let mut n_medoid_evals = 0usize;
    let mut cursor = 0usize;

    while n_active > 0 {
        if n_active == 1 {
            clusters.push(vec![active_ids[0]]);
            break;
        }

        let seed_pos = if cursor < n_active {
            let p = cursor;
            cursor += 1;
            p
        } else {
            cursor = 0;
            rng.gen_range(n_active)
        };

        let mut best_pos = seed_pos;
        let q_vec = active_vecs[best_pos * dim..(best_pos + 1) * dim].to_vec();

        compute_blended_distances(
            active_ids[best_pos],
            &q_vec,
            &active_vecs,
            &active_ids,
            n_active,
            dim,
            tax,
            cfg.tax_weight,
            cfg.threads,
            &mut dists[..n_active],
        );
        n_medoid_evals += 1;

        let mut r_wander = cfg.medoid_radius;
        let mut best_kde = local_kde_and_neighbors(
            &dists[..n_active],
            &active_weights[..n_active],
            r_wander,
            &mut inner_neighbors,
        );
        if inner_neighbors.len() <= 2 {
            let wide_kde = local_kde_and_neighbors(
                &dists[..n_active],
                &active_weights[..n_active],
                r_wander * 2.0,
                &mut inner_neighbors,
            );
            if inner_neighbors.len() <= 2 {
                let mut members = Vec::with_capacity(inner_neighbors.len());
                to_remove.clear();
                let medoid_lin = &tax.lineages[active_ids[best_pos]];
                for &slot in &inner_neighbors {
                    if dists[slot] <= r_wander {
                        if slot != best_pos
                            && cfg.tax_weight > 1e-6
                            && is_deep_tax_conflict(medoid_lin, &tax.lineages[active_ids[slot]])
                        {
                            continue;
                        }
                        members.push(active_ids[slot]);
                        to_remove.push(slot);
                    }
                }
                if members.is_empty() {
                    members.push(active_ids[best_pos]);
                    to_remove.push(best_pos);
                }
                remove_slots(
                    &mut to_remove,
                    &mut active_vecs,
                    &mut active_ids,
                    &mut active_weights,
                    &mut n_active,
                    dim,
                );
                clusters.push(members);
                continue;
            }
            r_wander *= 2.0;
            best_kde = wide_kde;
        }

        // Hill-climb to the local KDE mode within r_wander.
        visited.clear();
        visited.insert(best_pos);
        let mut no_improve = 0usize;
        let mut steps = 0usize;

        while steps < cfg.max_wander_steps && no_improve < 8 && inner_neighbors.len() > 1 {
            let mut chosen = None;
            for _ in 0..8 {
                let c = inner_neighbors[rng.gen_range(inner_neighbors.len())];
                if !visited.contains(&c) {
                    chosen = Some(c);
                    break;
                }
            }
            let cand = match chosen {
                Some(c) => c,
                None => break,
            };
            visited.insert(cand);
            steps += 1;

            let c_vec = active_vecs[cand * dim..(cand + 1) * dim].to_vec();

            compute_blended_distances(
                active_ids[cand],
                &c_vec,
                &active_vecs,
                &active_ids,
                n_active,
                dim,
                tax,
                cfg.tax_weight,
                cfg.threads,
                &mut cand_dists[..n_active],
            );
            n_medoid_evals += 1;

            let cand_kde = local_kde_and_neighbors(
                &cand_dists[..n_active],
                &active_weights[..n_active],
                r_wander,
                &mut cand_neighbors,
            );
            if cand_kde > best_kde + 1e-4 {
                best_pos = cand;
                best_kde = cand_kde;
                std::mem::swap(&mut dists, &mut cand_dists);
                std::mem::swap(&mut inner_neighbors, &mut cand_neighbors);
                no_improve = 0;
            } else {
                no_improve += 1;
            }
        }

        let est = find_valley_threshold(&dists[..n_active], cfg.bin_width, cfg.max_radius);
        let accept = (est.found_valley && est.valley_ratio <= max_valley_ratio)
            || max_valley_ratio >= 0.55;

        if accept {
            let cut = if est.found_valley {
                est.threshold.min(cfg.max_radius)
            } else {
                est.threshold.min(0.10)
            };

            to_remove.clear();
            let mut members = Vec::new();
            let medoid_lin = &tax.lineages[active_ids[best_pos]];
            for slot in 0..n_active {
                if dists[slot] <= cut {
                    if slot != best_pos
                        && cfg.tax_weight > 1e-6
                        && is_deep_tax_conflict(medoid_lin, &tax.lineages[active_ids[slot]])
                    {
                        continue;
                    }
                    members.push(active_ids[slot]);
                    to_remove.push(slot);
                }
            }
            if members.is_empty() {
                members.push(active_ids[best_pos]);
                to_remove.push(best_pos);
            }
            remove_slots(
                &mut to_remove,
                &mut active_vecs,
                &mut active_ids,
                &mut active_weights,
                &mut n_active,
                dim,
            );
            clusters.push(members);
            consecutive_rejects = 0;
        } else {
            consecutive_rejects += 1;
            let patience = (n_active / 25).clamp(10, 40);
            if consecutive_rejects >= patience {
                max_valley_ratio = (max_valley_ratio + 0.05).min(0.70);
                consecutive_rejects = 0;
            }
        }
    }

    let n_raw = clusters.len();
    let (final_clusters, n_tax_splits) = if cfg.tax_weight > 1e-6 {
        split_taxonomic_conflicts(clusters, embeddings, lengths, dim, tax, cfg.tax_weight)
    } else {
        (clusters, 0)
    };

    (
        final_clusters,
        ClusterStats {
            n_raw_clusters: n_raw,
            n_medoid_evals,
            n_tax_splits,
        },
    )
}

/// Resolve chimeric clusters using three complementary hierarchical rules:
/// 1. Strict deep-clade separation at domain (`0`), phylum (`1`), and class (`2`).
/// 2. Genome-scale oversize prokaryotic chimera separation (`> 5.5 Mb` non-eukaryotic clusters
///    containing `>= 2` distinct clades of `>= 1.0 Mb` each at order/family/genus/species,
///    including single-contig complete chromosomes).
/// 3. Feature-verified separation on medium prokaryotic clusters (`1.5..5.5 Mb`) at
///    order/family/genus/species when TNF+abundance centroids and contig self-assignment
///    clearly separate the clades.
///
/// Unclassified contigs (missing rank `r`) are assigned to their nearest clade centroid
/// in TNF+abundance space when within that clade's feature radius; minor contigs carrying
/// a distinct conflicting taxon are placed into a residual group rather than contaminating
/// a pure major clade.
fn split_taxonomic_conflicts(
    clusters: Vec<Vec<usize>>,
    embeddings: &[f32],
    lengths: &[usize],
    dim: usize,
    tax: &TaxonTable,
    tax_weight: f32,
) -> (Vec<Vec<usize>>, usize) {
    let mut out: Vec<Vec<usize>> = Vec::with_capacity(clusters.len());
    let mut n_splits = 0usize;

    let mut queue = clusters;
    while let Some(cluster) = queue.pop() {
        if cluster.len() < 2 {
            out.push(cluster);
            continue;
        }
        let cluster_bp: usize = cluster.iter().map(|&c| lengths[c]).sum();
        if cluster_bp < 40_000 {
            out.push(cluster);
            continue;
        }

        // Detect pure-Eukaryota clusters so multi-chromosome eukaryotic genomes are not
        // split by prokaryotic genome-size heuristics (still allowing cross-domain splits).
        let is_euk_only = if let Some(euk_id) = tax.eukaryota_domain_id {
            let mut has_euk = false;
            let mut has_other = false;
            for &cid in &cluster {
                let d = tax.lineages[cid].ranks[0];
                if d == euk_id {
                    has_euk = true;
                } else if d != 0 {
                    has_other = true;
                }
            }
            has_euk && !has_other
        } else {
            false
        };

        let max_rank = if is_euk_only { 0 } else { N_RANKS - 1 };
        let mut chosen_partition: Option<(usize, HashMap<u32, usize>, usize)> = None;

        for rank in 0..=max_rank {
            let mut bp_by_tid: HashMap<u32, (usize, usize)> = HashMap::new();
            let mut classified_bp = 0usize;
            for &cid in &cluster {
                let tid = tax.lineages[cid].ranks[rank];
                if tid != 0 {
                    let e = bp_by_tid.entry(tid).or_insert((0, 0));
                    e.0 += lengths[cid];
                    e.1 += 1;
                    classified_bp += lengths[cid];
                }
            }
            if bp_by_tid.len() < 2 || classified_bp == 0 {
                continue;
            }

            if rank == 0 {
                let min_bp = (((classified_bp as f64) * 0.05) as usize).max(50_000);
                let mut major_tids: Vec<(u32, usize)> = bp_by_tid
                    .into_iter()
                    .filter(|&(_, (bp, _))| bp >= min_bp)
                    .map(|(tid, (bp, _))| (tid, bp))
                    .collect();
                if major_tids.len() >= 2 {
                    major_tids.sort_by(|a, b| b.1.cmp(&a.1));
                    let k = major_tids.len();
                    let map: HashMap<u32, usize> = major_tids
                        .into_iter()
                        .enumerate()
                        .map(|(g, (t, _))| (t, g))
                        .collect();
                    chosen_partition = Some((rank, map, k));
                    break;
                }
            } else if rank <= 2 {
                // Tier 1: Strict cross-phylum / cross-class guard.
                let min_bp = if cluster_bp >= 1_500_000 {
                    (((classified_bp as f64) * 0.12) as usize).max(200_000)
                } else if cluster_bp >= 400_000 {
                    (((classified_bp as f64) * 0.15) as usize).max(80_000)
                } else {
                    (((classified_bp as f64) * 0.15) as usize).max(10_000)
                };
                let mut major_tids: Vec<(u32, usize)> = bp_by_tid
                    .into_iter()
                    .filter(|&(_, (bp, cnt))| bp >= min_bp && (cnt >= 2 || bp >= 500_000))
                    .map(|(tid, (bp, _))| (tid, bp))
                    .collect();
                if major_tids.len() >= 2 {
                    major_tids.sort_by(|a, b| b.1.cmp(&a.1));
                    let k = major_tids.len();
                    let map: HashMap<u32, usize> = major_tids
                        .into_iter()
                        .enumerate()
                        .map(|(g, (t, _))| (t, g))
                        .collect();
                    chosen_partition = Some((rank, map, k));
                    break;
                }
            } else {
                // Tier 2A: Oversize prokaryotic mega-bin (> 5.5 Mb) with >= 2 genome-scale clades (>= 1.0 Mb).
                if cluster_bp >= 5_500_000 {
                    let mut major_tids: Vec<(u32, usize)> = bp_by_tid
                        .iter()
                        .filter(|&(_, &(bp, _))| bp >= 1_000_000)
                        .map(|(&tid, &(bp, _))| (tid, bp))
                        .collect();
                    if major_tids.len() >= 2 {
                        major_tids.sort_by(|a, b| b.1.cmp(&a.1));
                        let k = major_tids.len();
                        let map: HashMap<u32, usize> = major_tids
                            .into_iter()
                            .enumerate()
                            .map(|(g, (t, _))| (t, g))
                            .collect();
                        chosen_partition = Some((rank, map, k));
                        break;
                    }
                }

                // Tier 2B: Feature-verified chimera guard on medium prokaryotic bins (>= 1.5 Mb).
                if cluster_bp < 1_500_000 {
                    continue;
                }
                let min_bp_floor = if rank <= 4 { 400_000 } else { 600_000 };
                let min_clade_bp = (((classified_bp as f64) * 0.18) as usize).max(min_bp_floor);
                let mut major_tids: Vec<(u32, usize)> = bp_by_tid
                    .into_iter()
                    .filter(|&(_, (bp, cnt))| bp >= min_clade_bp && (cnt >= 2 || bp >= 1_000_000))
                    .map(|(tid, (bp, _))| (tid, bp))
                    .collect();
                if major_tids.len() < 2 {
                    continue;
                }
                major_tids.sort_by(|a, b| b.1.cmp(&a.1));
                major_tids.truncate(6);
                let m = major_tids.len();
                let tid_idx: HashMap<u32, usize> = major_tids
                    .iter()
                    .enumerate()
                    .map(|(i, &(t, _))| (t, i))
                    .collect();

                let mut taxon_members: Vec<Vec<usize>> = vec![Vec::new(); m];
                let mut centroids = vec![0.0f32; m * dim];
                for &cid in &cluster {
                    let tid = tax.lineages[cid].ranks[rank];
                    if let Some(&ti) = tid_idx.get(&tid) {
                        taxon_members[ti].push(cid);
                        let v = &embeddings[cid * dim..(cid + 1) * dim];
                        let c = &mut centroids[ti * dim..(ti + 1) * dim];
                        let w = ((lengths[cid] as f32) / 2000.0).ln_1p().max(0.5);
                        for j in 0..dim {
                            c[j] += w * v[j];
                        }
                    }
                }
                for ti in 0..m {
                    let c = &mut centroids[ti * dim..(ti + 1) * dim];
                    let n2: f32 = c.iter().map(|&x| x * x).sum();
                    if n2 > 1e-12 {
                        let inv = 1.0 / n2.sqrt();
                        for x in c.iter_mut() {
                            *x *= inv;
                        }
                    }
                }

                let (min_cent_dist, min_self_acc) = match rank {
                    3 => (0.035f32, 0.85f32),
                    4 => (0.040f32, 0.86f32),
                    5 => (0.050f32, 0.90f32),
                    _ => (0.070f32, 0.92f32),
                };

                let mut parent: Vec<usize> = (0..m).collect();
                fn find_root(p: &mut [usize], mut x: usize) -> usize {
                    while p[x] != x {
                        p[x] = p[p[x]];
                        x = p[x];
                    }
                    x
                }

                for a in 0..m {
                    for b in (a + 1)..m {
                        let ca = &centroids[a * dim..(a + 1) * dim];
                        let cb = &centroids[b * dim..(b + 1) * dim];
                        let mut dot_ab = 0.0f32;
                        for j in 0..dim {
                            dot_ab += ca[j] * cb[j];
                        }
                        let d_cent = (1.0 - dot_ab).clamp(0.0, 2.0);
                        let mut separable = false;
                        if d_cent >= min_cent_dist {
                            let mut correct = 0usize;
                            let mut total = 0usize;
                            for &cid in &taxon_members[a] {
                                let v = &embeddings[cid * dim..(cid + 1) * dim];
                                let (mut da, mut db) = (0.0f32, 0.0f32);
                                for j in 0..dim {
                                    da += v[j] * ca[j];
                                    db += v[j] * cb[j];
                                }
                                if da > db {
                                    correct += 1;
                                }
                                total += 1;
                            }
                            for &cid in &taxon_members[b] {
                                let v = &embeddings[cid * dim..(cid + 1) * dim];
                                let (mut da, mut db) = (0.0f32, 0.0f32);
                                for j in 0..dim {
                                    da += v[j] * ca[j];
                                    db += v[j] * cb[j];
                                }
                                if db > da {
                                    correct += 1;
                                }
                                total += 1;
                            }
                            let acc = (correct as f32) / (total.max(1) as f32);
                            if acc >= min_self_acc {
                                separable = true;
                            }
                        }
                        if !separable {
                            let ra = find_root(&mut parent, a);
                            let rb = find_root(&mut parent, b);
                            if ra != rb {
                                parent[rb] = ra;
                            }
                        }
                    }
                }

                let mut root_to_group: HashMap<usize, usize> = HashMap::new();
                let mut map: HashMap<u32, usize> = HashMap::new();
                for i in 0..m {
                    let r = find_root(&mut parent, i);
                    let next_g = root_to_group.len();
                    let g = *root_to_group.entry(r).or_insert(next_g);
                    map.insert(major_tids[i].0, g);
                }
                let k = root_to_group.len();
                if k >= 2 {
                    chosen_partition = Some((rank, map, k));
                    break;
                }
            }
        }

        let (rank, tid_to_group, k) = match chosen_partition {
            Some(x) => x,
            None => {
                out.push(cluster);
                continue;
            }
        };

        n_splits += 1;
        let tax_dim = tax.tax_dim;
        let mut groups: Vec<Vec<usize>> = vec![Vec::new(); k];
        let mut unclassified: Vec<usize> = Vec::new();
        let mut minor_conflict: Vec<usize> = Vec::new();
        let mut centroids = vec![0.0f32; k * dim];
        let mut tax_centroids = vec![0.0f32; k * tax_dim];

        for &cid in &cluster {
            let tid = tax.lineages[cid].ranks[rank];
            if let Some(&g) = tid_to_group.get(&tid) {
                groups[g].push(cid);
                let v = &embeddings[cid * dim..(cid + 1) * dim];
                let c = &mut centroids[g * dim..(g + 1) * dim];
                let w = ((lengths[cid] as f32) / 2000.0).ln_1p().max(0.5);
                for j in 0..dim {
                    c[j] += w * v[j];
                }
                if tax_dim > 0 && tax.has_tax[cid] {
                    let tv = &tax.embeddings[cid * tax_dim..(cid + 1) * tax_dim];
                    let tc = &mut tax_centroids[g * tax_dim..(g + 1) * tax_dim];
                    for j in 0..tax_dim {
                        tc[j] += w * tv[j];
                    }
                }
            } else if tid == 0 {
                unclassified.push(cid);
            } else {
                minor_conflict.push(cid);
            }
        }

        // L2-normalize each clade's TNF+abundance centroid and taxonomy embedding centroid.
        let mut max_assign_dist = vec![0.18f32; k];
        for g in 0..k {
            let c = &mut centroids[g * dim..(g + 1) * dim];
            let n2: f32 = c.iter().map(|&x| x * x).sum();
            if n2 > 1e-12 {
                let inv = 1.0 / n2.sqrt();
                for x in c.iter_mut() {
                    *x *= inv;
                }
            }
            if tax_dim > 0 {
                let tc = &mut tax_centroids[g * tax_dim..(g + 1) * tax_dim];
                let tn2: f32 = tc.iter().map(|&x| x * x).sum();
                if tn2 > 1e-12 {
                    let inv = 1.0 / tn2.sqrt();
                    for x in tc.iter_mut() {
                        *x *= inv;
                    }
                }
            }
            if groups[g].len() >= 3 {
                let c_ref = &centroids[g * dim..(g + 1) * dim];
                let mut intra: Vec<f32> = groups[g]
                    .iter()
                    .map(|&cid| {
                        let v = &embeddings[cid * dim..(cid + 1) * dim];
                        let mut dot = 0.0f32;
                        for j in 0..dim {
                            dot += v[j] * c_ref[j];
                        }
                        (1.0 - dot).clamp(0.0, 2.0)
                    })
                    .collect();
                intra.sort_by(|a, b| a.total_cmp(b));
                let p90 = intra[(intra.len() * 9 / 10).min(intra.len() - 1)];
                max_assign_dist[g] = (p90 * 1.6).clamp(0.10, 0.25);
            }
        }

        // Assign contigs missing rank `rank`: completely unclassified contigs use pure TNF+abundance
        // similarity; partial-lineage contigs blend TNF+abundance with taxonomy SVD similarity.
        let mut residual: Vec<usize> = Vec::new();
        let w_t = tax_weight.clamp(0.0, 0.5);
        for cid in unclassified {
            let v = &embeddings[cid * dim..(cid + 1) * dim];
            let use_tax_emb = tax_dim > 0 && tax.has_tax[cid];
            let tv = if use_tax_emb {
                &tax.embeddings[cid * tax_dim..(cid + 1) * tax_dim]
            } else {
                &[]
            };
            let mut best_g = 0usize;
            let mut best_score = f32::NEG_INFINITY;
            let mut best_feat_dot = 0.0f32;
            for g in 0..k {
                let c = &centroids[g * dim..(g + 1) * dim];
                let mut fdot = 0.0f32;
                for j in 0..dim {
                    fdot += v[j] * c[j];
                }
                let score = if use_tax_emb {
                    let tc = &tax_centroids[g * tax_dim..(g + 1) * tax_dim];
                    let mut tdot = 0.0f32;
                    for j in 0..tax_dim {
                        tdot += tv[j] * tc[j];
                    }
                    (1.0 - w_t) * fdot + w_t * tdot.clamp(0.0, 1.0)
                } else {
                    fdot
                };
                if score > best_score {
                    best_score = score;
                    best_feat_dot = fdot;
                    best_g = g;
                }
            }
            let d_best = (1.0 - best_feat_dot).clamp(0.0, 2.0);
            if d_best <= max_assign_dist[best_g] {
                groups[best_g].push(cid);
            } else {
                residual.push(cid);
            }
        }

        // Partition minor conflicting contigs by their taxon at `rank` so every contig is
        // preserved for downstream `--minfasta` filtering without forming chimeric residuals.
        for grp in groups {
            if !grp.is_empty() {
                queue.push(grp);
            }
        }

        let mut minor_by_tid: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for cid in minor_conflict {
            let tid = tax.lineages[cid].ranks[rank];
            minor_by_tid.entry(tid).or_default().push(cid);
        }
        for (_, sub) in minor_by_tid {
            let sub_bp: usize = sub.iter().map(|&c| lengths[c]).sum();
            if sub.len() < cluster.len() && sub.len() >= 2 && sub_bp >= 40_000 {
                queue.push(sub);
            } else if !sub.is_empty() {
                out.push(sub);
            }
        }

        // Preserve unassigned outlier contigs instead of discarding them by a hard-coded size floor.
        if !residual.is_empty() {
            let res_bp: usize = residual.iter().map(|&c| lengths[c]).sum();
            if residual.len() < cluster.len() && residual.len() >= 2 && res_bp >= 40_000 {
                queue.push(residual);
            } else {
                out.push(residual);
            }
        }
    }

    (out, n_splits)
}
