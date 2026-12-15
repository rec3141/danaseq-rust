//! VAMB iterative medoid density clustering with adaptive histogram-valley
//! threshold discovery, 32-byte-aligned AVX2+FMA cosine sweeps, exact
//! triangle-inequality wandering shortlists, and optional SCG marker splitting.

use crate::pool::{SyncMutPtr, WorkerPool};
use crate::rng::Rng;
use crate::simd::cosine_dist_batch;
use std::collections::{BTreeMap, HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct ClusterConfig {
    pub seed: u64,
    pub threads: usize,
    /// Radius in `0.5 * (1 - cos)` space for local medoid density wandering (VAMB default: 0.05).
    pub medoid_radius: f32,
    /// Maximum wandering evaluations per seed.
    pub max_wander_steps: usize,
    /// Upper bound on extracted cluster radius in `0.5 * (1 - cos)` space (VAMB default: 0.30).
    pub max_radius: f32,
    /// Histogram bin width in `0.5 * (1 - cos)` space (VAMB default: 0.005).
    pub bin_width: f32,
}

impl Default for ClusterConfig {
    fn default() -> Self {
        Self {
            seed: 42,
            threads: 4,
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
    pub n_marker_splits: usize,
}

#[derive(Debug, Clone, Copy)]
struct ValleyEstimate {
    threshold: f32,
    valley_ratio: f32,
    found_valley: bool,
}

/// 32-byte-aligned 8-float block for SIMD-friendly contiguous latent slabs.
#[repr(C, align(32))]
#[derive(Clone, Copy, Default)]
struct Aligned8([f32; 8]);

#[inline]
fn slab_as_f32(slab: &[Aligned8]) -> &[f32] {
    // SAFETY: `Aligned8` is `#[repr(C, align(32))]` wrapping `[f32; 8]` with no padding.
    unsafe { std::slice::from_raw_parts(slab.as_ptr() as *const f32, slab.len() * 8) }
}

#[inline]
fn slab_as_f32_mut(slab: &mut [Aligned8]) -> &mut [f32] {
    // SAFETY: `Aligned8` is `#[repr(C, align(32))]` wrapping `[f32; 8]` with no padding.
    unsafe { std::slice::from_raw_parts_mut(slab.as_mut_ptr() as *mut f32, slab.len() * 8) }
}

/// Compute cosine distances `0.5 * (1.0 - dot(query, v_i))` in `[0, 1]` from `query` to all `n`
/// contiguous padded unit vectors in `vecs` (row-major `n x stride`) via `pool`.
fn compute_cosine_distances(
    pool: &mut WorkerPool,
    query: &[f32],
    vecs: &[f32],
    n: usize,
    stride: usize,
    out: &mut [f32],
) {
    debug_assert_eq!(out.len(), n);
    if n < 2048 || pool.num_threads() <= 1 {
        cosine_dist_batch(query, vecs, stride, out);
        return;
    }

    let n_threads = pool.num_threads().min((n / 512).max(1));
    // Round chunk up to a multiple of 4 so every worker hits full 4-way AVX2 blocks.
    let raw_chunk = (n + n_threads - 1) / n_threads;
    let chunk = ((raw_chunk + 3) / 4) * 4;
    let out_ptr = SyncMutPtr::new(out.as_mut_ptr());

    pool.run(n_threads, |tid| {
        let start = tid * chunk;
        if start >= n {
            return;
        }
        let end = (start + chunk).min(n);
        let len = end - start;
        let sub_vecs = &vecs[start * stride..end * stride];
        // SAFETY: each worker writes strictly disjoint output range `[start..end]`.
        let sub_out = unsafe { std::slice::from_raw_parts_mut(out_ptr.as_ptr().add(start), len) };
        cosine_dist_batch(query, sub_vecs, stride, sub_out);
    });
}

/// Compute triangular-kernel local density within `radius` and collect neighbor slots.
fn local_kde_and_neighbors(dists: &[f32], radius: f32, neighbors: &mut Vec<usize>) -> f32 {
    neighbors.clear();
    let inv_r = 1.0 / radius.max(1e-6);
    let mut kde = 0.0f32;
    for (i, &d) in dists.iter().enumerate() {
        if d <= radius {
            neighbors.push(i);
            kde += 1.0 - d * inv_r;
        }
    }
    kde
}

/// Compute triangular-kernel local density within `radius` over a triangle-inequality
/// shortlist whose slot indices are strictly ascending.
fn local_kde_and_neighbors_short(
    short_dists: &[f32],
    short_slots: &[usize],
    radius: f32,
    neighbors: &mut Vec<usize>,
) -> f32 {
    neighbors.clear();
    let inv_r = 1.0 / radius.max(1e-6);
    let mut kde = 0.0f32;
    for (&d, &slot) in short_dists.iter().zip(short_slots.iter()) {
        if d <= radius {
            neighbors.push(slot);
            kde += 1.0 - d * inv_r;
        }
    }
    kde
}

/// Populate `short_slots` and contiguous 32-byte-aligned `short_slab` with all active
/// contigs within `r_short` of the current reference medoid.
fn build_shortlist(
    dists: &[f32],
    r_short: f32,
    active_slab: &[Aligned8],
    blocks_per_row: usize,
    short_slots: &mut Vec<usize>,
    short_slab: &mut Vec<Aligned8>,
) {
    short_slots.clear();
    short_slab.clear();
    for (slot, &d) in dists.iter().enumerate() {
        if d <= r_short {
            short_slots.push(slot);
            let off = slot * blocks_per_row;
            short_slab.extend_from_slice(&active_slab[off..off + blocks_per_row]);
        }
    }
}

/// Estimate the bimodal valley threshold between the intra-genome distance peak
/// and the inter-genome background distribution.
fn find_valley_threshold(dists: &[f32], bin_width: f32, max_radius: f32) -> ValleyEstimate {
    let n_bins = ((max_radius / bin_width).ceil() as usize + 6).min(256).max(16);
    let max_bin = ((max_radius / bin_width).floor() as usize).min(n_bins - 1);
    let mut hist = [0u32; 256];
    let mut shist = [0.0f32; 256];

    let inv_bw = 1.0 / bin_width;
    for &d in dists {
        let b = (d * inv_bw) as usize;
        if b < n_bins {
            hist[b] += 1;
        }
    }

    // Light 3-point smoothing damps single-bin shot noise while preserving valleys.
    shist[0] = 0.75 * (hist[0] as f32) + 0.25 * (hist[1] as f32);
    for b in 1..(n_bins - 1) {
        shist[b] =
            0.20 * (hist[b - 1] as f32) + 0.60 * (hist[b] as f32) + 0.20 * (hist[b + 1] as f32);
    }
    shist[n_bins - 1] = 0.25 * (hist[n_bins - 2] as f32) + 0.75 * (hist[n_bins - 1] as f32);

    // Phase 1: locate the intra-genome peak in the near range [0, min(0.15, max_radius)].
    let peak_limit = ((0.15 * inv_bw) as usize).min(max_bin.saturating_sub(3)).max(2);
    let mut peak_idx = 0usize;
    let mut peak_val = shist[0];
    for b in 1..=peak_limit {
        if shist[b] >= peak_val {
            peak_val = shist[b];
            peak_idx = b;
        } else if shist[b] < 0.60 * peak_val && peak_val >= 2.0 {
            break;
        }
    }

    if peak_val < 1.0 {
        return ValleyEstimate {
            threshold: bin_width * 3.0,
            valley_ratio: 0.0,
            found_valley: true,
        };
    }

    // Phase 2: scan right of peak for a genuine zero-gap or a clear trough followed
    // by a sustained rise into the inter-genome background.
    let mut min_idx = peak_idx + 1;
    let mut min_val = shist[min_idx.min(n_bins - 1)];
    let mut consecutive_zeros = 0usize;

    for b in (peak_idx + 1)..=max_bin {
        if hist[b] == 0 {
            consecutive_zeros += 1;
            if consecutive_zeros >= 6
                || (consecutive_zeros >= 4 && peak_val >= 12.0 && b >= peak_idx + 6)
            {
                let cut_bin = b.saturating_sub(consecutive_zeros / 2);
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

        let rise_target = (min_val * 1.8 + 2.0).max(min_val + 0.15 * peak_val);
        let rose_significantly = shist[b] > rise_target
            && (b + 1 >= n_bins || shist[b + 1] >= min_val * 1.4 + 1.2);
        if rose_significantly && b >= min_idx + 1 && min_val < 0.70 * peak_val {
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
        found_valley: ratio <= 0.30,
    }
}

/// Run VAMB iterative medoid density clustering on L2-normalized latent vectors.
/// Seeds are traversed from longest to shortest contig so dense genome cores are
/// extracted before isolated fringe contigs. Results are deterministic and identical
/// across thread counts.
pub fn cluster_medoid_density(
    embeddings: &[f32],
    contig_lengths: &[usize],
    n_contigs: usize,
    dim: usize,
    cfg: &ClusterConfig,
) -> (Vec<Vec<usize>>, ClusterStats) {
    if n_contigs == 0 {
        return (
            Vec::new(),
            ClusterStats {
                n_raw_clusters: 0,
                n_medoid_evals: 0,
                n_marker_splits: 0,
            },
        );
    }

    let mut rng = Rng::seed_from_u64(cfg.seed);
    let mut pool = WorkerPool::new(cfg.threads.max(1));

    // Pack unit latent vectors into a 32-byte-aligned contiguous slab padded to a multiple of 8.
    let blocks_per_row = (dim + 7) / 8;
    let stride = blocks_per_row * 8;
    let mut active_slab = vec![Aligned8::default(); n_contigs * blocks_per_row];
    {
        let flat = slab_as_f32_mut(&mut active_slab);
        for i in 0..n_contigs {
            let src = &embeddings[i * dim..(i + 1) * dim];
            flat[i * stride..i * stride + dim].copy_from_slice(src);
        }
    }

    let mut active_ids: Vec<usize> = (0..n_contigs).collect();
    let mut orig_to_slot: Vec<usize> = (0..n_contigs).collect();
    let mut n_active = n_contigs;

    // Prioritize longer contigs as seeds (with deterministic hash tie-break).
    let mut seed_keys: Vec<(usize, u64, usize)> = (0..n_contigs)
        .map(|i| (contig_lengths[i], rng.next_u64(), i))
        .collect();
    seed_keys.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    let seed_order: Vec<usize> = seed_keys.into_iter().map(|t| t.2).collect();
    let mut seed_cursor = 0usize;

    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut dists = vec![0.0f32; n_contigs];
    let mut cand_dists = vec![0.0f32; n_contigs];
    let mut query_buf = vec![0.0f32; stride];
    let mut inner_neighbors: Vec<usize> = Vec::with_capacity(512);
    let mut cand_neighbors: Vec<usize> = Vec::with_capacity(512);
    let mut short_slots: Vec<usize> = Vec::with_capacity(2048);
    let mut short_slab: Vec<Aligned8> = Vec::with_capacity(2048 * blocks_per_row);
    let mut short_dists: Vec<f32> = Vec::with_capacity(2048);
    let mut visited: HashSet<usize> = HashSet::with_capacity(64);
    let mut to_remove: Vec<usize> = Vec::with_capacity(1024);

    let mut max_valley_ratio = 0.10f32;
    let mut consecutive_rejects = 0usize;
    let mut n_medoid_evals = 0usize;

    while n_active > 0 {
        if n_active == 1 {
            clusters.push(vec![active_ids[0]]);
            break;
        }

        // Advance seed_cursor to the next unclustered contig in descending-length order.
        let mut seed_pos = usize::MAX;
        for _ in 0..2 {
            while seed_cursor < n_contigs {
                let slot = orig_to_slot[seed_order[seed_cursor]];
                seed_cursor += 1;
                if slot != usize::MAX {
                    seed_pos = slot;
                    break;
                }
            }
            if seed_pos != usize::MAX {
                break;
            }
            seed_cursor = 0;
        }
        if seed_pos == usize::MAX {
            seed_pos = 0;
        }

        // Evaluate initial seed over all active contigs.
        let mut best_pos = seed_pos;
        let mut ref_pos = seed_pos;
        {
            let active_f32 = slab_as_f32(&active_slab);
            query_buf.copy_from_slice(&active_f32[best_pos * stride..(best_pos + 1) * stride]);
            compute_cosine_distances(
                &mut pool,
                &query_buf,
                active_f32,
                n_active,
                stride,
                &mut dists[..n_active],
            );
        }
        n_medoid_evals += 1;

        let mut r_wander = cfg.medoid_radius;
        let mut best_kde =
            local_kde_and_neighbors(&dists[..n_active], r_wander, &mut inner_neighbors);
        if inner_neighbors.len() <= 2 {
            // Try stepping to the nearest other point within 3 * medoid_radius.
            let mut nn_slot = usize::MAX;
            let mut nn_dist = r_wander * 3.0;
            for (slot, &d) in dists[..n_active].iter().enumerate() {
                if slot != best_pos && d < nn_dist {
                    nn_dist = d;
                    nn_slot = slot;
                }
            }
            if nn_slot != usize::MAX {
                {
                    let active_f32 = slab_as_f32(&active_slab);
                    query_buf
                        .copy_from_slice(&active_f32[nn_slot * stride..(nn_slot + 1) * stride]);
                    compute_cosine_distances(
                        &mut pool,
                        &query_buf,
                        active_f32,
                        n_active,
                        stride,
                        &mut cand_dists[..n_active],
                    );
                }
                n_medoid_evals += 1;
                let nn_kde = local_kde_and_neighbors(
                    &cand_dists[..n_active],
                    r_wander * 2.0,
                    &mut cand_neighbors,
                );
                if cand_neighbors.len() > inner_neighbors.len() {
                    best_pos = nn_slot;
                    ref_pos = nn_slot;
                    best_kde = nn_kde;
                    r_wander *= 2.0;
                    std::mem::swap(&mut dists, &mut cand_dists);
                    std::mem::swap(&mut inner_neighbors, &mut cand_neighbors);
                }
            }
            // Truly isolated contig (no neighbor within 3 * medoid_radius): emit directly.
            if inner_neighbors.len() <= 2 && nn_slot == usize::MAX {
                to_remove.clear();
                to_remove.push(best_pos);
                let cid = active_ids[best_pos];
                remove_slots(
                    &mut to_remove,
                    &mut active_slab,
                    &mut active_ids,
                    &mut orig_to_slot,
                    &mut n_active,
                    blocks_per_row,
                );
                clusters.push(vec![cid]);
                continue;
            }
        }

        // Medoid wandering: hill-climb to the local KDE mode within r_wander.
        // Triangle inequality on the unit sphere guarantees that any neighbor within
        // r_wander of candidate `c` must lie within (sqrt(d(ref, c)) + sqrt(r_wander))^2
        // of `ref_pos`, allowing exact wandering over a compact L1-resident shortlist.
        visited.clear();
        visited.insert(best_pos);
        let mut no_improve = 0usize;
        let mut steps = 0usize;

        let use_shortlist = n_active > 512 && inner_neighbors.len() > 1 && cfg.max_wander_steps > 0;
        let r_short = if r_wander <= 0.06 { 0.35f32 } else { 0.50f32 };
        if use_shortlist {
            build_shortlist(
                &dists[..n_active],
                r_short,
                &active_slab,
                blocks_per_row,
                &mut short_slots,
                &mut short_slab,
            );
            if short_dists.len() < short_slots.len() {
                short_dists.resize(short_slots.len(), 0.0);
            }
        }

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

            let d_ref_cand = dists[cand];
            let req_r =
                ((d_ref_cand.max(0.0) + 1e-5).sqrt() + (r_wander + 1e-5).sqrt()).powi(2) + 1e-4;

            if use_shortlist && req_r <= r_short {
                let n_short = short_slots.len();
                {
                    let active_f32 = slab_as_f32(&active_slab);
                    query_buf.copy_from_slice(&active_f32[cand * stride..(cand + 1) * stride]);
                }
                let short_f32 = slab_as_f32(&short_slab);
                compute_cosine_distances(
                    &mut pool,
                    &query_buf,
                    short_f32,
                    n_short,
                    stride,
                    &mut short_dists[..n_short],
                );
                n_medoid_evals += 1;

                let cand_kde = local_kde_and_neighbors_short(
                    &short_dists[..n_short],
                    &short_slots,
                    r_wander,
                    &mut cand_neighbors,
                );
                if cand_kde > best_kde + 1e-4 {
                    best_pos = cand;
                    best_kde = cand_kde;
                    std::mem::swap(&mut inner_neighbors, &mut cand_neighbors);
                    no_improve = 0;
                } else {
                    no_improve += 1;
                }
            } else {
                {
                    let active_f32 = slab_as_f32(&active_slab);
                    query_buf.copy_from_slice(&active_f32[cand * stride..(cand + 1) * stride]);
                    compute_cosine_distances(
                        &mut pool,
                        &query_buf,
                        active_f32,
                        n_active,
                        stride,
                        &mut cand_dists[..n_active],
                    );
                }
                n_medoid_evals += 1;

                let cand_kde = local_kde_and_neighbors(
                    &cand_dists[..n_active],
                    r_wander,
                    &mut cand_neighbors,
                );
                if cand_kde > best_kde + 1e-4 {
                    best_pos = cand;
                    ref_pos = cand;
                    best_kde = cand_kde;
                    std::mem::swap(&mut dists, &mut cand_dists);
                    std::mem::swap(&mut inner_neighbors, &mut cand_neighbors);
                    no_improve = 0;
                    if use_shortlist {
                        build_shortlist(
                            &dists[..n_active],
                            r_short,
                            &active_slab,
                            blocks_per_row,
                            &mut short_slots,
                            &mut short_slab,
                        );
                        if short_dists.len() < short_slots.len() {
                            short_dists.resize(short_slots.len(), 0.0);
                        }
                    }
                } else {
                    no_improve += 1;
                }
            }
        }

        // Refresh full distance vector for the converged medoid when wandering moved off `ref_pos`.
        if best_pos != ref_pos {
            let active_f32 = slab_as_f32(&active_slab);
            query_buf.copy_from_slice(&active_f32[best_pos * stride..(best_pos + 1) * stride]);
            compute_cosine_distances(
                &mut pool,
                &query_buf,
                active_f32,
                n_active,
                stride,
                &mut dists[..n_active],
            );
        }

        // Estimate the bimodal valley radius from the converged medoid.
        let est = find_valley_threshold(&dists[..n_active], cfg.bin_width, cfg.max_radius);
        let accept = (est.found_valley && est.valley_ratio <= max_valley_ratio)
            || max_valley_ratio >= 0.55;

        if accept {
            let cut = if est.found_valley {
                est.threshold.min(cfg.max_radius)
            } else {
                est.threshold.min(0.18)
            };

            to_remove.clear();
            let mut members = Vec::new();
            for slot in 0..n_active {
                if dists[slot] <= cut {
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
                &mut active_slab,
                &mut active_ids,
                &mut orig_to_slot,
                &mut n_active,
                blocks_per_row,
            );
            clusters.push(members);
            consecutive_rejects = 0;
        } else {
            consecutive_rejects += 1;
            let patience = (n_active / 25).clamp(10, 40);
            if consecutive_rejects >= patience {
                max_valley_ratio = (max_valley_ratio + 0.05).min(0.60);
                consecutive_rejects = 0;
            }
        }
    }

    let n_raw = clusters.len();
    (
        clusters,
        ClusterStats {
            n_raw_clusters: n_raw,
            n_medoid_evals,
            n_marker_splits: 0,
        },
    )
}

/// Remove `slots` from the compact active buffer via descending swap-remove,
/// keeping `orig_to_slot` synchronized in O(1) per removed slot.
fn remove_slots(
    slots: &mut Vec<usize>,
    active_slab: &mut [Aligned8],
    active_ids: &mut [usize],
    orig_to_slot: &mut [usize],
    n_active: &mut usize,
    blocks_per_row: usize,
) {
    slots.sort_unstable_by(|a, b| b.cmp(a));
    slots.dedup();
    for &slot in slots.iter() {
        let removed_orig = active_ids[slot];
        orig_to_slot[removed_orig] = usize::MAX;
        let last = *n_active - 1;
        if slot < last {
            let moved_orig = active_ids[last];
            active_ids[slot] = moved_orig;
            orig_to_slot[moved_orig] = slot;
            let src_start = last * blocks_per_row;
            let dst_start = slot * blocks_per_row;
            active_slab.copy_within(src_start..src_start + blocks_per_row, dst_start);
        }
        *n_active -= 1;
    }
}

/// Optional SCG marker split pass: split bins with substantial single-copy marker
/// duplication using conflict-anchored spherical k-means in latent space.
pub fn split_clusters_with_markers(
    clusters: Vec<Vec<usize>>,
    embeddings: &[f32],
    dim: usize,
    contig_names: &[String],
    contig_lengths: &[usize],
    markers: &HashMap<String, Vec<String>>,
    min_bin_bp: usize,
) -> (Vec<Vec<usize>>, usize) {
    let mut out = Vec::with_capacity(clusters.len());
    let mut n_splits = 0usize;

    for cluster in clusters {
        let total_bp: usize = cluster.iter().map(|&i| contig_lengths[i]).sum();
        if total_bp < min_bin_bp || cluster.len() < 4 {
            out.push(cluster);
            continue;
        }

        let mut marker_to_contigs: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        for &cid in &cluster {
            if let Some(ms) = markers.get(&contig_names[cid]) {
                let mut seen: HashSet<&str> = HashSet::new();
                for m in ms {
                    if seen.insert(m.as_str()) {
                        marker_to_contigs.entry(m.as_str()).or_default().push(cid);
                    }
                }
            }
        }

        let unique_m = marker_to_contigs.len();
        let total_hits: usize = marker_to_contigs.values().map(|v| v.len()).sum();
        let dup_hits = total_hits.saturating_sub(unique_m);
        if unique_m < 10 || dup_hits < 4 || (dup_hits as f32) / (unique_m as f32) < 0.12 {
            out.push(cluster);
            continue;
        }

        let mut mults: Vec<usize> = marker_to_contigs.values().map(|v| v.len()).collect();
        mults.sort_unstable();
        let p90 = mults[(mults.len() * 9) / 10];
        let k = p90.clamp(2, 5);

        let mut dup_contigs: Vec<usize> = marker_to_contigs
            .values()
            .filter(|v| v.len() >= 2)
            .flat_map(|v| v.iter().copied())
            .collect();
        dup_contigs.sort_unstable();
        dup_contigs.dedup();
        if dup_contigs.len() < k {
            out.push(cluster);
            continue;
        }

        let mut best_pair = (usize::MAX, usize::MAX);
        let mut best_dist = -1.0f32;
        for cands in marker_to_contigs.values().filter(|v| v.len() >= 2) {
            for a in 0..cands.len() {
                for b in (a + 1)..cands.len() {
                    let pair = if cands[a] <= cands[b] {
                        (cands[a], cands[b])
                    } else {
                        (cands[b], cands[a])
                    };
                    let d = pair_cos_dist(embeddings, dim, pair.0, pair.1);
                    if d > best_dist || (d == best_dist && pair < best_pair) {
                        best_dist = d;
                        best_pair = pair;
                    }
                }
            }
        }
        let mut seeds = vec![best_pair.0, best_pair.1];
        while seeds.len() < k {
            let mut farthest = dup_contigs[0];
            let mut max_min_d = -1.0f32;
            for &c in &dup_contigs {
                if seeds.contains(&c) {
                    continue;
                }
                let min_d = seeds
                    .iter()
                    .map(|&s| pair_cos_dist(embeddings, dim, c, s))
                    .fold(f32::INFINITY, f32::min);
                if min_d > max_min_d {
                    max_min_d = min_d;
                    farthest = c;
                }
            }
            seeds.push(farthest);
        }

        let mut centroids: Vec<Vec<f32>> = seeds
            .iter()
            .map(|&s| embeddings[s * dim..(s + 1) * dim].to_vec())
            .collect();
        let mut assign = vec![0usize; cluster.len()];

        for _iter in 0..12 {
            for (idx, &cid) in cluster.iter().enumerate() {
                let v = &embeddings[cid * dim..(cid + 1) * dim];
                let mut best_k = 0usize;
                let mut best_dot = f32::NEG_INFINITY;
                for (ki, cent) in centroids.iter().enumerate() {
                    let mut dot = 0.0f32;
                    for j in 0..dim {
                        dot += v[j] * cent[j];
                    }
                    if dot > best_dot {
                        best_dot = dot;
                        best_k = ki;
                    }
                }
                assign[idx] = best_k;
            }
            for c in &mut centroids {
                c.fill(0.0);
            }
            for (idx, &cid) in cluster.iter().enumerate() {
                let ki = assign[idx];
                let w = (contig_lengths[cid] as f32).ln().max(1.0);
                let v = &embeddings[cid * dim..(cid + 1) * dim];
                for j in 0..dim {
                    centroids[ki][j] += w * v[j];
                }
            }
            for c in &mut centroids {
                let n2: f32 = c.iter().map(|&x| x * x).sum();
                if n2 > 1e-12 {
                    let inv = 1.0 / n2.sqrt();
                    for x in c.iter_mut() {
                        *x *= inv;
                    }
                }
            }
        }

        let mut parts: Vec<Vec<usize>> = (0..k).map(|_| Vec::new()).collect();
        for (idx, &cid) in cluster.iter().enumerate() {
            parts[assign[idx]].push(cid);
        }
        parts.retain(|p| !p.is_empty());

        let score_before = (unique_m as isize) - 5 * (dup_hits as isize);
        let score_after: isize = parts
            .iter()
            .map(|p| marker_score(p, contig_names, markers))
            .sum();

        if parts.len() >= 2 && score_after > score_before {
            n_splits += 1;
            out.extend(parts);
        } else {
            out.push(cluster);
        }
    }

    (out, n_splits)
}

fn marker_score(
    cluster: &[usize],
    contig_names: &[String],
    markers: &HashMap<String, Vec<String>>,
) -> isize {
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for &cid in cluster {
        if let Some(ms) = markers.get(&contig_names[cid]) {
            let mut seen: HashSet<&str> = HashSet::new();
            for m in ms {
                if seen.insert(m.as_str()) {
                    *counts.entry(m.as_str()).or_insert(0) += 1;
                }
            }
        }
    }
    let uniq = counts.len() as isize;
    let total: usize = counts.values().sum();
    let dup = (total.saturating_sub(counts.len())) as isize;
    uniq - 5 * dup
}

#[inline]
fn pair_cos_dist(embeddings: &[f32], dim: usize, a: usize, b: usize) -> f32 {
    let va = &embeddings[a * dim..(a + 1) * dim];
    let vb = &embeddings[b * dim..(b + 1) * dim];
    let mut dot = 0.0f32;
    for j in 0..dim {
        dot += va[j] * vb[j];
    }
    (0.5 * (1.0 - dot)).clamp(0.0, 1.0)
}
