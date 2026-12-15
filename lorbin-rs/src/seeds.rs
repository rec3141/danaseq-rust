//! Stage 1: Long-contig self-binning, chromosome seed extraction, and protected recruitment.
//! Complete or near-complete long-read chromosomes (>= 500 kb circular, >= 50% SCG completeness,
//! or distinct composition + coverage outside multi-chromosome eukaryotic clouds) immediately
//! anchor protected bins before Stage 2 clusters remaining fragmented contigs.

use crate::features::{dot_slice, FeatureDataset, TNF4_DIM, TNF5_DIM};
use crate::markers::{BinMarkerTracker, MarkerIndex};

/// Length-weighted composition and coverage centroid for a bin (used in Stage 1 & Stage 2).
#[derive(Clone)]
pub struct BinCentroid {
    pub members: Vec<usize>,
    pub total_bp: usize,
    pub c4: Vec<f32>,
    pub c4_norm2: f32,
    pub c4_noise: f32,
    pub c5: Vec<f32>,
    pub c5_norm2: f32,
    pub c5_noise: f32,
    pub w5_c: f32,
    pub c_depth_mean: Vec<f32>,
    pub c_log_depth: Vec<f32>,
    pub c_hellinger: Vec<f32>,
    pub c_tot_log_depth: f32,
    pub tracker: BinMarkerTracker,
    pub is_seed: bool,
    pub seed_initial_bp: usize,
    pub seed_initial_completeness: f64,
    pub recruited_unmarked_bp: usize,
}

impl BinCentroid {
    pub fn from_members(
        ds: &FeatureDataset,
        markers: &MarkerIndex,
        members: &[usize],
        is_seed: bool,
    ) -> Self {
        let tracker = BinMarkerTracker::from_members(markers, members);
        let init_comp = tracker.completeness();
        let total_bp: usize = members.iter().map(|&i| ds.lengths[i]).sum();
        let mut bc = Self {
            members: members.to_vec(),
            total_bp,
            c4: vec![0.0f32; TNF4_DIM],
            c4_norm2: 0.0,
            c4_noise: 0.0,
            c5: if ds.has_5mer {
                vec![0.0f32; TNF5_DIM]
            } else {
                Vec::new()
            },
            c5_norm2: 0.0,
            c5_noise: 0.0,
            w5_c: 0.0,
            c_depth_mean: vec![0.0f32; ds.n_samples],
            c_log_depth: vec![0.0f32; ds.n_samples],
            c_hellinger: vec![0.0f32; ds.n_samples],
            c_tot_log_depth: 0.0,
            tracker,
            is_seed,
            seed_initial_bp: total_bp,
            seed_initial_completeness: init_comp,
            recruited_unmarked_bp: 0,
        };
        bc.recompute_centroid(ds);
        bc
    }

    pub fn recompute_centroid(&mut self, ds: &FeatureDataset) {
        if self.members.is_empty() {
            return;
        }
        let mut s4 = vec![0.0f64; TNF4_DIM];
        let mut s5 = if ds.has_5mer {
            vec![0.0f64; TNF5_DIM]
        } else {
            Vec::new()
        };
        let mut w4_sum = 0.0f64;
        let mut w5_sum = 0.0f64;
        let mut w5_max = 0.0f32;

        let ns = ds.n_samples;
        let mut ld_sum = vec![0.0f64; ns];
        let mut dm_sum = vec![0.0f64; ns];
        let mut tld_sum = 0.0f64;

        for &cid in &self.members {
            let w = (ds.lengths[cid] as f64).max(1.0);
            w4_sum += w;
            let row4 = &ds.clr4[cid * TNF4_DIM..(cid + 1) * TNF4_DIM];
            for d in 0..TNF4_DIM {
                s4[d] += w * (row4[d] as f64);
            }
            if ds.has_5mer && ds.w5[cid] > 0.0 {
                let ww5 = w * (ds.w5[cid] as f64);
                w5_sum += ww5;
                if ds.w5[cid] > w5_max {
                    w5_max = ds.w5[cid];
                }
                let row5 = &ds.clr5[cid * TNF5_DIM..(cid + 1) * TNF5_DIM];
                for d in 0..TNF5_DIM {
                    s5[d] += ww5 * (row5[d] as f64);
                }
            }
            if ns > 0 {
                let off = cid * ns;
                for s in 0..ns {
                    ld_sum[s] += w * (ds.log_depth[off + s] as f64);
                    dm_sum[s] += w * (ds.depth_mean[off + s] as f64);
                }
                tld_sum += w * (ds.total_log_depth[cid] as f64);
            }
        }

        let inv_w4 = if w4_sum > 0.0 { 1.0 / w4_sum } else { 1.0 };
        for d in 0..TNF4_DIM {
            self.c4[d] = (s4[d] * inv_w4) as f32;
        }
        self.c4_norm2 = dot_slice(&self.c4, &self.c4);
        self.c4_noise = (TNF4_DIM as f32) / ((w4_sum as f32) + (TNF4_DIM as f32));

        if ds.has_5mer {
            if w5_sum > 0.0 {
                let inv_w5 = 1.0 / w5_sum;
                for d in 0..TNF5_DIM {
                    self.c5[d] = (s5[d] * inv_w5) as f32;
                }
                self.c5_norm2 = dot_slice(&self.c5, &self.c5);
                self.c5_noise = (TNF5_DIM as f32) / ((w5_sum as f32) + (TNF5_DIM as f32));
                self.w5_c = w5_max;
            } else {
                for v in &mut self.c5 {
                    *v = 0.0;
                }
                self.c5_norm2 = 0.0;
                self.c5_noise = 0.0;
                self.w5_c = 0.0;
            }
        }

        if ns > 0 && w4_sum > 0.0 {
            let inv_w = 1.0 / w4_sum;
            let mut mean_tot = 0.0f64;
            for s in 0..ns {
                let m = (dm_sum[s] * inv_w).max(0.0);
                self.c_depth_mean[s] = m as f32;
                self.c_log_depth[s] = (ld_sum[s] * inv_w) as f32;
                mean_tot += m;
            }
            self.c_tot_log_depth = (tld_sum * inv_w) as f32;
            if ns > 1 && mean_tot > 1e-9 {
                let inv_t = 1.0 / mean_tot;
                for s in 0..ns {
                    let m = (dm_sum[s] * inv_w).max(0.0);
                    self.c_hellinger[s] = (m * inv_t).sqrt() as f32;
                }
            }
        }
    }

    pub fn add_member(&mut self, ds: &FeatureDataset, markers: &MarkerIndex, cid: usize) {
        self.members.push(cid);
        self.total_bp += ds.lengths[cid];
        if markers.contig_markers[cid].is_empty() {
            self.recruited_unmarked_bp += ds.lengths[cid];
        }
        self.tracker.add_contig(markers, cid);
    }

    #[inline]
    pub fn comp_sim(&self, ds: &FeatureDataset, cid: usize) -> f32 {
        let c5_opt = if ds.has_5mer && !self.c5.is_empty() && self.w5_c > 0.0 {
            Some(self.c5.as_slice())
        } else {
            None
        };
        ds.comp_similarity_centroid(
            cid,
            &self.c4,
            self.c4_norm2,
            self.c4_noise,
            c5_opt,
            self.c5_norm2,
            self.c5_noise,
            self.w5_c,
        )
    }

    /// Length-stabilized Aitchison similarity between two bin centroids.
    #[inline]
    pub fn centroid_comp_sim(&self, other: &BinCentroid, has_5mer: bool) -> f32 {
        let d2_4 = (self.c4_norm2 + other.c4_norm2 - 2.0 * dot_slice(&self.c4, &other.c4)).max(0.0);
        let msd4 = d2_4 * (1.0 / (TNF4_DIM as f32));
        let var4 = 0.5 * (self.c4_norm2 + other.c4_norm2) * (1.0 / (TNF4_DIM as f32));
        let tau4 = 0.055 + 0.85 * (self.c4_noise + other.c4_noise) + 0.45 * var4;
        let sim4 = (-msd4 / tau4).exp();
        if has_5mer && !self.c5.is_empty() && !other.c5.is_empty() {
            let w = self.w5_c.min(other.w5_c);
            if w > 0.0 {
                let d2_5 = (self.c5_norm2 + other.c5_norm2 - 2.0 * dot_slice(&self.c5, &other.c5))
                    .max(0.0);
                let msd5 = d2_5 * (1.0 / (TNF5_DIM as f32));
                let var5 = 0.5 * (self.c5_norm2 + other.c5_norm2) * (1.0 / (TNF5_DIM as f32));
                let tau5 = 0.090 + 0.85 * (self.c5_noise + other.c5_noise) + 0.45 * var5;
                let sim5 = (-msd5 / tau5).exp();
                let alpha = 0.45 * w;
                return (1.0 - alpha) * sim4 + alpha * sim5;
            }
        }
        sim4
    }

    #[inline]
    pub fn depth_sim(&self, ds: &FeatureDataset, cid: usize) -> f32 {
        ds.depth_affinity_centroid(
            cid,
            &self.c_depth_mean,
            &self.c_log_depth,
            &self.c_hellinger,
            self.c_tot_log_depth,
        )
    }

    /// True if the initial Stage 1 seed contig is already a complete single-contig chromosome.
    #[inline]
    pub fn is_complete_chromosome(&self, ds: &FeatureDataset, markers: &MarkerIndex) -> bool {
        if !self.is_seed {
            return false;
        }
        let primary = self.members[0];
        if !markers.is_empty() {
            return (self.seed_initial_completeness >= 0.95 && self.seed_initial_bp >= 1_200_000)
                || (ds.is_circular[primary] && self.seed_initial_completeness >= 0.85);
        }
        ds.is_circular[primary] || self.seed_initial_bp >= 1_500_000
    }
}

pub struct SeedStageResult {
    pub seed_bins: Vec<BinCentroid>,
    /// Per-contig flag: true if assigned to a Stage 1 seed bin.
    pub assigned: Vec<bool>,
    pub n_initial_seeds: usize,
    pub n_recruited: usize,
}

/// Runs Stage 1: identifies high-confidence long-contig chromosome seeds (>= 500 kb) and
/// iteratively recruits non-conflicting companion contigs while protecting complete chromosomes.
pub fn extract_chromosome_seeds(
    ds: &FeatureDataset,
    markers: &MarkerIndex,
    enable_seeds: bool,
) -> SeedStageResult {
    let n = ds.n_contigs;
    if !enable_seeds || n == 0 {
        return SeedStageResult {
            seed_bins: Vec::new(),
            assigned: vec![false; n],
            n_initial_seeds: 0,
            n_recruited: 0,
        };
    }

    let mut long_500k: Vec<usize> = (0..n)
        .filter(|&i| ds.valid_kmer[i] && ds.lengths[i] >= 500_000)
        .collect();
    if long_500k.is_empty() {
        return SeedStageResult {
            seed_bins: Vec::new(),
            assigned: vec![false; n],
            n_initial_seeds: 0,
            n_recruited: 0,
        };
    }
    long_500k.sort_by(|&a, &b| ds.lengths[b].cmp(&ds.lengths[a]).then_with(|| a.cmp(&b)));

    let long_250k: Vec<usize> = (0..n)
        .filter(|&i| ds.valid_kmer[i] && ds.lengths[i] >= 250_000)
        .collect();

    let mut seed_bins: Vec<BinCentroid> = Vec::new();
    let mut assigned = vec![false; n];

    for &cid in &long_500k {
        let is_circ = ds.is_circular[cid];
        let qualifies = if is_circ {
            true
        } else if !markers.is_empty() {
            markers.contig_completeness(cid) >= 0.50
        } else {
            // Without markers, exclude multi-chromosome eukaryotic clouds (>= 2 sibling chromosomes
            // >= 250 kb with high composition and coverage similarity), while promoting distinct
            // >= 500 kb chromosomes and >= 1.5 Mb bacterial chromosomes.
            let mut siblings = 0usize;
            for &other in &long_250k {
                if other == cid {
                    continue;
                }
                if ds.depth_affinity(cid, other) >= 0.65 && ds.comp_similarity(cid, other) >= 0.85 {
                    siblings += 1;
                }
            }
            siblings == 0 || (ds.lengths[cid] >= 1_500_000 && siblings <= 1)
        };

        if !qualifies {
            continue;
        }

        // If markers exist and this >= 500 kb contig fits cleanly into an existing incomplete seed
        // with zero/low conflict and very high similarity (e.g. a 50/50 split chromosome), merge it.
        if !markers.is_empty() && !is_circ {
            let mut merged_into: Option<usize> = None;
            let mut best_score = 0.0f32;
            for (si, sb) in seed_bins.iter().enumerate() {
                if sb.is_complete_chromosome(ds, markers) {
                    continue;
                }
                if !sb.tracker.can_recruit(markers, cid, 0.05) {
                    continue;
                }
                let dsim = sb.depth_sim(ds, cid);
                if dsim < 0.65 {
                    continue;
                }
                let csim = sb.comp_sim(ds, cid);
                if csim >= 0.88 {
                    let sc = 0.65 * csim + 0.35 * dsim;
                    if sc > best_score {
                        best_score = sc;
                        merged_into = Some(si);
                    }
                }
            }
            if let Some(si) = merged_into {
                seed_bins[si].add_member(ds, markers, cid);
                seed_bins[si].recompute_centroid(ds);
                assigned[cid] = true;
                continue;
            }
        }

        seed_bins.push(BinCentroid::from_members(ds, markers, &[cid], true));
        assigned[cid] = true;
    }

    let n_initial_seeds = seed_bins.len();
    if n_initial_seeds == 0 {
        return SeedStageResult {
            seed_bins,
            assigned,
            n_initial_seeds: 0,
            n_recruited: 0,
        };
    }

    // Order remaining contigs by descending length so large companion contigs stabilize centroids first.
    let mut candidates: Vec<usize> = (0..n)
        .filter(|&i| !assigned[i] && ds.valid_kmer[i])
        .collect();
    candidates.sort_by(|&a, &b| ds.lengths[b].cmp(&ds.lengths[a]).then_with(|| a.cmp(&b)));

    let mut n_recruited = 0usize;
    let max_passes = 3usize;
    for _pass in 0..max_passes {
        let mut added_this_pass = 0usize;
        let mut dirty = vec![false; seed_bins.len()];

        for &cid in &candidates {
            if assigned[cid] {
                continue;
            }
            let c_len = ds.lengths[cid];
            let c_has_mk = !markers.contig_markers[cid].is_empty();

            let mut best_si: Option<usize> = None;
            let mut best_score = 0.0f32;
            let mut second_score = 0.0f32;

            for (si, sb) in seed_bins.iter().enumerate() {
                // Fast depth prefilter before computing 136/512-d cosine similarity.
                let dsim = sb.depth_sim(ds, cid);
                let complete = sb.is_complete_chromosome(ds, markers);
                let min_dsim = if complete {
                    if ds.n_samples > 1 { 0.65 } else { 0.78 }
                } else if ds.n_samples > 1 {
                    0.40
                } else {
                    0.42
                };
                if dsim < min_dsim {
                    continue;
                }

                if complete {
                    if !markers.is_empty() {
                        if c_has_mk {
                            // A complete chromosome only accepts marked contigs that fill
                            // missing markers with zero duplicates.
                            let (added_u, added_d) = sb.tracker.preview_add(markers, cid);
                            if added_d > 0 || added_u == 0 {
                                continue;
                            }
                        } else {
                            // Protect complete chromosomes from absorbing foreign unmarked clouds.
                            let cap = (sb.seed_initial_bp / 20).min(200_000);
                            if c_len > 150_000 || sb.recruited_unmarked_bp + c_len > cap {
                                continue;
                            }
                        }
                    } else {
                        let cap = (sb.seed_initial_bp / 10).min(300_000);
                        if c_len > 250_000 || sb.recruited_unmarked_bp + c_len > cap {
                            continue;
                        }
                    }
                } else if !sb.tracker.can_recruit(markers, cid, 0.05) {
                    continue;
                }

                let csim = sb.comp_sim(ds, cid);
                let passes = if complete {
                    if !markers.is_empty() && c_has_mk {
                        csim >= 0.88 && dsim >= 0.65
                    } else {
                        csim >= 0.94 && dsim >= min_dsim
                    }
                } else if !markers.is_empty() && c_has_mk {
                    // Partial chromosome seed recruiting a companion contig carrying new markers.
                    let (added_u, added_d) = sb.tracker.preview_add(markers, cid);
                    let bonus_ok = (added_u >= 1 && added_d == 0)
                        || (added_u >= 4 && added_d <= 3 && added_d * 4 <= added_u);
                    let min_c = if bonus_ok { 0.65 } else { 0.78 };
                    let min_j = if bonus_ok { 0.62 } else { 0.72 };
                    csim >= min_c && (0.65 * csim + 0.35 * dsim) >= min_j
                } else {
                    csim >= 0.82 && (0.65 * csim + 0.35 * dsim) >= 0.72
                };

                if !passes {
                    continue;
                }

                let score = 0.65 * csim + 0.35 * dsim;
                if score > best_score {
                    second_score = best_score;
                    best_score = score;
                    best_si = Some(si);
                } else if score > second_score {
                    second_score = score;
                }
            }

            if let Some(si) = best_si {
                // Require clear margin if two seeds compete closely for an unmarked contig.
                if second_score > 0.0 && (best_score - second_score) < 0.03 && !c_has_mk {
                    continue;
                }
                seed_bins[si].add_member(ds, markers, cid);
                dirty[si] = true;
                assigned[cid] = true;
                added_this_pass += 1;
                n_recruited += 1;
            }
        }

        for (si, &is_dirty) in dirty.iter().enumerate() {
            if is_dirty {
                seed_bins[si].recompute_centroid(ds);
            }
        }
        if added_this_pass == 0 {
            break;
        }
    }

    SeedStageResult {
        seed_bins,
        assigned,
        n_initial_seeds,
        n_recruited,
    }
}
