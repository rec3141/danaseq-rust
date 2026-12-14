//! Single-copy marker-gene sets (107 bacterial / 40 universal), marker-guided initial bin
//! count `K` estimation and seed selection, and post-EM marker-guided chimera splitting.

use crate::io::Dataset;
use crate::math::{
    depth_profile_similarity, estimate_nb_dispersion, multi_sample_ll_scale,
    multi_sample_log_likelihood, negbin_log_pmf, MULTI_VAR_MAX, MULTI_VAR_MIN, MULTI_VAR_PRIOR,
    MULTI_VAR_PRIOR_WEIGHT,
};
use crate::tnf::{centroid_merge_tnf_threshold, tnf_l2_dist, TNF_DIM};

use std::collections::{HashMap, HashSet};

/// Universal 40 prokaryotic single-copy marker accessions (PFAM / TIGR / COG aliases).
const UNIVERSAL_40_MARKERS: &[&str] = &[
    "PF00164", "PF00177", "PF00181", "PF00189", "PF00203", "PF00237", "PF00238", "PF00252",
    "PF00276", "PF00281", "PF00297", "PF00312", "PF00318", "PF00327", "PF00333", "PF00338",
    "PF00347", "PF00366", "PF00380", "PF00410", "PF00411", "PF00416", "PF00453", "PF00466",
    "PF00572", "PF00573", "PF00673", "PF00687", "PF00831", "PF00861", "PF01000", "PF01193",
    "PF01196", "PF01280", "PF01655", "PF01725", "PF03719", "PF03946", "PF03947", "PF04997",
    "TIGR00001", "TIGR00002", "TIGR00009", "TIGR00012", "TIGR00029", "TIGR00030", "TIGR00059",
    "TIGR00060", "TIGR00061", "TIGR00062", "TIGR00158", "TIGR00165", "TIGR00231", "TIGR00344",
    "TIGR00392", "TIGR00408", "TIGR00422", "TIGR00425", "TIGR00435", "TIGR00442", "TIGR00460",
    "TIGR00468", "TIGR00487", "TIGR00663", "TIGR00855", "TIGR00922", "TIGR00952", "TIGR00981",
    "TIGR01009", "TIGR01011", "TIGR01017", "TIGR01021", "TIGR01024", "TIGR01029", "TIGR01032",
    "TIGR01044", "TIGR01050", "TIGR01066", "TIGR01071", "TIGR01079",
    "COG0012", "COG0016", "COG0018", "COG0048", "COG0049", "COG0052", "COG0080", "COG0081",
    "COG0085", "COG0087", "COG0088", "COG0090", "COG0091", "COG0092", "COG0093", "COG0094",
    "COG0096", "COG0097", "COG0098", "COG0099", "COG0100", "COG0102", "COG0103", "COG0124",
    "COG0172", "COG0184", "COG0185", "COG0186", "COG0197", "COG0200", "COG0201", "COG0202",
    "COG0215", "COG0256", "COG0495", "COG0522", "COG0525", "COG0533", "COG0541", "COG0552",
];

/// Indexed marker annotations aligned to `Dataset` contig indices.
pub struct MarkerIndex {
    /// Distinct marker IDs per contig (sorted, deduplicated per contig).
    pub contig_markers: Vec<Vec<u16>>,
    /// Number of distinct marker IDs in the active index.
    pub n_markers: usize,
    /// Per-marker flag marking reliable single-copy markers (excluding same-contig paralogs).
    pub is_single_copy: Vec<bool>,
    /// Denominator used to estimate bin completeness percentage.
    pub expected_set_size: usize,
}

impl MarkerIndex {
    /// Builds a `MarkerIndex` aligned with `dataset`, respecting `-markerset` (`107` or `40`).
    pub fn build(
        dataset: &Dataset,
        raw_markers: &HashMap<String, Vec<String>>,
        markerset: usize,
    ) -> Self {
        let univ40: HashSet<&str> = UNIVERSAL_40_MARKERS.iter().copied().collect();

        // Check whether restricting to the universal 40 set preserves substantial marker coverage.
        let restrict_40 = if markerset == 40 {
            let mut matched = HashSet::new();
            for (cname, ms) in raw_markers {
                if dataset.name_to_idx.contains_key(cname) {
                    for m in ms {
                        if univ40.contains(m.as_str()) {
                            matched.insert(m.as_str());
                        }
                    }
                }
            }
            matched.len() >= 15
        } else {
            false
        };

        let mut name_to_id: HashMap<String, u16> = HashMap::new();
        let mut contig_markers: Vec<Vec<u16>> = vec![Vec::new(); dataset.len()];
        let mut total_contig_hits: Vec<usize> = Vec::new();
        let mut same_contig_dup_hits: Vec<usize> = Vec::new();

        // Iterate deterministically over dataset contigs.
        for (i, cname) in dataset.names.iter().enumerate() {
            if let Some(ms) = raw_markers.get(cname) {
                let mut counts: HashMap<u16, usize> = HashMap::new();
                for m in ms {
                    if restrict_40 && !univ40.contains(m.as_str()) {
                        continue;
                    }
                    let id = if let Some(&existing) = name_to_id.get(m) {
                        existing
                    } else {
                        let new_id = name_to_id.len() as u16;
                        name_to_id.insert(m.clone(), new_id);
                        total_contig_hits.push(0);
                        same_contig_dup_hits.push(0);
                        new_id
                    };
                    *counts.entry(id).or_insert(0) += 1;
                }
                let mut uniq: Vec<u16> = counts.keys().copied().collect();
                uniq.sort_unstable();
                for (&id, &cnt) in &counts {
                    total_contig_hits[id as usize] += 1;
                    if cnt > 1 {
                        same_contig_dup_hits[id as usize] += 1;
                    }
                }
                contig_markers[i] = uniq;
            }
        }

        let n_markers = name_to_id.len();
        let mut is_single_copy = vec![true; n_markers];

        if n_markers > 0 {
            let mut nonzero_counts: Vec<usize> =
                total_contig_hits.iter().copied().filter(|&c| c > 0).collect();
            nonzero_counts.sort_unstable();
            let p75 = if nonzero_counts.is_empty() {
                1
            } else {
                nonzero_counts[(nonzero_counts.len() * 3) / 4]
            };
            let upper_cap = ((p75 as f64) * 2.2).ceil().max(4.0) as usize;
            for m in 0..n_markers {
                let tot = total_contig_hits[m];
                let dup = same_contig_dup_hits[m];
                if tot == 0 {
                    is_single_copy[m] = false;
                } else if tot >= 5 && (dup as f64 / tot as f64) > 0.12 {
                    is_single_copy[m] = false;
                } else if n_markers >= 10 && tot > upper_cap {
                    is_single_copy[m] = false;
                }
            }
            if !is_single_copy.iter().any(|&x| x) {
                is_single_copy.fill(true);
            }
        }

        let n_sc = is_single_copy.iter().filter(|&&x| x).count();
        let expected_set_size = if markerset == 40 {
            40.min(n_sc.max(1))
        } else if n_sc >= 80 {
            107
        } else {
            n_sc.max(1)
        };

        Self {
            contig_markers,
            n_markers,
            is_single_copy,
            expected_set_size,
        }
    }

    /// Counts `(unique_single_copy_markers, duplicate_single_copy_occurrences)` for a set of contigs.
    pub fn bin_marker_stats(&self, contigs: &[usize]) -> (usize, usize) {
        if self.n_markers == 0 {
            return (0, 0);
        }
        let mut counts: HashMap<u16, usize> = HashMap::new();
        for &c in contigs {
            for &m in &self.contig_markers[c] {
                if self.is_single_copy[m as usize] {
                    *counts.entry(m).or_insert(0) += 1;
                }
            }
        }
        let uniq = counts.len();
        let mut dup = 0usize;
        for &cnt in counts.values() {
            if cnt > 1 {
                dup += cnt - 1;
            }
        }
        (uniq, dup)
    }

    /// Computes whether merging two bins would exceed safe single-copy duplication limits.
    pub fn merge_violates_markers(&self, contigs_a: &[usize], contigs_b: &[usize]) -> bool {
        if self.n_markers == 0 {
            return false;
        }
        let mut set_a: HashSet<u16> = HashSet::new();
        for &c in contigs_a {
            for &m in &self.contig_markers[c] {
                if self.is_single_copy[m as usize] {
                    set_a.insert(m);
                }
            }
        }
        if set_a.is_empty() {
            return false;
        }
        let mut set_b: HashSet<u16> = HashSet::new();
        let mut overlap = 0usize;
        for &c in contigs_b {
            for &m in &self.contig_markers[c] {
                if self.is_single_copy[m as usize] && set_b.insert(m) && set_a.contains(&m) {
                    overlap += 1;
                }
            }
        }
        if set_b.is_empty() {
            return false;
        }
        let union = set_a.len() + set_b.len() - overlap;
        overlap >= 2 && (overlap as f64 / union.max(1) as f64) > 0.08
    }

    /// Computes completeness percentage in `0.0..=100.0` for each bin.
    pub fn completeness_per_bin(&self, assignments: &[Option<usize>], n_bins: usize) -> Vec<f64> {
        let mut bins: Vec<Vec<usize>> = vec![Vec::new(); n_bins];
        for (i, &opt_b) in assignments.iter().enumerate() {
            if let Some(b) = opt_b {
                if b < n_bins {
                    bins[b].push(i);
                }
            }
        }
        let denom = self.expected_set_size.max(1) as f64;
        bins.iter()
            .map(|ctgs| {
                let (uniq, _) = self.bin_marker_stats(ctgs);
                (100.0 * (uniq as f64) / denom).min(100.0)
            })
            .collect()
    }
}

/// Estimates initial bin count `K` from the median single-copy marker count and selects
/// marker-bearing seed contigs carrying distinct copies of the primary marker, supplemented
/// by well-separated residual marker contigs from genomes missing the primary marker.
pub fn select_marker_seeds(dataset: &Dataset, markers: &MarkerIndex) -> (usize, Vec<usize>) {
    if markers.n_markers == 0 || dataset.is_empty() {
        return (0, Vec::new());
    }

    let mut marker_to_contigs: Vec<Vec<usize>> = vec![Vec::new(); markers.n_markers];
    for (i, ms) in markers.contig_markers.iter().enumerate() {
        for &m in ms {
            if markers.is_single_copy[m as usize] {
                marker_to_contigs[m as usize].push(i);
            }
        }
    }

    let mut all_counts: Vec<usize> = marker_to_contigs
        .iter()
        .map(|v| v.len())
        .filter(|&c| c > 0)
        .collect();
    if all_counts.is_empty() {
        return (0, Vec::new());
    }
    all_counts.sort_unstable();
    let p75 = all_counts[(all_counts.len() * 3) / 4];

    // Exclude ultra-rare domain-specific markers (<25% of P75) when estimating the primary median.
    let active_floor = ((p75 as f64) * 0.25).floor() as usize;
    let active_counts: Vec<usize> = all_counts
        .iter()
        .copied()
        .filter(|&c| c >= active_floor.max(1))
        .collect();
    let k_median = if active_counts.is_empty() {
        all_counts[all_counts.len() / 2]
    } else {
        active_counts[active_counts.len() / 2]
    };

    // Choose the single-copy marker whose contig count is closest to `k_median` (preferring
    // counts >= k_median up to 1.15 * k_median), breaking ties by total contig length + depth spread.
    let band_hi = ((k_median as f64) * 1.15).ceil() as usize;
    let mut best_marker = 0usize;
    let mut best_score = (usize::MAX, 0u64);
    for (m, ctgs) in marker_to_contigs.iter().enumerate() {
        let c = ctgs.len();
        if c == 0 {
            continue;
        }
        let dist = if c >= k_median && c <= band_hi {
            0usize
        } else {
            c.abs_diff(k_median) + 1
        };
        let total_len: u64 = ctgs.iter().map(|&i| dataset.lengths[i] as u64).sum();
        let depth_spread = marker_depth_spread(dataset, ctgs);
        let tie_metric = total_len.saturating_add((depth_spread * 1000.0) as u64);
        if dist < best_score.0 || (dist == best_score.0 && tie_metric > best_score.1) {
            best_score = (dist, tie_metric);
            best_marker = m;
        }
    }

    // Order primary marker contigs by descending length (tie-break by contig index) and
    // deduplicate near-identical split hits from the exact same genome.
    let mut primary = marker_to_contigs[best_marker].clone();
    primary.sort_by(|&a, &b| {
        dataset.lengths[b]
            .cmp(&dataset.lengths[a])
            .then_with(|| a.cmp(&b))
    });

    let mut seeds: Vec<usize> = Vec::with_capacity(primary.len() + 64);
    for &c in &primary {
        if !is_near_duplicate_seed(dataset, c, &seeds, 0.55) {
            seeds.push(c);
        }
    }

    // Residual marker seed expansion: rescue genomes missing the primary marker (including
    // archaea or fragmented genomes) when a multi-marker or long marker-bearing contig is
    // clearly separated from all existing seeds.
    let seed_cap = (((k_median as f64) * 1.35).ceil() as usize)
        .max(k_median + 24)
        .min(1200);
    let mut candidates: Vec<(usize, usize, usize)> = Vec::new();
    for (i, ms) in markers.contig_markers.iter().enumerate() {
        let sc_count = ms
            .iter()
            .filter(|&&m| markers.is_single_copy[m as usize])
            .count();
        if sc_count > 0 && (sc_count >= 2 || dataset.lengths[i] >= 5000) {
            candidates.push((sc_count, dataset.lengths[i], i));
        }
    }
    candidates.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| b.1.cmp(&a.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    for (_, _, c) in candidates {
        if seeds.len() >= seed_cap {
            break;
        }
        if !is_within_seed_neighborhood(dataset, c, &seeds) {
            seeds.push(c);
        }
    }

    (k_median, seeds)
}

fn marker_depth_spread(dataset: &Dataset, ctgs: &[usize]) -> f64 {
    if ctgs.len() < 2 || dataset.n_samples == 0 {
        return 0.0;
    }
    let mut min_d = f64::INFINITY;
    let mut max_d = f64::NEG_INFINITY;
    for &c in ctgs {
        let d = (1.0 + dataset.mean_depth[c] as f64).ln();
        if d < min_d {
            min_d = d;
        }
        if d > max_d {
            max_d = d;
        }
    }
    (max_d - min_d).max(0.0)
}

fn is_near_duplicate_seed(
    dataset: &Dataset,
    c: usize,
    seeds: &[usize],
    tnf_frac: f64,
) -> bool {
    let m = dataset.tnf_models[c];
    let tnf_lim = m.mu_intra * tnf_frac;
    let lc = dataset.log_depth_row(c);
    for &s in seeds {
        let dt = tnf_l2_dist(&dataset.tnf[c], &dataset.tnf[s]);
        if dt <= tnf_lim {
            if dataset.n_samples == 0 {
                return true;
            }
            let ls = dataset.log_depth_row(s);
            let (cos, rms) = depth_profile_similarity(lc, ls);
            if rms < 0.18 && (dataset.n_samples == 1 || cos > 0.98) {
                return true;
            }
        }
    }
    false
}

fn is_within_seed_neighborhood(dataset: &Dataset, c: usize, seeds: &[usize]) -> bool {
    let m = dataset.tnf_models[c];
    let tnf_lim = m.mu_intra + 3.0 * m.sigma_intra;
    let lc = dataset.log_depth_row(c);
    for &s in seeds {
        let dt = tnf_l2_dist(&dataset.tnf[c], &dataset.tnf[s]);
        if dt <= tnf_lim {
            if dataset.n_samples == 0 {
                return true;
            }
            let ls = dataset.log_depth_row(s);
            let (cos, rms) = depth_profile_similarity(lc, ls);
            if dataset.n_samples == 1 {
                if rms < 0.60 {
                    return true;
                }
            } else if rms < 0.55 && cos > 0.85 {
                return true;
            }
        }
    }
    false
}

/// Post-EM marker-guided chimera splitting: recursively splits any bin whose duplicate
/// single-copy marker rate exceeds `max_dup_rate` (default `0.25`) when a bimodal 2-component
/// TNF+depth EM split reduces contamination.
pub fn split_chimeric_bins(
    dataset: &Dataset,
    markers: &MarkerIndex,
    assignments: &mut [Option<usize>],
    n_bins: usize,
    max_dup_rate: f64,
) -> (usize, usize) {
    if markers.n_markers == 0 || n_bins == 0 {
        return (n_bins, 0);
    }

    let mut bins: Vec<Vec<usize>> = vec![Vec::new(); n_bins];
    for (i, &opt_b) in assignments.iter().enumerate() {
        if let Some(b) = opt_b {
            if b < n_bins {
                bins[b].push(i);
            }
        }
    }

    let mut queue: Vec<(Vec<usize>, usize)> = bins
        .into_iter()
        .filter(|v| !v.is_empty())
        .map(|v| (v, 0usize))
        .collect();
    let mut final_bins: Vec<Vec<usize>> = Vec::with_capacity(queue.len() + 32);
    let mut n_splits = 0usize;

    while let Some((ctgs, depth)) = queue.pop() {
        if depth >= 4 || ctgs.len() < 2 {
            final_bins.push(ctgs);
            continue;
        }
        let (uniq, dup) = markers.bin_marker_stats(&ctgs);
        let dup_rate = (dup as f64) / (uniq.max(1) as f64);
        if dup < 2 || dup_rate <= max_dup_rate {
            final_bins.push(ctgs);
            continue;
        }

        if let Some((b1, b2)) = try_bimodal_marker_split(dataset, markers, &ctgs, uniq, dup) {
            n_splits += 1;
            queue.push((b2, depth + 1));
            queue.push((b1, depth + 1));
        } else {
            final_bins.push(ctgs);
        }
    }

    // Sort bins deterministically by descending total bp (tie-break by first contig index).
    final_bins.sort_by(|a, b| {
        let bp_a: usize = a.iter().map(|&i| dataset.lengths[i]).sum();
        let bp_b: usize = b.iter().map(|&i| dataset.lengths[i]).sum();
        bp_b.cmp(&bp_a)
            .then_with(|| a.first().cmp(&b.first()))
    });

    assignments.fill(None);
    for (b_idx, ctgs) in final_bins.iter().enumerate() {
        for &c in ctgs {
            assignments[c] = Some(b_idx);
        }
    }

    (final_bins.len(), n_splits)
}

fn try_bimodal_marker_split(
    dataset: &Dataset,
    markers: &MarkerIndex,
    ctgs: &[usize],
    parent_uniq: usize,
    parent_dup: usize,
) -> Option<(Vec<usize>, Vec<usize>)> {
    // Group contigs in this bin by each duplicated single-copy marker.
    let mut m_to_ctgs: HashMap<u16, Vec<usize>> = HashMap::new();
    for &c in ctgs {
        for &m in &markers.contig_markers[c] {
            if markers.is_single_copy[m as usize] {
                m_to_ctgs.entry(m).or_default().push(c);
            }
        }
    }

    // Pick the pair of contigs sharing a duplicated marker with the strongest TNF+depth separation.
    let mut best_pair: Option<(usize, usize)> = None;
    let mut best_sep = 0.0f64;

    let mut dup_markers: Vec<u16> = m_to_ctgs
        .iter()
        .filter(|(_, v)| v.len() >= 2)
        .map(|(&m, _)| m)
        .collect();
    dup_markers.sort_unstable();

    for m in dup_markers {
        let mut v = m_to_ctgs[&m].clone();
        if v.len() > 64 {
            v.sort_by(|&a, &b| {
                dataset.lengths[b]
                    .cmp(&dataset.lengths[a])
                    .then_with(|| a.cmp(&b))
            });
            v.truncate(64);
        }
        for i in 0..v.len() {
            for j in (i + 1)..v.len() {
                let c1 = v[i];
                let c2 = v[j];
                let sep = pairwise_separation(dataset, c1, c2);
                let len_w = ((dataset.lengths[c1].min(dataset.lengths[c2]) as f64) + 1.0).ln();
                let score = sep * len_w;
                if score > best_sep {
                    best_sep = score;
                    best_pair = Some((c1, c2));
                }
            }
        }
    }

    let (seed_a, seed_b) = best_pair?;
    if pairwise_separation(dataset, seed_a, seed_b) < 0.75 {
        return None;
    }

    // Run 2-component local EM inside this bin.
    let mut cent_tnf = [dataset.tnf[seed_a], dataset.tnf[seed_b]];
    let s = dataset.n_samples;
    let mut cent_logd = [
        dataset.log_depth_row(seed_a).to_vec(),
        dataset.log_depth_row(seed_b).to_vec(),
    ];
    let mut cent_var = [vec![MULTI_VAR_PRIOR; s], vec![MULTI_VAR_PRIOR; s]];
    let mut cent_mean_raw = [
        if s == 1 { dataset.depths[seed_a] as f64 } else { 1.0 },
        if s == 1 { dataset.depths[seed_b] as f64 } else { 1.0 },
    ];
    let mut cent_r = [12.0f64, 12.0f64];
    let mut pi = [0.5f64, 0.5f64];
    let ll_scale = multi_sample_ll_scale(s);

    let mut resp_a = vec![0.5f64; ctgs.len()];
    for _iter in 0..15 {
        let mut log_norm = [0.0f64; 2];
        let mut inv_2v = [vec![0.0f32; s], vec![0.0f32; s]];
        if s >= 2 {
            for k in 0..2 {
                let mut ln_sum = 0.0f64;
                for j in 0..s {
                    let v = cent_var[k][j].clamp(MULTI_VAR_MIN, MULTI_VAR_MAX);
                    ln_sum += (2.0 * std::f64::consts::PI * v).ln();
                    inv_2v[k][j] = (0.5 / v) as f32;
                }
                log_norm[k] = -0.5 * ln_sum;
            }
        }

        let mut max_delta = 0.0f64;
        for (idx, &c) in ctgs.iter().enumerate() {
            let mut lls = [0.0f64; 2];
            for k in 0..2 {
                let d_tnf = tnf_l2_dist(&dataset.tnf[c], &cent_tnf[k]);
                let ll_tnf = dataset.tnf_models[c].intra_log_likelihood(d_tnf);
                let ll_ab = if s == 0 {
                    0.0
                } else if s == 1 {
                    negbin_log_pmf(dataset.depths[c] as f64, cent_mean_raw[k], cent_r[k])
                } else {
                    multi_sample_log_likelihood(
                        dataset.log_depth_row(c),
                        &cent_logd[k],
                        &inv_2v[k],
                        log_norm[k],
                        ll_scale,
                    )
                };
                lls[k] = pi[k].max(1e-6).ln() + ll_tnf + ll_ab;
            }
            let diff = (lls[1] - lls[0]).clamp(-60.0, 60.0);
            let new_ra = 1.0 / (1.0 + diff.exp());
            let delta = (new_ra - resp_a[idx]).abs();
            if delta > max_delta {
                max_delta = delta;
            }
            resp_a[idx] = new_ra;
        }

        // Length-weighted M-step.
        let mut w_sum = [0.0f64; 2];
        let mut tnf_acc = [[0.0f64; TNF_DIM]; 2];
        let mut logd_acc = [vec![0.0f64; s], vec![0.0f64; s]];
        let mut raw_acc = [0.0f64; 2];
        let mut raw_sq_acc = [0.0f64; 2];

        for (idx, &c) in ctgs.iter().enumerate() {
            let l = dataset.lengths[c] as f64;
            let r = [resp_a[idx], 1.0 - resp_a[idx]];
            for k in 0..2 {
                let w = l * r[k];
                w_sum[k] += w;
                for d in 0..TNF_DIM {
                    tnf_acc[k][d] += w * (dataset.tnf[c][d] as f64);
                }
                if s == 1 {
                    let v = dataset.depths[c] as f64;
                    raw_acc[k] += w * v;
                    raw_sq_acc[k] += w * v * v;
                } else if s >= 2 {
                    let ld = dataset.log_depth_row(c);
                    for j in 0..s {
                        logd_acc[k][j] += w * (ld[j] as f64);
                    }
                }
            }
        }
        if w_sum[0] < 1.0 || w_sum[1] < 1.0 {
            return None;
        }
        let tot_w = w_sum[0] + w_sum[1];
        for k in 0..2 {
            pi[k] = (w_sum[k] / tot_w).clamp(0.05, 0.95);
            for d in 0..TNF_DIM {
                cent_tnf[k][d] = (tnf_acc[k][d] / w_sum[k]) as f32;
            }
            if s == 1 {
                let mu = raw_acc[k] / w_sum[k];
                let var = (raw_sq_acc[k] / w_sum[k] - mu * mu).max(0.0);
                cent_mean_raw[k] = mu;
                cent_r[k] = estimate_nb_dispersion(mu, var);
            } else if s >= 2 {
                for j in 0..s {
                    cent_logd[k][j] = (logd_acc[k][j] / w_sum[k]) as f32;
                }
            }
        }
        if s >= 2 {
            let mut var_acc = [vec![0.0f64; s], vec![0.0f64; s]];
            for (idx, &c) in ctgs.iter().enumerate() {
                let l = dataset.lengths[c] as f64;
                let r = [resp_a[idx], 1.0 - resp_a[idx]];
                let ld = dataset.log_depth_row(c);
                for k in 0..2 {
                    let w = l * r[k];
                    for j in 0..s {
                        let d = (ld[j] - cent_logd[k][j]) as f64;
                        var_acc[k][j] += w * d * d;
                    }
                }
            }
            for k in 0..2 {
                for j in 0..s {
                    let emp = var_acc[k][j] / w_sum[k];
                    cent_var[k][j] = ((w_sum[k] * emp + MULTI_VAR_PRIOR_WEIGHT * MULTI_VAR_PRIOR)
                        / (w_sum[k] + MULTI_VAR_PRIOR_WEIGHT))
                        .clamp(MULTI_VAR_MIN, MULTI_VAR_MAX);
                }
            }
        }
        if max_delta < 1e-4 {
            break;
        }
    }

    let mut b1 = Vec::new();
    let mut b2 = Vec::new();
    for (idx, &c) in ctgs.iter().enumerate() {
        if resp_a[idx] >= 0.5 {
            b1.push(c);
        } else {
            b2.push(c);
        }
    }
    if b1.is_empty() || b2.is_empty() {
        return None;
    }

    // Verify bimodal centroid separation AND genuine contamination reduction.
    let d_tnf = tnf_l2_dist(&cent_tnf[0], &cent_tnf[1]);
    let tnf_thresh = centroid_merge_tnf_threshold(dataset.metric);
    let depth_sep = if s == 0 {
        0.0
    } else if s == 1 {
        ((1.0 + cent_mean_raw[0].max(0.0)).ln() - (1.0 + cent_mean_raw[1].max(0.0)).ln()).abs()
    } else {
        let (_, rms) = depth_profile_similarity(&cent_logd[0], &cent_logd[1]);
        rms
    };
    let bimodal = d_tnf >= 0.85 * tnf_thresh || depth_sep >= 0.30;
    if !bimodal {
        return None;
    }

    let (u1, d1) = markers.bin_marker_stats(&b1);
    let (u2, d2) = markers.bin_marker_stats(&b2);
    if d1 + d2 >= parent_dup {
        return None;
    }
    let parent_q = (parent_uniq as f64) - 5.0 * (parent_dup as f64);
    let child_q = ((u1 as f64) - 5.0 * (d1 as f64)) + ((u2 as f64) - 5.0 * (d2 as f64));
    if child_q <= parent_q + 1.0 {
        return None;
    }

    Some((b1, b2))
}

fn pairwise_separation(dataset: &Dataset, c1: usize, c2: usize) -> f64 {
    let dt = tnf_l2_dist(&dataset.tnf[c1], &dataset.tnf[c2]);
    let tnf_scale = 0.5 * (dataset.tnf_models[c1].mu_intra + dataset.tnf_models[c2].mu_intra);
    let tnf_ratio = dt / tnf_scale.max(1e-6);
    let depth_ratio = if dataset.n_samples == 0 {
        0.0
    } else {
        let (_, rms) = depth_profile_similarity(dataset.log_depth_row(c1), dataset.log_depth_row(c2));
        rms / 0.35
    };
    (tnf_ratio * tnf_ratio + depth_ratio * depth_ratio).sqrt()
}
