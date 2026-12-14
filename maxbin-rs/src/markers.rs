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

/// Canonical 40 universal prokaryotic single-copy marker genes (Ciccarelli/Sorek/MaxBin2
/// 40-COG set) with verified PFAM, TIGRFAM, and COG aliases per canonical gene.
///
/// Mapping all namespace aliases of the same universal gene to a single canonical ID (`0..40`)
/// prevents mixed-namespace marker files (e.g. Pfam + TIGRFAM + COG) from double-counting
/// the same gene in completeness estimates or missing cross-namespace duplicate contamination.
pub const UNIVERSAL_40_GROUPS: [&[&str]; 40] = [
    &["COG0012", "PF06071", "TIGR00092"],                             // ychF
    &["COG0016", "PF01409", "TIGR00468"],                             // pheS
    &["COG0018", "PF03485", "TIGR00456"],                             // argS
    &["COG0048", "PF00164", "TIGR00981"],                             // rpsL (uS12)
    &["COG0049", "PF00177", "TIGR01029"],                             // rpsG (uS7)
    &["COG0052", "PF00318", "TIGR01011"],                             // rpsB (uS2)
    &["COG0080", "PF03946", "PF00298"],                               // rplK (uL11)
    &["COG0081", "PF00687", "TIGR01169"],                             // rplA (uL1)
    &["COG0085", "PF04997", "PF04563", "TIGR02013", "TIGR03670"],     // rpoB
    &["COG0087", "PF00297"],                                          // rplC (uL3)
    &["COG0088", "PF00573", "TIGR03953"],                             // rplD (uL4)
    &["COG0090", "PF00181", "PF03947", "TIGR01171"],                  // rplB (uL2)
    &["COG0091", "PF00237", "TIGR01044"],                             // rplV (uL22)
    &["COG0092", "PF00189", "TIGR01009"],                             // rpsC (uS3)
    &["COG0093", "PF00238", "TIGR01067"],                             // rplN (uL14)
    &["COG0094", "PF00281", "PF00673"],                               // rplE (uL5)
    &["COG0096", "PF00410"],                                          // rpsH (uS8)
    &["COG0097", "PF00347"],                                          // rplF (uL6)
    &["COG0098", "PF00333", "PF03719", "TIGR01021"],                  // rpsE (uS5)
    &["COG0099", "PF00416"],                                          // rpsM (uS13)
    &["COG0100", "PF00411"],                                          // rpsK (uS11)
    &["COG0102", "PF00572", "TIGR01066"],                             // rplM (uL13)
    &["COG0103", "PF00380"],                                          // rpsI (uS9)
    &["COG0124", "TIGR00442"],                                        // hisS
    &["COG0172", "PF02403", "TIGR00414", "TIGR00415"],                // serS
    &["COG0184", "PF00312", "TIGR00952"],                             // rpsO (uS15)
    &["COG0185", "PF00203", "TIGR01050"],                             // rpsS (uS19)
    &["COG0186", "PF00366"],                                          // rpsQ (uS17)
    &["COG0197", "PF00252", "TIGR01164"],                             // rplP (uL16)
    &["COG0200", "PF00828", "TIGR01071"],                             // rplO (uL15)
    &["COG0201", "PF00344", "TIGR00967"],                             // secY
    &["COG0202", "PF01000", "PF01193", "TIGR02027"],                  // rpoA
    &["COG0215", "PF01406", "TIGR00435"],                             // cysS
    &["COG0256", "PF00861", "TIGR00060"],                             // rplR (uL18)
    &["COG0495", "PF13603", "TIGR00395", "TIGR00396"],                // leuS
    &["COG0522", "PF00163", "TIGR01017", "TIGR01018"],                // rpsD (uS4)
    &["COG0525", "TIGR00422"],                                        // valS
    &["COG0533", "TIGR00329", "TIGR03723"],                           // tsaD/kae1
    &["COG0541", "PF02978", "TIGR00959"],                             // ffh
    &["COG0552", "TIGR00064"],                                        // ftsY
];

/// Build lookup table mapping every PFAM/TIGR/COG alias in `UNIVERSAL_40_GROUPS` to its
/// canonical gene index `0..40`.
fn build_universal_40_map() -> HashMap<&'static str, usize> {
    let mut map = HashMap::with_capacity(128);
    for (gid, aliases) in UNIVERSAL_40_GROUPS.iter().enumerate() {
        for &acc in *aliases {
            map.insert(acc, gid);
        }
    }
    map
}

#[inline]
fn strip_accession_version(acc: &str) -> &str {
    acc.split('.').next().unwrap_or(acc)
}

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
        let univ40_map = build_universal_40_map();

        // Check whether restricting to the universal 40 set preserves substantial canonical gene coverage.
        let restrict_40 = if markerset == 40 {
            let mut matched_genes: HashSet<usize> = HashSet::new();
            for (cname, ms) in raw_markers {
                if dataset.name_to_idx.contains_key(cname) {
                    for m in ms {
                        if let Some(&gid) = univ40_map.get(strip_accession_version(m)) {
                            matched_genes.insert(gid);
                        }
                    }
                }
            }
            matched_genes.len() >= 15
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
                // Track canonical IDs seen on this contig and per-(canonical_id, raw_accession)
                // hit counts so cross-namespace aliases of the same gene on one contig collapse
                // to a single copy rather than triggering false same-contig paralog flags.
                let mut seen_ids: HashSet<u16> = HashSet::new();
                let mut raw_acc_counts: HashMap<(u16, &str), usize> = HashMap::new();
                for m in ms {
                    let base = strip_accession_version(m);
                    let univ_gid = univ40_map.get(base).copied();
                    if restrict_40 && univ_gid.is_none() {
                        continue;
                    }
                    let canonical_key: &str = if markerset == 40 {
                        if let Some(gid) = univ_gid {
                            UNIVERSAL_40_GROUPS[gid][0]
                        } else {
                            m.as_str()
                        }
                    } else {
                        m.as_str()
                    };
                    let id = if let Some(&existing) = name_to_id.get(canonical_key) {
                        existing
                    } else {
                        let new_id = name_to_id.len() as u16;
                        name_to_id.insert(canonical_key.to_string(), new_id);
                        total_contig_hits.push(0);
                        same_contig_dup_hits.push(0);
                        new_id
                    };
                    seen_ids.insert(id);
                    *raw_acc_counts.entry((id, base)).or_insert(0) += 1;
                }
                let mut uniq: Vec<u16> = seen_ids.into_iter().collect();
                uniq.sort_unstable();
                let mut dup_ids: HashSet<u16> = HashSet::new();
                for (&(id, _), &cnt) in &raw_acc_counts {
                    if cnt > 1 {
                        dup_ids.insert(id);
                    }
                }
                for &id in &uniq {
                    total_contig_hits[id as usize] += 1;
                    if dup_ids.contains(&id) {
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
