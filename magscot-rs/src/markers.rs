use std::collections::{BTreeMap, HashMap};

/// Single-copy marker weights across prokaryotic domains (e.g. Bacteria, Archaea).
/// Supports CheckM1 collocated marker sets and flat GTDBtk/MAGScoT profiles.
#[derive(Debug, Clone)]
pub struct MarkerModel {
    pub marker_to_id: HashMap<String, u16>,
    pub num_markers: usize,
    pub domain_names: Vec<String>,
    /// Per-domain marker weights summing to 1.0 across all sets in that domain.
    pub domain_weights: Vec<Vec<f64>>,
    pub bacteria_idx: Option<usize>,
}

/// CSR mapping from dense contig ID (`0..num_contigs`) to marker IDs (`u16`), preserving multiplicity.
#[derive(Debug, Clone)]
pub struct ContigMarkers {
    pub offsets: Vec<u32>,
    pub markers: Vec<u16>,
}

/// Completeness, contamination, and composite score for a bin on the `[0, 1]` fraction scale.
#[derive(Debug, Clone, Copy, Default)]
pub struct BinScore {
    pub domain_idx: u8,
    pub completeness: f64,
    pub contamination: f64,
    pub score: f64,
    pub q5: f64,
    pub unique_markers: u16,
    pub total_markers: u16,
}

impl MarkerModel {
    /// Builds marker weights from `domain -> Vec<collocated_set>`.
    /// Each collocated set contributes `1.0 / n_sets` equally divided across its members.
    pub fn from_marker_sets(sets_by_domain: &BTreeMap<String, Vec<Vec<String>>>) -> Self {
        let mut marker_to_id: HashMap<String, u16> = HashMap::new();
        let mut all_markers: Vec<String> = Vec::new();
        for sets in sets_by_domain.values() {
            for set in sets {
                for raw_m in set {
                    let m = normalize_marker_name(raw_m);
                    if !marker_to_id.contains_key(&m) {
                        let id = all_markers.len() as u16;
                        marker_to_id.insert(m.clone(), id);
                        all_markers.push(m);
                    }
                }
            }
        }
        let num_markers = all_markers.len();
        let mut domain_names = Vec::with_capacity(sets_by_domain.len());
        let mut domain_weights = Vec::with_capacity(sets_by_domain.len());
        let mut bacteria_idx = None;

        for (dom, sets) in sets_by_domain {
            if dom.eq_ignore_ascii_case("Bacteria") || dom.eq_ignore_ascii_case("bac120") {
                bacteria_idx = Some(domain_names.len());
            }
            domain_names.push(dom.clone());
            let mut weights = vec![0.0f64; num_markers];
            let n_sets = sets.len().max(1) as f64;
            for set in sets {
                let w = 1.0 / (n_sets * set.len().max(1) as f64);
                for raw_m in set {
                    let m = normalize_marker_name(raw_m);
                    if let Some(&id) = marker_to_id.get(&m) {
                        weights[id as usize] += w;
                    }
                }
            }
            domain_weights.push(weights);
        }

        Self {
            marker_to_id,
            num_markers,
            domain_names,
            domain_weights,
            bacteria_idx,
        }
    }

    /// Resolves a raw marker name (handling optional `.hmm`/`.HMM` or Pfam `.version` suffixes).
    pub fn lookup_marker(&self, raw: &str) -> Option<u16> {
        if let Some(&id) = self.marker_to_id.get(raw) {
            return Some(id);
        }
        let norm = normalize_marker_name(raw);
        if let Some(&id) = self.marker_to_id.get(&norm) {
            return Some(id);
        }
        None
    }

    /// Scores a contig slice using reusable scratch buffer `counts` (all zeros on entry and exit).
    pub fn score_contigs(
        &self,
        contigs: &[u32],
        contig_markers: &ContigMarkers,
        w_c: f64,
        w_x: f64,
        counts: &mut [u16],
        touched: &mut Vec<u16>,
    ) -> BinScore {
        if self.domain_weights.is_empty() {
            return BinScore::default();
        }

        touched.clear();
        for &cid in contigs {
            for &mid in contig_markers.markers_of(cid) {
                let slot = &mut counts[mid as usize];
                if *slot == 0 {
                    touched.push(mid);
                }
                *slot = slot.saturating_add(1);
            }
        }

        let sc = self.score_from_touched(counts, touched, w_c, w_x);

        for &mid in touched.iter() {
            counts[mid as usize] = 0;
        }
        touched.clear();
        sc
    }

    /// Scores a union of two sorted contig slices without allocating a merged vector.
    pub fn score_union_sorted(
        &self,
        a: &[u32],
        b: &[u32],
        contig_markers: &ContigMarkers,
        w_c: f64,
        w_x: f64,
        counts: &mut [u16],
        touched: &mut Vec<u16>,
    ) -> BinScore {
        if self.domain_weights.is_empty() {
            return BinScore::default();
        }

        touched.clear();
        let mut i = 0;
        let mut j = 0;
        while i < a.len() || j < b.len() {
            let cid = if i < a.len() && (j >= b.len() || a[i] < b[j]) {
                let c = a[i];
                i += 1;
                c
            } else if j < b.len() && (i >= a.len() || b[j] < a[i]) {
                let c = b[j];
                j += 1;
                c
            } else {
                let c = a[i];
                i += 1;
                j += 1;
                c
            };
            for &mid in contig_markers.markers_of(cid) {
                let slot = &mut counts[mid as usize];
                if *slot == 0 {
                    touched.push(mid);
                }
                *slot = slot.saturating_add(1);
            }
        }

        let sc = self.score_from_touched(counts, touched, w_c, w_x);

        for &mid in touched.iter() {
            counts[mid as usize] = 0;
        }
        touched.clear();
        sc
    }

    fn score_from_touched(
        &self,
        counts: &[u16],
        touched: &[u16],
        w_c: f64,
        w_x: f64,
    ) -> BinScore {
        let mut best_dom: usize = self.bacteria_idx.unwrap_or(0);
        let mut best_comp = -1.0f64;
        let mut best_cont = 0.0f64;
        let mut best_uniq: u16 = 0;
        let mut best_tot: u16 = 0;

        for (d_idx, wmap) in self.domain_weights.iter().enumerate() {
            let mut comp = 0.0f64;
            let mut cont = 0.0f64;
            let mut uniq: u16 = 0;
            let mut tot: u16 = 0;
            for &mid in touched {
                let w = wmap[mid as usize];
                if w > 0.0 {
                    let c = counts[mid as usize];
                    comp += w;
                    uniq = uniq.saturating_add(1);
                    tot = tot.saturating_add(c);
                    if c > 1 {
                        cont += w * ((c - 1) as f64);
                    }
                }
            }
            let is_bacteria = self.bacteria_idx == Some(d_idx);
            // Select domain by highest completeness; tie-break within 0.5% to Bacteria.
            if comp > best_comp + 0.005 || ((comp - best_comp).abs() <= 0.005 && is_bacteria) {
                best_dom = d_idx;
                best_comp = comp;
                best_cont = cont;
                best_uniq = uniq;
                best_tot = tot;
            }
        }

        if best_comp < 0.0 {
            best_comp = 0.0;
        }

        BinScore {
            domain_idx: best_dom as u8,
            completeness: best_comp,
            contamination: best_cont,
            score: w_c * best_comp - w_x * best_cont,
            q5: best_comp - 5.0 * best_cont,
            unique_markers: best_uniq,
            total_markers: best_tot,
        }
    }

    /// Greedily drops single contigs whose removal strictly increases `w_c * C - w_x * X`
    /// while maintaining `total_bp >= min_size_bp`. Returns `(dropped_count, updated_score)`.
    pub fn refine_contigs(
        &self,
        contigs: &mut Vec<u32>,
        contig_lengths: &[u32],
        contig_markers: &ContigMarkers,
        w_c: f64,
        w_x: f64,
        min_size_bp: u64,
        counts: &mut [u16],
        touched: &mut Vec<u16>,
    ) -> (usize, BinScore) {
        if self.domain_weights.is_empty() || contigs.len() <= 1 {
            let sc = self.score_contigs(contigs, contig_markers, w_c, w_x, counts, touched);
            return (0, sc);
        }

        let initial = self.score_contigs(contigs, contig_markers, w_c, w_x, counts, touched);
        let dom_idx = initial.domain_idx as usize;
        let wmap = &self.domain_weights[dom_idx];

        let mut total_bp: u64 = contigs.iter().map(|&c| contig_lengths[c as usize] as u64).sum();

        // Populate counts for the active bin.
        touched.clear();
        for &cid in contigs.iter() {
            for &mid in contig_markers.markers_of(cid) {
                let slot = &mut counts[mid as usize];
                if *slot == 0 {
                    touched.push(mid);
                }
                *slot = slot.saturating_add(1);
            }
        }

        // Track indices of marker-carrying contigs only; markerless contigs have zero delta.
        let mut marker_positions: Vec<usize> = contigs
            .iter()
            .enumerate()
            .filter_map(|(pos, &cid)| {
                let has_dom_marker = contig_markers
                    .markers_of(cid)
                    .iter()
                    .any(|&mid| wmap[mid as usize] > 0.0);
                if has_dom_marker {
                    Some(pos)
                } else {
                    None
                }
            })
            .collect();

        let mut removed = vec![false; contigs.len()];
        let mut dropped_count = 0usize;
        let mut local_counts: Vec<(u16, u16)> = Vec::new();

        loop {
            let mut best_pos: Option<usize> = None;
            let mut best_delta: f64 = 1e-9;
            let mut best_len: u32 = u32::MAX;

            for &pos in &marker_positions {
                if removed[pos] {
                    continue;
                }
                let cid = contigs[pos];
                let clen = contig_lengths[cid as usize];
                if total_bp.saturating_sub(clen as u64) < min_size_bp {
                    continue;
                }

                // Aggregate per-marker multiplicity on this single contig.
                local_counts.clear();
                for &mid in contig_markers.markers_of(cid) {
                    if wmap[mid as usize] <= 0.0 {
                        continue;
                    }
                    if let Some(entry) = local_counts.iter_mut().find(|e| e.0 == mid) {
                        entry.1 = entry.1.saturating_add(1);
                    } else {
                        local_counts.push((mid, 1));
                    }
                }

                let mut comp_loss = 0.0f64;
                let mut cont_gain = 0.0f64;
                for &(mid, k_c) in &local_counts {
                    let w = wmap[mid as usize];
                    let cur = counts[mid as usize];
                    let after = cur.saturating_sub(k_c);
                    if cur >= 1 && after == 0 {
                        comp_loss += w;
                    }
                    let old_excess = cur.saturating_sub(1);
                    let new_excess = after.saturating_sub(1);
                    if old_excess > new_excess {
                        cont_gain += w * ((old_excess - new_excess) as f64);
                    }
                }

                let delta = w_x * cont_gain - w_c * comp_loss;
                if delta > best_delta + 1e-12
                    || ((delta - best_delta).abs() <= 1e-12 && delta > 1e-9 && clen < best_len)
                {
                    best_delta = delta;
                    best_pos = Some(pos);
                    best_len = clen;
                }
            }

            let Some(drop_pos) = best_pos else {
                break;
            };

            removed[drop_pos] = true;
            dropped_count += 1;
            let cid = contigs[drop_pos];
            total_bp = total_bp.saturating_sub(contig_lengths[cid as usize] as u64);
            for &mid in contig_markers.markers_of(cid) {
                counts[mid as usize] = counts[mid as usize].saturating_sub(1);
            }
            // Compact active marker_positions lazily only when needed.
            marker_positions.retain(|&p| !removed[p]);
        }

        // Restore scratch buffer to all zeros.
        for &mid in touched.iter() {
            counts[mid as usize] = 0;
        }
        touched.clear();

        if dropped_count > 0 {
            let mut keep_idx = 0usize;
            for i in 0..contigs.len() {
                if !removed[i] {
                    contigs[keep_idx] = contigs[i];
                    keep_idx += 1;
                }
            }
            contigs.truncate(keep_idx);
        }

        let final_score = self.score_contigs(contigs, contig_markers, w_c, w_x, counts, touched);
        (dropped_count, final_score)
    }
}

/// Normalizes marker accessions by stripping `.hmm`/`.HMM` and Pfam `.version` suffixes.
pub fn normalize_marker_name(raw: &str) -> String {
    let trimmed = raw.trim();
    let stripped = trimmed
        .strip_suffix(".HMM")
        .or_else(|| trimmed.strip_suffix(".hmm"))
        .unwrap_or(trimmed);
    if stripped.starts_with("PF") {
        if let Some(dot) = stripped.find('.') {
            return stripped[..dot].to_owned();
        }
    }
    stripped.to_owned()
}

impl ContigMarkers {
    pub fn from_per_contig(num_contigs: usize, per_contig: Vec<Vec<u16>>) -> Self {
        let mut offsets = Vec::with_capacity(num_contigs + 1);
        let total: usize = per_contig.iter().map(|v| v.len()).sum();
        let mut markers = Vec::with_capacity(total);
        offsets.push(0);
        for ms in per_contig {
            markers.extend_from_slice(&ms);
            offsets.push(markers.len() as u32);
        }
        Self { offsets, markers }
    }

    #[inline]
    pub fn markers_of(&self, cid: u32) -> &[u16] {
        let start = self.offsets[cid as usize] as usize;
        let end = self.offsets[cid as usize + 1] as usize;
        &self.markers[start..end]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_model() -> MarkerModel {
        let mut sets = BTreeMap::new();
        // Bacteria: 2 sets -> {M1, M2} (each 0.25), {M3} (0.50).
        sets.insert(
            "Bacteria".to_string(),
            vec![
                vec!["PF00181.18".to_string(), "M2".to_string()],
                vec!["M3".to_string()],
            ],
        );
        // Archaea: 1 set -> {M4} (1.00).
        sets.insert("Archaea".to_string(), vec![vec!["M4.hmm".to_string()]]);
        MarkerModel::from_marker_sets(&sets)
    }

    #[test]
    fn test_domain_selection_and_scoring() {
        let model = sample_model();
        let m1 = model.lookup_marker("PF00181.18").unwrap();
        let m2 = model.lookup_marker("M2").unwrap();
        let m3 = model.lookup_marker("M3").unwrap();
        let m4 = model.lookup_marker("M4").unwrap();

        let cm = ContigMarkers::from_per_contig(3, vec![vec![m1, m3], vec![m1, m2], vec![m4]]);
        let mut counts = vec![0u16; model.num_markers];
        let mut touched = Vec::new();

        // Contigs 0 + 1: Bacteria C=1.0, X=0.25; MAGScoT (1, 0.5) => 0.875; Q5 => -0.25.
        let sc = model.score_contigs(&[0, 1], &cm, 1.0, 0.5, &mut counts, &mut touched);
        assert_eq!(model.domain_names[sc.domain_idx as usize], "Bacteria");
        assert!((sc.completeness - 1.0).abs() < 1e-9);
        assert!((sc.contamination - 0.25).abs() < 1e-9);
        assert!((sc.score - 0.875).abs() < 1e-9);
        assert!((sc.q5 - (-0.25)).abs() < 1e-9);
        assert!(counts.iter().all(|&c| c == 0));

        // Contig 2 only: Archaea C=1.0, X=0.0.
        let sc_arc = model.score_contigs(&[2], &cm, 1.0, 0.5, &mut counts, &mut touched);
        assert_eq!(model.domain_names[sc_arc.domain_idx as usize], "Archaea");
        assert!((sc_arc.completeness - 1.0).abs() < 1e-9);
        assert!((sc_arc.contamination - 0.0).abs() < 1e-9);
    }

    #[test]
    fn test_refine_drops_contaminating_contig() {
        let model = sample_model();
        let m1 = model.lookup_marker("PF00181").unwrap();
        let m2 = model.lookup_marker("M2").unwrap();
        let m3 = model.lookup_marker("M3").unwrap();

        // Contig 0: M1, M2; Contig 1: M3; Contig 2: duplicate M1 (pure contamination).
        let cm = ContigMarkers::from_per_contig(3, vec![vec![m1, m2], vec![m3], vec![m1]]);
        let lengths = vec![50_000, 50_000, 5_000];
        let mut contigs = vec![0, 1, 2];
        let mut counts = vec![0u16; model.num_markers];
        let mut touched = Vec::new();

        let (dropped, sc) = model.refine_contigs(
            &mut contigs,
            &lengths,
            &cm,
            1.0,
            0.5,
            0,
            &mut counts,
            &mut touched,
        );
        assert_eq!(dropped, 1);
        assert_eq!(contigs, vec![0, 1]);
        assert!((sc.completeness - 1.0).abs() < 1e-9);
        assert!((sc.contamination - 0.0).abs() < 1e-9);
        assert!(counts.iter().all(|&c| c == 0));
    }
}
