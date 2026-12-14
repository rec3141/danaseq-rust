use std::collections::{BTreeMap, HashMap};

/// CheckM1 collocated marker weights across prokaryotic domains (e.g. Archaea, Bacteria).
#[derive(Debug, Clone)]
pub struct MarkerModel {
    pub marker_to_id: HashMap<String, u16>,
    pub num_markers: usize,
    pub domain_names: Vec<String>,
    /// Flat per-domain weight tables, each of length `num_markers`.
    pub domain_weights: Vec<Vec<f64>>,
    pub bacteria_idx: Option<usize>,
}

/// CSR mapping from dense contig ID (`0..num_contigs`) to marker IDs (`u16`), preserving multiplicity.
#[derive(Debug, Clone)]
pub struct ContigMarkers {
    pub offsets: Vec<u32>,
    pub markers: Vec<u16>,
}

#[derive(Debug, Clone, Copy)]
pub struct CheckmScore {
    pub domain_idx: u8,
    pub completeness: f64,
    pub contamination: f64,
    pub q5: f64,
    pub max_domain_completeness: f64,
}

impl MarkerModel {
    /// Builds exact CheckM1 collocated marker weights from `domain -> Vec<collocated_set>`.
    pub fn from_marker_sets(sets_by_domain: &BTreeMap<String, Vec<Vec<String>>>) -> Self {
        let mut marker_to_id: HashMap<String, u16> = HashMap::new();
        let mut all_markers: Vec<String> = Vec::new();
        for sets in sets_by_domain.values() {
            for set in sets {
                for m in set {
                    if !marker_to_id.contains_key(m) {
                        let id = all_markers.len() as u16;
                        marker_to_id.insert(m.clone(), id);
                        all_markers.push(m.clone());
                    }
                }
            }
        }
        let num_markers = all_markers.len();
        let mut domain_names = Vec::with_capacity(sets_by_domain.len());
        let mut domain_weights = Vec::with_capacity(sets_by_domain.len());
        let mut bacteria_idx = None;

        for (dom, sets) in sets_by_domain {
            if dom == "Bacteria" {
                bacteria_idx = Some(domain_names.len());
            }
            domain_names.push(dom.clone());
            let mut weights = vec![0.0f64; num_markers];
            let n_sets = sets.len().max(1) as f64;
            for set in sets {
                let w = 100.0 / (n_sets * set.len().max(1) as f64);
                for m in set {
                    if let Some(&id) = marker_to_id.get(m) {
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

    /// Scores a contig slice using reusable scratch buffer `counts` (must be all zeros on entry).
    /// Restores `counts` to all zeros before returning.
    pub fn score_contigs(
        &self,
        contigs: &[u32],
        contig_markers: &ContigMarkers,
        counts: &mut [u16],
        touched: &mut Vec<u16>,
    ) -> CheckmScore {
        if self.domain_weights.is_empty() {
            return CheckmScore {
                domain_idx: 0,
                completeness: 0.0,
                contamination: 0.0,
                q5: 0.0,
                max_domain_completeness: 0.0,
            };
        }

        touched.clear();
        for &cid in contigs {
            let start = contig_markers.offsets[cid as usize] as usize;
            let end = contig_markers.offsets[cid as usize + 1] as usize;
            for &mid in &contig_markers.markers[start..end] {
                let slot = &mut counts[mid as usize];
                if *slot == 0 {
                    touched.push(mid);
                }
                *slot = slot.saturating_add(1);
            }
        }

        let mut best_dom: usize = self.bacteria_idx.unwrap_or(0);
        let mut best_comp = -1.0f64;
        let mut best_cont = 0.0f64;
        let mut max_comp = 0.0f64;

        for (d_idx, wmap) in self.domain_weights.iter().enumerate() {
            let mut comp = 0.0f64;
            let mut cont = 0.0f64;
            for &mid in touched.iter() {
                let w = wmap[mid as usize];
                if w > 0.0 {
                    let c = counts[mid as usize];
                    comp += w;
                    if c > 1 {
                        cont += w * ((c - 1) as f64);
                    }
                }
            }
            if comp > max_comp {
                max_comp = comp;
            }
            let is_bacteria = self.bacteria_idx == Some(d_idx);
            // Prefer domain with higher completeness; tie-break within 0.5% to Bacteria.
            if comp > best_comp + 0.5 || ((comp - best_comp).abs() <= 0.5 && is_bacteria) {
                best_dom = d_idx;
                best_comp = comp;
                best_cont = cont;
            }
        }

        // Clear only touched entries so scoring stays O(markers_in_bin).
        for &mid in touched.iter() {
            counts[mid as usize] = 0;
        }
        touched.clear();

        if best_comp < 0.0 {
            best_comp = 0.0;
        }

        CheckmScore {
            domain_idx: best_dom as u8,
            completeness: best_comp,
            contamination: best_cont,
            q5: best_comp - 5.0 * best_cont,
            max_domain_completeness: max_comp,
        }
    }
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
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_checkm1_collocated_scoring() {
        let mut sets = BTreeMap::new();
        // Bacteria: 2 collocated sets: {M1, M2} (each 25%), {M3} (50%).
        sets.insert(
            "Bacteria".to_string(),
            vec![
                vec!["M1".to_string(), "M2".to_string()],
                vec!["M3".to_string()],
            ],
        );
        // Archaea: 1 set {M4} (100%).
        sets.insert("Archaea".to_string(), vec![vec!["M4".to_string()]]);

        let model = MarkerModel::from_marker_sets(&sets);
        let m1 = model.marker_to_id["M1"];
        let m2 = model.marker_to_id["M2"];
        let m3 = model.marker_to_id["M3"];
        let m4 = model.marker_to_id["M4"];

        let cm = ContigMarkers::from_per_contig(
            3,
            vec![vec![m1, m3], vec![m1, m2], vec![m4]],
        );

        let mut counts = vec![0u16; model.num_markers];
        let mut touched = Vec::new();

        // Contigs 0 + 1: M1 appears twice (+25% comp, +25% cont), M2 once (+25%), M3 once (+50%)
        // => Bacteria C = 100%, X = 25%, Q5 = -25.
        let sc = model.score_contigs(&[0, 1], &cm, &mut counts, &mut touched);
        assert_eq!(model.domain_names[sc.domain_idx as usize], "Bacteria");
        assert!((sc.completeness - 100.0).abs() < 1e-9);
        assert!((sc.contamination - 25.0).abs() < 1e-9);
        assert!((sc.q5 - (-25.0)).abs() < 1e-9);
        assert!(counts.iter().all(|&c| c == 0));

        // Contig 2 only: Archaea C = 100%, X = 0%, Q5 = 100.
        let sc2 = model.score_contigs(&[2], &cm, &mut counts, &mut touched);
        assert_eq!(model.domain_names[sc2.domain_idx as usize], "Archaea");
        assert!((sc2.completeness - 100.0).abs() < 1e-9);
        assert!((sc2.contamination - 0.0).abs() < 1e-9);
        assert!((sc2.q5 - 100.0).abs() < 1e-9);
    }
}
