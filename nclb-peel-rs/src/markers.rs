use std::collections::{BTreeMap, HashMap};

pub const DEFAULT_MARKER_SETS_JSON: &str = include_str!("default_marker_sets.json");

/// CheckM1 collocated marker weights across prokaryotic domains (Archaea, Bacteria).
#[derive(Debug, Clone)]
pub struct MarkerModel {
    pub marker_to_id: HashMap<String, u16>,
    pub id_to_marker: Vec<String>,
    pub num_markers: usize,
    #[allow(dead_code)]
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

/// Reusable scratch buffers for O(markers_in_bin) scoring without heap allocations.
#[derive(Debug, Clone)]
pub struct MarkerScratch {
    pub counts: Vec<u16>,
    pub touched: Vec<u16>,
}

impl MarkerScratch {
    pub fn new(num_markers: usize) -> Self {
        Self {
            counts: vec![0u16; num_markers],
            touched: Vec::with_capacity(256),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CheckmScore {
    pub domain_idx: usize,
    pub completeness: f64,
    pub contamination: f64,
    pub q5: f64,
    pub n_unique: usize,
    pub n_total: usize,
    pub n_duplicated: usize,
}

impl MarkerModel {
    /// Builds exact CheckM1 collocated marker weights from `domain -> Vec<collocated_set>`.
    pub fn from_marker_sets(sets_by_domain: &BTreeMap<String, Vec<Vec<String>>>) -> Self {
        let mut marker_to_id: HashMap<String, u16> = HashMap::new();
        let mut id_to_marker: Vec<String> = Vec::new();
        for sets in sets_by_domain.values() {
            for set in sets {
                for m in set {
                    if !marker_to_id.contains_key(m) {
                        let id = id_to_marker.len() as u16;
                        marker_to_id.insert(m.clone(), id);
                        id_to_marker.push(m.clone());
                    }
                }
            }
        }
        let num_markers = id_to_marker.len();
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
            id_to_marker,
            num_markers,
            domain_names,
            domain_weights,
            bacteria_idx,
        }
    }

    /// Returns whether marker `mid` belongs to `domain_idx`.
    #[inline]
    pub fn marker_in_domain(&self, domain_idx: usize, mid: u16) -> bool {
        self.domain_weights
            .get(domain_idx)
            .and_then(|w| w.get(mid as usize))
            .map_or(false, |&v| v > 0.0)
    }

    /// Scores a contig slice using reusable scratch buffers, restoring `counts` to zero on return.
    pub fn score_contigs(
        &self,
        contigs: &[u32],
        contig_markers: &ContigMarkers,
        scratch: &mut MarkerScratch,
    ) -> CheckmScore {
        if self.domain_weights.is_empty() {
            return CheckmScore {
                domain_idx: 0,
                completeness: 0.0,
                contamination: 0.0,
                q5: 0.0,
                n_unique: 0,
                n_total: 0,
                n_duplicated: 0,
            };
        }

        scratch.touched.clear();
        for &cid in contigs {
            let ms = contig_markers.slice(cid);
            for &mid in ms {
                let slot = &mut scratch.counts[mid as usize];
                if *slot == 0 {
                    scratch.touched.push(mid);
                }
                *slot = slot.saturating_add(1);
            }
        }

        let mut best_dom = self.bacteria_idx.unwrap_or(0);
        let mut best_comp = -1.0f64;
        let mut best_cont = 0.0f64;
        let mut best_uniq = 0usize;
        let mut best_tot = 0usize;
        let mut best_dups = 0usize;

        for (d_idx, wmap) in self.domain_weights.iter().enumerate() {
            let mut comp = 0.0f64;
            let mut cont = 0.0f64;
            let mut uniq = 0usize;
            let mut tot = 0usize;
            let mut dups = 0usize;
            for &mid in scratch.touched.iter() {
                let w = wmap[mid as usize];
                if w > 0.0 {
                    let c = scratch.counts[mid as usize] as usize;
                    uniq += 1;
                    tot += c;
                    comp += w;
                    if c > 1 {
                        cont += w * ((c - 1) as f64);
                        dups += 1;
                    }
                }
            }
            let is_bacteria = self.bacteria_idx == Some(d_idx);
            // Prefer domain with higher completeness; tie-break within 0.5% to Bacteria.
            if comp > best_comp + 0.5 || ((comp - best_comp).abs() <= 0.5 && is_bacteria) {
                best_dom = d_idx;
                best_comp = comp;
                best_cont = cont;
                best_uniq = uniq;
                best_tot = tot;
                best_dups = dups;
            }
        }

        for &mid in scratch.touched.iter() {
            scratch.counts[mid as usize] = 0;
        }
        scratch.touched.clear();

        if best_comp < 0.0 {
            best_comp = 0.0;
        }

        CheckmScore {
            domain_idx: best_dom,
            completeness: best_comp,
            contamination: best_cont,
            q5: best_comp - 5.0 * best_cont,
            n_unique: best_uniq,
            n_total: best_tot,
            n_duplicated: best_dups,
        }
    }

    /// Returns a boolean presence bitmask (length `num_markers`) for markers of `domain_idx` present in `contigs`.
    pub fn domain_marker_mask(
        &self,
        contigs: &[u32],
        contig_markers: &ContigMarkers,
        domain_idx: usize,
    ) -> Vec<bool> {
        let mut mask = vec![false; self.num_markers];
        let wmap = match self.domain_weights.get(domain_idx) {
            Some(w) => w,
            None => return mask,
        };
        for &cid in contigs {
            for &mid in contig_markers.slice(cid) {
                if wmap[mid as usize] > 0.0 {
                    mask[mid as usize] = true;
                }
            }
        }
        mask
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

    #[inline]
    pub fn slice(&self, cid: u32) -> &[u16] {
        let i = cid as usize;
        let start = self.offsets[i] as usize;
        let end = self.offsets[i + 1] as usize;
        &self.markers[start..end]
    }

    #[inline]
    pub fn has_any(&self, cid: u32) -> bool {
        !self.slice(cid).is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::json::parse_marker_sets_json;

    #[test]
    fn test_default_marker_sets_loaded() {
        let sets = parse_marker_sets_json(DEFAULT_MARKER_SETS_JSON.as_bytes()).unwrap();
        let model = MarkerModel::from_marker_sets(&sets);
        assert_eq!(model.domain_names, vec!["Archaea", "Bacteria"]);
        assert_eq!(model.bacteria_idx, Some(1));
        assert_eq!(model.num_markers, 207);
    }

    #[test]
    fn test_checkm1_scoring_matches_collocated_weights() {
        let mut sets = BTreeMap::new();
        sets.insert(
            "Bacteria".to_string(),
            vec![
                vec!["M1".to_string(), "M2".to_string()],
                vec!["M3".to_string()],
            ],
        );
        sets.insert("Archaea".to_string(), vec![vec!["M4".to_string()]]);

        let model = MarkerModel::from_marker_sets(&sets);
        let m1 = model.marker_to_id["M1"];
        let m2 = model.marker_to_id["M2"];
        let m3 = model.marker_to_id["M3"];
        let m4 = model.marker_to_id["M4"];
        let cm = ContigMarkers::from_per_contig(3, vec![vec![m1, m3], vec![m1, m2], vec![m4]]);

        let mut scratch = MarkerScratch::new(model.num_markers);
        let sc = model.score_contigs(&[0, 1], &cm, &mut scratch);
        assert_eq!(model.domain_names[sc.domain_idx], "Bacteria");
        assert!((sc.completeness - 100.0).abs() < 1e-9);
        assert!((sc.contamination - 25.0).abs() < 1e-9);
        assert!((sc.q5 - (-25.0)).abs() < 1e-9);
        assert_eq!(sc.n_unique, 3);
        assert_eq!(sc.n_duplicated, 1);
        assert!(scratch.counts.iter().all(|&c| c == 0));

        let sc2 = model.score_contigs(&[2], &cm, &mut scratch);
        assert_eq!(model.domain_names[sc2.domain_idx], "Archaea");
        assert!((sc2.completeness - 100.0).abs() < 1e-9);
        assert!((sc2.contamination - 0.0).abs() < 1e-9);
    }
}
