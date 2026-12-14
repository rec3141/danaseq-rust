//! Single-copy marker completeness, contamination, strain heterogeneity, and domain scoring.
//! Embeds the CheckM1 207-marker Bacteria (58 collocated sets, 104 markers) and Archaea
//! (108 collocated sets, 150 markers) domain profiles and supports custom JSON/TSV marker sets
//! (such as GTDB-Tk bac120/ar53 or CheckM2 KO lists).

use std::collections::{BTreeMap, HashMap};

use crate::json::parse_marker_sets_json;

/// Embedded CheckM1 207-marker collocated Bacteria & Archaea marker sets.
pub const EMBEDDED_CHECKM1_MARKER_SETS_JSON: &str = r#"{
  "Archaea": [
    ["PF00900", "PF08071", "TIGR01080"],
    ["PF00312", "PF08069"],
    ["PF00562", "PF00623", "PF01191", "PF04560", "PF04561", "PF04563", "PF04565", "PF04566", "PF04567", "PF04983", "PF04997", "PF05000", "TIGR02389"],
    ["PF00276", "PF00297", "PF00573"],
    ["PF00189", "PF00237", "PF00831", "PF01868"],
    ["PF00752", "PF00867"],
    ["PF00861", "PF01280", "PF01655"],
    ["PF00380", "PF00572", "PF01194"],
    ["PF08068", "TIGR00425"],
    ["PF01157", "PF03874"],
    ["PF00416", "TIGR01018"],
    ["PF00679", "PF03764"],
    ["TIGR00344", "TIGR03683"],
    ["PF00327", "PF00333", "PF03719"],
    ["PF01000", "PF01193"],
    ["PF00750", "PF05746"],
    ["PF00935", "PF01667"],
    ["PF01172", "PF09377"],
    ["PF00749", "PF03950"],
    ["PF00181", "PF03947"],
    ["PF00466", "PF00687"],
    ["TIGR00289", "TIGR03679"],
    ["PF01198", "PF01912"],
    ["PF00281", "PF00673"],
    ["TIGR00134"],
    ["PF00410"],
    ["PF00411"],
    ["PF01090"],
    ["PF01092"],
    ["PF04919"],
    ["TIGR00336"],
    ["PF01864"],
    ["TIGR00442"],
    ["PF01866"],
    ["PF01780"],
    ["TIGR01046"],
    ["PF00318"],
    ["PF00252"],
    ["PF09173"],
    ["PF00238"],
    ["PF01798"],
    ["PF01246"],
    ["PF07541"],
    ["PF00736"],
    ["TIGR00522"],
    ["PF01269"],
    ["TIGR00329"],
    ["PF01015"],
    ["TIGR00392"],
    ["PF00203"],
    ["TIGR00398"],
    ["PF01725"],
    ["PF02005"],
    ["TIGR00422"],
    ["PF03439"],
    ["PF01351"],
    ["PF01922"],
    ["PF11987"],
    ["PF04127"],
    ["TIGR00064"],
    ["TIGR00389"],
    ["PF13656"],
    ["PF00298"],
    ["TIGR00432"],
    ["TIGR03677"],
    ["PF00958"],
    ["PF05221"],
    ["PF00347"],
    ["TIGR03685"],
    ["PF03876"],
    ["PF01192"],
    ["PF01984"],
    ["PF00827"],
    ["PF01982"],
    ["PF01981"],
    ["TIGR00408"],
    ["TIGR00270"],
    ["TIGR03665"],
    ["PF02978"],
    ["PF03484"],
    ["PF01201"],
    ["TIGR02076"],
    ["PF00832"],
    ["PF00833"],
    ["TIGR00419"],
    ["PF00177"],
    ["PF06418"],
    ["TIGR00057"],
    ["TIGR00549"],
    ["PF13685"],
    ["PF05670"],
    ["PF01849"],
    ["TIGR02338"],
    ["TIGR00468"],
    ["PF09249"],
    ["PF01287"],
    ["PF00164"],
    ["PF01282"],
    ["TIGR03724"],
    ["PF01200"],
    ["TIGR02153"],
    ["TIGR00670"],
    ["PF00398"],
    ["TIGR01213"],
    ["PF06026"],
    ["PF04019"],
    ["PF04010"],
    ["PF00366"]
  ],
  "Bacteria": [
    ["PF00411", "PF00416", "PF01000", "PF01193", "PF01196"],
    ["PF00238", "PF00281", "PF00333", "PF00347", "PF00410", "PF00673", "PF00828", "PF00861", "PF03719", "TIGR00967", "TIGR01079"],
    ["PF00181", "PF00189", "PF00203", "PF00237", "PF00252", "PF00276", "PF00297", "PF00366", "PF00573", "PF00831", "PF03947"],
    ["PF00562", "PF00623", "PF04560", "PF04561", "PF04563", "PF04565", "PF04983", "PF04997", "PF04998", "PF05000", "PF10385"],
    ["PF00380", "PF00572"],
    ["PF00298", "PF00687", "PF03946"],
    ["PF01281", "PF03948"],
    ["PF08529", "PF13184"],
    ["PF00453", "PF01632"],
    ["PF00164", "PF00177"],
    ["PF00466", "TIGR00855"],
    ["PF01409", "PF02912"],
    ["PF00318", "PF00889"],
    ["PF00829", "PF01016"],
    ["TIGR00329", "TIGR03723"],
    ["PF01668"],
    ["PF01250"],
    ["PF00312"],
    ["PF01121"],
    ["TIGR00459"],
    ["PF01245"],
    ["TIGR00755"],
    ["PF02130"],
    ["PF02367"],
    ["TIGR03594"],
    ["PF02033"],
    ["TIGR00615"],
    ["TIGR00084"],
    ["PF01018"],
    ["PF01195"],
    ["TIGR00019"],
    ["PF01649"],
    ["PF01795"],
    ["TIGR00250"],
    ["PF00886"],
    ["PF06421"],
    ["PF11987"],
    ["PF00338"],
    ["TIGR00392"],
    ["PF01509"],
    ["PF01746"],
    ["PF06071"],
    ["PF05697"],
    ["TIGR00922"],
    ["PF02978"],
    ["PF03484"],
    ["TIGR02075"],
    ["TIGR00810"],
    ["PF13603"],
    ["PF01765"],
    ["PF00162"],
    ["PF12344"],
    ["TIGR02432"],
    ["TIGR00460"],
    ["PF05491"],
    ["TIGR03263"],
    ["PF08459"],
    ["TIGR00344"]
  ]
}"#;

/// Single-copy marker hit attached to a contig, with optional HMMER/DIAMOND metadata
/// for strain heterogeneity estimation.
#[derive(Debug, Clone, Copy)]
pub struct MarkerHit {
    pub marker_id: u16,
    /// HMMER bit-score (0.0 when unavailable).
    pub bitscore: f32,
    /// DIAMOND percent identity (0.0 when unavailable).
    pub pident: f32,
}

/// Weighted domain marker model supporting CheckM1 collocated sets and flat profiles.
#[derive(Debug, Clone)]
pub struct MarkerModel {
    pub marker_to_id: HashMap<String, u16>,
    pub num_markers: usize,
    pub domain_names: Vec<String>,
    /// Per-domain marker percentage weights summing to 100.0 per domain.
    pub domain_weights: Vec<Vec<f64>>,
    pub bacteria_idx: Option<usize>,
    pub archaea_idx: Option<usize>,
    pub model_label: String,
}

/// Marker scoring summary for one MAG across domains.
#[derive(Debug, Clone)]
pub struct MarkerScore {
    pub best_domain: String,
    pub completeness: f64,
    pub contamination: f64,
    pub strain_heterogeneity: f64,
    pub q5: f64,
    pub bacteria_completeness: f64,
    pub archaea_completeness: f64,
    #[allow(dead_code)]
    pub unique_markers: u16,
    #[allow(dead_code)]
    pub total_markers: u16,
    pub duplicated_markers: u16,
}

impl Default for MarkerScore {
    fn default() -> Self {
        Self {
            best_domain: "Unknown".to_string(),
            completeness: 0.0,
            contamination: 0.0,
            strain_heterogeneity: 0.0,
            q5: 0.0,
            bacteria_completeness: 0.0,
            archaea_completeness: 0.0,
            unique_markers: 0,
            total_markers: 0,
            duplicated_markers: 0,
        }
    }
}

impl MarkerModel {
    /// Builds the embedded CheckM1 207-marker Bacteria/Archaea collocated model.
    pub fn embedded_checkm1() -> Self {
        let sets = parse_marker_sets_json(EMBEDDED_CHECKM1_MARKER_SETS_JSON)
            .expect("embedded CheckM1 marker sets JSON must be valid");
        Self::from_marker_sets(&sets, "CheckM1-207 Collocated (checkm-rs)")
    }

    /// Builds a marker model from `domain -> Vec<collocated_set>`.
    /// Each collocated set contributes `100.0 / n_sets` divided equally across its members.
    pub fn from_marker_sets(
        sets_by_domain: &BTreeMap<String, Vec<Vec<String>>>,
        label: &str,
    ) -> Self {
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
        let mut archaea_idx = None;

        for (dom, sets) in sets_by_domain {
            let low = dom.to_ascii_lowercase();
            if low == "bacteria" || low == "bac120" || low.starts_with("bac") {
                bacteria_idx = Some(domain_names.len());
            } else if low == "archaea" || low == "ar53" || low.starts_with("arc") {
                archaea_idx = Some(domain_names.len());
            }
            domain_names.push(dom.clone());
            let mut weights = vec![0.0f64; num_markers];
            let n_sets = sets.len().max(1) as f64;
            for set in sets {
                let w = 100.0 / (n_sets * set.len().max(1) as f64);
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
            archaea_idx,
            model_label: label.to_string(),
        }
    }

    /// Resolves a raw marker accession (handling `.hmm`/`.HMM` and Pfam `.version` suffixes).
    pub fn lookup_marker(&self, raw: &str) -> Option<u16> {
        if let Some(&id) = self.marker_to_id.get(raw) {
            return Some(id);
        }
        let norm = normalize_marker_name(raw);
        self.marker_to_id.get(&norm).copied()
    }

    /// Scores a bin from its marker hits (and optional per-hit contig GC fraction in `[0, 1]`, or `< 0` if unknown).
    pub fn score_hits(&self, hits: &[(MarkerHit, f32)]) -> MarkerScore {
        if self.domain_weights.is_empty() || hits.is_empty() {
            return MarkerScore::default();
        }

        let mut counts = vec![0u16; self.num_markers];
        let mut touched: Vec<u16> = Vec::new();
        for &(hit, _) in hits {
            let idx = hit.marker_id as usize;
            if idx < self.num_markers {
                if counts[idx] == 0 {
                    touched.push(hit.marker_id);
                }
                counts[idx] = counts[idx].saturating_add(1);
            }
        }

        let mut best_dom: usize = self.bacteria_idx.unwrap_or(0);
        let mut best_comp = -1.0f64;
        let mut best_cont = 0.0f64;
        let mut best_uniq: u16 = 0;
        let mut best_tot: u16 = 0;
        let mut best_dup: u16 = 0;
        let mut bac_comp = 0.0f64;
        let mut arc_comp = 0.0f64;

        for (d_idx, wmap) in self.domain_weights.iter().enumerate() {
            let mut comp = 0.0f64;
            let mut cont = 0.0f64;
            let mut uniq: u16 = 0;
            let mut tot: u16 = 0;
            let mut dup: u16 = 0;

            for &mid in &touched {
                let w = wmap[mid as usize];
                if w > 0.0 {
                    let c = counts[mid as usize];
                    comp += w;
                    uniq = uniq.saturating_add(1);
                    tot = tot.saturating_add(c);
                    if c > 1 {
                        dup = dup.saturating_add(1);
                        cont += w * ((c - 1) as f64);
                    }
                }
            }

            if self.bacteria_idx == Some(d_idx) {
                bac_comp = comp;
            }
            if self.archaea_idx == Some(d_idx) {
                arc_comp = comp;
            }

            let is_bacteria = self.bacteria_idx == Some(d_idx);
            // Select domain by highest completeness; tie-break within 0.5% to Bacteria.
            if comp > best_comp + 0.5 || ((comp - best_comp).abs() <= 0.5 && is_bacteria) {
                best_dom = d_idx;
                best_comp = comp;
                best_cont = cont;
                best_uniq = uniq;
                best_tot = tot;
                best_dup = dup;
            }
        }

        if best_comp <= 0.0 {
            return MarkerScore::default();
        }

        // Estimate strain heterogeneity across duplicated markers in the winning domain.
        let strain_het = if best_dup > 0 {
            let wmap = &self.domain_weights[best_dom];
            let mut by_marker: HashMap<u16, Vec<(MarkerHit, f32)>> = HashMap::new();
            for &(hit, gc) in hits {
                let mid = hit.marker_id;
                if (mid as usize) < self.num_markers
                    && wmap[mid as usize] > 0.0
                    && counts[mid as usize] > 1
                {
                    by_marker.entry(mid).or_default().push((hit, gc));
                }
            }
            let mut total_pairs = 0u64;
            let mut strain_pairs = 0u64;
            for list in by_marker.values() {
                for i in 0..list.len() {
                    for j in (i + 1)..list.len() {
                        total_pairs += 1;
                        let (ha, gca) = list[i];
                        let (hb, gcb) = list[j];
                        let is_strain = if ha.pident > 0.0 && hb.pident > 0.0 {
                            ha.pident.min(hb.pident) >= 90.0 && (ha.pident - hb.pident).abs() <= 10.0
                        } else if ha.bitscore > 0.0 && hb.bitscore > 0.0 {
                            let max_s = ha.bitscore.max(hb.bitscore);
                            let score_close = (ha.bitscore - hb.bitscore).abs() / max_s <= 0.05;
                            let gc_ok = gca < 0.0 || gcb < 0.0 || (gca - gcb).abs() <= 0.03;
                            score_close && gc_ok
                        } else if gca >= 0.0 && gcb >= 0.0 {
                            (gca - gcb).abs() <= 0.02
                        } else {
                            false
                        };
                        if is_strain {
                            strain_pairs += 1;
                        }
                    }
                }
            }
            if total_pairs > 0 {
                100.0 * (strain_pairs as f64) / (total_pairs as f64)
            } else {
                0.0
            }
        } else {
            0.0
        };

        let raw_dom = &self.domain_names[best_dom];
        let canonical_dom = if self.bacteria_idx == Some(best_dom) {
            "Bacteria".to_string()
        } else if self.archaea_idx == Some(best_dom) {
            "Archaea".to_string()
        } else {
            raw_dom.clone()
        };

        MarkerScore {
            best_domain: canonical_dom,
            completeness: best_comp,
            contamination: best_cont,
            strain_heterogeneity: strain_het,
            q5: best_comp - 5.0 * best_cont,
            bacteria_completeness: bac_comp,
            archaea_completeness: arc_comp,
            unique_markers: best_uniq,
            total_markers: best_tot,
            duplicated_markers: best_dup,
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_embedded_checkm1_counts() {
        let model = MarkerModel::embedded_checkm1();
        assert_eq!(model.num_markers, 207);
        assert!(model.bacteria_idx.is_some());
        assert!(model.archaea_idx.is_some());
        let bac_sum: f64 = model.domain_weights[model.bacteria_idx.unwrap()].iter().sum();
        let arc_sum: f64 = model.domain_weights[model.archaea_idx.unwrap()].iter().sum();
        assert!((bac_sum - 100.0).abs() < 1e-6);
        assert!((arc_sum - 100.0).abs() < 1e-6);
    }

    #[test]
    fn test_collocated_scoring_and_strain_heterogeneity() {
        let mut sets = BTreeMap::new();
        sets.insert(
            "Bacteria".to_string(),
            vec![
                vec!["PF00181.18".to_string(), "M2".to_string()],
                vec!["M3".to_string()],
            ],
        );
        sets.insert("Archaea".to_string(), vec![vec!["M4.hmm".to_string()]]);
        let model = MarkerModel::from_marker_sets(&sets, "test");

        let m1 = model.lookup_marker("PF00181.18").unwrap();
        let m2 = model.lookup_marker("M2").unwrap();
        let m3 = model.lookup_marker("M3").unwrap();
        let m4 = model.lookup_marker("M4").unwrap();

        // Duplicated M1 with near-identical HMMER bitscores -> 100% strain heterogeneity.
        let hits = vec![
            (MarkerHit { marker_id: m1, bitscore: 125.0, pident: 0.0 }, 0.50),
            (MarkerHit { marker_id: m1, bitscore: 123.5, pident: 0.0 }, 0.51),
            (MarkerHit { marker_id: m2, bitscore: 90.0, pident: 0.0 }, 0.50),
            (MarkerHit { marker_id: m3, bitscore: 150.0, pident: 0.0 }, 0.50),
        ];
        let sc = model.score_hits(&hits);
        assert_eq!(sc.best_domain, "Bacteria");
        assert!((sc.completeness - 100.0).abs() < 1e-6);
        assert!((sc.contamination - 25.0).abs() < 1e-6);
        assert!((sc.q5 - (-25.0)).abs() < 1e-6);
        assert!((sc.strain_heterogeneity - 100.0).abs() < 1e-6);

        // Single archaeal marker -> Archaea 100%, 0% contamination.
        let arc_hits = vec![(MarkerHit { marker_id: m4, bitscore: 100.0, pident: 0.0 }, 0.31)];
        let sc_arc = model.score_hits(&arc_hits);
        assert_eq!(sc_arc.best_domain, "Archaea");
        assert!((sc_arc.completeness - 100.0).abs() < 1e-6);
        assert!((sc_arc.contamination - 0.0).abs() < 1e-6);
    }
}
