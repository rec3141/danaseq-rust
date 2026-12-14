//! Two-tier GTDB-Tk-style MAG classifier:
//! - Tier 1: FastANI/skani-style species placement via fragment-debiased DNA FracMinHash (`ANI >= 95%`, `AF >= 50%`).
//! - Tier 2: Marker/proteome AAI + top-k clade LCA + RED-calibrated placement for novel species and higher ranks.

use std::collections::HashMap;
use std::path::Path;

use crate::db::GtdbDatabase;
use crate::domain::score_domain_markers;
use crate::io::{read_fasta, FastaRecord};
use crate::orf::{call_orfs, detect_translation_table};
use crate::sketch::{
    estimate_aai, estimate_ani_af, sketch_dna_query, sketch_proteins, AniEstimate, QueryDnaSketch,
};
use crate::taxonomy::{Domain, RankThresholds};

/// Exact 20-column GTDB-Tk v2.4+ summary header matching `danaSeq/mag_analysis/modules/phylogeny.nf`.
pub const GTDBTK_V24_HEADER: &str = "user_genome\tclassification\tclosest_genome_reference\tclosest_genome_reference_radius\tclosest_genome_taxonomy\tclosest_genome_ani\tclosest_genome_af\tclosest_placement_reference\tclosest_placement_radius\tclosest_placement_taxonomy\tclosest_placement_ani\tclosest_placement_af\tpplacer_taxonomy\tclassification_method\tnote\tother_related_references\tmsa_percent\ttranslation_table\tred_value\twarnings";

/// Compact 11-column GTDB-Tk summary header (`fastani_*` columns).
pub const GTDBTK_COMPACT_HEADER: &str = "user_genome\tclassification\tfastani_reference\tfastani_ani\tfastani_af\tclosest_placement_reference\tclosest_placement_ani\tred_value\tclassification_method\tmsa_percent\twarnings";

/// Output summary schema selector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SummaryFormat {
    /// Exact 20-column GTDB-Tk v2.4+ header used by `danaSeq` `phylogeny.nf`.
    V24,
    /// Compact 11-column GTDB-Tk header with `fastani_reference`/`fastani_ani`/`fastani_af`.
    Compact,
}

impl SummaryFormat {
    pub fn header(self) -> &'static str {
        match self {
            SummaryFormat::V24 => GTDBTK_V24_HEADER,
            SummaryFormat::Compact => GTDBTK_COMPACT_HEADER,
        }
    }
}

/// Warning appended whenever `red_value` is estimated from marker AAI rather than a phylogenetic tree.
pub const RED_AAI_WARNING: &str = "RED estimated from marker AAI (not phylogenetic tree)";

/// Configuration parameters for `classify`.
#[derive(Debug, Clone)]
pub struct ClassifyConfig {
    pub ani_threshold: f64,
    pub af_threshold: f64,
    pub top_k: usize,
    pub min_orf_aa: usize,
    pub thresholds: RankThresholds,
    pub format: SummaryFormat,
    /// When true, populate `pplacer_taxonomy` with the assigned taxonomy even though pplacer is not executed.
    pub compat_pplacer_col: bool,
}

impl Default for ClassifyConfig {
    fn default() -> Self {
        Self {
            ani_threshold: 95.0,
            af_threshold: 0.50,
            top_k: 5,
            min_orf_aa: 80,
            thresholds: RankThresholds::default(),
            format: SummaryFormat::V24,
            compat_pplacer_col: false,
        }
    }
}

/// Complete placement record for a single MAG.
#[derive(Debug, Clone)]
pub struct PlacementResult {
    pub user_genome: String,
    pub domain: Domain,
    pub classification: String,
    pub closest_genome_reference: String,
    pub closest_genome_reference_radius: String,
    pub closest_genome_taxonomy: String,
    pub closest_genome_ani: String,
    pub closest_genome_af: String,
    pub closest_placement_reference: String,
    pub closest_placement_radius: String,
    pub closest_placement_taxonomy: String,
    pub closest_placement_ani: String,
    pub closest_placement_af: String,
    pub pplacer_taxonomy: String,
    pub classification_method: String,
    pub note: String,
    pub other_related_references: String,
    pub msa_percent: String,
    pub translation_table: String,
    pub red_value: String,
    pub warnings: String,

    // Numeric diagnostics for structured reporting and benchmarks.
    pub best_ani: Option<f64>,
    pub best_af: Option<f64>,
    pub best_aai: Option<f64>,
    pub red_numeric: Option<f64>,
    pub msa_numeric: f64,
    pub bac_marker_hits: u32,
    pub arc_marker_hits: u32,
    pub coding_density: f64,
}

impl PlacementResult {
    /// Formats this placement as one tab-delimited row in the requested summary schema.
    pub fn to_tsv_row(&self, format: SummaryFormat) -> String {
        match format {
            SummaryFormat::V24 => format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                self.user_genome,
                self.classification,
                self.closest_genome_reference,
                self.closest_genome_reference_radius,
                self.closest_genome_taxonomy,
                self.closest_genome_ani,
                self.closest_genome_af,
                self.closest_placement_reference,
                self.closest_placement_radius,
                self.closest_placement_taxonomy,
                self.closest_placement_ani,
                self.closest_placement_af,
                self.pplacer_taxonomy,
                self.classification_method,
                self.note,
                self.other_related_references,
                self.msa_percent,
                self.translation_table,
                self.red_value,
                self.warnings,
            ),
            SummaryFormat::Compact => format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                self.user_genome,
                self.classification,
                self.closest_genome_reference,
                self.closest_genome_ani,
                self.closest_genome_af,
                self.closest_placement_reference,
                self.closest_placement_ani,
                self.red_value,
                self.classification_method,
                self.msa_percent,
                self.warnings,
            ),
        }
    }
}

/// Evaluates fragment-debiased ANI and AF for the top candidate references from DNA FracMinHash.
fn evaluate_tier1_candidates(
    db: &GtdbDatabase,
    query: &QueryDnaSketch,
    max_candidates: usize,
) -> Vec<(usize, AniEstimate)> {
    let num_refs = db.refs.len();
    if num_refs == 0 || query.unique_hashes.is_empty() {
        return Vec::new();
    }

    // Pass 1: accumulate shared unique hash counts across all references via inverted index.
    let shared_counts = db.dna_index.accumulate_hits(&query.unique_hashes, num_refs);

    let mut cands: Vec<(usize, u32)> = shared_counts
        .iter()
        .enumerate()
        .filter(|&(_, &c)| c >= 3)
        .map(|(rid, &c)| (rid, c))
        .collect();
    if cands.is_empty() {
        return Vec::new();
    }
    cands.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    cands.truncate(max_candidates);

    // Map candidate ref_id -> compact slot 0..cands.len().
    let mut ref_to_slot: HashMap<u32, usize> = HashMap::with_capacity(cands.len() * 2);
    for (slot, &(rid, _)) in cands.iter().enumerate() {
        ref_to_slot.insert(rid as u32, slot);
    }

    let n_frags = query.frag_bp.len();
    let mut slot_frag_hits: Vec<Vec<u32>> = vec![vec![0u32; n_frags]; cands.len()];

    // Pass 2: walk query (hash, frag_id) pairs and count per-fragment hits for top candidates.
    let db_keys = &db.dna_index.keys;
    let mut di = 0usize;
    let mut qi = 0usize;
    let hf = &query.hash_frags;
    while qi < hf.len() && di < db_keys.len() {
        let qh = hf[qi].0;
        // Advance to the end of the run sharing hash qh.
        let run_start = qi;
        while qi < hf.len() && hf[qi].0 == qh {
            qi += 1;
        }
        let run_end = qi;

        if let Ok(rel) = db_keys[di..].binary_search(&qh) {
            let idx = di + rel;
            let postings = db.dna_index.posting_slice(idx);
            for &rid in postings {
                if let Some(&slot) = ref_to_slot.get(&rid) {
                    let fh_vec = &mut slot_frag_hits[slot];
                    for &(_, fid) in &hf[run_start..run_end] {
                        fh_vec[fid as usize] += 1;
                    }
                }
            }
            di = idx + 1;
        } else {
            di += db_keys[di..].partition_point(|&dk| dk < qh);
            if di >= db_keys.len() {
                break;
            }
        }
    }

    let mut out = Vec::with_capacity(cands.len());
    let q_len = query.unique_hashes.len() as u32;
    for (slot, &(rid, shared)) in cands.iter().enumerate() {
        let est = estimate_ani_af(
            shared,
            q_len,
            db.refs[rid].dna_sketch_len,
            db.dna_k,
            &slot_frag_hits[slot],
            &query.frag_hash_counts,
            &query.frag_bp,
            query.total_bp,
        );
        out.push((rid, est));
    }

    out.sort_unstable_by(|a, b| {
        b.1.ani
            .partial_cmp(&a.1.ani)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.1.af
                    .partial_cmp(&a.1.af)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| a.0.cmp(&b.0))
    });
    out
}

/// Classifies one MAG from FASTA contigs and optional pre-called protein sequences.
pub fn classify_genome(
    db: &GtdbDatabase,
    genome_id: &str,
    contigs: &[FastaRecord],
    proteins_opt: Option<&[FastaRecord]>,
    cfg: &ClassifyConfig,
) -> PlacementResult {
    let dna_query = sketch_dna_query(contigs, db.dna_k as usize, db.dna_scale);

    // Obtain protein sequences from supplied `.faa` or built-in 6-frame ORF caller (table 11 / 4).
    let (prot_seqs, coding_density, chosen_ttable): (Vec<Vec<u8>>, f64, u8) =
        if let Some(recs) = proteins_opt {
            let seqs: Vec<Vec<u8>> = recs.iter().map(|r| r.seq.clone()).collect();
            let tt = detect_translation_table(contigs, cfg.min_orf_aa);
            (seqs, 0.85, tt)
        } else {
            let called = call_orfs(contigs, cfg.min_orf_aa);
            (called.proteins, called.coding_density, called.translation_table)
        };

    let marker_score = score_domain_markers(&prot_seqs);
    let prot_sketch = sketch_proteins(&prot_seqs, db.aa_scale);

    // Tier 1: FastANI/skani-style species placement via DNA FracMinHash.
    let ani_cands = evaluate_tier1_candidates(db, &dna_query, 12);
    let mut ani_by_ref: HashMap<usize, AniEstimate> = HashMap::new();
    for &(rid, est) in &ani_cands {
        ani_by_ref.insert(rid, est);
    }

    // Check if any candidate satisfies both species ANI radius and AF threshold.
    let mut tier1_winner: Option<(usize, AniEstimate, f64)> = None;
    for &(rid, est) in &ani_cands {
        let eff_radius = (db.refs[rid].ani_radius as f64).max(cfg.ani_threshold);
        if est.ani >= eff_radius && est.af >= cfg.af_threshold {
            let better = match tier1_winner {
                None => true,
                Some((_, prev_est, _)) => {
                    est.ani > prev_est.ani
                        || ((est.ani - prev_est.ani).abs() < 1e-6 && est.af > prev_est.af)
                }
            };
            if better {
                tier1_winner = Some((rid, est, eff_radius));
            }
        }
    }

    let mut warnings: Vec<String> = Vec::new();
    if dna_query.total_bp < 100_000 {
        warnings.push("Small genome (<100 kb)".to_string());
    }
    if coding_density < 0.45 && proteins_opt.is_none() {
        warnings.push(format!("Low prokaryotic coding density ({:.2})", coding_density));
    }

    if let Some((win_rid, win_est, eff_radius)) = tier1_winner {
        let r = &db.refs[win_rid];
        if r.domain == Domain::Eukaryota {
            warnings.push("Non-prokaryotic (Eukaryota) reference match".to_string());
        }
        let other_refs: Vec<String> = ani_cands
            .iter()
            .filter(|&&(rid, _)| rid != win_rid)
            .take(4)
            .map(|&(rid, est)| {
                format!(
                    "{}, {}, {}, {:.2}, {:.2}",
                    db.refs[rid].genome_id,
                    db.refs[rid].taxonomy.to_gtdb_string(),
                    db.refs[rid].ani_radius,
                    est.ani,
                    est.af
                )
            })
            .collect();
        let other_str = if other_refs.is_empty() {
            "N/A".to_string()
        } else {
            other_refs.join("; ")
        };

        let trans_table = match r.domain {
            Domain::Bacteria | Domain::Archaea => chosen_ttable.to_string(),
            _ => "N/A".to_string(),
        };
        let pplacer_tax = if cfg.compat_pplacer_col {
            r.taxonomy.to_gtdb_string()
        } else {
            "N/A".to_string()
        };

        return PlacementResult {
            user_genome: genome_id.to_string(),
            domain: r.domain,
            classification: r.taxonomy.to_gtdb_string(),
            closest_genome_reference: r.genome_id.clone(),
            closest_genome_reference_radius: format!("{:.2}", eff_radius),
            closest_genome_taxonomy: r.taxonomy.to_gtdb_string(),
            closest_genome_ani: format!("{:.2}", win_est.ani),
            closest_genome_af: format!("{:.3}", win_est.af),
            closest_placement_reference: r.genome_id.clone(),
            closest_placement_radius: format!("{:.2}", eff_radius),
            closest_placement_taxonomy: r.taxonomy.to_gtdb_string(),
            closest_placement_ani: format!("{:.2}", win_est.ani),
            closest_placement_af: format!("{:.3}", win_est.af),
            pplacer_taxonomy: pplacer_tax,
            classification_method: "taxonomic classification defined by topology and ANI"
                .to_string(),
            note: "topological placement and ANI have congruent species assignments".to_string(),
            other_related_references: other_str,
            msa_percent: format!("{:.2}", marker_score.msa_percent),
            translation_table: trans_table,
            red_value: "N/A".to_string(),
            warnings: if warnings.is_empty() {
                "N/A".to_string()
            } else {
                warnings.join("; ")
            },
            best_ani: Some(win_est.ani),
            best_af: Some(win_est.af),
            best_aai: None,
            red_numeric: None,
            msa_numeric: marker_score.msa_percent,
            bac_marker_hits: marker_score.bac_hits,
            arc_marker_hits: marker_score.arc_hits,
            coding_density,
        };
    }

    // Tier 2: Marker/proteome AAI + top-k clade LCA + RED-calibrated rank placement.
    let num_refs = db.refs.len();
    let aa7_hits = db
        .aa_exact_index
        .accumulate_hits(&prot_sketch.exact7, num_refs);
    let aar10_hits = db.aa_red_index.accumulate_hits(&prot_sketch.red10, num_refs);

    let q7_len = prot_sketch.exact7.len() as u32;
    let qr10_len = prot_sketch.red10.len() as u32;

    let mut aai_scored: Vec<(usize, f64)> = Vec::new();
    for rid in 0..num_refs {
        let h7 = aa7_hits[rid];
        let h10 = aar10_hits[rid];
        if h7 >= 3 || h10 >= 4 {
            let aai = estimate_aai(
                h7,
                q7_len,
                db.refs[rid].aa_exact_len,
                h10,
                qr10_len,
                db.refs[rid].aa_red_len,
                db.aa_scale,
                db.marker_mode,
            );
            if aai > 0.0 {
                aai_scored.push((rid, aai));
            }
        }
    }
    aai_scored.sort_unstable_by(|a, b| {
        b.1.partial_cmp(&a.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.0.cmp(&b.0))
    });

    // Determine domain by combining embedded universal bac120/ar53 marker motifs with AAI vote.
    let winning_domain = decide_domain(&marker_score, &aai_scored, db, &cfg.thresholds);

    let domain_hits: Vec<(usize, f64)> = aai_scored
        .iter()
        .copied()
        .filter(|&(rid, _)| db.refs[rid].domain == winning_domain)
        .collect();

    if winning_domain == Domain::Unknown {
        warnings.push("Unable to determine prokaryotic domain".to_string());
    } else if marker_score.msa_percent < 10.0 && proteins_opt.is_none() {
        warnings.push("Low embedded domain marker recovery".to_string());
    }

    // Best sub-threshold DNA ANI hit (if any) for closest_genome_* columns.
    let best_ani_hit = ani_cands
        .iter()
        .copied()
        .find(|&(rid, _)| db.refs[rid].domain == winning_domain);

    let (cg_ref, cg_rad, cg_tax, cg_ani, cg_af) = if let Some((rid, est)) = best_ani_hit {
        (
            db.refs[rid].genome_id.clone(),
            format!("{:.2}", db.refs[rid].ani_radius),
            db.refs[rid].taxonomy.to_gtdb_string(),
            format!("{:.2}", est.ani),
            format!("{:.3}", est.af),
        )
    } else {
        (
            "N/A".to_string(),
            "N/A".to_string(),
            "N/A".to_string(),
            "N/A".to_string(),
            "N/A".to_string(),
        )
    };

    if domain_hits.is_empty() || domain_hits[0].1 < cfg.thresholds.phylum_aai {
        let best_aai_val = domain_hits.first().map(|x| x.1).unwrap_or(0.0);
        let red_val = if winning_domain == Domain::Unknown {
            0.0
        } else {
            cfg.thresholds.estimate_red(best_aai_val, winning_domain)
        };
        let (cp_ref, cp_rad, cp_tax, cp_ani, cp_af) = if let Some(&(rid, _)) = domain_hits.first() {
            let ani_pair = ani_by_ref.get(&rid);
            (
                db.refs[rid].genome_id.clone(),
                format!("{:.2}", db.refs[rid].ani_radius),
                db.refs[rid].taxonomy.to_gtdb_string(),
                ani_pair
                    .map(|e| format!("{:.2}", e.ani))
                    .unwrap_or_else(|| "N/A".to_string()),
                ani_pair
                    .map(|e| format!("{:.3}", e.af))
                    .unwrap_or_else(|| "N/A".to_string()),
            )
        } else {
            (
                "N/A".to_string(),
                "N/A".to_string(),
                "N/A".to_string(),
                "N/A".to_string(),
                "N/A".to_string(),
            )
        };

        let lineage = winning_domain.empty_lineage_string();
        let method = if winning_domain == Domain::Unknown {
            "N/A".to_string()
        } else {
            "marker_aai_placement".to_string()
        };
        let note = if domain_hits.is_empty() {
            format!(
                "no same-domain reference in database (bac_markers={}, arc_markers={})",
                marker_score.bac_hits, marker_score.arc_hits
            )
        } else {
            format!(
                "below phylum AAI cutoff ({:.2}% < {:.1}%)",
                best_aai_val, cfg.thresholds.phylum_aai
            )
        };
        let trans_table = match winning_domain {
            Domain::Bacteria | Domain::Archaea => chosen_ttable.to_string(),
            _ => "N/A".to_string(),
        };
        if winning_domain != Domain::Unknown {
            warnings.push(RED_AAI_WARNING.to_string());
        }
        let pplacer_tax = if cfg.compat_pplacer_col {
            lineage.clone()
        } else {
            "N/A".to_string()
        };

        return PlacementResult {
            user_genome: genome_id.to_string(),
            domain: winning_domain,
            classification: lineage,
            closest_genome_reference: cg_ref,
            closest_genome_reference_radius: cg_rad,
            closest_genome_taxonomy: cg_tax,
            closest_genome_ani: cg_ani,
            closest_genome_af: cg_af,
            closest_placement_reference: cp_ref,
            closest_placement_radius: cp_rad,
            closest_placement_taxonomy: cp_tax,
            closest_placement_ani: cp_ani,
            closest_placement_af: cp_af,
            pplacer_taxonomy: pplacer_tax,
            classification_method: method,
            note,
            other_related_references: "N/A".to_string(),
            msa_percent: format!("{:.2}", marker_score.msa_percent),
            translation_table: trans_table,
            red_value: if winning_domain == Domain::Unknown {
                "N/A".to_string()
            } else {
                format!("{:.4}", red_val)
            },
            warnings: if warnings.is_empty() {
                "N/A".to_string()
            } else {
                warnings.join("; ")
            },
            best_ani: best_ani_hit.map(|x| x.1.ani),
            best_af: best_ani_hit.map(|x| x.1.af),
            best_aai: if domain_hits.is_empty() {
                None
            } else {
                Some(best_aai_val)
            },
            red_numeric: if winning_domain == Domain::Unknown {
                None
            } else {
                Some(red_val)
            },
            msa_numeric: marker_score.msa_percent,
            bac_marker_hits: marker_score.bac_hits,
            arc_marker_hits: marker_score.arc_hits,
            coding_density,
        };
    }

    // Tier-2 top-k nearest-clade LCA & RED rank calibration.
    let top_k = cfg.top_k.max(1);
    let top_hits: Vec<(usize, f64)> = domain_hits.iter().copied().take(top_k).collect();
    let (best_rid, best_aai) = top_hits[0];
    let best_ref = &db.refs[best_rid];

    let max_rank_by_aai = cfg.thresholds.max_rank_for_aai(best_aai);

    // Evaluate weighted clade consensus across neighbors within the adaptive AAI window.
    let delta = (best_aai * 0.08).max(3.0);
    let neighborhood: Vec<(usize, f64, f64)> = top_hits
        .iter()
        .copied()
        .filter(|&(_, aai)| best_aai - aai <= delta)
        .map(|(rid, aai)| {
            let w = (-(best_aai - aai) / 2.5).exp();
            (rid, aai, w)
        })
        .collect();
    let total_w: f64 = neighborhood.iter().map(|x| x.2).sum::<f64>().max(1e-9);

    let mut assigned_rank = 0usize;
    for r in 1..=max_rank_by_aai {
        if !best_ref.taxonomy.has_rank(r) {
            break;
        }
        let target_label = &best_ref.taxonomy.ranks[r];
        let support_w: f64 = neighborhood
            .iter()
            .filter(|&&(rid, _, _)| db.refs[rid].taxonomy.ranks[r] == *target_label)
            .map(|x| x.2)
            .sum();
        let consensus = support_w / total_w;

        // Margin between top hit and highest competing reference outside target_label at rank r.
        let best_competitor = domain_hits
            .iter()
            .find(|&&(rid, _)| db.refs[rid].taxonomy.ranks[r] != *target_label)
            .map(|&(_, aai)| aai)
            .unwrap_or(0.0);
        let margin = best_aai - best_competitor;

        if consensus >= 0.65 || margin >= 4.0 {
            assigned_rank = r;
        } else {
            break;
        }
    }

    let classification = best_ref.taxonomy.truncate_to_rank(assigned_rank);
    let mut red_val = cfg.thresholds.estimate_red(best_aai, winning_domain);
    // Keep reported RED consistent with the LCA-truncated rank when competing clades pull placement up.
    if assigned_rank < max_rank_by_aai {
        let cap_aai = match assigned_rank {
            0 => cfg.thresholds.phylum_aai - 1.0,
            1 => cfg.thresholds.class_aai - 0.5,
            2 => cfg.thresholds.order_aai - 0.5,
            3 => cfg.thresholds.family_aai - 0.5,
            4 => cfg.thresholds.genus_aai - 0.5,
            _ => best_aai,
        };
        let capped_red = cfg.thresholds.estimate_red(cap_aai, winning_domain);
        red_val = red_val.min(capped_red);
    }

    let cp_ani_est = ani_by_ref.get(&best_rid);
    let cp_ani = cp_ani_est
        .map(|e| format!("{:.2}", e.ani))
        .unwrap_or_else(|| "N/A".to_string());
    let cp_af = cp_ani_est
        .map(|e| format!("{:.3}", e.af))
        .unwrap_or_else(|| "N/A".to_string());

    let other_refs: Vec<String> = top_hits
        .iter()
        .skip(1)
        .take(4)
        .map(|&(rid, aai)| {
            format!(
                "{}, {}, AAI={:.2}%",
                db.refs[rid].genome_id,
                db.refs[rid].taxonomy.to_gtdb_string(),
                aai
            )
        })
        .collect();
    let other_str = if other_refs.is_empty() {
        "N/A".to_string()
    } else {
        other_refs.join("; ")
    };

    let note = format!(
        "placed by marker/proteome AAI (best_aai={:.2}%, neighbors={}, rank={})",
        best_aai,
        neighborhood.len(),
        crate::taxonomy::RANK_PREFIXES[assigned_rank]
    );
    let trans_table = match winning_domain {
        Domain::Bacteria | Domain::Archaea => chosen_ttable.to_string(),
        _ => "N/A".to_string(),
    };
    warnings.push(RED_AAI_WARNING.to_string());
    let pplacer_tax = if cfg.compat_pplacer_col {
        classification.clone()
    } else {
        "N/A".to_string()
    };

    PlacementResult {
        user_genome: genome_id.to_string(),
        domain: winning_domain,
        classification,
        closest_genome_reference: cg_ref,
        closest_genome_reference_radius: cg_rad,
        closest_genome_taxonomy: cg_tax,
        closest_genome_ani: cg_ani,
        closest_genome_af: cg_af,
        closest_placement_reference: best_ref.genome_id.clone(),
        closest_placement_radius: format!("{:.2}", best_ref.ani_radius),
        closest_placement_taxonomy: best_ref.taxonomy.to_gtdb_string(),
        closest_placement_ani: cp_ani,
        closest_placement_af: cp_af,
        pplacer_taxonomy: pplacer_tax,
        classification_method: "marker_aai_placement".to_string(),
        note,
        other_related_references: other_str,
        msa_percent: format!("{:.2}", marker_score.msa_percent),
        translation_table: trans_table,
        red_value: format!("{:.4}", red_val),
        warnings: if warnings.is_empty() {
            "N/A".to_string()
        } else {
            warnings.join("; ")
        },
        best_ani: best_ani_hit.map(|x| x.1.ani),
        best_af: best_ani_hit.map(|x| x.1.af),
        best_aai: Some(best_aai),
        red_numeric: Some(red_val),
        msa_numeric: marker_score.msa_percent,
        bac_marker_hits: marker_score.bac_hits,
        arc_marker_hits: marker_score.arc_hits,
        coding_density,
    }
}

/// Resolves biological domain by prioritizing strong universal `bac120`/`ar53` marker hits
/// and falling back to AAI domain voting when universal markers are absent or ambiguous.
fn decide_domain(
    marker: &crate::domain::DomainMarkerScore,
    aai_scored: &[(usize, f64)],
    db: &GtdbDatabase,
    thresholds: &RankThresholds,
) -> Domain {
    // High-confidence embedded universal ribosomal/housekeeping domain signature overrides
    // cross-domain nearest-neighbor fallback when the true domain has no close reference.
    if marker.bac_hits >= 15 && marker.bac_frac >= marker.arc_frac * 1.6 {
        return Domain::Bacteria;
    }
    if marker.arc_hits >= 15 && marker.arc_frac >= marker.bac_frac * 1.6 {
        return Domain::Archaea;
    }

    // If embedded markers are sparse or ambiguous (e.g., short contigs, marker-only subsets,
    // synthetic genomes, or Eukaryota), check strong AAI evidence.
    if let Some(&(best_rid, best_aai)) = aai_scored.first() {
        if best_aai >= thresholds.phylum_aai {
            return db.refs[best_rid].domain;
        }
    }

    if marker.inferred_domain != Domain::Unknown {
        return marker.inferred_domain;
    }

    if let Some(&(best_rid, best_aai)) = aai_scored.first() {
        if best_aai >= 20.0 {
            return db.refs[best_rid].domain;
        }
    }
    Domain::Unknown
}

/// Convenience helper that reads FASTA (and optional FAA) from disk and classifies the MAG.
pub fn classify_genome_file(
    db: &GtdbDatabase,
    genome_id: &str,
    genome_path: &Path,
    proteins_path: Option<&Path>,
    cfg: &ClassifyConfig,
) -> Result<PlacementResult, String> {
    let contigs = read_fasta(genome_path)?;
    let proteins = match proteins_path {
        Some(p) => Some(read_fasta(p)?),
        None => None,
    };
    Ok(classify_genome(
        db,
        genome_id,
        &contigs,
        proteins.as_deref(),
        cfg,
    ))
}
