//! Exact BUSCO v5 single-copy/duplicated/fragmented/missing marker classification,
//! domain calling (`Eukarya` / `Partial_Eukarya` / `Non_Eukarya`), and diploid-vs-chimera
//! heterozygosity discrimination (`--ploidy-check`).

use std::collections::HashMap;

use crate::fasta::{aa_to_idx, contig_gc, tnf_cosine_similarity, AssemblyStats, FastaRecord, TnfIndex};
use crate::hmm::{MarkerProfile, TbloutHit};
use crate::odb::EukOdb;
use crate::search::{pairwise_aa_identity, MarkerHit, PreparedProfile};

/// BUSCO v5 per-marker status.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MarkerStatus {
    CompleteSingle,
    CompleteDuplicated,
    Fragmented,
    Missing,
}

impl MarkerStatus {
    pub fn as_busco_str(self) -> &'static str {
        match self {
            MarkerStatus::CompleteSingle => "Complete",
            MarkerStatus::CompleteDuplicated => "Duplicated",
            MarkerStatus::Fragmented => "Fragmented",
            MarkerStatus::Missing => "Missing",
        }
    }
}

/// Classification of an individual duplicate copy under `--ploidy-check`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CopyClass {
    Primary,
    AllelicDiploid,
    DivergentContaminant,
    Fragment,
}

impl CopyClass {
    pub fn as_str(self) -> &'static str {
        match self {
            CopyClass::Primary => "primary",
            CopyClass::AllelicDiploid => "allelic_diploid",
            CopyClass::DivergentContaminant => "contaminant",
            CopyClass::Fragment => "fragment",
        }
    }
}

/// Annotated hit row for `full_table.tsv`.
#[derive(Debug, Clone)]
pub struct AnnotatedMarkerRow {
    pub marker_id: String,
    pub marker_name: String,
    pub category: String,
    pub description: String,
    pub status: MarkerStatus,
    pub seq_id: String,
    pub gene_start: usize,
    pub gene_end: usize,
    pub strand: char,
    pub bitscore: f32,
    pub aligned_len: usize,
    pub identity: f32,
    pub copy_class: CopyClass,
    pub pair_aa_identity: Option<f64>,
}

/// Ploidy vs inter-species contamination diagnostics.
#[derive(Debug, Clone, Default)]
pub struct PloidyDiagnostics {
    pub n_dup_markers: usize,
    pub n_extra_copies: usize,
    pub n_allelic_copies: usize,
    pub n_divergent_copies: usize,
    pub median_dup_aa_identity: f64,
    pub mean_dup_gc_diff: f64,
    pub mean_dup_tnf_cos: f64,
}

/// Complete BUSCO assessment result for one MAG, assembly, or proteome.
#[derive(Debug, Clone)]
pub struct AssessmentResult {
    pub name: String,
    pub mode: String,
    pub domain_call: String,
    pub n_markers: usize,
    pub n_complete: usize,
    pub n_single: usize,
    pub n_duplicated: usize,
    pub n_fragmented: usize,
    pub n_missing: usize,
    pub completeness_pct: f64,
    pub single_copy_pct: f64,
    pub duplicated_pct: f64,
    pub est_contamination_pct: f64,
    pub fragmented_pct: f64,
    pub missing_pct: f64,
    pub stats: AssemblyStats,
    pub diploid_flag: String,
    pub busco_notation: String,
    pub ploidy: PloidyDiagnostics,
    pub wall_sec: f64,
    pub rows: Vec<AnnotatedMarkerRow>,
}

/// Formats exact BUSCO v5 short summary notation:
/// `C:96.7%[S:95.0%,D:1.7%],F:1.7%,M:1.6%,n:72`
pub fn format_busco_notation(
    n_single: usize,
    n_duplicated: usize,
    n_fragmented: usize,
    n_missing: usize,
    n_markers: usize,
) -> String {
    if n_markers == 0 {
        return "C:0.0%[S:0.0%,D:0.0%],F:0.0%,M:0.0%,n:0".to_string();
    }
    let nf = n_markers as f64;
    let c = 100.0 * ((n_single + n_duplicated) as f64) / nf;
    let s = 100.0 * (n_single as f64) / nf;
    let d = 100.0 * (n_duplicated as f64) / nf;
    let f = 100.0 * (n_fragmented as f64) / nf;
    let m = 100.0 * (n_missing as f64) / nf;
    format!(
        "C:{:.1}%[S:{:.1}%,D:{:.1}%],F:{:.1}%,M:{:.1}%,n:{}",
        c, s, d, f, m, n_markers
    )
}

/// Computes complete-hit minimum aligned length threshold matching BUSCO v5:
/// `(length_mean - 2 * sigma).max(0.0)`, substituting `sigma = 1.0` when `length_sigma <= 0.0`.
#[inline]
pub fn min_complete_length(marker: &MarkerProfile) -> f32 {
    let sigma = if marker.length_sigma > 0.0 {
        marker.length_sigma
    } else {
        1.0
    };
    (marker.length_mean - 2.0 * sigma).max(0.0)
}

/// Evaluates marker hits against an `EukOdb`, running BUSCO v5 classification and optional
/// diploid-vs-chimera discrimination (`ploidy_check`).
pub fn evaluate_hits(
    sample_name: &str,
    mode: &str,
    odb: &EukOdb,
    hits: &[MarkerHit],
    stats: AssemblyStats,
    contigs: Option<&[FastaRecord]>,
    ploidy_check: bool,
    wall_sec: f64,
) -> AssessmentResult {
    let n_markers = odb.markers.len();
    let mut by_marker: Vec<Vec<&MarkerHit>> = vec![Vec::new(); n_markers];
    for h in hits {
        if h.marker_idx < n_markers && h.bitscore >= odb.markers[h.marker_idx].score_cutoff {
            by_marker[h.marker_idx].push(h);
        }
    }
    for group in &mut by_marker {
        group.sort_by(|a, b| {
            b.bitscore
                .total_cmp(&a.bitscore)
                .then_with(|| a.seq_id.cmp(&b.seq_id))
                .then_with(|| a.gene_start.cmp(&b.gene_start))
        });
    }

    // Lazily cache per-contig GC & TNF vectors only for contigs participating in duplicated markers
    let tnf_index = TnfIndex::new();
    let mut contig_gc_cache: HashMap<usize, f64> = HashMap::new();
    let mut contig_tnf_cache: HashMap<usize, [f32; 136]> = HashMap::new();

    let mut n_single = 0usize;
    let mut n_duplicated = 0usize;
    let mut n_fragmented = 0usize;
    let mut n_missing = 0usize;

    let mut ploidy = PloidyDiagnostics::default();
    let mut dup_aa_ids: Vec<f64> = Vec::new();
    let mut dup_gc_diffs: Vec<f64> = Vec::new();
    let mut dup_tnf_coss: Vec<f64> = Vec::new();
    let mut rows: Vec<AnnotatedMarkerRow> = Vec::with_capacity(n_markers + 16);

    for (mi, marker) in odb.markers.iter().enumerate() {
        let min_len = min_complete_length(marker);
        let group = &by_marker[mi];

        if group.is_empty() {
            n_missing += 1;
            rows.push(AnnotatedMarkerRow {
                marker_id: marker.id.clone(),
                marker_name: marker.name.clone(),
                category: marker.category.clone(),
                description: marker.description.clone(),
                status: MarkerStatus::Missing,
                seq_id: "-".to_string(),
                gene_start: 0,
                gene_end: 0,
                strand: '.',
                bitscore: 0.0,
                aligned_len: 0,
                identity: 0.0,
                copy_class: CopyClass::Fragment,
                pair_aa_identity: None,
            });
            continue;
        }

        let mut complete_hits: Vec<&MarkerHit> = Vec::new();
        let mut frag_hits: Vec<&MarkerHit> = Vec::new();
        for &h in group {
            // Unknown or zero aligned length cannot qualify as Complete even when min_len == 0.
            if h.aligned_len > 0 && (h.aligned_len as f32) >= min_len {
                complete_hits.push(h);
            } else {
                frag_hits.push(h);
            }
        }

        if complete_hits.is_empty() {
            n_fragmented += 1;
            let best = frag_hits[0];
            rows.push(AnnotatedMarkerRow {
                marker_id: marker.id.clone(),
                marker_name: marker.name.clone(),
                category: marker.category.clone(),
                description: marker.description.clone(),
                status: MarkerStatus::Fragmented,
                seq_id: best.seq_id.clone(),
                gene_start: best.gene_start,
                gene_end: best.gene_end,
                strand: if best.strand >= 0 { '+' } else { '-' },
                bitscore: best.bitscore,
                aligned_len: best.aligned_len,
                identity: best.identity,
                copy_class: CopyClass::Fragment,
                pair_aa_identity: None,
            });
        } else if complete_hits.len() == 1 {
            n_single += 1;
            let best = complete_hits[0];
            rows.push(AnnotatedMarkerRow {
                marker_id: marker.id.clone(),
                marker_name: marker.name.clone(),
                category: marker.category.clone(),
                description: marker.description.clone(),
                status: MarkerStatus::CompleteSingle,
                seq_id: best.seq_id.clone(),
                gene_start: best.gene_start,
                gene_end: best.gene_end,
                strand: if best.strand >= 0 { '+' } else { '-' },
                bitscore: best.bitscore,
                aligned_len: best.aligned_len,
                identity: best.identity,
                copy_class: CopyClass::Primary,
                pair_aa_identity: None,
            });
        } else {
            n_duplicated += 1;
            ploidy.n_dup_markers += 1;

            let primary = complete_hits[0];
            rows.push(AnnotatedMarkerRow {
                marker_id: marker.id.clone(),
                marker_name: marker.name.clone(),
                category: marker.category.clone(),
                description: marker.description.clone(),
                status: MarkerStatus::CompleteDuplicated,
                seq_id: primary.seq_id.clone(),
                gene_start: primary.gene_start,
                gene_end: primary.gene_end,
                strand: if primary.strand >= 0 { '+' } else { '-' },
                bitscore: primary.bitscore,
                aligned_len: primary.aligned_len,
                identity: primary.identity,
                copy_class: CopyClass::Primary,
                pair_aa_identity: Some(1.0),
            });

            for &dup in &complete_hits[1..] {
                ploidy.n_extra_copies += 1;
                let aa_id = if !primary.protein_seq.is_empty() && !dup.protein_seq.is_empty() {
                    pairwise_aa_identity(&primary.protein_seq, &dup.protein_seq)
                } else {
                    0.0
                };
                dup_aa_ids.push(aa_id);

                // Compute optional contig GC & TNF concordance in genome mode
                let mut gc_diff_opt = None;
                let mut tnf_cos_opt = None;
                if let (Some(ctgs), Some(c1), Some(c2)) = (contigs, primary.contig_idx, dup.contig_idx) {
                    if c1 < ctgs.len() && c2 < ctgs.len() && ctgs[c1].seq.len() >= 2000 && ctgs[c2].seq.len() >= 2000 {
                        let gc1 = *contig_gc_cache
                            .entry(c1)
                            .or_insert_with(|| contig_gc(&ctgs[c1].seq));
                        let gc2 = *contig_gc_cache
                            .entry(c2)
                            .or_insert_with(|| contig_gc(&ctgs[c2].seq));
                        let gdiff = (gc1 - gc2).abs();
                        gc_diff_opt = Some(gdiff);
                        dup_gc_diffs.push(gdiff);

                        let t1 = *contig_tnf_cache
                            .entry(c1)
                            .or_insert_with(|| tnf_index.compute(&ctgs[c1].seq));
                        let t2 = *contig_tnf_cache
                            .entry(c2)
                            .or_insert_with(|| tnf_index.compute(&ctgs[c2].seq));
                        let tcos = tnf_cosine_similarity(&t1, &t2);
                        tnf_cos_opt = Some(tcos);
                        dup_tnf_coss.push(tcos);
                    }
                }

                let copy_class = if !ploidy_check {
                    ploidy.n_divergent_copies += 1;
                    CopyClass::DivergentContaminant
                } else {
                    classify_duplicate_copy(aa_id, gc_diff_opt, tnf_cos_opt)
                };

                if ploidy_check {
                    match copy_class {
                        CopyClass::AllelicDiploid => ploidy.n_allelic_copies += 1,
                        CopyClass::DivergentContaminant => ploidy.n_divergent_copies += 1,
                        _ => {}
                    }
                }

                rows.push(AnnotatedMarkerRow {
                    marker_id: marker.id.clone(),
                    marker_name: marker.name.clone(),
                    category: marker.category.clone(),
                    description: marker.description.clone(),
                    status: MarkerStatus::CompleteDuplicated,
                    seq_id: dup.seq_id.clone(),
                    gene_start: dup.gene_start,
                    gene_end: dup.gene_end,
                    strand: if dup.strand >= 0 { '+' } else { '-' },
                    bitscore: dup.bitscore,
                    aligned_len: dup.aligned_len,
                    identity: dup.identity,
                    copy_class,
                    pair_aa_identity: Some(aa_id),
                });
            }
        }
    }

    if !dup_aa_ids.is_empty() {
        dup_aa_ids.sort_by(|a, b| a.total_cmp(b));
        ploidy.median_dup_aa_identity = dup_aa_ids[dup_aa_ids.len() / 2];
    }
    if !dup_gc_diffs.is_empty() {
        ploidy.mean_dup_gc_diff = dup_gc_diffs.iter().sum::<f64>() / dup_gc_diffs.len() as f64;
    }
    if !dup_tnf_coss.is_empty() {
        ploidy.mean_dup_tnf_cos = dup_tnf_coss.iter().sum::<f64>() / dup_tnf_coss.len() as f64;
    }

    let n_complete = n_single + n_duplicated;
    let nf = n_markers.max(1) as f64;
    let completeness_pct = 100.0 * (n_complete as f64) / nf;
    let single_copy_pct = 100.0 * (n_single as f64) / nf;
    let duplicated_pct = 100.0 * (n_duplicated as f64) / nf;
    let fragmented_pct = 100.0 * (n_fragmented as f64) / nf;
    let missing_pct = 100.0 * (n_missing as f64) / nf;

    // Est_Contamination counts only divergent (inter-species) extra copies when --ploidy-check is active
    let est_contamination_pct = if ploidy_check {
        100.0 * (ploidy.n_divergent_copies as f64) / nf
    } else {
        100.0 * (ploidy.n_extra_copies as f64) / nf
    };

    let n_detected = n_complete + n_fragmented;
    let domain_call = if n_detected >= 5 || (completeness_pct + fragmented_pct) >= 10.0 {
        "Eukarya".to_string()
    } else if n_detected >= 2 {
        "Partial_Eukarya".to_string()
    } else {
        "Non_Eukarya".to_string()
    };

    let diploid_flag = determine_diploid_flag(
        &domain_call,
        duplicated_pct,
        est_contamination_pct,
        &ploidy,
        ploidy_check,
    );

    let busco_notation =
        format_busco_notation(n_single, n_duplicated, n_fragmented, n_missing, n_markers);

    AssessmentResult {
        name: sample_name.to_string(),
        mode: mode.to_string(),
        domain_call,
        n_markers,
        n_complete,
        n_single,
        n_duplicated,
        n_fragmented,
        n_missing,
        completeness_pct,
        single_copy_pct,
        duplicated_pct,
        est_contamination_pct,
        fragmented_pct,
        missing_pct,
        stats,
        diploid_flag,
        busco_notation,
        ploidy,
        wall_sec,
        rows,
    }
}

/// Classifies a duplicated marker copy as benign diploid allele vs divergent inter-species contaminant.
fn classify_duplicate_copy(
    aa_id: f64,
    gc_diff_opt: Option<f64>,
    tnf_cos_opt: Option<f64>,
) -> CopyClass {
    // High-divergence copies (< 92% AA identity) are inter-species contamination
    if aa_id < 0.92 {
        return CopyClass::DivergentContaminant;
    }
    // Check host-contig GC/TNF discordance when long host contigs are available
    if let (Some(gdiff), Some(tcos)) = (gc_diff_opt, tnf_cos_opt) {
        if gdiff > 0.08 && tcos < 0.75 {
            return CopyClass::DivergentContaminant;
        }
        if aa_id >= 0.96 && gdiff <= 0.06 && tcos >= 0.80 {
            return CopyClass::AllelicDiploid;
        }
        if aa_id >= 0.92 && gdiff <= 0.04 && tcos >= 0.88 {
            return CopyClass::AllelicDiploid;
        }
        if aa_id >= 0.96 {
            return CopyClass::AllelicDiploid;
        }
        return CopyClass::DivergentContaminant;
    }
    // Proteins-only mode (no host contig TNF/GC)
    if aa_id >= 0.95 {
        CopyClass::AllelicDiploid
    } else {
        CopyClass::DivergentContaminant
    }
}

fn determine_diploid_flag(
    domain_call: &str,
    duplicated_pct: f64,
    est_contamination_pct: f64,
    ploidy: &PloidyDiagnostics,
    ploidy_check: bool,
) -> String {
    if domain_call == "Non_Eukarya" {
        return "non_eukarya".to_string();
    }
    if !ploidy_check {
        return if duplicated_pct >= 5.0 {
            "duplicated_unchecked".to_string()
        } else {
            "haploid".to_string()
        };
    }
    let has_contam = est_contamination_pct >= 5.0
        || (ploidy.n_divergent_copies >= 3 && ploidy.n_divergent_copies > ploidy.n_allelic_copies);
    let has_diploid = duplicated_pct >= 5.0
        && ploidy.n_allelic_copies >= 3
        && ploidy.median_dup_aa_identity >= 0.94;

    if has_diploid && has_contam {
        "mixed_diploid_contaminated".to_string()
    } else if has_contam {
        "contaminated".to_string()
    } else if has_diploid || (duplicated_pct >= 5.0 && est_contamination_pct < 5.0) {
        "diploid".to_string()
    } else {
        "haploid".to_string()
    }
}

/// Validates parsed `--tblout`/`--domtblout` hits for finite scores and ODB HMM coordinate bounds.
pub fn validate_tblout_hits_against_odb(
    odb: &EukOdb,
    tbl_hits: &[TbloutHit],
) -> Result<(), String> {
    let mut marker_map: HashMap<&str, usize> = HashMap::new();
    for (i, m) in odb.markers.iter().enumerate() {
        marker_map.insert(m.id.as_str(), i);
        marker_map.insert(m.name.as_str(), i);
    }

    for (idx, h) in tbl_hits.iter().enumerate() {
        if !h.evalue.is_finite() || h.evalue < 0.0 {
            return Err(format!(
                "hit #{} (target '{}', query '{}'): E-value must be finite and >= 0",
                idx + 1,
                h.target_name,
                h.query_name
            ));
        }
        if !h.score.is_finite() {
            return Err(format!(
                "hit #{} (target '{}', query '{}'): score must be finite",
                idx + 1,
                h.target_name,
                h.query_name
            ));
        }
        if let Some(&m_idx) = marker_map.get(h.query_name.as_str()) {
            let m_len = odb.markers[m_idx].length;
            if let (Some(hf), Some(ht)) = (h.hmm_from, h.hmm_to) {
                if hf == 0 || ht < hf || ht > m_len {
                    return Err(format!(
                        "hit #{} (target '{}', query '{}'): hmm coordinates {}..{} out of ODB marker bounds 1..={}",
                        idx + 1,
                        h.target_name,
                        h.query_name,
                        hf,
                        ht,
                        m_len
                    ));
                }
            }
        }
    }
    Ok(())
}

/// Converts external `hmmsearch --tblout` or `--domtblout` hits (paired with optional protein
/// sequences for alignment coordinates and `--ploidy-check` AA identity) into `MarkerHit` records.
///
/// For `--domtblout` hits, aligned HMM length is the non-overlapping union of domain intervals
/// `[hmm_from..=hmm_to]`. For coordinate-less `--tblout` hits with `-i` proteins supplied, each
/// hit protein is aligned against its matched HMM profile to obtain true HMM coverage rather than
/// full protein length. Without coordinates or protein sequences, aligned length is reported as `0`
/// instead of fabricating `length_mean`.
pub fn hits_from_tblout(
    odb: &EukOdb,
    tbl_hits: &[TbloutHit],
    proteins: Option<&[FastaRecord]>,
) -> Vec<MarkerHit> {
    let mut marker_map: HashMap<&str, usize> = HashMap::new();
    for (i, m) in odb.markers.iter().enumerate() {
        marker_map.insert(m.id.as_str(), i);
        marker_map.insert(m.name.as_str(), i);
    }

    let mut prot_map: HashMap<&str, &FastaRecord> = HashMap::new();
    if let Some(prots) = proteins {
        for p in prots {
            prot_map.insert(p.id.as_str(), p);
        }
    }

    // Best-HMM-per-target assignment, preserving all domain intervals for the winning marker.
    let mut best_marker_by_target: HashMap<&str, (usize, f32)> = HashMap::new();
    for h in tbl_hits {
        if proteins.is_some() && !prot_map.contains_key(h.target_name.as_str()) {
            continue;
        }
        let Some(&m_idx) = marker_map.get(h.query_name.as_str()) else {
            continue;
        };
        if !h.score.is_finite() || h.score < odb.markers[m_idx].score_cutoff {
            continue;
        }
        let replace = match best_marker_by_target.get(h.target_name.as_str()) {
            None => true,
            Some(&(prev_m, prev_sc)) => {
                h.score > prev_sc || (h.score == prev_sc && m_idx < prev_m)
            }
        };
        if replace {
            best_marker_by_target.insert(h.target_name.as_str(), (m_idx, h.score));
        }
    }

    // Collect domain coordinate spans for each `(target, winning_marker)` when present.
    let mut dom_spans: HashMap<&str, (Vec<(usize, usize)>, usize, usize)> = HashMap::new();
    for h in tbl_hits {
        let Some(&m_idx) = marker_map.get(h.query_name.as_str()) else {
            continue;
        };
        let Some(&(win_m, _)) = best_marker_by_target.get(h.target_name.as_str()) else {
            continue;
        };
        if m_idx != win_m {
            continue;
        }
        if let (Some(hf), Some(ht)) = (h.hmm_from, h.hmm_to) {
            let entry = dom_spans
                .entry(h.target_name.as_str())
                .or_insert_with(|| (Vec::new(), usize::MAX, 0usize));
            entry.0.push((hf, ht));
            if let (Some(af), Some(at)) = (h.ali_from, h.ali_to) {
                entry.1 = entry.1.min(af);
                entry.2 = entry.2.max(at);
            }
        }
    }

    // Lazily prepare only the profiles needed to align coordinate-less `--tblout` hits with `-i`.
    let mut prof_cache: HashMap<usize, PreparedProfile> = HashMap::new();

    let mut out = Vec::with_capacity(best_marker_by_target.len());
    for (tname, (m_idx, score)) in best_marker_by_target {
        let pseq = prot_map
            .get(tname)
            .map(|p| p.seq.clone())
            .unwrap_or_default();

        if let Some((intervals, ali_start, ali_end)) = dom_spans.get_mut(tname) {
            intervals.sort_unstable();
            let mut merged_len = 0usize;
            let mut cur_s = intervals[0].0;
            let mut cur_e = intervals[0].1;
            let mut min_h = cur_s;
            let mut max_h = cur_e;
            for &(s, e) in &intervals[1..] {
                min_h = min_h.min(s);
                max_h = max_h.max(e);
                if s <= cur_e + 1 {
                    cur_e = cur_e.max(e);
                } else {
                    merged_len += cur_e - cur_s + 1;
                    cur_s = s;
                    cur_e = e;
                }
            }
            merged_len += cur_e - cur_s + 1;
            let g_start = if *ali_start == usize::MAX { 0 } else { *ali_start };
            let g_end = *ali_end;
            out.push(MarkerHit {
                marker_idx: m_idx,
                seq_id: tname.to_string(),
                contig_idx: None,
                gene_start: g_start,
                gene_end: g_end,
                strand: 1,
                bitscore: score,
                aligned_len: merged_len.min(odb.markers[m_idx].length),
                hmm_from: min_h,
                hmm_to: max_h,
                identity: 0.0,
                protein_seq: pseq,
            });
        } else if !pseq.is_empty() {
            let prof = prof_cache
                .entry(m_idx)
                .or_insert_with(|| PreparedProfile::from_marker(m_idx, &odb.markers[m_idx]));
            let enc: Vec<u8> = pseq.iter().map(|&b| aa_to_idx(b)).collect();
            let ali = prof.viterbi_align(&enc);
            out.push(MarkerHit {
                marker_idx: m_idx,
                seq_id: tname.to_string(),
                contig_idx: None,
                gene_start: ali.seq_from,
                gene_end: ali.seq_to,
                strand: 1,
                bitscore: score,
                aligned_len: ali.aligned_len,
                hmm_from: ali.hmm_from,
                hmm_to: ali.hmm_to,
                identity: ali.identity,
                protein_seq: pseq,
            });
        } else {
            out.push(MarkerHit {
                marker_idx: m_idx,
                seq_id: tname.to_string(),
                contig_idx: None,
                gene_start: 0,
                gene_end: 0,
                strand: 1,
                bitscore: score,
                aligned_len: 0,
                hmm_from: 0,
                hmm_to: 0,
                identity: 0.0,
                protein_seq: Vec::new(),
            });
        }
    }
    out.sort_by(|a, b| {
        a.marker_idx
            .cmp(&b.marker_idx)
            .then_with(|| b.bitscore.total_cmp(&a.bitscore))
            .then_with(|| a.seq_id.cmp(&b.seq_id))
    });
    out
}
