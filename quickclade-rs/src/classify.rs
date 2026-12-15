//! Multi-signal taxonomic classification (25-mer FracMinHash + built-in 16S/18S SSU rRNA +
//! 1-5-mer composition spectra), empirical per-rank confidence calibration, and intra-bin
//! contamination auditing.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::db::{
    format_taxonomy, lineage_prefix, rank_is_named, QuickCladeDb, N_RANKS, RANK_LETTERS,
    RANK_PREFIXES,
};
use crate::fastx::{collect_input_paths, read_all_records, stem_id, SeqRecord};
use crate::sketch::{
    containment_to_ani, finalize_sketch_u32, finalize_sketch_u64,
    sketch_dna_25mers_excluding_into, sketch_ssu_15mers_into,
};
use crate::spectra::{
    coarse_k4_dist, comp_distance, expected_length_noise, CladeSpectrum, SpectrumCounter,
};
use crate::ssu::{extract_ssu_from_contig, rrna_operon_intervals, ExtractedSsu, SsuDomain};

/// Classification granularity mode.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum ClassifyMode {
    Contig,
    Bin,
}

/// Configuration for `quickclade-rs classify`.
#[derive(Clone, Debug)]
pub struct ClassifyConfig {
    pub mode: ClassifyMode,
    pub threads: usize,
    pub min_len: usize,
    pub shortlist: usize,
    pub min_conf: f32,
    pub use_sketch: bool,
    pub use_ssu: bool,
    pub check_bin_consistency: bool,
    pub min_contig_len: usize,
}

impl Default for ClassifyConfig {
    fn default() -> Self {
        Self {
            mode: ClassifyMode::Contig,
            threads: 2,
            min_len: 0,
            shortlist: 16,
            min_conf: 0.50,
            use_sketch: true,
            use_ssu: true,
            check_bin_consistency: false,
            min_contig_len: 2000,
        }
    }
}

/// Extracted multi-signal features for a single query (contig or bin).
struct QueryFeatures {
    valid_bp: u64,
    n_contigs: usize,
    spectrum: CladeSpectrum,
    dna_hashes: Vec<u64>,
    ssu_kmers: Vec<u32>,
    ssu_domain: SsuDomain,
    ssu_best_score: f32,
    ssu_best_blocks: usize,
}

/// Classification result for a single contig or MAG bin.
#[derive(Clone, Debug)]
pub struct ClassificationResult {
    pub query_id: String,
    pub mode: &'static str,
    pub total_bp: u64,
    pub n_contigs: usize,
    pub gc: f32,
    pub assigned_taxonomy: String,
    pub assigned_ranks: [String; N_RANKS],
    pub assigned_rank: &'static str,
    pub nearest_ref_id: String,
    pub nearest_ref_taxonomy: String,
    pub method: String,
    pub ani_25mer: f32,
    pub sketch_hits: u32,
    pub query_sketch_len: u32,
    pub ssu_gene: &'static str,
    pub ssu_id: f32,
    pub ssu_hits: u32,
    pub comp_dist: f32,
    pub abs_dist: f32,
    pub cos_dist: f32,
    pub jsd_dist: f32,
    pub second_clade_dist: f32,
    pub conf: [f32; N_RANKS],
}

/// Intra-bin taxonomic consistency audit result (`--check-bin-consistency`).
#[derive(Clone, Debug)]
pub struct BinConsistencyResult {
    pub bin_id: String,
    pub status: &'static str,
    pub n_contigs_total: usize,
    pub n_contigs_evaluated: usize,
    pub total_bp: u64,
    pub evaluated_bp: u64,
    pub dominant_domain: String,
    pub dominant_phylum: String,
    pub dominant_family: String,
    pub dominant_family_bp_frac: f32,
    pub n_conflicting_contigs: usize,
    pub conflicting_bp: u64,
    pub conflicting_bp_frac: f32,
    pub contaminant_families: String,
    pub contaminant_phyla: String,
}

/// Build multi-signal features from a slice of sequence records (1 record for contig, many for bin).
fn extract_query_features(
    records: &[&[u8]],
    scale: u32,
    use_sketch: bool,
    use_ssu: bool,
) -> QueryFeatures {
    let mut counter = SpectrumCounter::new();
    let mut dna_hashes = Vec::new();
    let mut ssu_kmers = Vec::new();
    let mut best_ssu_domain = SsuDomain::None;
    let mut best_ssu_score = 0.0f32;
    let mut best_ssu_blocks = 0usize;

    for seq in records {
        counter.accumulate(seq);
        let ssus: Vec<ExtractedSsu> = if use_ssu || use_sketch {
            extract_ssu_from_contig(seq)
        } else {
            Vec::new()
        };
        if use_sketch {
            let rrna_mask = rrna_operon_intervals(&ssus, seq.len());
            sketch_dna_25mers_excluding_into(seq, scale, &rrna_mask, &mut dna_hashes);
        }
        if use_ssu {
            for ssu in ssus {
                if ssu.score > best_ssu_score {
                    best_ssu_score = ssu.score;
                    best_ssu_domain = ssu.domain;
                    best_ssu_blocks = ssu.n_blocks;
                }
                sketch_ssu_15mers_into(&ssu.seq, &mut ssu_kmers);
            }
        }
    }

    if use_sketch {
        finalize_sketch_u64(&mut dna_hashes);
    }
    if use_ssu {
        finalize_sketch_u32(&mut ssu_kmers);
    }

    QueryFeatures {
        valid_bp: counter.valid_bp(),
        n_contigs: records.len(),
        spectrum: counter.finalize(),
        dna_hashes,
        ssu_kmers,
        ssu_domain: best_ssu_domain,
        ssu_best_score: best_ssu_score,
        ssu_best_blocks: best_ssu_blocks,
    }
}

/// Classify a single query (contig or bin) against `db` using 3-signal fusion.
pub fn classify_sequences(
    db: &QuickCladeDb,
    query_id: &str,
    records: &[&[u8]],
    cfg: &ClassifyConfig,
) -> ClassificationResult {
    let q = extract_query_features(records, db.scale, cfg.use_sketch, cfg.use_ssu);
    classify_from_features(db, query_id, &q, cfg)
}

fn classify_from_features(
    db: &QuickCladeDb,
    query_id: &str,
    q: &QueryFeatures,
    cfg: &ClassifyConfig,
) -> ClassificationResult {
    let mode_str = match cfg.mode {
        ClassifyMode::Contig => "contig",
        ClassifyMode::Bin => "bin",
    };

    let empty_ranks: [String; N_RANKS] = std::array::from_fn(|i| RANK_PREFIXES[i].to_string());
    if db.refs.is_empty() || q.valid_bp < 50 {
        return ClassificationResult {
            query_id: query_id.to_string(),
            mode: mode_str,
            total_bp: q.valid_bp,
            n_contigs: q.n_contigs,
            gc: q.spectrum.gc,
            assigned_taxonomy: format_taxonomy(&empty_ranks),
            assigned_ranks: empty_ranks,
            assigned_rank: "U",
            nearest_ref_id: "N/A".to_string(),
            nearest_ref_taxonomy: "N/A".to_string(),
            method: "unclassified".to_string(),
            ani_25mer: 0.0,
            sketch_hits: 0,
            query_sketch_len: q.dna_hashes.len() as u32,
            ssu_gene: q.ssu_domain.gene_name(),
            ssu_id: 0.0,
            ssu_hits: 0,
            comp_dist: 1.0,
            abs_dist: 1.0,
            cos_dist: 1.0,
            jsd_dist: 1.0,
            second_clade_dist: 1.0,
            conf: [0.0; N_RANKS],
        };
    }

    let n_refs = db.refs.len();

    // Signal 1: 25-mer FracMinHash sketch lookup.
    let mut best_sketch_idx: Option<usize> = None;
    let mut best_sketch_hits = 0u32;
    let mut best_sketch_ani = 0.0f32;
    let mut second_species_ani = 0.0f32;
    let sketch_counts = if cfg.use_sketch && !q.dna_hashes.is_empty() {
        db.dna_index.query_counts(&q.dna_hashes, n_refs)
    } else {
        vec![0u32; n_refs]
    };
    let min_sketch_hits: u32 = if q.dna_hashes.len() < 6 { 3 } else { 4 };
    if cfg.use_sketch && !q.dna_hashes.is_empty() {
        for &hits in sketch_counts.iter() {
            if hits > best_sketch_hits {
                best_sketch_hits = hits;
            }
        }
        if best_sketch_hits > 0 {
            let mut best_comp = f32::INFINITY;
            let mut best_len_diff = usize::MAX;
            let q_len = q.dna_hashes.len();
            for (i, &hits) in sketch_counts.iter().enumerate() {
                if hits != best_sketch_hits {
                    continue;
                }
                let cd = comp_distance(&q.spectrum, &db.refs[i].spectrum, q.valid_bp).total;
                let len_diff = (db.refs[i].dna_sketch_len as usize).abs_diff(q_len);
                if best_sketch_idx.is_none()
                    || cd + 1e-6 < best_comp
                    || ((cd - best_comp).abs() <= 1e-6 && len_diff < best_len_diff)
                {
                    best_sketch_idx = Some(i);
                    best_comp = cd;
                    best_len_diff = len_diff;
                }
            }
        }
        if let Some(bi) = best_sketch_idx {
            best_sketch_ani =
                containment_to_ani(best_sketch_hits, q.dna_hashes.len(), db.dna_k as usize);
            let best_sp = &db.refs[bi].ranks[6];
            for (i, &hits) in sketch_counts.iter().enumerate() {
                if hits > 0 && &db.refs[i].ranks[6] != best_sp {
                    let a = containment_to_ani(hits, q.dna_hashes.len(), db.dna_k as usize);
                    if a > second_species_ani {
                        second_species_ani = a;
                    }
                }
            }
        }
    }
    let strong_sketch =
        q.dna_hashes.len() >= 4 && best_sketch_hits >= min_sketch_hits && best_sketch_ani >= 0.93;

    // Signal 2: Built-in 16S/18S SSU rRNA 15-mer lookup + zero-DB domain anchor.
    let mut best_ssu_idx: Option<usize> = None;
    let mut best_ssu_hits = 0u32;
    let mut best_ssu_id = 0.0f32;
    let ssu_counts = if cfg.use_ssu && q.ssu_kmers.len() >= 100 {
        db.ssu_index.query_counts(&q.ssu_kmers, n_refs)
    } else {
        vec![0u32; n_refs]
    };
    if cfg.use_ssu && q.ssu_kmers.len() >= 100 {
        for &hits in ssu_counts.iter() {
            if hits > best_ssu_hits {
                best_ssu_hits = hits;
            }
        }
        if best_ssu_hits >= 15 {
            let mut best_comp = f32::INFINITY;
            let mut best_len_diff = usize::MAX;
            let q_len = q.ssu_kmers.len();
            for (i, &hits) in ssu_counts.iter().enumerate() {
                if hits != best_ssu_hits {
                    continue;
                }
                let cd = comp_distance(&q.spectrum, &db.refs[i].spectrum, q.valid_bp).total;
                let len_diff = (db.refs[i].ssu_kmer_len as usize).abs_diff(q_len);
                if best_ssu_idx.is_none()
                    || cd + 1e-6 < best_comp
                    || ((cd - best_comp).abs() <= 1e-6 && len_diff < best_len_diff)
                {
                    best_ssu_idx = Some(i);
                    best_comp = cd;
                    best_len_diff = len_diff;
                }
            }
            best_ssu_id = containment_to_ani(best_ssu_hits, q.ssu_kmers.len(), db.ssu_k as usize);
        } else {
            best_ssu_idx = None;
            best_ssu_hits = 0;
        }
    }

    let strong_ssu_domain =
        cfg.use_ssu && q.ssu_domain != SsuDomain::None && q.ssu_best_blocks >= 4 && q.ssu_best_score >= 650.0;
    let ssu_domain_in_db = strong_ssu_domain
        && db
            .refs
            .iter()
            .any(|r| r.ranks[0] == q.ssu_domain.label());

    // Signal 3: GC pre-filter -> 4-mer coarse shortlist -> exact k = 1..5 composition distance.
    let shortlist_cap = cfg.shortlist.max(12).min(n_refs);
    let mut candidates: Vec<usize> = Vec::with_capacity(shortlist_cap + 6);
    if n_refs <= shortlist_cap {
        candidates.extend(0..n_refs);
    } else {
        // Stage 3a: GC pre-filter.
        let mut gc_cands: Vec<(f32, usize)> = Vec::with_capacity(n_refs);
        for (i, rg) in db.refs.iter().enumerate() {
            let dg = (q.spectrum.gc - rg.spectrum.gc).abs();
            if dg <= 0.18 {
                gc_cands.push((dg, i));
            }
        }
        if gc_cands.len() < shortlist_cap {
            gc_cands.clear();
            for (i, rg) in db.refs.iter().enumerate() {
                gc_cands.push(((q.spectrum.gc - rg.spectrum.gc).abs(), i));
            }
            gc_cands.sort_by(|a, b| a.0.total_cmp(&b.0));
            gc_cands.truncate(shortlist_cap * 2);
        }
        // Stage 3b: Coarse 4-mer L1 shortlist.
        let mut coarse: Vec<(f32, usize)> = gc_cands
            .into_iter()
            .map(|(_, i)| (coarse_k4_dist(&q.spectrum, &db.refs[i].spectrum), i))
            .collect();
        coarse.sort_by(|a, b| a.0.total_cmp(&b.0));
        coarse.truncate(shortlist_cap);
        candidates.extend(coarse.into_iter().map(|(_, i)| i));

        // Keep the closest representative from each domain so cross-domain gaps remain exact.
        let mut best_by_dom: HashMap<&str, (f32, usize)> = HashMap::new();
        for (i, rg) in db.refs.iter().enumerate() {
            let d4 = coarse_k4_dist(&q.spectrum, &rg.spectrum);
            let e = best_by_dom.entry(rg.ranks[0].as_str()).or_insert((f32::INFINITY, i));
            if d4 < e.0 {
                *e = (d4, i);
            }
        }
        for (_, idx) in best_by_dom.into_values() {
            if !candidates.contains(&idx) {
                candidates.push(idx);
            }
        }
    }

    // Ensure top Signal 1 & Signal 2 hits are included in exact composition scoring.
    if let Some(si) = best_sketch_idx {
        if !candidates.contains(&si) {
            candidates.push(si);
        }
    }
    if let Some(ri) = best_ssu_idx {
        if !candidates.contains(&ri) {
            candidates.push(ri);
        }
    }

    // Stage 3c: Exact multi-scale k = 1..5 distance on shortlist.
    let mut scored: Vec<(usize, crate::spectra::CompDistance)> = candidates
        .into_iter()
        .map(|i| (i, comp_distance(&q.spectrum, &db.refs[i].spectrum, q.valid_bp)))
        .collect();
    scored.sort_by(|a, b| a.1.total.total_cmp(&b.1.total));

    // Zero-DB SSU domain override when the detected SSU domain is absent from the reference DB
    // (e.g., an Archaeon queried against a Bacteria/Eukarya-only database).
    if strong_ssu_domain && !ssu_domain_in_db && !strong_sketch {
        let mut ranks = empty_ranks.clone();
        ranks[0] = q.ssu_domain.label().to_string();
        let mut conf = [0.0f32; N_RANKS];
        conf[0] = (0.88 + 0.015 * (q.ssu_best_blocks as f32).min(7.0)).min(0.98);
        let top_comp = scored[0];
        return ClassificationResult {
            query_id: query_id.to_string(),
            mode: mode_str,
            total_bp: q.valid_bp,
            n_contigs: q.n_contigs,
            gc: q.spectrum.gc,
            assigned_taxonomy: format_taxonomy(&ranks),
            assigned_ranks: ranks,
            assigned_rank: "d",
            nearest_ref_id: "N/A".to_string(),
            nearest_ref_taxonomy: "N/A".to_string(),
            method: "ssu_domain_only".to_string(),
            ani_25mer: best_sketch_ani,
            sketch_hits: best_sketch_hits,
            query_sketch_len: q.dna_hashes.len() as u32,
            ssu_gene: q.ssu_domain.gene_name(),
            ssu_id: best_ssu_id,
            ssu_hits: best_ssu_hits,
            comp_dist: top_comp.1.total,
            abs_dist: top_comp.1.abs_dist,
            cos_dist: top_comp.1.cos_dist,
            jsd_dist: top_comp.1.jsd_dist,
            second_clade_dist: top_comp.1.total,
            conf,
        };
    }

    // Pick best composition candidate, constraining to the zero-DB SSU domain when strongly present.
    let best_comp_entry = if strong_ssu_domain && ssu_domain_in_db && !strong_sketch {
        scored
            .iter()
            .copied()
            .find(|(idx, _)| db.refs[*idx].ranks[0] == q.ssu_domain.label())
            .unwrap_or(scored[0])
    } else {
        scored[0]
    };

    // 3-signal fusion to choose anchor reference genome.
    let (chosen_idx, method) = if strong_sketch {
        let bi = best_sketch_idx.unwrap();
        let m = if best_ssu_idx.is_some() && best_ssu_id >= 0.85 {
            "sketch25+ssu+comp"
        } else {
            "sketch25+comp"
        };
        (bi, m.to_string())
    } else if let Some(ri) = best_ssu_idx {
        if best_ssu_id >= 0.85 && best_ssu_hits >= 25 {
            (ri, "ssu+comp".to_string())
        } else if strong_ssu_domain {
            (best_comp_entry.0, "ssu_domain+comp".to_string())
        } else {
            (best_comp_entry.0, "comp_only".to_string())
        }
    } else if strong_ssu_domain {
        (best_comp_entry.0, "ssu_domain+comp".to_string())
    } else {
        (best_comp_entry.0, "comp_only".to_string())
    };

    let chosen_ref = &db.refs[chosen_idx];
    let chosen_comp = scored
        .iter()
        .find(|(idx, _)| *idx == chosen_idx)
        .map(|(_, d)| *d)
        .unwrap_or_else(|| comp_distance(&q.spectrum, &chosen_ref.spectrum, q.valid_bp));

    // Compute per-rank nearest competing clade distance (guaranteed monotonic across ranks d -> s).
    let mut second_dist = [f32::INFINITY; N_RANKS];
    for &(idx, dist) in &scored {
        let rg = &db.refs[idx];
        for r in 0..N_RANKS {
            if rg.ranks[r] != chosen_ref.ranks[r] && dist.total < second_dist[r] {
                second_dist[r] = dist.total;
            }
        }
    }

    // Refine domain/phylum/class/order/family affinity using own vs nearest competing `.qcdb` centroid.
    let mut centroid_bonus = [0.0f32; N_RANKS];
    for r in 0..5 {
        if !rank_is_named(&chosen_ref.ranks[r]) {
            continue;
        }
        let target_lin = lineage_prefix(&chosen_ref.ranks, r);
        let mut own_idx: Option<usize> = None;
        let mut alt_idx: Option<usize> = None;
        let mut alt_coarse = f32::INFINITY;
        for (ci, c) in db.centroids.iter().enumerate() {
            if c.rank as usize != r {
                continue;
            }
            if c.lineage == target_lin {
                own_idx = Some(ci);
            } else {
                let d4 = coarse_k4_dist(&q.spectrum, &c.spectrum);
                if d4 < alt_coarse {
                    alt_coarse = d4;
                    alt_idx = Some(ci);
                }
            }
        }
        if let (Some(oi), Some(ai)) = (own_idx, alt_idx) {
            let own_d = comp_distance(&q.spectrum, &db.centroids[oi].spectrum, q.valid_bp).total;
            let alt_d = comp_distance(&q.spectrum, &db.centroids[ai].spectrum, q.valid_bp).total;
            centroid_bonus[r] = ((alt_d - own_d) / (own_d + 0.05)).clamp(-0.15, 0.15);
        }
    }

    // Empirical per-rank confidence calibration from composition distance, clade gap, and fragment length.
    let noise = expected_length_noise(q.valid_bp);
    let eff_dist = (chosen_comp.total - 0.65 * noise).max(0.0);
    // Calibrated composition distance midpoints per taxonomic rank (d, p, c, o, f, g, s).
    const RANK_THRESH: [f32; N_RANKS] = [0.24, 0.135, 0.100, 0.076, 0.058, 0.042, 0.028];
    const LEN_HALF: [f32; N_RANKS] = [150.0, 300.0, 500.0, 750.0, 1000.0, 1500.0, 2000.0];
    let l = q.valid_bp as f32;

    let mut conf = [0.0f32; N_RANKS];
    for r in 0..N_RANKS {
        if !rank_is_named(&chosen_ref.ranks[r]) {
            conf[r] = 0.0;
            continue;
        }
        let t_r = RANK_THRESH[r];
        let z = (eff_dist - t_r) / (0.24 * t_r);
        let s_abs = 1.0 / (1.0 + z.exp());

        let s_gap = if second_dist[r].is_finite() {
            let gap = (second_dist[r] - chosen_comp.total).max(0.0);
            let rel_gap = gap / (chosen_comp.total + 0.035);
            (0.40 + 0.60 * (rel_gap / (rel_gap + 0.18))).clamp(0.0, 1.0)
        } else {
            0.78
        };

        let len_rel = l / (l + LEN_HALF[r]);
        let base_c =
            s_abs * (0.38 + 0.62 * s_gap) * (0.55 + 0.45 * len_rel) + centroid_bonus[r] * 0.20;
        conf[r] = base_c.clamp(0.0, 0.99);
    }

    // Fuse Signal 1 (25-mer FracMinHash) confidence boost.
    if strong_sketch && best_sketch_idx == Some(chosen_idx) {
        let h_fac = (best_sketch_hits as f32) / (best_sketch_hits as f32 + 2.0);
        let ani_norm_g = ((best_sketch_ani - 0.88) / 0.12).clamp(0.0, 1.0);
        let ani_norm_s = ((best_sketch_ani - 0.92) / 0.08).clamp(0.0, 1.0);
        let ambig_species_pen = if second_species_ani >= best_sketch_ani - 0.015 && second_species_ani >= 0.93 {
            0.65
        } else {
            1.0
        };
        for r in 0..6 {
            let sc = (0.72 + 0.27 * h_fac) * (0.50 + 0.50 * ani_norm_g);
            conf[r] = conf[r].max(sc.clamp(0.0, 0.999));
        }
        let sp_c = if best_sketch_ani >= 0.95 {
            (0.68 + 0.31 * h_fac) * (0.45 + 0.55 * ani_norm_s) * ambig_species_pen
        } else {
            0.35 * h_fac * ambig_species_pen
        };
        conf[6] = conf[6].max(sp_c.clamp(0.0, 0.999));
    }

    // Fuse Signal 2 (SSU rRNA domain & 15-mer identity) confidence boost.
    // Thresholds account for clustered variable regions (V1-V9) vs conserved stems in 16S/18S,
    // and require composition corroboration at genus/species since SSU alone cannot resolve species.
    if strong_ssu_domain && chosen_ref.ranks[0] == q.ssu_domain.label() {
        conf[0] = conf[0].max(0.96);
    }
    if let Some(ri) = best_ssu_idx {
        if best_ssu_id >= 0.88 && best_ssu_hits >= 20 {
            const SSU_K15_THRESH: [f32; N_RANKS] = [0.80, 0.90, 0.925, 0.945, 0.965, 0.988, 0.996];
            let ssu_ref = &db.refs[ri];
            for r in 0..N_RANKS {
                if chosen_ref.ranks[r] != ssu_ref.ranks[r] || best_ssu_id < SSU_K15_THRESH[r] {
                    continue;
                }
                // Guard genus/species SSU promotion with composition distance when 25-mer sketch is absent.
                if r == 5 && !strong_sketch && eff_dist > 0.050 {
                    continue;
                }
                if r == 6 && !strong_sketch && eff_dist > 0.032 {
                    continue;
                }
                let frac = ((best_ssu_id - SSU_K15_THRESH[r])
                    / (1.0 - SSU_K15_THRESH[r] + 0.005))
                    .clamp(0.0, 1.0);
                let sc = (0.62 + 0.35 * frac).clamp(0.0, 0.98);
                conf[r] = conf[r].max(sc);
            }
        }
    }

    // Enforce monotonic confidence from Domain down to Species.
    for r in 1..N_RANKS {
        conf[r] = conf[r].min(conf[r - 1]);
    }

    // Truncate assigned taxonomy at the deepest rank meeting `cfg.min_conf`.
    let mut assigned_ranks = empty_ranks;
    let mut assigned_rank: &'static str = "U";
    for r in 0..N_RANKS {
        if conf[r] >= cfg.min_conf && rank_is_named(&chosen_ref.ranks[r]) {
            assigned_ranks[r] = chosen_ref.ranks[r].clone();
            assigned_rank = RANK_LETTERS[r];
        } else {
            break;
        }
    }

    let sec_report = if second_dist[5].is_finite() {
        second_dist[5]
    } else if second_dist[4].is_finite() {
        second_dist[4]
    } else if second_dist[0].is_finite() {
        second_dist[0]
    } else {
        1.0
    };

    ClassificationResult {
        query_id: query_id.to_string(),
        mode: mode_str,
        total_bp: q.valid_bp,
        n_contigs: q.n_contigs,
        gc: q.spectrum.gc,
        assigned_taxonomy: format_taxonomy(&assigned_ranks),
        assigned_ranks,
        assigned_rank,
        nearest_ref_id: chosen_ref.genome_id.clone(),
        nearest_ref_taxonomy: format_taxonomy(&chosen_ref.ranks),
        method,
        ani_25mer: best_sketch_ani,
        sketch_hits: best_sketch_hits,
        query_sketch_len: q.dna_hashes.len() as u32,
        ssu_gene: q.ssu_domain.gene_name(),
        ssu_id: best_ssu_id,
        ssu_hits: best_ssu_hits,
        comp_dist: chosen_comp.total,
        abs_dist: chosen_comp.abs_dist,
        cos_dist: chosen_comp.cos_dist,
        jsd_dist: chosen_comp.jsd_dist,
        second_clade_dist: sec_report,
        conf,
    }
}

/// Audit intra-bin taxonomic consistency by classifying individual contigs in a MAG bin
/// and flagging contigs confidently assigned to conflicting domains, phyla, or families.
#[allow(dead_code)]
pub fn check_bin_consistency(
    db: &QuickCladeDb,
    bin_id: &str,
    records: &[SeqRecord],
    bin_result: &ClassificationResult,
    cfg: &ClassifyConfig,
) -> BinConsistencyResult {
    let total_bp: u64 = records.iter().map(|r| r.seq.len() as u64).sum();
    let mut contig_cfg = cfg.clone();
    contig_cfg.mode = ClassifyMode::Contig;
    contig_cfg.check_bin_consistency = false;

    let mut min_c = cfg.min_contig_len;
    let mut eval_recs: Vec<&SeqRecord> = records.iter().filter(|r| r.seq.len() >= min_c).collect();
    if eval_recs.is_empty() && min_c > 1000 {
        min_c = 1000;
        eval_recs = records.iter().filter(|r| r.seq.len() >= min_c).collect();
    }

    let mut contig_res: Vec<ClassificationResult> = Vec::with_capacity(eval_recs.len());
    for rec in &eval_recs {
        let slice = [rec.seq.as_slice()];
        contig_res.push(classify_sequences(db, &rec.id, &slice, &contig_cfg));
    }

    summarize_bin_consistency(bin_id, records.len(), total_bp, bin_result, &contig_res)
}

/// Classify a bin and audit its per-contig taxonomic consistency in a single scan over the contigs.
fn classify_bin_single_pass(
    db: &QuickCladeDb,
    bin_id: &str,
    records: &[SeqRecord],
    cfg: &ClassifyConfig,
) -> (ClassificationResult, BinConsistencyResult) {
    let total_bp: u64 = records.iter().map(|r| r.seq.len() as u64).sum();
    let mut min_c = cfg.min_contig_len;
    if !records.iter().any(|r| r.seq.len() >= min_c) && min_c > 1000 {
        min_c = 1000;
    }

    let mut bin_counter = SpectrumCounter::new();
    let mut bin_dna_hashes: Vec<u64> = Vec::new();
    let mut bin_ssu_kmers: Vec<u32> = Vec::new();
    let mut bin_ssu_domain = SsuDomain::None;
    let mut bin_ssu_score = 0.0f32;
    let mut bin_ssu_blocks = 0usize;

    let mut contig_features: Vec<(String, QueryFeatures)> = Vec::new();

    for rec in records {
        let mut c_counter = SpectrumCounter::new();
        c_counter.accumulate(&rec.seq);
        bin_counter.merge_from(&c_counter);

        let ssus = if cfg.use_ssu || cfg.use_sketch {
            extract_ssu_from_contig(&rec.seq)
        } else {
            Vec::new()
        };

        let mut c_hashes = Vec::new();
        if cfg.use_sketch {
            let rrna_mask = rrna_operon_intervals(&ssus, rec.seq.len());
            sketch_dna_25mers_excluding_into(&rec.seq, db.scale, &rrna_mask, &mut c_hashes);
            bin_dna_hashes.extend_from_slice(&c_hashes);
        }

        let mut c_ssu_kmers = Vec::new();
        let mut c_ssu_domain = SsuDomain::None;
        let mut c_ssu_score = 0.0f32;
        let mut c_ssu_blocks = 0usize;
        if cfg.use_ssu {
            for ssu in ssus {
                if ssu.score > c_ssu_score {
                    c_ssu_score = ssu.score;
                    c_ssu_domain = ssu.domain;
                    c_ssu_blocks = ssu.n_blocks;
                }
                if ssu.score > bin_ssu_score {
                    bin_ssu_score = ssu.score;
                    bin_ssu_domain = ssu.domain;
                    bin_ssu_blocks = ssu.n_blocks;
                }
                sketch_ssu_15mers_into(&ssu.seq, &mut c_ssu_kmers);
            }
            bin_ssu_kmers.extend_from_slice(&c_ssu_kmers);
        }

        if rec.seq.len() >= min_c {
            if cfg.use_sketch {
                finalize_sketch_u64(&mut c_hashes);
            }
            if cfg.use_ssu {
                finalize_sketch_u32(&mut c_ssu_kmers);
            }
            contig_features.push((
                rec.id.clone(),
                QueryFeatures {
                    valid_bp: c_counter.valid_bp(),
                    n_contigs: 1,
                    spectrum: c_counter.finalize(),
                    dna_hashes: c_hashes,
                    ssu_kmers: c_ssu_kmers,
                    ssu_domain: c_ssu_domain,
                    ssu_best_score: c_ssu_score,
                    ssu_best_blocks: c_ssu_blocks,
                },
            ));
        }
    }

    if cfg.use_sketch {
        finalize_sketch_u64(&mut bin_dna_hashes);
    }
    if cfg.use_ssu {
        finalize_sketch_u32(&mut bin_ssu_kmers);
    }

    let bin_q = QueryFeatures {
        valid_bp: bin_counter.valid_bp(),
        n_contigs: records.len(),
        spectrum: bin_counter.finalize(),
        dna_hashes: bin_dna_hashes,
        ssu_kmers: bin_ssu_kmers,
        ssu_domain: bin_ssu_domain,
        ssu_best_score: bin_ssu_score,
        ssu_best_blocks: bin_ssu_blocks,
    };
    let bin_res = classify_from_features(db, bin_id, &bin_q, cfg);

    let mut contig_cfg = cfg.clone();
    contig_cfg.mode = ClassifyMode::Contig;
    contig_cfg.check_bin_consistency = false;
    let contig_res: Vec<ClassificationResult> = contig_features
        .iter()
        .map(|(cid, qf)| classify_from_features(db, cid, qf, &contig_cfg))
        .collect();

    let cons = summarize_bin_consistency(bin_id, records.len(), total_bp, &bin_res, &contig_res);
    (bin_res, cons)
}

fn summarize_bin_consistency(
    bin_id: &str,
    n_contigs_total: usize,
    total_bp: u64,
    bin_result: &ClassificationResult,
    contig_res: &[ClassificationResult],
) -> BinConsistencyResult {
    let evaluated_bp: u64 = contig_res.iter().map(|cr| cr.total_bp).sum();

    // Tally confident domain, phylum, and family bp across contigs.
    const DOM_CONF: f32 = 0.78;
    const PHY_CONF: f32 = 0.75;
    const FAM_CONF: f32 = 0.70;

    let mut dom_bp: BTreeMap<String, u64> = BTreeMap::new();
    let mut phy_bp: BTreeMap<String, (usize, u64)> = BTreeMap::new();
    let mut fam_bp: BTreeMap<String, (usize, u64)> = BTreeMap::new();
    let mut fam_called_bp = 0u64;

    for cr in contig_res {
        if cr.conf[0] >= DOM_CONF && rank_is_named(&cr.assigned_ranks[0]) {
            *dom_bp.entry(cr.assigned_ranks[0].clone()).or_default() += cr.total_bp;
        }
        if cr.conf[1] >= PHY_CONF && rank_is_named(&cr.assigned_ranks[1]) {
            let e = phy_bp.entry(cr.assigned_ranks[1].clone()).or_default();
            e.0 += 1;
            e.1 += cr.total_bp;
        }
        if cr.conf[4] >= FAM_CONF && rank_is_named(&cr.assigned_ranks[4]) {
            let e = fam_bp.entry(cr.assigned_ranks[4].clone()).or_default();
            e.0 += 1;
            e.1 += cr.total_bp;
            fam_called_bp += cr.total_bp;
        }
    }

    let dominant_domain = dom_bp
        .iter()
        .max_by_key(|(_, &bp)| bp)
        .map(|(k, _)| k.clone())
        .unwrap_or_else(|| bin_result.assigned_ranks[0].clone());
    let dominant_phylum = phy_bp
        .iter()
        .max_by_key(|(_, &(_, bp))| bp)
        .map(|(k, _)| k.clone())
        .unwrap_or_else(|| bin_result.assigned_ranks[1].clone());
    let dominant_family = fam_bp
        .iter()
        .max_by_key(|(_, &(_, bp))| bp)
        .map(|(k, _)| k.clone())
        .unwrap_or_else(|| bin_result.assigned_ranks[4].clone());

    let mut n_conflicting_contigs = 0usize;
    let mut high_conf_family_conflicts = 0usize;
    let mut conflicting_bp = 0u64;
    let mut contam_fams: BTreeMap<String, (usize, u64)> = BTreeMap::new();
    let mut contam_phys: BTreeMap<String, (usize, u64)> = BTreeMap::new();

    for cr in contig_res {
        let dom_conflict = cr.conf[0] >= DOM_CONF
            && rank_is_named(&cr.assigned_ranks[0])
            && rank_is_named(&dominant_domain)
            && cr.assigned_ranks[0] != dominant_domain;
        let phy_conflict = cr.conf[1] >= PHY_CONF
            && rank_is_named(&cr.assigned_ranks[1])
            && rank_is_named(&dominant_phylum)
            && cr.assigned_ranks[1] != dominant_phylum;
        let fam_conflict = cr.conf[4] >= FAM_CONF
            && rank_is_named(&cr.assigned_ranks[4])
            && rank_is_named(&dominant_family)
            && cr.assigned_ranks[4] != dominant_family;

        if dom_conflict || phy_conflict || fam_conflict {
            n_conflicting_contigs += 1;
            conflicting_bp += cr.total_bp;
            if fam_conflict && cr.conf[4] >= 0.85 {
                high_conf_family_conflicts += 1;
            }
            if fam_conflict {
                let e = contam_fams.entry(cr.assigned_ranks[4].clone()).or_default();
                e.0 += 1;
                e.1 += cr.total_bp;
            } else if phy_conflict {
                let e = contam_fams.entry(cr.assigned_ranks[1].clone()).or_default();
                e.0 += 1;
                e.1 += cr.total_bp;
            } else if dom_conflict {
                let e = contam_fams.entry(cr.assigned_ranks[0].clone()).or_default();
                e.0 += 1;
                e.1 += cr.total_bp;
            }
            if phy_conflict {
                let e = contam_phys.entry(cr.assigned_ranks[1].clone()).or_default();
                e.0 += 1;
                e.1 += cr.total_bp;
            }
        }
    }

    let dom_fam_bp = fam_bp
        .get(&dominant_family)
        .map(|&(_, bp)| bp)
        .unwrap_or(0);
    let unevaluated = contig_res.is_empty() || evaluated_bp == 0;
    let dominant_family_bp_frac = if unevaluated {
        f32::NAN
    } else if fam_called_bp > 0 {
        dom_fam_bp as f32 / fam_called_bp as f32
    } else {
        (evaluated_bp.saturating_sub(conflicting_bp)) as f32 / evaluated_bp as f32
    };
    let conflicting_bp_frac = if unevaluated {
        f32::NAN
    } else {
        conflicting_bp as f32 / evaluated_bp as f32
    };

    let contaminated = !unevaluated
        && (conflicting_bp_frac >= 0.01
            || (n_conflicting_contigs >= 2 && conflicting_bp >= 5000)
            || (high_conf_family_conflicts >= 1 && conflicting_bp >= 5000));

    let status = if unevaluated {
        "UNEVALUATED"
    } else if contaminated {
        "CONTAMINATED"
    } else {
        "CLEAN"
    };

    let contaminant_families = if contam_fams.is_empty() {
        "none".to_string()
    } else {
        contam_fams
            .iter()
            .map(|(k, &(c, bp))| format!("{k}({c},{bp}bp)"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let contaminant_phyla = if contam_phys.is_empty() {
        "none".to_string()
    } else {
        contam_phys
            .iter()
            .map(|(k, &(c, bp))| format!("{k}({c},{bp}bp)"))
            .collect::<Vec<_>>()
            .join(",")
    };

    BinConsistencyResult {
        bin_id: bin_id.to_string(),
        status,
        n_contigs_total,
        n_contigs_evaluated: contig_res.len(),
        total_bp,
        evaluated_bp,
        dominant_domain,
        dominant_phylum,
        dominant_family,
        dominant_family_bp_frac,
        n_conflicting_contigs,
        conflicting_bp,
        conflicting_bp_frac,
        contaminant_families,
        contaminant_phyla,
    }
}

/// Load a two-column contig-to-bin TSV (`contig_id\tbin_id`).
pub fn load_c2b<P: AsRef<Path>>(path: P) -> io::Result<HashMap<String, String>> {
    let f = File::open(path)?;
    let reader = BufReader::new(f);
    let mut map = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        if cols.len() >= 2 {
            if cols[0].eq_ignore_ascii_case("contig_id") || cols[0].eq_ignore_ascii_case("contig") {
                continue;
            }
            map.insert(cols[0].trim().to_string(), cols[1].trim().to_string());
        }
    }
    Ok(map)
}

/// Run classification across input files/directories using `cfg.threads` worker threads.
pub fn run_classify(
    db: &QuickCladeDb,
    inputs: &[String],
    c2b_path: Option<&Path>,
    cfg: &ClassifyConfig,
) -> io::Result<(Vec<ClassificationResult>, Vec<BinConsistencyResult>)> {
    let paths: Vec<PathBuf> = collect_input_paths(inputs)?;
    let n_threads = cfg.threads.max(1);

    match cfg.mode {
        ClassifyMode::Contig => {
            // Load all contigs passing min_len, then classify in parallel.
            let mut records: Vec<SeqRecord> = Vec::new();
            for p in &paths {
                for rec in read_all_records(p)? {
                    if rec.seq.len() >= cfg.min_len {
                        records.push(rec);
                    }
                }
            }
            let n = records.len();
            let next_idx = AtomicUsize::new(0);
            let t = n_threads.min(n.max(1));

            let mut out: Vec<(usize, ClassificationResult)> = thread::scope(|s| {
                let mut handles = Vec::with_capacity(t);
                for _ in 0..t {
                    handles.push(s.spawn(|| {
                        let mut local = Vec::new();
                        loop {
                            let i = next_idx.fetch_add(1, Ordering::Relaxed);
                            if i >= n {
                                break;
                            }
                            let rec = &records[i];
                            let slice = [rec.seq.as_slice()];
                            let res = classify_sequences(db, &rec.id, &slice, cfg);
                            local.push((i, res));
                        }
                        local
                    }));
                }
                let mut all = Vec::with_capacity(n);
                for h in handles {
                    all.extend(h.join().expect("contig worker panicked"));
                }
                all
            });
            out.sort_by_key(|(i, _)| *i);
            Ok((out.into_iter().map(|(_, r)| r).collect(), Vec::new()))
        }
        ClassifyMode::Bin => {
            // Either group an assembly FASTA by `--c2b`, or treat each input FASTA as one bin.
            let bins: Vec<(String, Vec<SeqRecord>)> = if let Some(c2b_p) = c2b_path {
                let c2b = load_c2b(c2b_p)?;
                let mut grouped: BTreeMap<String, Vec<SeqRecord>> = BTreeMap::new();
                for p in &paths {
                    for rec in read_all_records(p)? {
                        if let Some(bin_id) = c2b.get(&rec.id) {
                            grouped.entry(bin_id.clone()).or_default().push(rec);
                        }
                    }
                }
                grouped.into_iter().collect()
            } else {
                let mut list = Vec::with_capacity(paths.len());
                for p in &paths {
                    let bid = stem_id(p);
                    let recs = read_all_records(p)?;
                    list.push((bid, recs));
                }
                list
            };

            let n = bins.len();
            let next_idx = AtomicUsize::new(0);
            let t = n_threads.min(n.max(1));

            let mut out: Vec<(usize, ClassificationResult, Option<BinConsistencyResult>)> =
                thread::scope(|s| {
                    let mut handles = Vec::with_capacity(t);
                    for _ in 0..t {
                        handles.push(s.spawn(|| {
                            let mut local = Vec::new();
                            loop {
                                let i = next_idx.fetch_add(1, Ordering::Relaxed);
                                if i >= n {
                                    break;
                                }
                                let (ref bin_id, ref recs) = bins[i];
                                if cfg.check_bin_consistency {
                                    let (res, cons) =
                                        classify_bin_single_pass(db, bin_id, recs, cfg);
                                    local.push((i, res, Some(cons)));
                                } else {
                                    let slices: Vec<&[u8]> =
                                        recs.iter().map(|r| r.seq.as_slice()).collect();
                                    let res = classify_sequences(db, bin_id, &slices, cfg);
                                    local.push((i, res, None));
                                }
                            }
                            local
                        }));
                    }
                    let mut all = Vec::with_capacity(n);
                    for h in handles {
                        all.extend(h.join().expect("bin worker panicked"));
                    }
                    all
                });

            out.sort_by_key(|(i, _, _)| *i);
            let mut results = Vec::with_capacity(n);
            let mut consistency = Vec::new();
            for (_, r, c) in out {
                results.push(r);
                if let Some(bc) = c {
                    consistency.push(bc);
                }
            }
            Ok((results, consistency))
        }
    }
}

/// Write classification results as TSV.
pub fn write_results_tsv<P: AsRef<Path>>(
    path: P,
    results: &[ClassificationResult],
) -> io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "query_id\tmode\ttotal_bp\tn_contigs\tgc\tassigned_rank\tassigned_taxonomy\tnearest_ref_id\tnearest_ref_taxonomy\tmethod\tani_25mer\tsketch_hits\tquery_sketch_len\tssu_gene\tssu_id\tssu_hits\tcomp_dist\tabs_dist\tcos_dist\tjsd_dist\tsecond_clade_dist\tconf_d\tconf_p\tconf_c\tconf_o\tconf_f\tconf_g\tconf_s"
    )?;
    for r in results {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
            r.query_id,
            r.mode,
            r.total_bp,
            r.n_contigs,
            r.gc,
            r.assigned_rank,
            r.assigned_taxonomy,
            r.nearest_ref_id,
            r.nearest_ref_taxonomy,
            r.method,
            r.ani_25mer * 100.0,
            r.sketch_hits,
            r.query_sketch_len,
            r.ssu_gene,
            r.ssu_id * 100.0,
            r.ssu_hits,
            r.comp_dist,
            r.abs_dist,
            r.cos_dist,
            r.jsd_dist,
            r.second_clade_dist,
            r.conf[0],
            r.conf[1],
            r.conf[2],
            r.conf[3],
            r.conf[4],
            r.conf[5],
            r.conf[6],
        )?;
    }
    w.flush()
}

/// Write intra-bin consistency audit results as TSV.
pub fn write_consistency_tsv<P: AsRef<Path>>(
    path: P,
    rows: &[BinConsistencyResult],
) -> io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "bin_id\tstatus\tn_contigs_total\tn_contigs_evaluated\ttotal_bp\tevaluated_bp\tdominant_domain\tdominant_phylum\tdominant_family\tdominant_family_bp_frac\tn_conflicting_contigs\tconflicting_bp\tconflicting_bp_frac\tcontaminant_families\tcontaminant_phyla"
    )?;
    let fmt_frac = |v: f32| -> String {
        if v.is_finite() {
            format!("{v:.4}")
        } else {
            "NA".to_string()
        }
    };
    for b in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            b.bin_id,
            b.status,
            b.n_contigs_total,
            b.n_contigs_evaluated,
            b.total_bp,
            b.evaluated_bp,
            b.dominant_domain,
            b.dominant_phylum,
            b.dominant_family,
            fmt_frac(b.dominant_family_bp_frac),
            b.n_conflicting_contigs,
            b.conflicting_bp,
            fmt_frac(b.conflicting_bp_frac),
            b.contaminant_families,
            b.contaminant_phyla,
        )?;
    }
    w.flush()
}
