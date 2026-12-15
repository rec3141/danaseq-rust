//! Unified data model for all discovered QC, alignment, binning, taxonomy, MGE, and functional modules.

#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use crate::json::JsonWriter;

/// Quality tier classification under standard MIMAG completeness/contamination thresholds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum MagTier {
    Hq,
    Mq,
    Lq,
}

impl MagTier {
    pub fn from_scores(completeness: f64, contamination: f64) -> Self {
        if completeness >= 90.0 && contamination <= 5.0 {
            MagTier::Hq
        } else if completeness >= 50.0 && contamination <= 10.0 {
            MagTier::Mq
        } else {
            MagTier::Lq
        }
    }

    pub fn from_label(s: &str) -> Self {
        match s.trim().to_ascii_uppercase().as_str() {
            "HQ" | "HIGH" => MagTier::Hq,
            "MQ" | "MEDIUM" => MagTier::Mq,
            _ => MagTier::Lq,
        }
    }

    pub fn as_str(&self) -> &'static str {
        match self {
            MagTier::Hq => "HQ",
            MagTier::Mq => "MQ",
            MagTier::Lq => "LQ",
        }
    }
}

#[derive(Debug, Clone)]
pub struct FastqcEntry {
    pub sample: String,
    pub source_file: String,
    pub filename: String,
    pub total_sequences: u64,
    pub total_bases: u64,
    pub gc_pct: f64,
    pub q20_pct: Option<f64>,
    pub q30_pct: Option<f64>,
    pub mean_q: Option<f64>,
    pub min_len: u64,
    pub max_len: u64,
    pub poor_quality: u64,
    pub module_statuses: BTreeMap<String, String>,
    pub per_base_mean_q: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct FastprepEntry {
    pub sample: String,
    pub source_file: String,
    pub raw_pairs: u64,
    pub pairs_after_dedupe: u64,
    pub pairs_after_filter: u64,
    pub pairs_after_qtrim: u64,
    pub merged_pairs: u64,
    pub unmerged_pairs: u64,
    pub dup_rate: f64,
    pub adapter_hit_rate: f64,
    pub phix_hit_rate: f64,
    pub low_entropy_rate: f64,
    pub survival_rate: f64,
    pub merge_rate: f64,
    pub pre_q30_pct: Option<f64>,
    pub post_q30_pct: Option<f64>,
    pub pre_gc_pct: Option<f64>,
    pub post_gc_pct: Option<f64>,
    pub insert_size_mean: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct FiltlongEntry {
    pub sample: String,
    pub source_file: String,
    pub total_reads: u64,
    pub input_bases: u64,
    pub passing_reads: u64,
    pub passing_bases: u64,
    pub kept_reads: u64,
    pub kept_bases: u64,
    pub short_reads: u64,
    pub low_mean_q_reads: u64,
    pub duplicate_reads: u64,
    pub score_threshold: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct RrnaSortEntry {
    pub sample: String,
    pub source_file: String,
    pub paired_mode: bool,
    pub input_reads: u64,
    pub input_pairs: u64,
    pub input_bases: u64,
    pub rrna_reads: u64,
    pub rrna_pairs: u64,
    pub rrna_pct: f64,
    pub other_reads: u64,
    pub other_pairs: u64,
    pub rrna_type_counts: BTreeMap<String, u64>,
}

#[derive(Debug, Clone)]
pub struct FlagstatEntry {
    pub sample: String,
    pub source_file: String,
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub mapped_pct: f64,
    pub primary_mapped: Option<u64>,
    pub properly_paired: u64,
    pub properly_paired_pct: f64,
    pub duplicates: u64,
    pub secondary: u64,
    pub supplementary: u64,
    pub singletons: u64,
}

#[derive(Debug, Clone)]
pub struct CovstatsEntry {
    pub sample: String,
    pub source_file: String,
    pub n_contigs: u64,
    pub total_length_bp: u64,
    pub weighted_mean_fold: f64,
    pub median_contig_fold: f64,
    pub weighted_covered_pct: f64,
    pub total_mapped_reads: u64,
    pub mean_ref_gc: f64,
}

#[derive(Debug, Clone)]
pub struct FeatcountEntry {
    pub sample: String,
    pub source_file: String,
    pub assigned: u64,
    pub unassigned_unmapped: u64,
    pub unassigned_multimapping: u64,
    pub unassigned_nofeatures: u64,
    pub unassigned_ambiguity: u64,
    pub unassigned_mapq: u64,
    pub unassigned_other: u64,
    pub total_fragments: u64,
    pub assigned_pct: f64,
}

#[derive(Debug, Clone)]
pub struct AssemblyStatsEntry {
    pub sample: String,
    pub source_file: String,
    pub filename: String,
    pub n_scaffolds: u64,
    pub n_contigs: u64,
    pub scaf_bp: u64,
    pub contig_bp: u64,
    pub gap_pct: f64,
    pub scaf_n50: u64,
    pub scaf_l50: u64,
    pub ctg_n50: u64,
    pub scaf_max: u64,
    pub n_gt50k: u64,
    pub gc_avg: f64,
}

#[derive(Debug, Clone)]
pub struct Checkm2Entry {
    pub name: String,
    pub source_file: String,
    pub completeness: f64,
    pub contamination: f64,
    pub genome_size: u64,
    pub gc_content: f64,
    pub contig_n50: u64,
    pub total_contigs: u64,
    pub coding_density: f64,
    pub total_cds: u64,
    pub model_used: String,
    pub tier: MagTier,
}

#[derive(Debug, Clone)]
pub struct MimagEntry {
    pub name: String,
    pub source_file: String,
    pub completeness: f64,
    pub contamination: f64,
    pub domain: String,
    pub coding_density: f64,
    pub genome_size: u64,
    pub contigs: u64,
    pub n50: u64,
    pub gc: f64,
    pub has_16s: bool,
    pub has_23s: bool,
    pub has_5s: bool,
    pub unique_trna_aa: u64,
    pub total_trna: u64,
    pub mimag_tier: MagTier,
}

#[derive(Debug, Clone)]
pub struct EukscreenEntry {
    pub sample: String,
    pub source_file: String,
    pub total_contigs: u64,
    pub prokarya: u64,
    pub eukarya: u64,
    pub organelle: u64,
    pub unknown: u64,
    pub euk_pct: f64,
    pub mean_gc: Option<f64>,
    pub mean_coding_density: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct BinnerStarEntry {
    pub binner: String,
    pub hq: usize,
    pub mq: usize,
    pub lq: usize,
    pub mq_plus: usize,
    pub contigs_total: u64,
    pub contigs_in_hqmq: u64,
    pub contigs_out_hqmq: u64,
    pub contigs_in_pct: f64,
    pub contigs_out_pct: f64,
    pub bp_total: u64,
    pub bp_in_hqmq: u64,
    pub bp_out_hqmq: u64,
    pub bp_in_pct: f64,
    pub bp_out_pct: f64,
    pub depth_proxy_in_pct: f64,
    pub depth_proxy_out_pct: f64,
    pub binned_any_bp_pct: f64,
}

#[derive(Debug, Clone)]
pub struct StarMetricsEntry {
    pub sample: String,
    pub source_file: String,
    pub primary_binner: String,
    pub min_contig_len: u64,
    pub primary: BinnerStarEntry,
    pub by_binner: Vec<BinnerStarEntry>,
}

#[derive(Debug, Clone)]
pub struct KrakenRow {
    pub pct: f64,
    pub clade_reads: u64,
    pub direct_reads: u64,
    pub rank_code: String,
    pub taxid: u64,
    pub indent: usize,
    pub name: String,
}

#[derive(Debug, Clone)]
pub struct KrakenReport {
    pub sample: String,
    pub source_file: String,
    pub total_reads: u64,
    pub classified_reads: u64,
    pub unclassified_reads: u64,
    pub classified_pct: f64,
    pub rows: Vec<KrakenRow>,
}

#[derive(Debug, Clone, Default)]
pub struct MgeSummary {
    pub sample: String,
    pub source_files: Vec<String>,
    pub classify_total: u64,
    pub chromosome: u64,
    pub plasmid: u64,
    pub virus: u64,
    pub provirus: u64,
    pub total_islands: u64,
    pub total_island_bp: u64,
    pub integron_replicons: u64,
    pub integron_complete: u64,
    pub integron_calin: u64,
    pub integron_in0: u64,
}

#[derive(Debug, Clone)]
pub struct BgcDefenseMag {
    pub bin_id: String,
    pub source_file: String,
    pub contigs: u64,
    pub cds_count: u64,
    pub defense_count: u64,
    pub defense_types: String,
    pub macsy_count: u64,
    pub macsy_types: String,
    pub conjugative: bool,
    pub bgc_count: u64,
    pub bgc_products: String,
}

#[derive(Debug, Clone)]
pub struct KeggModuleHeader {
    pub id: String,
    pub name: String,
    pub category: String,
}

#[derive(Debug, Clone)]
pub struct KeggMatrix {
    pub sample: String,
    pub source_file: String,
    pub mags: Vec<String>,
    pub modules: Vec<KeggModuleHeader>,
    /// Row-major completeness matrix `[mag_idx][module_idx]` in `[0.0, 1.0]`.
    pub values: Vec<Vec<f64>>,
    pub complete_cells: usize,
    pub partial_high_cells: usize,
}

/// Executive MAG table row fusing CheckM2, MIMAG, BGC/Defense, and KEGG metrics per MAG.
#[derive(Debug, Clone)]
pub struct ExecutiveMagRow {
    pub mag_id: String,
    pub tier: MagTier,
    pub completeness: Option<f64>,
    pub contamination: Option<f64>,
    pub genome_size: Option<u64>,
    pub gc_pct: Option<f64>,
    pub n50: Option<u64>,
    pub domain: Option<String>,
    pub rrna_summary: Option<String>,
    pub unique_trna: Option<u64>,
    pub defense_count: Option<u64>,
    pub bgc_count: Option<u64>,
    pub macsy_count: Option<u64>,
    pub complete_kegg_modules: Option<usize>,
}

/// Read-level QC funnel stage computed across discovered read QC and mapping modules.
#[derive(Debug, Clone)]
pub struct FunnelStage {
    pub label: String,
    pub count: u64,
    pub pct_of_initial: f64,
    pub source: String,
}

/// Top-level aggregated multi-module report.
#[derive(Debug, Default, Clone)]
pub struct ReportData {
    pub title: String,
    pub input_dirs: Vec<String>,
    pub files_scanned: usize,
    pub files_parsed: usize,
    pub fastqc: Vec<FastqcEntry>,
    pub fastprep: Vec<FastprepEntry>,
    pub filtlong: Vec<FiltlongEntry>,
    pub rrna_sort: Vec<RrnaSortEntry>,
    pub flagstat: Vec<FlagstatEntry>,
    pub covstats: Vec<CovstatsEntry>,
    pub featcount: Vec<FeatcountEntry>,
    pub assembly_stats: Vec<AssemblyStatsEntry>,
    pub checkm2: Vec<Checkm2Entry>,
    pub mimag: Vec<MimagEntry>,
    pub eukscreen: Vec<EukscreenEntry>,
    pub star_metrics: Vec<StarMetricsEntry>,
    pub kraken: Vec<KrakenReport>,
    pub mge: Vec<MgeSummary>,
    pub bgc_defense: Vec<BgcDefenseMag>,
    pub kegg: Vec<KeggMatrix>,
    pub warnings: Vec<String>,
}

impl ReportData {
    /// Returns per-module parsed record counts (non-zero modules only).
    pub fn module_counts(&self) -> BTreeMap<&'static str, usize> {
        let mut m = BTreeMap::new();
        let entries: [(&'static str, usize); 16] = [
            ("fastqc", self.fastqc.len()),
            ("fastprep", self.fastprep.len()),
            ("filtlong", self.filtlong.len()),
            ("rrna_sort", self.rrna_sort.len()),
            ("flagstat", self.flagstat.len()),
            ("covstats", self.covstats.len()),
            ("featcount", self.featcount.len()),
            ("assembly_stats", self.assembly_stats.len()),
            ("checkm2", self.checkm2.len()),
            ("checkm_mimag", self.mimag.len()),
            ("eukscreen", self.eukscreen.len()),
            ("star_metrics", self.star_metrics.len()),
            ("taxkmer_kraken", self.kraken.len()),
            ("mge_scan", self.mge.len()),
            ("bgc_defense", self.bgc_defense.len()),
            ("keggpath", self.kegg.len()),
        ];
        for (k, v) in entries {
            if v > 0 {
                m.insert(k, v);
            }
        }
        m
    }

    /// Sorts all module vectors deterministically so multi-threaded scans produce byte-identical output.
    pub fn sort_deterministic(&mut self) {
        self.fastqc
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.fastprep
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.filtlong
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.rrna_sort
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.flagstat
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.covstats
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.featcount
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.assembly_stats
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.filename.cmp(&b.filename)));
        self.checkm2
            .sort_by(|a, b| a.name.cmp(&b.name).then(a.source_file.cmp(&b.source_file)));
        self.mimag
            .sort_by(|a, b| a.name.cmp(&b.name).then(a.source_file.cmp(&b.source_file)));
        self.eukscreen
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.star_metrics
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.kraken
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.mge.sort_by(|a, b| a.sample.cmp(&b.sample));
        self.bgc_defense
            .sort_by(|a, b| a.bin_id.cmp(&b.bin_id).then(a.source_file.cmp(&b.source_file)));
        self.kegg
            .sort_by(|a, b| a.sample.cmp(&b.sample).then(a.source_file.cmp(&b.source_file)));
        self.warnings.sort();
    }

    /// Synthesizes unified executive per-MAG rows across CheckM2, MIMAG, BGC/Defense, and KEGG.
    /// Same-named bins originating from distinct sample contexts are qualified as `<sample>/<bin>`
    /// rather than merged or overwritten.
    pub fn executive_mags(&self) -> Vec<ExecutiveMagRow> {
        let mut mag_contexts: BTreeMap<String, BTreeSet<(String, String)>> = BTreeMap::new();
        for c in &self.checkm2 {
            let ctx = mag_sample_context(&c.source_file);
            mag_contexts.entry(c.name.clone()).or_default().insert(ctx);
        }
        for m in &self.mimag {
            let ctx = mag_sample_context(&m.source_file);
            mag_contexts.entry(m.name.clone()).or_default().insert(ctx);
        }
        for b in &self.bgc_defense {
            let ctx = mag_sample_context(&b.source_file);
            mag_contexts.entry(b.bin_id.clone()).or_default().insert(ctx);
        }
        for k in &self.kegg {
            let ctx = mag_sample_context(&k.source_file);
            for m in &k.mags {
                mag_contexts.entry(m.clone()).or_default().insert(ctx.clone());
            }
        }

        // Build canonical keys `(context_key, bare_mag_name)` and display labels.
        let mut key_to_label: BTreeMap<(String, String), String> = BTreeMap::new();
        for (mag_name, ctxs) in &mag_contexts {
            if ctxs.len() <= 1 {
                if let Some((ctx_key, _)) = ctxs.iter().next() {
                    key_to_label.insert((ctx_key.clone(), mag_name.clone()), mag_name.clone());
                }
            } else {
                // Disambiguate colliding leaf labels if two distinct directories share a leaf name.
                let mut label_counts: BTreeMap<&str, usize> = BTreeMap::new();
                for (_, lbl) in ctxs {
                    *label_counts.entry(lbl.as_str()).or_insert(0) += 1;
                }
                let mut label_seen: BTreeMap<&str, usize> = BTreeMap::new();
                for (ctx_key, lbl) in ctxs {
                    let prefix = if label_counts.get(lbl.as_str()).copied().unwrap_or(0) > 1 {
                        let n = label_seen.entry(lbl.as_str()).or_insert(0);
                        *n += 1;
                        format!("{lbl}_{n}")
                    } else {
                        lbl.clone()
                    };
                    let display = if prefix.is_empty() {
                        mag_name.clone()
                    } else {
                        format!("{prefix}/{mag_name}")
                    };
                    key_to_label.insert((ctx_key.clone(), mag_name.clone()), display);
                }
            }
        }

        let mut checkm_map: BTreeMap<(String, String), &Checkm2Entry> = BTreeMap::new();
        for c in &self.checkm2 {
            let (ctx_key, _) = mag_sample_context(&c.source_file);
            checkm_map.insert((ctx_key, c.name.clone()), c);
        }
        let mut mimag_map: BTreeMap<(String, String), &MimagEntry> = BTreeMap::new();
        for m in &self.mimag {
            let (ctx_key, _) = mag_sample_context(&m.source_file);
            mimag_map.insert((ctx_key, m.name.clone()), m);
        }
        let mut bgc_map: BTreeMap<(String, String), &BgcDefenseMag> = BTreeMap::new();
        for b in &self.bgc_defense {
            let (ctx_key, _) = mag_sample_context(&b.source_file);
            bgc_map.insert((ctx_key, b.bin_id.clone()), b);
        }

        let mut kegg_complete: BTreeMap<(String, String), usize> = BTreeMap::new();
        for km in &self.kegg {
            let (ctx_key, _) = mag_sample_context(&km.source_file);
            for (mi, mag) in km.mags.iter().enumerate() {
                let c = km.values[mi].iter().filter(|&&v| v >= 0.999).count();
                let entry = kegg_complete
                    .entry((ctx_key.clone(), mag.clone()))
                    .or_insert(0);
                if c > *entry {
                    *entry = c;
                }
            }
        }

        let mut rows = Vec::with_capacity(key_to_label.len());
        for (full_key, mag_id) in key_to_label {
            let cm = checkm_map.get(&full_key).copied();
            let mm = mimag_map.get(&full_key).copied();
            let bg = bgc_map.get(&full_key).copied();
            let kc = kegg_complete.get(&full_key).copied();

            let completeness = cm.map(|c| c.completeness).or_else(|| mm.map(|m| m.completeness));
            let contamination = cm
                .map(|c| c.contamination)
                .or_else(|| mm.map(|m| m.contamination));
            let tier = if let (Some(comp), Some(cont)) = (completeness, contamination) {
                MagTier::from_scores(comp, cont)
            } else if let Some(m) = mm {
                m.mimag_tier
            } else {
                MagTier::Lq
            };

            let genome_size = cm
                .map(|c| c.genome_size)
                .or_else(|| mm.map(|m| m.genome_size));
            let gc_pct = cm
                .map(|c| if c.gc_content <= 1.0 { c.gc_content * 100.0 } else { c.gc_content })
                .or_else(|| mm.map(|m| if m.gc <= 1.0 { m.gc * 100.0 } else { m.gc }));
            let n50 = cm.map(|c| c.contig_n50).or_else(|| mm.map(|m| m.n50));
            let domain = mm.map(|m| m.domain.clone());
            let rrna_summary = mm.map(|m| {
                let mut parts = Vec::new();
                if m.has_16s {
                    parts.push("16S");
                }
                if m.has_23s {
                    parts.push("23S");
                }
                if m.has_5s {
                    parts.push("5S");
                }
                if parts.is_empty() {
                    "none".to_string()
                } else {
                    parts.join("+")
                }
            });

            rows.push(ExecutiveMagRow {
                mag_id,
                tier,
                completeness,
                contamination,
                genome_size,
                gc_pct,
                n50,
                domain,
                rrna_summary,
                unique_trna: mm.map(|m| m.unique_trna_aa),
                defense_count: bg.map(|b| b.defense_count),
                bgc_count: bg.map(|b| b.bgc_count),
                macsy_count: bg.map(|b| b.macsy_count),
                complete_kegg_modules: kc,
            });
        }

        // Order HQ first, then by completeness descending.
        rows.sort_by(|a, b| {
            a.tier
                .cmp(&b.tier)
                .then_with(|| {
                    b.completeness
                        .unwrap_or(-1.0)
                        .partial_cmp(&a.completeness.unwrap_or(-1.0))
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .then_with(|| a.mag_id.cmp(&b.mag_id))
        });
        rows
    }

    /// Constructs the Read QC & Mapping funnel stages from whichever read-level modules are present.
    pub fn read_qc_funnel(&self) -> Vec<FunnelStage> {
        let mut raw_stages: Vec<(String, u64, String)> = Vec::new();

        if !self.fastprep.is_empty() {
            let raw: u64 = self.fastprep.iter().map(|e| e.raw_pairs * 2).sum();
            let dedup: u64 = self.fastprep.iter().map(|e| e.pairs_after_dedupe * 2).sum();
            let filt: u64 = self.fastprep.iter().map(|e| e.pairs_after_filter * 2).sum();
            let qtrim: u64 = self.fastprep.iter().map(|e| e.pairs_after_qtrim * 2).sum();
            if raw > 0 {
                raw_stages.push(("Raw Reads".to_string(), raw, "fastprep-rs".to_string()));
                raw_stages.push(("After Dedup".to_string(), dedup, "fastprep-rs".to_string()));
                raw_stages.push((
                    "After Trim/Filter".to_string(),
                    filt,
                    "fastprep-rs".to_string(),
                ));
                raw_stages.push((
                    "After QTrim".to_string(),
                    qtrim,
                    "fastprep-rs".to_string(),
                ));
            }
        } else if !self.fastqc.is_empty() {
            let raw: u64 = self.fastqc.iter().map(|e| e.total_sequences).sum();
            if raw > 0 {
                raw_stages.push(("Raw Reads".to_string(), raw, "fastqc".to_string()));
            }
        }

        if !self.filtlong.is_empty() {
            let fl_in: u64 = self.filtlong.iter().map(|e| e.total_reads).sum();
            let fl_kept: u64 = self.filtlong.iter().map(|e| e.kept_reads).sum();
            if raw_stages.is_empty() && fl_in > 0 {
                raw_stages.push(("Raw Long Reads".to_string(), fl_in, "filtlong-rs".to_string()));
            }
            if fl_kept > 0 {
                raw_stages.push(("Filtered Reads".to_string(), fl_kept, "filtlong-rs".to_string()));
            }
        }

        if !self.rrna_sort.is_empty() {
            let rr_in: u64 = self.rrna_sort.iter().map(|e| e.input_reads).sum();
            let non_rrna: u64 = self.rrna_sort.iter().map(|e| e.other_reads).sum();
            if raw_stages.is_empty() && rr_in > 0 {
                raw_stages.push(("Input Reads".to_string(), rr_in, "rrna-sort-rs".to_string()));
            }
            if non_rrna > 0 {
                raw_stages.push(("Non-rRNA Reads".to_string(), non_rrna, "rrna-sort-rs".to_string()));
            }
        }

        if !self.flagstat.is_empty() {
            let fs_tot: u64 = self.flagstat.iter().map(|e| e.total_reads).sum();
            let fs_map: u64 = self.flagstat.iter().map(|e| e.mapped_reads).sum();
            if raw_stages.is_empty() && fs_tot > 0 {
                raw_stages.push(("Total Reads".to_string(), fs_tot, "flagstat".to_string()));
            }
            if fs_map > 0 {
                raw_stages.push(("Mapped Reads".to_string(), fs_map, "flagstat".to_string()));
            }
        } else if !self.covstats.is_empty() {
            let mapped: u64 = self.covstats.iter().map(|e| e.total_mapped_reads).sum();
            if mapped > 0 {
                raw_stages.push(("Mapped Reads".to_string(), mapped, "bbmap covstats".to_string()));
            }
        }

        if !self.featcount.is_empty() {
            let fc_tot: u64 = self.featcount.iter().map(|e| e.total_fragments).sum();
            let fc_asgn: u64 = self.featcount.iter().map(|e| e.assigned).sum();
            if raw_stages.is_empty() && fc_tot > 0 {
                raw_stages.push(("Quantified Fragments".to_string(), fc_tot, "featcount-rs".to_string()));
            }
            if fc_asgn > 0 {
                raw_stages.push(("Assigned to Features".to_string(), fc_asgn, "featcount-rs".to_string()));
            }
        }

        if raw_stages.is_empty() {
            return Vec::new();
        }
        let baseline = raw_stages
            .iter()
            .map(|(_, c, _)| *c)
            .max()
            .unwrap_or(1)
            .max(1);
        let first = raw_stages[0].1.max(1);
        let denom = first.max(baseline) as f64;
        raw_stages
            .into_iter()
            .map(|(label, count, source)| FunnelStage {
                label,
                count,
                pct_of_initial: (count as f64 * 100.0 / denom).min(100.0),
                source,
            })
            .collect()
    }

    /// Serializes the full report data structure to deterministic RFC 8259 JSON.
    pub fn to_json(&self) -> String {
        let mut w = JsonWriter::with_capacity(32 * 1024);
        w.raw("{\n");
        w.raw("  \"schema_version\": \"1.0\",\n");
        w.raw("  \"tool\": \"multiqc-rs\",\n");
        w.raw("  \"version\": \"");
        w.raw(env!("CARGO_PKG_VERSION"));
        w.raw("\",\n  \"title\": ");
        w.str(&self.title);
        w.raw(",\n  \"scan\": {\n    \"input_dirs\": [");
        for (i, d) in self.input_dirs.iter().enumerate() {
            if i > 0 {
                w.raw(", ");
            }
            w.str(d);
        }
        w.raw("],\n    \"files_scanned\": ");
        w.usize(self.files_scanned);
        w.raw(",\n    \"files_parsed\": ");
        w.usize(self.files_parsed);
        w.raw(",\n    \"module_counts\": {");
        for (i, (k, v)) in self.module_counts().iter().enumerate() {
            if i > 0 {
                w.raw(", ");
            }
            w.key(k);
            w.usize(*v);
        }
        w.raw("}\n  },\n");

        // Executive MAG summary
        let exec_mags = self.executive_mags();
        w.raw("  \"executive_mags\": [");
        for (i, r) in exec_mags.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n    {");
            w.key("mag_id");
            w.str(&r.mag_id);
            w.raw(",\"tier\":");
            w.str(r.tier.as_str());
            w.raw(",\"completeness\":");
            w.opt_f64(r.completeness, 2);
            w.raw(",\"contamination\":");
            w.opt_f64(r.contamination, 2);
            w.raw(",\"genome_size\":");
            match r.genome_size {
                Some(v) => w.u64(v),
                None => w.raw("null"),
            }
            w.raw(",\"gc_pct\":");
            w.opt_f64(r.gc_pct, 2);
            w.raw(",\"n50\":");
            match r.n50 {
                Some(v) => w.u64(v),
                None => w.raw("null"),
            }
            w.raw(",\"domain\":");
            w.opt_str(r.domain.as_deref());
            w.raw(",\"rrna\":");
            w.opt_str(r.rrna_summary.as_deref());
            w.raw(",\"unique_trna\":");
            match r.unique_trna {
                Some(v) => w.u64(v),
                None => w.raw("null"),
            }
            w.raw(",\"defense_count\":");
            match r.defense_count {
                Some(v) => w.u64(v),
                None => w.raw("null"),
            }
            w.raw(",\"bgc_count\":");
            match r.bgc_count {
                Some(v) => w.u64(v),
                None => w.raw("null"),
            }
            w.raw(",\"macsy_count\":");
            match r.macsy_count {
                Some(v) => w.u64(v),
                None => w.raw("null"),
            }
            w.raw(",\"complete_kegg_modules\":");
            match r.complete_kegg_modules {
                Some(v) => w.usize(v),
                None => w.raw("null"),
            }
            w.ch('}');
        }
        w.raw("\n  ],\n");

        // Funnel stages
        let funnel = self.read_qc_funnel();
        w.raw("  \"read_qc_funnel\": [");
        for (i, s) in funnel.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n    {");
            w.key("label");
            w.str(&s.label);
            w.raw(",\"count\":");
            w.u64(s.count);
            w.raw(",\"pct_of_initial\":");
            w.f64(s.pct_of_initial, 2);
            w.raw(",\"source\":");
            w.str(&s.source);
            w.ch('}');
        }
        w.raw("\n  ],\n");

        w.raw("  \"modules\": {\n");

        // 1. fastqc
        w.raw("    \"fastqc\": [");
        for (i, e) in self.fastqc.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"filename\":");
            w.str(&e.filename);
            w.raw(",\"total_sequences\":");
            w.u64(e.total_sequences);
            w.raw(",\"total_bases\":");
            w.u64(e.total_bases);
            w.raw(",\"gc_pct\":");
            w.f64(e.gc_pct, 2);
            w.raw(",\"q20_pct\":");
            w.opt_f64(e.q20_pct, 2);
            w.raw(",\"q30_pct\":");
            w.opt_f64(e.q30_pct, 2);
            w.raw(",\"mean_q\":");
            w.opt_f64(e.mean_q, 2);
            w.raw(",\"min_len\":");
            w.u64(e.min_len);
            w.raw(",\"max_len\":");
            w.u64(e.max_len);
            w.raw(",\"poor_quality\":");
            w.u64(e.poor_quality);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 2. fastprep
        w.raw("    \"fastprep\": [");
        for (i, e) in self.fastprep.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"raw_pairs\":");
            w.u64(e.raw_pairs);
            w.raw(",\"pairs_after_dedupe\":");
            w.u64(e.pairs_after_dedupe);
            w.raw(",\"pairs_after_filter\":");
            w.u64(e.pairs_after_filter);
            w.raw(",\"pairs_after_qtrim\":");
            w.u64(e.pairs_after_qtrim);
            w.raw(",\"merged_pairs\":");
            w.u64(e.merged_pairs);
            w.raw(",\"duplication_rate\":");
            w.f64(e.dup_rate, 6);
            w.raw(",\"adapter_hit_rate\":");
            w.f64(e.adapter_hit_rate, 6);
            w.raw(",\"phix_hit_rate\":");
            w.f64(e.phix_hit_rate, 6);
            w.raw(",\"survival_rate\":");
            w.f64(e.survival_rate, 6);
            w.raw(",\"merge_rate\":");
            w.f64(e.merge_rate, 6);
            w.raw(",\"post_q30_pct\":");
            w.opt_f64(e.post_q30_pct, 2);
            w.raw(",\"insert_size_mean\":");
            w.opt_f64(e.insert_size_mean, 2);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 3. filtlong
        w.raw("    \"filtlong\": [");
        for (i, e) in self.filtlong.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"total_reads\":");
            w.u64(e.total_reads);
            w.raw(",\"input_bases\":");
            w.u64(e.input_bases);
            w.raw(",\"kept_reads\":");
            w.u64(e.kept_reads);
            w.raw(",\"kept_bases\":");
            w.u64(e.kept_bases);
            w.raw(",\"short_reads\":");
            w.u64(e.short_reads);
            w.raw(",\"low_mean_q_reads\":");
            w.u64(e.low_mean_q_reads);
            w.raw(",\"score_threshold\":");
            w.opt_f64(e.score_threshold, 4);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 4. rrna_sort
        w.raw("    \"rrna_sort\": [");
        for (i, e) in self.rrna_sort.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"paired_mode\":");
            w.bool(e.paired_mode);
            w.raw(",\"input_reads\":");
            w.u64(e.input_reads);
            w.raw(",\"rrna_reads\":");
            w.u64(e.rrna_reads);
            w.raw(",\"rrna_pct\":");
            w.f64(e.rrna_pct, 4);
            w.raw(",\"other_reads\":");
            w.u64(e.other_reads);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 5. flagstat
        w.raw("    \"flagstat\": [");
        for (i, e) in self.flagstat.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"total_reads\":");
            w.u64(e.total_reads);
            w.raw(",\"mapped_reads\":");
            w.u64(e.mapped_reads);
            w.raw(",\"mapped_pct\":");
            w.f64(e.mapped_pct, 2);
            w.raw(",\"properly_paired\":");
            w.u64(e.properly_paired);
            w.raw(",\"properly_paired_pct\":");
            w.f64(e.properly_paired_pct, 2);
            w.raw(",\"duplicates\":");
            w.u64(e.duplicates);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 6. covstats
        w.raw("    \"covstats\": [");
        for (i, e) in self.covstats.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"n_contigs\":");
            w.u64(e.n_contigs);
            w.raw(",\"total_length_bp\":");
            w.u64(e.total_length_bp);
            w.raw(",\"weighted_mean_fold\":");
            w.f64(e.weighted_mean_fold, 3);
            w.raw(",\"median_contig_fold\":");
            w.f64(e.median_contig_fold, 3);
            w.raw(",\"weighted_covered_pct\":");
            w.f64(e.weighted_covered_pct, 3);
            w.raw(",\"total_mapped_reads\":");
            w.u64(e.total_mapped_reads);
            w.raw(",\"mean_ref_gc\":");
            w.f64(e.mean_ref_gc, 4);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 7. featcount
        w.raw("    \"featcount\": [");
        for (i, e) in self.featcount.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"assigned\":");
            w.u64(e.assigned);
            w.raw(",\"total_fragments\":");
            w.u64(e.total_fragments);
            w.raw(",\"assigned_pct\":");
            w.f64(e.assigned_pct, 2);
            w.raw(",\"unassigned_unmapped\":");
            w.u64(e.unassigned_unmapped);
            w.raw(",\"unassigned_nofeatures\":");
            w.u64(e.unassigned_nofeatures);
            w.raw(",\"unassigned_multimapping\":");
            w.u64(e.unassigned_multimapping);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 8. assembly_stats
        w.raw("    \"assembly_stats\": [");
        for (i, e) in self.assembly_stats.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"filename\":");
            w.str(&e.filename);
            w.raw(",\"n_scaffolds\":");
            w.u64(e.n_scaffolds);
            w.raw(",\"n_contigs\":");
            w.u64(e.n_contigs);
            w.raw(",\"scaf_bp\":");
            w.u64(e.scaf_bp);
            w.raw(",\"scaf_n50\":");
            w.u64(e.scaf_n50);
            w.raw(",\"scaf_l50\":");
            w.u64(e.scaf_l50);
            w.raw(",\"scaf_max\":");
            w.u64(e.scaf_max);
            w.raw(",\"n_gt50k\":");
            w.u64(e.n_gt50k);
            w.raw(",\"gc_avg\":");
            w.f64(e.gc_avg, 4);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 9. checkm2
        w.raw("    \"checkm2\": [");
        for (i, e) in self.checkm2.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("name");
            w.str(&e.name);
            w.raw(",\"completeness\":");
            w.f64(e.completeness, 2);
            w.raw(",\"contamination\":");
            w.f64(e.contamination, 2);
            w.raw(",\"tier\":");
            w.str(e.tier.as_str());
            w.raw(",\"genome_size\":");
            w.u64(e.genome_size);
            w.raw(",\"gc_content\":");
            w.f64(e.gc_content, 4);
            w.raw(",\"contig_n50\":");
            w.u64(e.contig_n50);
            w.raw(",\"total_contigs\":");
            w.u64(e.total_contigs);
            w.raw(",\"coding_density\":");
            w.f64(e.coding_density, 4);
            w.raw(",\"total_cds\":");
            w.u64(e.total_cds);
            w.raw(",\"model_used\":");
            w.str(&e.model_used);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 10. checkm_mimag
        w.raw("    \"checkm_mimag\": [");
        for (i, e) in self.mimag.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("name");
            w.str(&e.name);
            w.raw(",\"completeness\":");
            w.f64(e.completeness, 2);
            w.raw(",\"contamination\":");
            w.f64(e.contamination, 2);
            w.raw(",\"domain\":");
            w.str(&e.domain);
            w.raw(",\"genome_size\":");
            w.u64(e.genome_size);
            w.raw(",\"contigs\":");
            w.u64(e.contigs);
            w.raw(",\"n50\":");
            w.u64(e.n50);
            w.raw(",\"gc\":");
            w.f64(e.gc, 4);
            w.raw(",\"has_16s\":");
            w.bool(e.has_16s);
            w.raw(",\"has_23s\":");
            w.bool(e.has_23s);
            w.raw(",\"has_5s\":");
            w.bool(e.has_5s);
            w.raw(",\"unique_trna_aa\":");
            w.u64(e.unique_trna_aa);
            w.raw(",\"total_trna\":");
            w.u64(e.total_trna);
            w.raw(",\"mimag_tier\":");
            w.str(e.mimag_tier.as_str());
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 11. eukscreen
        w.raw("    \"eukscreen\": [");
        for (i, e) in self.eukscreen.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"total_contigs\":");
            w.u64(e.total_contigs);
            w.raw(",\"prokarya\":");
            w.u64(e.prokarya);
            w.raw(",\"eukarya\":");
            w.u64(e.eukarya);
            w.raw(",\"organelle\":");
            w.u64(e.organelle);
            w.raw(",\"unknown\":");
            w.u64(e.unknown);
            w.raw(",\"euk_pct\":");
            w.f64(e.euk_pct, 3);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 12. star_metrics
        w.raw("    \"star_metrics\": [");
        for (i, e) in self.star_metrics.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"primary_binner\":");
            w.str(&e.primary_binner);
            w.raw(",\"min_contig_len\":");
            w.u64(e.min_contig_len);
            w.raw(",\"hq\":");
            w.usize(e.primary.hq);
            w.raw(",\"mq\":");
            w.usize(e.primary.mq);
            w.raw(",\"lq\":");
            w.usize(e.primary.lq);
            w.raw(",\"mq_plus\":");
            w.usize(e.primary.mq_plus);
            w.raw(",\"contigs_in_pct\":");
            w.f64(e.primary.contigs_in_pct, 2);
            w.raw(",\"contigs_out_pct\":");
            w.f64(e.primary.contigs_out_pct, 2);
            w.raw(",\"bp_in_pct\":");
            w.f64(e.primary.bp_in_pct, 2);
            w.raw(",\"bp_out_pct\":");
            w.f64(e.primary.bp_out_pct, 2);
            w.raw(",\"depth_proxy_in_pct\":");
            w.f64(e.primary.depth_proxy_in_pct, 2);
            w.raw(",\"depth_proxy_out_pct\":");
            w.f64(e.primary.depth_proxy_out_pct, 2);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 13. taxkmer_kraken
        w.raw("    \"taxkmer_kraken\": [");
        for (i, e) in self.kraken.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"total_reads\":");
            w.u64(e.total_reads);
            w.raw(",\"classified_reads\":");
            w.u64(e.classified_reads);
            w.raw(",\"unclassified_reads\":");
            w.u64(e.unclassified_reads);
            w.raw(",\"classified_pct\":");
            w.f64(e.classified_pct, 2);
            w.raw(",\"n_taxa\":");
            w.usize(e.rows.len());
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 14. mge_scan
        w.raw("    \"mge_scan\": [");
        for (i, e) in self.mge.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"classify_total\":");
            w.u64(e.classify_total);
            w.raw(",\"chromosome\":");
            w.u64(e.chromosome);
            w.raw(",\"plasmid\":");
            w.u64(e.plasmid);
            w.raw(",\"virus\":");
            w.u64(e.virus);
            w.raw(",\"provirus\":");
            w.u64(e.provirus);
            w.raw(",\"total_islands\":");
            w.u64(e.total_islands);
            w.raw(",\"total_island_bp\":");
            w.u64(e.total_island_bp);
            w.raw(",\"integron_replicons\":");
            w.u64(e.integron_replicons);
            w.raw(",\"integron_complete\":");
            w.u64(e.integron_complete);
            w.raw(",\"integron_calin\":");
            w.u64(e.integron_calin);
            w.raw(",\"integron_in0\":");
            w.u64(e.integron_in0);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 15. bgc_defense
        w.raw("    \"bgc_defense\": [");
        for (i, e) in self.bgc_defense.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("bin_id");
            w.str(&e.bin_id);
            w.raw(",\"contigs\":");
            w.u64(e.contigs);
            w.raw(",\"cds_count\":");
            w.u64(e.cds_count);
            w.raw(",\"defense_count\":");
            w.u64(e.defense_count);
            w.raw(",\"defense_types\":");
            w.str(&e.defense_types);
            w.raw(",\"macsy_count\":");
            w.u64(e.macsy_count);
            w.raw(",\"macsy_types\":");
            w.str(&e.macsy_types);
            w.raw(",\"conjugative\":");
            w.bool(e.conjugative);
            w.raw(",\"bgc_count\":");
            w.u64(e.bgc_count);
            w.raw(",\"bgc_products\":");
            w.str(&e.bgc_products);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ],\n");

        // 16. keggpath
        w.raw("    \"keggpath\": [");
        for (i, e) in self.kegg.iter().enumerate() {
            if i > 0 {
                w.ch(',');
            }
            w.raw("\n      {");
            w.key("sample");
            w.str(&e.sample);
            w.raw(",\"n_mags\":");
            w.usize(e.mags.len());
            w.raw(",\"n_modules\":");
            w.usize(e.modules.len());
            w.raw(",\"complete_cells\":");
            w.usize(e.complete_cells);
            w.raw(",\"partial_high_cells\":");
            w.usize(e.partial_high_cells);
            w.raw(",\"source_file\":");
            w.str(&e.source_file);
            w.ch('}');
        }
        w.raw("\n    ]\n  },\n");

        // Warnings
        w.raw("  \"warnings\": [");
        for (i, warn) in self.warnings.iter().enumerate() {
            if i > 0 {
                w.raw(", ");
            }
            w.str(warn);
        }
        w.raw("]\n}\n");
        w.into_string()
    }
}

fn normalize_lexical(path: &Path) -> std::path::PathBuf {
    let mut out = std::path::PathBuf::new();
    for comp in path.components() {
        match comp {
            std::path::Component::CurDir => {}
            std::path::Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn resolve_context_path(p: &Path) -> std::path::PathBuf {
    if let Ok(canon) = std::fs::canonicalize(p) {
        return canon;
    }
    let abs = if p.is_absolute() {
        p.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(p)
    } else {
        p.to_path_buf()
    };
    normalize_lexical(&abs)
}

/// Derive a stable `(context_key, display_label)` identifying which sample produced a MAG report file.
/// Tool-named subdirectories (`checkm2`, `checkm_rs`, `bgc`, `kegg`, etc.) are stripped so reports
/// from different tools for the same sample share one context while reports from distinct sample
/// directories stay separate.
fn mag_sample_context(source_file: &str) -> (String, String) {
    let resolved = resolve_context_path(Path::new(source_file));
    let fname = resolved
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let base = fname.strip_suffix(".gz").unwrap_or(&fname);
    let lower = base.to_ascii_lowercase();

    for suf in [
        ".quality_report.tsv",
        ".mimag_report.tsv",
        ".mag_summary.tsv",
        ".kegg_modules.tsv",
        ".modules.tsv",
        ".completeness.tsv",
    ] {
        if lower.ends_with(suf) && base.len() > suf.len() {
            let stem = &base[..base.len() - suf.len()];
            let parent = resolved
                .parent()
                .map(|d| d.to_string_lossy().into_owned())
                .unwrap_or_default();
            return (format!("{parent}::{stem}"), stem.to_string());
        }
    }

    let tool_dirs = [
        "checkm2",
        "checkm",
        "checkm_rs",
        "checkm-rs",
        "mimag",
        "bgc",
        "bgc_defense",
        "bgc-defense",
        "kegg",
        "keggpath",
        "bins",
        "mags",
        "qc",
        "reports",
        "results",
    ];

    let mut cur = resolved.parent();
    while let Some(dir) = cur {
        let leaf = dir
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        if leaf.is_empty() {
            return (dir.to_string_lossy().into_owned(), String::new());
        }
        if tool_dirs.contains(&leaf.to_ascii_lowercase().as_str()) {
            cur = dir.parent();
            continue;
        }
        let canon = std::fs::canonicalize(dir)
            .unwrap_or_else(|_| dir.to_path_buf())
            .to_string_lossy()
            .into_owned();
        return (canon, leaf);
    }

    (resolved.to_string_lossy().into_owned(), String::new())
}
