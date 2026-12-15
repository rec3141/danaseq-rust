//! Marker-backed and sequence-based plasmid / virus / chromosome classifier (`geNomad`-style)
//! and provirus host-flank boundary detector (`CheckV`-style).

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::fasta::{
    load_circular_ids, load_proteins_faa, validate_io_paths, write_fasta_record, Contig,
    FastaStream, ProteinRecord,
};
use crate::features::{
    calc_karlin_rho, classify_gene_hallmark, extract_contig_features, karlin_delta, ContigFeatures,
    GeneHallmarkClass, Topology,
};
use crate::gff::{load_annotations, DepthTable, GeneRecord};
use crate::marker_db::{MarkerDb, MarkerHit, SearchWorkspace};
use crate::orf::translate_gene;

#[derive(Debug, Clone)]
pub struct ClassifyConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub marker_db: Option<PathBuf>,
    pub mini_db: bool,
    pub seq_only: bool,
    pub faa: Option<PathBuf>,
    pub gff: Option<PathBuf>,
    pub tsv: Option<PathBuf>,
    pub depths: Option<PathBuf>,
    pub circular_ids: Option<PathBuf>,
    pub markers_out: Option<PathBuf>,
    pub provirus_out: Option<PathBuf>,
    pub provirus_fasta: Option<PathBuf>,
    pub out_dir: Option<PathBuf>,
    pub min_len: usize,
    pub min_provirus_contig: usize,
    pub min_provirus_len: usize,
    pub min_bitscore: f64,
    pub max_evalue: f64,
    pub threads: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MgeClass {
    Chromosome,
    Plasmid,
    Virus,
}

impl MgeClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            MgeClass::Chromosome => "chromosome",
            MgeClass::Plasmid => "plasmid",
            MgeClass::Virus => "virus",
        }
    }
}

/// Aggregated marker-database evidence for one contig.
#[derive(Debug, Clone, Default)]
pub struct MarkerSummary {
    pub has_db: bool,
    pub n_hits: usize,
    pub n_virus_markers: usize,
    pub n_virus_hallmarks: usize,
    pub n_plasmid_markers: usize,
    pub n_plasmid_hallmarks: usize,
    pub n_chrom_markers: usize,
    pub n_conjugation_markers: usize,
    pub n_amr_markers: usize,
    pub n_uscg_markers: usize,
    pub weighted_c: f64,
    pub weighted_p: f64,
    pub weighted_v: f64,
    pub marker_chrom_score: f64,
    pub marker_plasmid_score: f64,
    pub marker_virus_score: f64,
}

/// Per-gene marker hit retained for provirus segmentation and optional `--markers-out` reporting.
#[derive(Debug, Clone)]
pub struct GeneMarkerHit {
    pub gene_idx: usize,
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    pub hit: MarkerHit,
}

#[derive(Debug, Clone)]
pub struct ContigClassification {
    pub seq_name: String,
    pub length: usize,
    pub topology: Topology,
    pub repeat_len: usize,
    pub n_genes: usize,
    pub genetic_code: u8,
    pub n_virus_markers: usize,
    pub n_virus_hallmarks: usize,
    pub n_plasmid_markers: usize,
    pub n_plasmid_hallmarks: usize,
    pub n_chrom_markers: usize,
    pub n_conjugation_markers: usize,
    pub n_amr_markers: usize,
    pub n_uscg_markers: usize,
    pub marker_chrom_score: f64,
    pub marker_plasmid_score: f64,
    pub marker_virus_score: f64,
    pub chromosome_score: f64,
    pub plasmid_score: f64,
    pub virus_score: f64,
    pub classification: MgeClass,
    pub n_hallmarks: usize,
    #[allow(dead_code)]
    pub n_chrom_hallmarks: usize,
}

#[derive(Debug, Clone)]
pub struct ProvirusHit {
    pub provirus_id: String,
    pub source_seq: String,
    pub start: usize,
    pub end: usize,
    pub length: usize,
    pub n_genes: usize,
    pub n_virus_hallmarks: usize,
    pub n_host_hallmarks: usize,
    pub viral_score: f64,
    pub left_host_bp: usize,
    pub right_host_bp: usize,
}

/// Evaluates all CDSs on a contig against `db`, returning summary statistics and per-gene hits.
pub fn annotate_contig_markers(
    seq: &[u8],
    f: &ContigFeatures,
    faa_proteins: Option<&[ProteinRecord]>,
    db: &MarkerDb,
    min_bitscore: f64,
    max_evalue: f64,
    ws: &mut SearchWorkspace,
) -> (MarkerSummary, Vec<Option<MarkerHit>>, Vec<GeneMarkerHit>) {
    let cds_indices: Vec<usize> = f
        .genes
        .iter()
        .enumerate()
        .filter_map(|(i, g)| if g.is_cds() { Some(i) } else { None })
        .collect();

    let mut summary = MarkerSummary {
        has_db: true,
        ..Default::default()
    };
    let mut per_cds_hit: Vec<Option<MarkerHit>> = vec![None; cds_indices.len()];
    let mut hit_records: Vec<GeneMarkerHit> = Vec::new();

    if let Some(prots) = faa_proteins {
        for (p_idx, prot) in prots.iter().enumerate() {
            if let Some(hit) = db.search_protein(&prot.seq, min_bitscore, max_evalue, ws) {
                accumulate_marker_hit(&mut summary, db, hit);
                if p_idx < per_cds_hit.len() {
                    per_cds_hit[p_idx] = Some(hit);
                }
                hit_records.push(GeneMarkerHit {
                    gene_idx: p_idx + 1,
                    start: prot.start,
                    end: prot.end,
                    strand: prot.strand,
                    hit,
                });
            }
        }
    } else {
        for (cds_pos, &g_idx) in cds_indices.iter().enumerate() {
            let g = &f.genes[g_idx];
            let aa = translate_gene(seq, g.start, g.end, g.strand, f.genetic_code);
            if aa.len() < 18 {
                continue;
            }
            if let Some(hit) = db.search_protein(&aa, min_bitscore, max_evalue, ws) {
                accumulate_marker_hit(&mut summary, db, hit);
                per_cds_hit[cds_pos] = Some(hit);
                hit_records.push(GeneMarkerHit {
                    gene_idx: cds_pos + 1,
                    start: g.start,
                    end: g.end,
                    strand: g.strand,
                    hit,
                });
            }
        }
    }

    let tot = summary.weighted_c + summary.weighted_p + summary.weighted_v;
    if tot > 0.0 {
        summary.marker_chrom_score = summary.weighted_c / tot;
        summary.marker_plasmid_score = summary.weighted_p / tot;
        summary.marker_virus_score = summary.weighted_v / tot;
    }

    (summary, per_cds_hit, hit_records)
}

#[inline]
fn accumulate_marker_hit(summary: &mut MarkerSummary, db: &MarkerDb, hit: MarkerHit) {
    let meta = &db.metas[hit.marker_idx];
    summary.n_hits += 1;
    let w = ((hit.bitscore - 30.0) / 50.0).clamp(0.4, 2.5) * (0.4 + 0.6 * meta.pielou as f64);
    summary.weighted_c += w * meta.spm_c as f64;
    summary.weighted_p += w * meta.spm_p as f64;
    summary.weighted_v += w * meta.spm_v as f64;

    match meta.spec_class.primary_class() {
        0 => summary.n_chrom_markers += 1,
        1 => summary.n_plasmid_markers += 1,
        2 => summary.n_virus_markers += 1,
        _ => {
            if meta.spm_v >= meta.spm_p && meta.spm_v >= meta.spm_c && meta.spm_v > 0.0 {
                summary.n_virus_markers += 1;
            } else if meta.spm_p >= meta.spm_c && meta.spm_p > 0.0 {
                summary.n_plasmid_markers += 1;
            } else if meta.spm_c > 0.0 {
                summary.n_chrom_markers += 1;
            }
        }
    }
    if meta.is_virus_hallmark() {
        summary.n_virus_hallmarks += 1;
    }
    if meta.is_plasmid_hallmark() {
        summary.n_plasmid_hallmarks += 1;
    }
    if meta.is_conjugation() {
        summary.n_conjugation_markers += 1;
    }
    if meta.is_amr() {
        summary.n_amr_markers += 1;
    }
    if meta.is_uscg() {
        summary.n_uscg_markers += 1;
    }
}

/// Computes raw sequence-composition and gene-architecture logits `(chrom, plasmid, virus)`.
fn compute_sequence_logits(f: &ContigFeatures, has_marker_db: bool, ms: &MarkerSummary) -> (f64, f64, f64) {
    let mut chrom_logit = 2.55f64;
    let mut plasmid_logit = -0.35f64;
    let mut virus_logit = -1.35f64;

    let len_f = f.len as f64;
    let len_conf = ((len_f - 400.0) / 2800.0).clamp(0.30, 1.0);
    let sw_conf = ((f.n_genes as f64 - 3.0) / 6.0).clamp(0.0, 1.0);

    // 1. Terminal repeat topology (exact 20-500 bp DTR/ITR or verified circularity).
    match f.topology {
        Topology::Dtr => {
            if f.len <= 300_000 {
                chrom_logit -= 1.85;
                plasmid_logit += 1.75;
                virus_logit += 2.05;
                if f.len <= 20_000 {
                    plasmid_logit += 0.45;
                } else if f.len <= 200_000 && f.strand_switch_rate < 0.25 {
                    virus_logit += 0.85;
                }
            }
        }
        Topology::Itr => {
            if f.len <= 250_000 {
                chrom_logit -= 0.75;
                virus_logit += 1.15;
                plasmid_logit += 0.55;
            }
        }
        Topology::NoTerminalRepeats => {}
    }

    // 2. Viral biophysical signals: unidirectional gene blocks, compact high coding density,
    // tight intergenic spacing, shorter structural ORFs, and palindromic 4-mer avoidance.
    let is_prok_coding = f.coding_density >= 0.68;
    if f.n_genes >= 4 && is_prok_coding {
        if f.strand_switch_rate < 0.24 {
            virus_logit += sw_conf * (0.24 - f.strand_switch_rate) * 16.0;
        } else if f.strand_switch_rate > 0.34 {
            virus_logit -= sw_conf * (f.strand_switch_rate - 0.34) * 5.5;
        }
        if f.max_same_strand_frac > 0.50 {
            virus_logit += sw_conf * (f.max_same_strand_frac - 0.50) * 3.4;
        }
        if f.overlap_same_strand_frac > 0.35 {
            virus_logit += sw_conf * (f.overlap_same_strand_frac - 0.35) * 3.0;
        }
        virus_logit += sw_conf * (f.atg_start_frac - 0.80).clamp(-0.20, 0.20) * 2.0;

        if f.mean_intergenic < 95.0 {
            virus_logit += sw_conf * ((95.0 - f.mean_intergenic) / 70.0).min(1.0) * 0.95;
        } else if f.mean_intergenic > 170.0 {
            virus_logit -= sw_conf * ((f.mean_intergenic - 170.0) / 140.0).min(1.2) * 0.90;
        }
    }

    if f.gene_density > 1.18 && f.coding_density >= 0.78 {
        virus_logit += ((f.gene_density - 1.18).clamp(0.0, 1.0)) * 2.8 * len_conf;
    } else if f.gene_density < 0.85 && f.len >= 3000 {
        virus_logit -= 0.7;
    }

    if f.n_genes >= 4
        && f.coding_density >= 0.84
        && f.mean_gene_len > 180.0
        && f.mean_gene_len < 780.0
    {
        virus_logit += sw_conf * ((780.0 - f.mean_gene_len) / 260.0).min(1.0) * 1.15;
    }

    if f.len >= 2500 {
        let pal_w = ((len_f / 8000.0).clamp(0.3, 1.0)) * 5.0;
        virus_logit += (0.93 - f.pal4_oe).clamp(-0.25, 0.35) * pal_w;
    }

    // 3. Plasmid biophysical signals: coding density window, shorter CDS, wider intergenic
    // spacing, internal GC/dinuc mosaicism, and short-range iteron repeats.
    if f.coding_density >= 0.62 && f.coding_density < 0.86 {
        let cd_signal = if f.coding_density >= 0.72 {
            (0.86 - f.coding_density) / 0.14
        } else {
            ((f.coding_density - 0.62) / 0.10).clamp(0.0, 1.0)
        };
        plasmid_logit += cd_signal * 1.15 * len_conf;
    } else if f.coding_density >= 0.88 {
        chrom_logit += (f.coding_density - 0.88) * 6.0;
        plasmid_logit -= (f.coding_density - 0.88) * 4.0;
    } else if f.coding_density < 0.55 {
        plasmid_logit -= (0.55 - f.coding_density) * 3.5;
        virus_logit -= (0.55 - f.coding_density) * 4.5;
    }

    let expected_chrom_gene_len = (len_f * 0.42).min(880.0).max(460.0);
    if f.n_genes >= 2 && f.mean_gene_len > 150.0 && f.coding_density >= 0.60 {
        let len_delta = ((expected_chrom_gene_len - f.mean_gene_len) / 280.0).clamp(-0.8, 1.3);
        let plasmid_gene_gate = if f.strand_switch_rate < 0.16 && f.coding_density >= 0.86 {
            0.25
        } else {
            1.0
        };
        plasmid_logit += len_delta * 1.15 * len_conf * plasmid_gene_gate;
        plasmid_logit +=
            (f.short_gene_frac - 0.32).clamp(-0.30, 0.50) * 1.6 * len_conf * plasmid_gene_gate;
        if f.mean_gene_len > 940.0 {
            chrom_logit += ((f.mean_gene_len - 940.0) / 380.0).min(0.9) * 0.9;
        }
    }

    if f.n_genes >= 2 && f.coding_density >= 0.58 {
        plasmid_logit +=
            ((f.mean_intergenic - 140.0) / 180.0).clamp(-0.55, 1.35) * 1.10 * len_conf;
    }

    if f.len >= 3000 {
        plasmid_logit += ((f.local_gc_std - 0.036) / 0.025).clamp(-0.5, 2.0) * 1.35;
        plasmid_logit += ((f.local_delta_mean - 44.0) / 25.0).clamp(-0.5, 1.6) * 1.05;
    }

    if f.iteron_density > 0.15 || f.distant_repeat_density > 0.15 {
        plasmid_logit += (f.iteron_density - 0.15).clamp(0.0, 3.5) * 0.55
            + (f.distant_repeat_density - 0.15).clamp(0.0, 2.5) * 0.35;
    }

    if f.karlin_delta_neutral > 78.0 {
        plasmid_logit += ((f.karlin_delta_neutral - 78.0) / 45.0).min(1.0) * 0.65;
    }

    // Large contigs (>300 kb) favor chromosomes unless backed by strong viral/plasmid markers
    // (allowing jumbo phages and megaplasmids up to 600 kb when markers support them).
    let marker_protects_jumbo = has_marker_db
        && ((ms.n_virus_hallmarks >= 2 && ms.n_uscg_markers == 0)
            || ((ms.n_plasmid_hallmarks >= 1 || ms.n_conjugation_markers >= 1)
                && ms.n_uscg_markers == 0));
    if f.len > 300_000 && !(marker_protects_jumbo && f.len <= 600_000) {
        chrom_logit += ((f.len - 300_000) as f64 / 180_000.0).min(3.5);
        virus_logit -= 1.5;
    }

    // 4. Optional coverage depth-ratio anomaly.
    if let Some(ratio) = f.depth_ratio {
        if ratio > 2.4 {
            let log2_r = ratio.log2();
            plasmid_logit += (log2_r - 1.25).clamp(0.0, 2.8) * 0.70;
            virus_logit += (log2_r - 1.50).clamp(0.0, 2.8) * 0.35;
        }
    }

    // 5. Optional GFF3/Bakta keyword hallmarks.
    if f.has_annotations {
        if f.hallmarks.virus_strong > 0 {
            virus_logit += (f.hallmarks.virus_strong as f64).min(6.0) * 2.8;
            if f.hallmarks.virus_strong >= 2 {
                chrom_logit -= 1.0;
            }
        }
        if f.hallmarks.plasmid_strong > 0 {
            plasmid_logit += (f.hallmarks.plasmid_strong as f64).min(6.0) * 2.7;
            if f.hallmarks.plasmid_strong >= 2 {
                chrom_logit -= 1.0;
            }
        }
        let mod_p = f.hallmarks.plasmid.saturating_sub(f.hallmarks.plasmid_strong);
        if mod_p > 0 {
            plasmid_logit += (mod_p as f64).min(4.0) * 1.05;
        }
        if f.hallmarks.mobility > 0 {
            let mob_frac = f.hallmarks.mobility as f64 / (f.n_genes.max(1) as f64);
            plasmid_logit += (mob_frac * 4.5).min(1.5);
        }
        if f.hallmarks.chromosome > 0 {
            chrom_logit += (f.hallmarks.chromosome as f64).min(8.0) * 2.2;
        }
    }

    (chrom_logit, plasmid_logit, virus_logit)
}

/// Computes calibrated 3-class probabilities (`chromosome`, `plasmid`, `virus`) using sequence
/// features alone (exact v0.1 behavior).
pub fn score_contig(f: &ContigFeatures) -> ContigClassification {
    score_contig_with_markers(f, &MarkerSummary::default())
}

/// Fuses sequence-composition logits with real marker-database evidence into calibrated
/// 3-class probabilities (`chromosome`, `plasmid`, `virus`).
pub fn score_contig_with_markers(
    f: &ContigFeatures,
    ms: &MarkerSummary,
) -> ContigClassification {
    let (seq_c, seq_p, seq_v) = compute_sequence_logits(f, ms.has_db, ms);

    let (chrom_logit, plasmid_logit, virus_logit, temp) = if !ms.has_db {
        (seq_c, seq_p, seq_v, 1.0f64)
    } else {
        // Normalize sequence logits to centered log-probabilities before fusing with markers.
        let s_max = seq_c.max(seq_p).max(seq_v);
        let sec = (seq_c - s_max).exp();
        let sep = (seq_p - s_max).exp();
        let sev = (seq_v - s_max).exp();
        let s_sum = sec + sep + sev;
        let lp_c = (sec / s_sum).max(1e-6).ln();
        let lp_p = (sep / s_sum).max(1e-6).ln();
        let lp_v = (sev / s_sum).max(1e-6).ln();

        if ms.n_hits == 0 {
            let damp_v = if f.len >= 5_000 && f.n_genes >= 5 { 0.55 } else { 0.35 };
            let damp_p = if f.len >= 5_000 && f.n_genes >= 5 { 0.35 } else { 0.20 };
            (lp_c * 0.75 + 0.5, lp_p * 0.75 - damp_p, lp_v * 0.75 - damp_v, 1.4f64)
        } else {
            let seq_w = if ms.n_hits <= 2 { 0.45 } else { 0.25 };
            let eff_n = f.n_genes.max(ms.n_hits).max(1) as f64;
            let fv = ms.n_virus_markers as f64 / eff_n;
            let fp = ms.n_plasmid_markers as f64 / eff_n;
            let fc = ms.n_chrom_markers as f64 / eff_n;
            let vh_d = (ms.n_virus_hallmarks as f64 / eff_n).min(0.40);

            let mut c_l = lp_c * seq_w
                + 1.3
                + 1.8 * ms.marker_chrom_score
                + 3.2 * fc
                + 1.4 * (1.0 + ms.n_chrom_markers as f64).ln()
                + 2.2 * (ms.n_uscg_markers as f64).min(4.0);
            let mut p_l = lp_p * seq_w
                + 2.2 * ms.marker_plasmid_score
                + 3.6 * fp
                + 1.0 * (1.0 + ms.n_plasmid_markers as f64).ln()
                + 1.2 * (ms.n_plasmid_hallmarks as f64).min(3.0)
                + 1.0 * (ms.n_conjugation_markers as f64).min(3.0)
                + 0.3 * (ms.n_amr_markers as f64).min(2.0);
            let mut v_l = lp_v * seq_w
                + 2.4 * ms.marker_virus_score
                + 4.4 * fv
                + 1.0 * (1.0 + ms.n_virus_markers as f64).ln()
                + 1.1 * (ms.n_virus_hallmarks as f64).min(5.0)
                + 4.5 * vh_d;

            // Chromosomal host protection: contigs with multiple chromosomal markers or USCGs
            // are bacterial chromosomes (potentially carrying integrated prophages/ICEs).
            if ms.n_chrom_markers >= 2 || ms.n_uscg_markers >= 1 {
                let host_pen = 1.2 * (1.0 + ms.n_chrom_markers as f64).ln()
                    + 2.5 * (ms.n_uscg_markers as f64).min(3.0)
                    + 3.0 * ms.marker_chrom_score;
                v_l -= host_pen;
                p_l -= 0.6 * host_pen;
            }
            // Pure viral hallmark clarity when free of chromosomal markers.
            if ms.n_virus_hallmarks >= 1
                && ms.n_chrom_markers == 0
                && ms.n_uscg_markers == 0
                && ms.marker_virus_score >= 0.75
            {
                v_l += 1.2 + 0.4 * (ms.n_virus_hallmarks as f64).min(5.0);
            }
            // Pure plasmid hallmark / conjugation clarity when free of chromosomal USCGs.
            if (ms.n_plasmid_hallmarks >= 1 || ms.n_conjugation_markers >= 1)
                && ms.n_uscg_markers == 0
                && ms.marker_plasmid_score >= 0.55
            {
                p_l += 0.9;
            }
            // Stop-codon-recoded phage genomes (code 4 or 15) with viral markers.
            if f.genetic_code != 11 && ms.n_virus_markers >= 1 && ms.n_uscg_markers == 0 {
                v_l += 1.2;
            }
            if ms.n_chrom_markers >= 2 && ms.n_virus_markers == 0 && ms.n_virus_hallmarks == 0 {
                v_l -= 1.5;
            }
            if ms.n_chrom_markers >= 3
                && ms.n_plasmid_markers == 0
                && ms.n_plasmid_hallmarks == 0
                && ms.n_conjugation_markers == 0
            {
                p_l -= 1.5;
            }
            // Keep chromosomal baseline calibrated for closed circular genomes with pure viral/plasmid markers.
            if f.topology == Topology::Dtr
                && ms.n_uscg_markers == 0
                && (ms.n_virus_hallmarks >= 1 || ms.n_plasmid_hallmarks >= 1 || ms.n_conjugation_markers >= 1)
            {
                c_l -= 0.8;
            }
            (c_l, p_l, v_l, 1.6f64)
        }
    };

    let max_l = chrom_logit.max(plasmid_logit).max(virus_logit);
    let ec = ((chrom_logit - max_l) / temp).exp();
    let ep = ((plasmid_logit - max_l) / temp).exp();
    let ev = ((virus_logit - max_l) / temp).exp();
    let sum = ec + ep + ev;

    let p_chrom = ec / sum;
    let p_plasmid = ep / sum;
    let p_virus = ev / sum;

    let classification = if p_virus >= p_plasmid && p_virus >= p_chrom {
        MgeClass::Virus
    } else if p_plasmid >= p_chrom {
        MgeClass::Plasmid
    } else {
        MgeClass::Chromosome
    };

    let total_vhall = f.hallmarks.virus + ms.n_virus_hallmarks;
    let total_phall = f.hallmarks.plasmid + ms.n_plasmid_hallmarks + ms.n_conjugation_markers;
    let total_chall = f.hallmarks.chromosome + ms.n_uscg_markers;

    ContigClassification {
        seq_name: f.id.clone(),
        length: f.len,
        topology: f.topology,
        repeat_len: f.repeat_len,
        n_genes: f.n_genes,
        genetic_code: f.genetic_code,
        n_virus_markers: ms.n_virus_markers,
        n_virus_hallmarks: total_vhall,
        n_plasmid_markers: ms.n_plasmid_markers,
        n_plasmid_hallmarks: total_phall,
        n_chrom_markers: ms.n_chrom_markers,
        n_conjugation_markers: ms.n_conjugation_markers,
        n_amr_markers: ms.n_amr_markers,
        n_uscg_markers: ms.n_uscg_markers,
        marker_chrom_score: ms.marker_chrom_score,
        marker_plasmid_score: ms.marker_plasmid_score,
        marker_virus_score: ms.marker_virus_score,
        chromosome_score: p_chrom,
        plasmid_score: p_plasmid,
        virus_score: p_virus,
        classification,
        n_hallmarks: total_vhall + total_phall,
        n_chrom_hallmarks: total_chall,
    }
}

/// Detects integrated proviruses and trims host chromosomal flanks using a 2-state Viterbi
/// segmentation combining marker-database hits, optional GFF3 hallmarks, and local coding/dinuc signals.
pub fn detect_proviruses(
    seq: &[u8],
    f: &ContigFeatures,
    marker_db: Option<&MarkerDb>,
    per_cds_hits: Option<&[Option<MarkerHit>]>,
    min_contig_len: usize,
    min_provirus_len: usize,
) -> Vec<ProvirusHit> {
    if f.len < min_contig_len {
        return Vec::new();
    }
    let cds: Vec<&GeneRecord> = f.genes.iter().filter(|g| g.is_cds()).collect();
    let n_genes = cds.len();
    if n_genes < 10 {
        return Vec::new();
    }

    let has_marker_evidence = marker_db.is_some() && per_cds_hits.is_some();
    let has_rich = f.has_annotations || has_marker_evidence;

    let mut gene_scores = vec![0.0f64; n_genes];
    let mut gene_is_vhall = vec![false; n_genes];
    let mut gene_is_chhall = vec![false; n_genes];

    let win_radius = 2usize;
    for i in 0..n_genes {
        let lo = i.saturating_sub(win_radius);
        let hi = (i + win_radius).min(n_genes - 1);
        let span_n = hi - lo + 1;

        let mut switches = 0usize;
        let mut sum_len = 0usize;
        for k in lo..=hi {
            sum_len += cds[k].len();
            if k > lo && cds[k].strand != cds[k - 1].strand {
                switches += 1;
            }
        }
        let local_sw = if span_n > 1 {
            switches as f64 / (span_n - 1) as f64
        } else {
            0.5
        };
        let local_mean_len = sum_len as f64 / span_n as f64;

        let dna_s = cds[lo].start.saturating_sub(1).min(seq.len());
        let dna_e = cds[hi].end.min(seq.len());
        let local_delta = if dna_e > dna_s + 500 {
            let sub_rho = calc_karlin_rho(&seq[dna_s..dna_e]);
            karlin_delta(&sub_rho, &f.rho)
        } else {
            0.0
        };

        let mut score = 0.0f64;
        if local_sw <= 0.05 {
            score += 0.65;
        } else if local_sw <= 0.25 {
            score += 0.20;
        } else {
            score -= 0.55;
        }
        if local_mean_len < 720.0 {
            score += 0.25;
        } else if local_mean_len > 1050.0 {
            score -= 0.20;
        }
        if local_delta > 45.0 {
            score += ((local_delta - 45.0) / 35.0).min(1.0) * 0.80;
        } else {
            score -= 0.15;
        }

        if let (Some(db), Some(hits)) = (marker_db, per_cds_hits) {
            if let Some(Some(hit)) = hits.get(i) {
                let m = &db.metas[hit.marker_idx];
                if m.is_virus_hallmark() {
                    score += 3.6;
                    gene_is_vhall[i] = true;
                } else if m.spm_v > m.spm_c && m.spm_v >= 0.5 {
                    score += 2.2 * m.spm_v as f64;
                }
                if m.is_uscg() {
                    score -= 3.8;
                    gene_is_chhall[i] = true;
                } else if m.spm_c > m.spm_v && m.spm_c >= 0.6 {
                    score -= 2.4 * m.spm_c as f64;
                    if m.spm_c >= 0.9 {
                        gene_is_chhall[i] = true;
                    }
                } else if m.is_plasmid_hallmark() || m.is_conjugation() {
                    score -= 1.4;
                }
            }
        }

        if f.has_annotations {
            match classify_gene_hallmark(cds[i]) {
                GeneHallmarkClass::VirusStrong => {
                    score += 3.2;
                    gene_is_vhall[i] = true;
                }
                GeneHallmarkClass::Mobility => {
                    score += 0.45;
                }
                GeneHallmarkClass::Chromosome => {
                    score -= 3.2;
                    gene_is_chhall[i] = true;
                }
                GeneHallmarkClass::PlasmidStrong => {
                    score -= 1.2;
                }
                _ => {}
            }
        }

        let baseline = if has_rich { 0.50 } else { 0.72 };
        gene_scores[i] = score - baseline;
    }

    // 2-state Viterbi segmentation: state 0 = HOST, state 1 = PROVIRUS.
    let switch_pen = 3.2f64;
    let mut dp0 = vec![0.0f64; n_genes];
    let mut dp1 = vec![0.0f64; n_genes];
    let mut bt0 = vec![0u8; n_genes];
    let mut bt1 = vec![0u8; n_genes];

    dp0[0] = 0.0;
    dp1[0] = gene_scores[0] - switch_pen;
    bt1[0] = 0;

    for i in 1..n_genes {
        let stay0 = dp0[i - 1];
        let from1 = dp1[i - 1] - switch_pen;
        if stay0 >= from1 {
            dp0[i] = stay0;
            bt0[i] = 0;
        } else {
            dp0[i] = from1;
            bt0[i] = 1;
        }

        let stay1 = dp1[i - 1] + gene_scores[i];
        let from0 = dp0[i - 1] - switch_pen + gene_scores[i];
        if stay1 >= from0 {
            dp1[i] = stay1;
            bt1[i] = 1;
        } else {
            dp1[i] = from0;
            bt1[i] = 0;
        }
    }

    let mut states = vec![0u8; n_genes];
    let mut cur_state = if dp1[n_genes - 1] > dp0[n_genes - 1] {
        1u8
    } else {
        0u8
    };
    for i in (0..n_genes).rev() {
        states[i] = cur_state;
        cur_state = if cur_state == 1 { bt1[i] } else { bt0[i] };
    }

    let mut hits = Vec::new();
    let mut idx = 0usize;
    let mut hit_num = 0usize;
    while idx < n_genes {
        if states[idx] == 0 {
            idx += 1;
            continue;
        }
        let seg_start_idx = idx;
        while idx < n_genes && states[idx] == 1 {
            idx += 1;
        }
        let seg_end_idx = idx - 1;
        let seg_genes = seg_end_idx - seg_start_idx + 1;
        if seg_genes < 6 {
            continue;
        }
        let p_start = cds[seg_start_idx].start;
        let p_end = cds[seg_end_idx].end.min(f.len);
        let p_len = p_end.saturating_sub(p_start) + 1;
        if p_len < min_provirus_len {
            continue;
        }
        let left_host_bp = p_start.saturating_sub(1);
        let right_host_bp = f.len.saturating_sub(p_end);
        if left_host_bp < 1500 && right_host_bp < 1500 {
            continue;
        }

        let mut n_vhall = 0usize;
        let mut n_chhall = 0usize;
        let mut score_sum = 0.0f64;
        let mut seg_switches = 0usize;
        for k in seg_start_idx..=seg_end_idx {
            if gene_is_vhall[k] {
                n_vhall += 1;
            }
            if gene_is_chhall[k] {
                n_chhall += 1;
            }
            score_sum += gene_scores[k];
            if k > seg_start_idx && cds[k].strand != cds[k - 1].strand {
                seg_switches += 1;
            }
        }
        let mean_score = score_sum / seg_genes as f64;
        let seg_sw = seg_switches as f64 / (seg_genes - 1) as f64;

        let sub_rho = calc_karlin_rho(&seq[p_start - 1..p_end]);
        let seg_delta = karlin_delta(&sub_rho, &f.rho);

        let passes = if has_rich {
            (n_vhall >= 2 && n_chhall == 0 && mean_score >= 0.25)
                || (n_vhall >= 1
                    && n_chhall == 0
                    && seg_sw <= 0.15
                    && seg_delta >= 45.0
                    && mean_score >= 0.35)
        } else {
            seg_sw <= 0.12 && seg_delta >= 48.0 && mean_score >= 0.45 && p_len >= min_provirus_len
        };

        if passes {
            hit_num += 1;
            let prob = 1.0 / (1.0 + (-mean_score * 1.8).exp());
            hits.push(ProvirusHit {
                provirus_id: format!("{}|provirus_{}", f.id, hit_num),
                source_seq: f.id.clone(),
                start: p_start,
                end: p_end,
                length: p_len,
                n_genes: seg_genes,
                n_virus_hallmarks: n_vhall,
                n_host_hallmarks: n_chhall,
                viral_score: prob,
                left_host_bp,
                right_host_bp,
            });
        }
    }

    hits
}

/// Runs the full `classify` subcommand with streaming batches across `cfg.threads` worker threads.
pub fn run_classify(cfg: &ClassifyConfig) -> Result<(), String> {
    let mut provirus_tsv_path = cfg.provirus_out.clone();
    let mut provirus_fa_path = cfg.provirus_fasta.clone();
    let mut out_dir_paths: Vec<PathBuf> = Vec::new();
    if let Some(dir) = &cfg.out_dir {
        out_dir_paths.push(dir.join("virus_summary.tsv"));
        out_dir_paths.push(dir.join("plasmid_summary.tsv"));
        out_dir_paths.push(dir.join("virus.fna"));
        out_dir_paths.push(dir.join("plasmid.fna"));
        if provirus_tsv_path.is_none() {
            provirus_tsv_path = Some(dir.join("provirus.tsv"));
        }
        if provirus_fa_path.is_none() {
            provirus_fa_path = Some(dir.join("provirus.fna"));
        }
    }

    let mut inputs: Vec<&Path> = vec![cfg.input.as_path()];
    if !cfg.seq_only {
        if let Some(p) = cfg.marker_db.as_deref() {
            inputs.push(p);
        }
    }
    for opt in [&cfg.faa, &cfg.gff, &cfg.tsv, &cfg.depths, &cfg.circular_ids] {
        if let Some(p) = opt.as_deref() {
            inputs.push(p);
        }
    }
    let mut outputs: Vec<&Path> = vec![cfg.output.as_path()];
    if let Some(p) = cfg.markers_out.as_deref() {
        outputs.push(p);
    }
    for p in &out_dir_paths {
        outputs.push(p.as_path());
    }
    if let Some(p) = provirus_tsv_path.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = provirus_fa_path.as_deref() {
        outputs.push(p);
    }
    validate_io_paths(&inputs, &outputs)?;

    let n_threads = cfg.threads.max(1);
    let marker_db = if cfg.seq_only {
        None
    } else if let Some(db_path) = &cfg.marker_db {
        let t0 = std::time::Instant::now();
        let db = MarkerDb::load_or_build_genomad(db_path, cfg.mini_db, n_threads)?;
        eprintln!(
            "[mge-scan-rs classify] loaded marker DB ({} markers, {} residues) in {:.2}s",
            db.len(),
            db.total_residues,
            t0.elapsed().as_secs_f64()
        );
        Some(db)
    } else {
        None
    };

    let faa_map = match &cfg.faa {
        Some(p) => Some(load_proteins_faa(p)?),
        None => None,
    };
    let annotations = load_annotations(cfg.gff.as_deref(), cfg.tsv.as_deref())?;
    let depths = match &cfg.depths {
        Some(p) => Some(DepthTable::parse(p)?),
        None => None,
    };
    let circular_ids = match &cfg.circular_ids {
        Some(p) => Some(load_circular_ids(p)?),
        None => None,
    };
    let mut stream = FastaStream::open(&cfg.input, cfg.min_len)?;

    if let Some(parent) = cfg.output.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create output directory: {}", e))?;
        }
    }
    let mut main_out = BufWriter::with_capacity(
        256 * 1024,
        File::create(&cfg.output)
            .map_err(|e| format!("failed to create {}: {}", cfg.output.display(), e))?,
    );
    writeln!(
        main_out,
        "seq_name\tlength\ttopology\tn_genes\tgenetic_code\tn_virus_markers\tn_virus_hallmarks\tn_plasmid_markers\tn_plasmid_hallmarks\tn_chrom_markers\tn_conjugation_markers\tn_amr_markers\tn_uscg_markers\tmarker_chrom_score\tmarker_plasmid_score\tmarker_virus_score\tchromosome_score\tplasmid_score\tvirus_score\tclassification\tn_hallmarks"
    )
    .map_err(|e| format!("write error: {}", e))?;

    let mut markers_writer = match &cfg.markers_out {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            let mut w = BufWriter::with_capacity(
                256 * 1024,
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            );
            writeln!(
                w,
                "seq_name\tgene_idx\tstart\tend\tstrand\tmarker_id\tspec_class\tbitscore\tevalue\tvirus_hallmark\tplasmid_hallmark\tconjugation\tamr\tuscg\tdescription"
            )
            .map_err(|e| format!("write error: {}", e))?;
            Some(w)
        }
        None => None,
    };

    let mut virus_sum_out: Option<BufWriter<File>> = None;
    let mut plasmid_sum_out: Option<BufWriter<File>> = None;
    let mut virus_fa_out: Option<BufWriter<File>> = None;
    let mut plasmid_fa_out: Option<BufWriter<File>> = None;

    if let Some(dir) = &cfg.out_dir {
        fs::create_dir_all(dir)
            .map_err(|e| format!("failed to create out-dir {}: {}", dir.display(), e))?;
        let mut vs = BufWriter::new(
            File::create(dir.join("virus_summary.tsv"))
                .map_err(|e| format!("create virus_summary.tsv: {}", e))?,
        );
        writeln!(
            vs,
            "seq_name\tlength\ttopology\tn_genes\tgenetic_code\tvirus_score\tmarker_virus_score\tn_virus_markers\tn_hallmarks\trepeat_len"
        )
        .map_err(|e| format!("write error: {}", e))?;
        virus_sum_out = Some(vs);

        let mut ps = BufWriter::new(
            File::create(dir.join("plasmid_summary.tsv"))
                .map_err(|e| format!("create plasmid_summary.tsv: {}", e))?,
        );
        writeln!(
            ps,
            "seq_name\tlength\ttopology\tn_genes\tgenetic_code\tplasmid_score\tmarker_plasmid_score\tn_plasmid_markers\tn_hallmarks\tn_conjugation_markers\trepeat_len"
        )
        .map_err(|e| format!("write error: {}", e))?;
        plasmid_sum_out = Some(ps);

        virus_fa_out = Some(BufWriter::new(
            File::create(dir.join("virus.fna")).map_err(|e| format!("create virus.fna: {}", e))?,
        ));
        plasmid_fa_out = Some(BufWriter::new(
            File::create(dir.join("plasmid.fna"))
                .map_err(|e| format!("create plasmid.fna: {}", e))?,
        ));
    }

    let mut provirus_out = match &provirus_tsv_path {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            let mut w = BufWriter::new(
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            );
            writeln!(
                w,
                "provirus_id\tsource_seq\tstart\tend\tlength\tn_genes\tn_virus_hallmarks\tn_host_hallmarks\tviral_score\tleft_host_bp\tright_host_bp"
            )
            .map_err(|e| format!("write error: {}", e))?;
            Some(w)
        }
        None => None,
    };

    let mut provirus_fa = match &provirus_fa_path {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            Some(BufWriter::new(
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            ))
        }
        None => None,
    };

    let mut n_chrom = 0usize;
    let mut n_plasmid = 0usize;
    let mut n_virus = 0usize;
    let mut n_dtr = 0usize;
    let mut n_provirus = 0usize;
    let mut n_marker_hits = 0usize;

    let ann_ref = annotations.as_ref();
    let faa_ref = faa_map.as_ref();
    let dep_ref = depths.as_ref();
    let circ_ref = circular_ids.as_ref();
    let db_ref = marker_db.as_ref();
    let emit_markers = markers_writer.is_some();

    loop {
        let batch = stream.next_batch(256, 16 * 1024 * 1024)?;
        if batch.is_empty() {
            break;
        }
        let results = process_classify_batch(
            &batch,
            ann_ref,
            faa_ref,
            dep_ref,
            circ_ref,
            db_ref,
            cfg.min_bitscore,
            cfg.max_evalue,
            cfg.min_provirus_contig,
            cfg.min_provirus_len,
            emit_markers,
            n_threads,
        );

        for (contig, (cls, proviruses, gene_hits)) in batch.iter().zip(results.into_iter()) {
            match cls.classification {
                MgeClass::Chromosome => n_chrom += 1,
                MgeClass::Plasmid => n_plasmid += 1,
                MgeClass::Virus => n_virus += 1,
            }
            if cls.topology == Topology::Dtr {
                n_dtr += 1;
            }
            n_marker_hits += cls.n_virus_markers + cls.n_plasmid_markers + cls.n_chrom_markers;

            writeln!(
                main_out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}",
                cls.seq_name,
                cls.length,
                cls.topology.as_str(),
                cls.n_genes,
                cls.genetic_code,
                cls.n_virus_markers,
                cls.n_virus_hallmarks,
                cls.n_plasmid_markers,
                cls.n_plasmid_hallmarks,
                cls.n_chrom_markers,
                cls.n_conjugation_markers,
                cls.n_amr_markers,
                cls.n_uscg_markers,
                cls.marker_chrom_score,
                cls.marker_plasmid_score,
                cls.marker_virus_score,
                cls.chromosome_score,
                cls.plasmid_score,
                cls.virus_score,
                cls.classification.as_str(),
                cls.n_hallmarks
            )
            .map_err(|e| format!("write error: {}", e))?;

            if let (Some(w), Some(db)) = (markers_writer.as_mut(), db_ref) {
                for gh in gene_hits {
                    let m = &db.metas[gh.hit.marker_idx];
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{:.1}\t{:.2e}\t{}\t{}\t{}\t{}\t{}\t{}",
                        cls.seq_name,
                        gh.gene_idx,
                        gh.start,
                        gh.end,
                        gh.strand,
                        db.marker_name(gh.hit.marker_idx),
                        m.spec_class,
                        gh.hit.bitscore,
                        gh.hit.evalue,
                        m.is_virus_hallmark() as u8,
                        m.is_plasmid_hallmark() as u8,
                        m.is_conjugation() as u8,
                        m.is_amr() as u8,
                        m.is_uscg() as u8,
                        db.marker_desc(gh.hit.marker_idx)
                    )
                    .map_err(|e| format!("write error: {}", e))?;
                }
            }

            if cls.classification == MgeClass::Virus {
                if let Some(w) = virus_sum_out.as_mut() {
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}",
                        cls.seq_name,
                        cls.length,
                        cls.topology.as_str(),
                        cls.n_genes,
                        cls.genetic_code,
                        cls.virus_score,
                        cls.marker_virus_score,
                        cls.n_virus_markers,
                        cls.n_virus_hallmarks,
                        cls.repeat_len
                    )
                    .map_err(|e| format!("write error: {}", e))?;
                }
                if let Some(w) = virus_fa_out.as_mut() {
                    write_fasta_record(w, &cls.seq_name, &contig.seq)
                        .map_err(|e| format!("write error: {}", e))?;
                }
            } else if cls.classification == MgeClass::Plasmid {
                if let Some(w) = plasmid_sum_out.as_mut() {
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}",
                        cls.seq_name,
                        cls.length,
                        cls.topology.as_str(),
                        cls.n_genes,
                        cls.genetic_code,
                        cls.plasmid_score,
                        cls.marker_plasmid_score,
                        cls.n_plasmid_markers,
                        cls.n_plasmid_hallmarks,
                        cls.n_conjugation_markers,
                        cls.repeat_len
                    )
                    .map_err(|e| format!("write error: {}", e))?;
                }
                if let Some(w) = plasmid_fa_out.as_mut() {
                    write_fasta_record(w, &cls.seq_name, &contig.seq)
                        .map_err(|e| format!("write error: {}", e))?;
                }
            }

            for pv in proviruses {
                n_provirus += 1;
                if let Some(w) = provirus_out.as_mut() {
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
                        pv.provirus_id,
                        pv.source_seq,
                        pv.start,
                        pv.end,
                        pv.length,
                        pv.n_genes,
                        pv.n_virus_hallmarks,
                        pv.n_host_hallmarks,
                        pv.viral_score,
                        pv.left_host_bp,
                        pv.right_host_bp
                    )
                    .map_err(|e| format!("write error: {}", e))?;
                }
                if let Some(w) = provirus_fa.as_mut() {
                    let s = pv.start.saturating_sub(1).min(contig.seq.len());
                    let e = pv.end.min(contig.seq.len());
                    if e > s {
                        write_fasta_record(w, &pv.provirus_id, &contig.seq[s..e])
                            .map_err(|err| format!("write error: {}", err))?;
                    }
                }
            }
        }
    }

    main_out.flush().map_err(|e| format!("flush error: {}", e))?;
    if let Some(mut w) = markers_writer {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = virus_sum_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = plasmid_sum_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = virus_fa_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = plasmid_fa_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = provirus_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = provirus_fa {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }

    eprintln!(
        "[mge-scan-rs classify] contigs_seen={} kept(>= {} bp)={} chromosome={} plasmid={} virus={} dtr_circular={} marker_hits={} proviruses={}",
        stream.total_seen,
        cfg.min_len,
        stream.total_kept,
        n_chrom,
        n_plasmid,
        n_virus,
        n_dtr,
        n_marker_hits,
        n_provirus
    );
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn process_classify_batch(
    batch: &[Contig],
    ann: Option<&HashMap<String, Vec<GeneRecord>>>,
    faa: Option<&HashMap<String, Vec<ProteinRecord>>>,
    depths: Option<&DepthTable>,
    circular_ids: Option<&HashSet<String>>,
    marker_db: Option<&MarkerDb>,
    min_bitscore: f64,
    max_evalue: f64,
    min_provirus_contig: usize,
    min_provirus_len: usize,
    emit_markers: bool,
    n_threads: usize,
) -> Vec<(ContigClassification, Vec<ProvirusHit>, Vec<GeneMarkerHit>)> {
    let n_markers = marker_db.map(|d| d.len()).unwrap_or(0);
    if n_threads <= 1 || batch.len() < 4 {
        let mut ws = SearchWorkspace::new(n_markers);
        return batch
            .iter()
            .map(|c| {
                classify_one(
                    c,
                    ann,
                    faa,
                    depths,
                    circular_ids,
                    marker_db,
                    min_bitscore,
                    max_evalue,
                    min_provirus_contig,
                    min_provirus_len,
                    emit_markers,
                    &mut ws,
                )
            })
            .collect();
    }

    let chunk_size = (batch.len() + n_threads - 1) / n_threads;
    let mut out: Vec<Vec<(ContigClassification, Vec<ProvirusHit>, Vec<GeneMarkerHit>)>> =
        vec![Vec::new(); (batch.len() + chunk_size - 1) / chunk_size];

    std::thread::scope(|s| {
        for (chunk, slot) in batch.chunks(chunk_size).zip(out.iter_mut()) {
            s.spawn(move || {
                let mut ws = SearchWorkspace::new(n_markers);
                *slot = chunk
                    .iter()
                    .map(|c| {
                        classify_one(
                            c,
                            ann,
                            faa,
                            depths,
                            circular_ids,
                            marker_db,
                            min_bitscore,
                            max_evalue,
                            min_provirus_contig,
                            min_provirus_len,
                            emit_markers,
                            &mut ws,
                        )
                    })
                    .collect();
            });
        }
    });

    out.into_iter().flatten().collect()
}

#[allow(clippy::too_many_arguments)]
fn classify_one(
    c: &Contig,
    ann: Option<&HashMap<String, Vec<GeneRecord>>>,
    faa: Option<&HashMap<String, Vec<ProteinRecord>>>,
    depths: Option<&DepthTable>,
    circular_ids: Option<&HashSet<String>>,
    marker_db: Option<&MarkerDb>,
    min_bitscore: f64,
    max_evalue: f64,
    min_provirus_contig: usize,
    min_provirus_len: usize,
    emit_markers: bool,
    ws: &mut SearchWorkspace,
) -> (ContigClassification, Vec<ProvirusHit>, Vec<GeneMarkerHit>) {
    let genes = ann.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
    let depth_ratio = depths.and_then(|d| d.ratio(&c.id));
    let mut feat = extract_contig_features(&c.id, &c.seq, genes, depth_ratio);
    if feat.topology == Topology::NoTerminalRepeats {
        if let Some(circ) = circular_ids {
            if circ.contains(&c.id) {
                feat.topology = Topology::Dtr;
            }
        }
    }

    let (ms, per_cds, gene_hits) = if let Some(db) = marker_db {
        let prots = faa.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
        let (s, pc, gh) =
            annotate_contig_markers(&c.seq, &feat, prots, db, min_bitscore, max_evalue, ws);
        (s, Some(pc), if emit_markers { gh } else { Vec::new() })
    } else {
        (MarkerSummary::default(), None, Vec::new())
    };

    let cls = score_contig_with_markers(&feat, &ms);
    let proviruses = detect_proviruses(
        &c.seq,
        &feat,
        marker_db,
        per_cds.as_deref(),
        min_provirus_contig,
        min_provirus_len,
    );
    (cls, proviruses, gene_hits)
}

#[allow(dead_code)]
pub fn classify_single_sequence(
    id: &str,
    seq: &[u8],
    genes: Option<&[GeneRecord]>,
    depth_ratio: Option<f64>,
) -> (ContigClassification, Vec<ProvirusHit>) {
    let feat = extract_contig_features(id, seq, genes, depth_ratio);
    let cls = score_contig(&feat);
    let proviruses = detect_proviruses(seq, &feat, None, None, 10_000, 5_000);
    (cls, proviruses)
}

#[allow(dead_code)]
pub fn classify_single_sequence_with_markers(
    id: &str,
    seq: &[u8],
    db: &MarkerDb,
    min_bitscore: f64,
    max_evalue: f64,
) -> (ContigClassification, Vec<ProvirusHit>) {
    let feat = extract_contig_features(id, seq, None, None);
    let mut ws = SearchWorkspace::new(db.len());
    let (ms, per_cds, _) =
        annotate_contig_markers(seq, &feat, None, db, min_bitscore, max_evalue, &mut ws);
    let cls = score_contig_with_markers(&feat, &ms);
    let proviruses = detect_proviruses(seq, &feat, Some(db), Some(&per_cds), 10_000, 5_000);
    (cls, proviruses)
}
