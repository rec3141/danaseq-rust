//! Drop-in output writers for DefenseFinder, MacSyFinder, antiSMASH (TSV/GFF3/GBK), and per-MAG rollups.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, Write};
use std::path::Path;

use crate::engine::{DetectedBgcRegion, DetectedSystem, ScanResults};
use crate::io::{open_writer, FxHashMap};
use crate::model::GenomeDataset;

/// Writes DefenseFinder-compatible `defense_systems.tsv` and `defense_genes.tsv`.
pub fn write_defense_outputs(outdir: &Path, systems: &[DetectedSystem]) -> io::Result<()> {
    let mut sys_w = open_writer(outdir.join("defense_systems.tsv"))?;
    writeln!(
        sys_w,
        "sys_id\ttype\tsubtype\tactivity\tsys_beg\tsys_end\tprotein_in_syst\tgenes_count\tname_of_profiles_in_sys"
    )?;
    for s in systems {
        let proteins: Vec<&str> = s.hits.iter().map(|h| h.gene_id.as_str()).collect();
        writeln!(
            sys_w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.sys_id,
            s.system_type,
            s.subtype,
            s.activity,
            s.sys_beg,
            s.sys_end,
            proteins.join(","),
            s.genes_count,
            s.profiles.join(",")
        )?;
    }
    sys_w.flush()?;

    let mut gene_w = open_writer(outdir.join("defense_genes.tsv"))?;
    writeln!(
        gene_w,
        "replicon\thit_id\tgene_name\thit_pos\tsys_id\tsys_type\tsys_subtype\thit_status\tmatch_evidence"
    )?;
    for s in systems {
        for h in &s.hits {
            writeln!(
                gene_w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                s.contig,
                h.gene_id,
                h.slot_name,
                h.gene_idx + 1,
                s.sys_id,
                s.system_type,
                s.subtype,
                h.role.as_str(),
                h.evidence
            )?;
        }
    }
    gene_w.flush()
}

/// Writes MacSyFinder v2-compatible `macsy_systems.tsv` and `macsy_summary.tsv`.
pub fn write_macsy_outputs(outdir: &Path, systems: &[DetectedSystem]) -> io::Result<()> {
    let mut w = open_writer(outdir.join("macsy_systems.tsv"))?;
    writeln!(
        w,
        "replicon\thit_id\tgene_name\thit_pos\tmodel_fqn\tsys_id\tsys_loci\tlocus_num\tsys_wholeness\tsys_score\tsys_occ\thit_gene_ref\thit_status\thit_seq_len\thit_i_eval\thit_score\thit_profile_cov\thit_seq_cov\thit_begin_match\thit_end_match"
    )?;
    for s in systems {
        for h in &s.hits {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t1\t1\t{:.4}\t{:.4}\t1\t{}\t{}\t{}\t{:.3e}\t{:.2}\t{:.4}\t{:.4}\t{}\t{}",
                s.contig,
                h.gene_id,
                h.slot_name,
                h.gene_idx + 1,
                s.subtype,
                s.sys_id,
                s.wholeness,
                s.score,
                h.slot_name,
                h.role.as_str(),
                h.aa_len,
                h.hmm_evalue,
                h.hmm_score,
                h.hmm_profile_cov,
                h.hmm_seq_cov,
                h.hmm_begin,
                h.hmm_end
            )?;
        }
    }
    w.flush()?;

    let mut sum_w = open_writer(outdir.join("macsy_summary.tsv"))?;
    writeln!(
        sum_w,
        "sys_id\tcontig\tmodel_fqn\ttype\tactivity\tsys_beg\tsys_end\tgenes_count\tsys_wholeness\tsys_score\tname_of_profiles_in_sys"
    )?;
    for s in systems {
        writeln!(
            sum_w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}",
            s.sys_id,
            s.contig,
            s.subtype,
            s.system_type,
            s.activity,
            s.sys_beg,
            s.sys_end,
            s.genes_count,
            s.wholeness,
            s.score,
            s.profiles.join(",")
        )?;
    }
    sum_w.flush()
}

/// Writes antiSMASH-compatible `bgc_regions.tsv`, `bgc_regions.gff3`, and `bgc_regions.gbk`.
pub fn write_bgc_outputs(outdir: &Path, regions: &[DetectedBgcRegion]) -> io::Result<()> {
    let mut tsv_w = open_writer(outdir.join("bgc_regions.tsv"))?;
    writeln!(
        tsv_w,
        "region\tcontig\tstart\tend\tlength_bp\tproduct\tgenes_count\tcore_genes\tprofiles\tis_hybrid\tis_wrapped"
    )?;
    for r in regions {
        writeln!(
            tsv_w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.region_id,
            r.contig,
            r.start,
            r.end,
            r.length_bp,
            r.products.join(","),
            r.core_genes.len(),
            r.core_genes.join(","),
            r.profiles.join(","),
            r.is_hybrid,
            r.is_wrapped
        )?;
    }
    tsv_w.flush()?;

    let mut gff_w = open_writer(outdir.join("bgc_regions.gff3"))?;
    writeln!(gff_w, "##gff-version 3")?;
    for r in regions {
        let prod_str = r.products.join(",");
        writeln!(
            gff_w,
            "{}\tbgc-defense-rs\tregion\t{}\t{}\t{:.2}\t+\t.\tID={};product={};core_genes={};is_hybrid={};is_wrapped={}",
            r.contig,
            r.start,
            r.end,
            r.score,
            r.region_id,
            prod_str,
            r.core_genes.join(","),
            r.is_hybrid,
            r.is_wrapped
        )?;
        for h in &r.hits {
            let strand_ch = if h.strand < 0 { '-' } else { '+' };
            writeln!(
                gff_w,
                "{}\tbgc-defense-rs\tCDS\t{}\t{}\t.\t{}\t0\tID={};Parent={};gene_kind={};profile={};evidence={}",
                r.contig,
                h.start,
                h.end,
                strand_ch,
                h.gene_id,
                r.region_id,
                if h.role == crate::rules::GeneRole::Mandatory {
                    "biosynthetic"
                } else {
                    "biosynthetic-additional"
                },
                h.slot_name,
                h.evidence
            )?;
        }
    }
    gff_w.flush()?;

    let mut gbk_w = open_writer(outdir.join("bgc_regions.gbk"))?;
    for r in regions {
        let topology = if r.is_wrapped { "circular" } else { "linear" };
        writeln!(
            gbk_w,
            "LOCUS       {} {} bp    DNA     {}   BCT",
            r.region_id, r.length_bp, topology
        )?;
        writeln!(
            gbk_w,
            "DEFINITION  BGC region {} ({}) on contig {}.",
            r.region_id,
            r.products.join(","),
            r.contig
        )?;
        writeln!(gbk_w, "ACCESSION   {}", r.region_id)?;
        writeln!(gbk_w, "FEATURES             Location/Qualifiers")?;
        writeln!(gbk_w, "     region          {}..{}", r.start, r.end)?;
        for prod in &r.products {
            writeln!(gbk_w, "                     /product=\"{}\"", prod)?;
        }
        writeln!(gbk_w, "                     /contig=\"{}\"", r.contig)?;
        writeln!(
            gbk_w,
            "                     /tool=\"bgc-defense-rs\""
        )?;
        for h in &r.hits {
            if h.strand < 0 {
                writeln!(gbk_w, "     CDS             complement({}..{})", h.start, h.end)?;
            } else {
                writeln!(gbk_w, "     CDS             {}..{}", h.start, h.end)?;
            }
            writeln!(gbk_w, "                     /locus_tag=\"{}\"", h.gene_id)?;
            writeln!(
                gbk_w,
                "                     /gene_kind=\"{}\"",
                if h.role == crate::rules::GeneRole::Mandatory {
                    "biosynthetic"
                } else {
                    "biosynthetic-additional"
                }
            )?;
            writeln!(gbk_w, "                     /note=\"profile={}; evidence={}\"", h.slot_name, h.evidence)?;
        }
        writeln!(gbk_w, "//")?;
    }
    gbk_w.flush()
}

#[derive(Default)]
struct MagAccumulator {
    contigs: usize,
    cds_count: usize,
    defense_count: usize,
    defense_types: BTreeMap<String, usize>,
    macsy_count: usize,
    macsy_types: BTreeMap<String, usize>,
    conjugative: bool,
    bgc_count: usize,
    bgc_products: BTreeMap<String, usize>,
}

fn fmt_counts(map: &BTreeMap<String, usize>) -> String {
    if map.is_empty() {
        "none".to_string()
    } else {
        map.iter()
            .map(|(k, v)| if *v > 1 { format!("{}:{}", k, v) } else { k.clone() })
            .collect::<Vec<_>>()
            .join(";")
    }
}

/// Writes per-MAG rollup (`mag_summary.tsv`) and per-system MAG assignments (`mag_systems_detail.tsv`).
pub fn write_mag_rollup(
    outdir: &Path,
    dataset: &GenomeDataset,
    bins: &FxHashMap<String, String>,
    results: &ScanResults,
) -> io::Result<()> {
    let mut mags: BTreeMap<String, MagAccumulator> = BTreeMap::new();
    let mut all_bins: BTreeSet<String> = BTreeSet::new();
    for b in bins.values() {
        all_bins.insert(b.clone());
    }
    for b in &all_bins {
        mags.entry(b.clone()).or_default();
    }

    for c in &dataset.contigs {
        if let Some(bin) = bins.get(&c.name) {
            let acc = mags.entry(bin.clone()).or_default();
            acc.contigs += 1;
            acc.cds_count += c.genes.len();
        }
    }

    let mut det_w = open_writer(outdir.join("mag_systems_detail.tsv"))?;
    writeln!(
        det_w,
        "bin_id\tdomain\tsys_id\tcontig\ttype\tsubtype\tactivity\tstart\tend\tgenes_count\tprofiles"
    )?;

    for s in &results.defense_systems {
        if let Some(bin) = bins.get(&s.contig) {
            let acc = mags.entry(bin.clone()).or_default();
            acc.defense_count += 1;
            *acc.defense_types.entry(s.subtype.clone()).or_insert(0) += 1;
            writeln!(
                det_w,
                "{}\tdefense\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                bin,
                s.sys_id,
                s.contig,
                s.system_type,
                s.subtype,
                s.activity,
                s.start_bp,
                s.end_bp,
                s.genes_count,
                s.profiles.join(",")
            )?;
        }
    }

    for s in &results.macsy_systems {
        if let Some(bin) = bins.get(&s.contig) {
            let acc = mags.entry(bin.clone()).or_default();
            acc.macsy_count += 1;
            *acc.macsy_types.entry(s.system_type.clone()).or_insert(0) += 1;
            if s.activity.eq_ignore_ascii_case("Conjugation") || s.system_type == "T4SS_CONJ" {
                acc.conjugative = true;
            }
            writeln!(
                det_w,
                "{}\tmacsy\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                bin,
                s.sys_id,
                s.contig,
                s.system_type,
                s.subtype,
                s.activity,
                s.start_bp,
                s.end_bp,
                s.genes_count,
                s.profiles.join(",")
            )?;
        }
    }

    for r in &results.bgc_regions {
        if let Some(bin) = bins.get(&r.contig) {
            let acc = mags.entry(bin.clone()).or_default();
            acc.bgc_count += 1;
            let prod = r.products.join("+");
            *acc.bgc_products.entry(prod.clone()).or_insert(0) += 1;
            writeln!(
                det_w,
                "{}\tbgc\t{}\t{}\t{}\t{}\tBiosynthesis\t{}\t{}\t{}\t{}",
                bin,
                r.region_id,
                r.contig,
                prod,
                prod,
                r.start,
                r.end,
                r.core_genes.len(),
                r.profiles.join(",")
            )?;
        }
    }
    det_w.flush()?;

    let mut sum_w = open_writer(outdir.join("mag_summary.tsv"))?;
    writeln!(
        sum_w,
        "bin_id\tcontigs\tcds_count\tdefense_count\tdefense_types\tmacsy_count\tmacsy_types\tconjugative_flag\tbgc_count\tbgc_products"
    )?;
    for (bin, acc) in &mags {
        writeln!(
            sum_w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            bin,
            acc.contigs,
            acc.cds_count,
            acc.defense_count,
            fmt_counts(&acc.defense_types),
            acc.macsy_count,
            fmt_counts(&acc.macsy_types),
            acc.conjugative,
            acc.bgc_count,
            fmt_counts(&acc.bgc_products)
        )?;
    }
    sum_w.flush()
}

/// Ensures the output directory exists and writes all enabled outputs.
pub fn write_all_outputs(
    outdir: &Path,
    dataset: &GenomeDataset,
    bins: Option<&FxHashMap<String, String>>,
    results: &ScanResults,
    run_defense: bool,
    run_macsy: bool,
    run_bgc: bool,
) -> io::Result<()> {
    fs::create_dir_all(outdir)?;
    if run_defense {
        write_defense_outputs(outdir, &results.defense_systems)?;
    }
    if run_macsy {
        write_macsy_outputs(outdir, &results.macsy_systems)?;
    }
    if run_bgc {
        write_bgc_outputs(outdir, &results.bgc_regions)?;
    }
    if let Some(bin_map) = bins {
        write_mag_rollup(outdir, dataset, bin_map, results)?;
    }
    Ok(())
}
