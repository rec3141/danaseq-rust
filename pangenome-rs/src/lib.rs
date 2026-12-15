//! `pangenome-rs` — Zero-dependency pure-Rust microbial pangenome analysis engine (Roary / Panaroo).
//!
//! Pipeline stages:
//! 1. Input ingestion (`.gff3` with embedded `##FASTA` or paired `.faa`/`.ffn`, `.faa`, or raw `.fa` via `orfcall-rs`/built-in ORF caller).
//! 2. Stage 1: O(N) Linclust-style Murphy-11 + exact k-mer clustering with banded Gotoh BLOSUM62 verification.
//! 3. Stage 2: Panaroo/Roary synteny-aware paralog splitting using 2-gene flanking neighborhoods.
//! 4. Stage 3: Roary tier classification, Heaps' law openness (`gamma`/`alpha`), and Tettelin core-decay fitting.
//! 5. Stage 4: Core-genome concatenated star-MSA (`core_gene_alignment.aln`) and inline SVG report (`pangenome_report.svg`).

pub mod align;
pub mod blosum;
pub mod cluster;
pub mod io;
pub mod paralogs;
pub mod stats;
pub mod svg;
pub mod zlib;

use std::fs;
use std::io as stdio;
use std::path::PathBuf;
use std::time::Instant;

use crate::cluster::cluster_proteins;
use crate::io::{load_genomes, Gene, OrfCallerMode};
use crate::paralogs::split_paralogs_by_synteny;
use crate::stats::{
    build_cluster_rows, compute_rarefaction_and_openness, write_core_gene_alignment,
    write_presence_absence_csv, write_rtab, write_summary_json, write_summary_statistics,
    CoreAlignmentStats, OpennessFit, SummaryJsonParams, TierCounts,
};
use crate::svg::{write_pangenome_svg, SvgReportParams};

/// Configuration for `pangenome-rs build`.
#[derive(Clone, Debug)]
pub struct BuildConfig {
    pub inputs: Vec<PathBuf>,
    pub out_dir: PathBuf,
    pub svg_path: Option<PathBuf>,
    pub ident: f64,
    pub cov: f64,
    pub core_thresh: f64,
    pub split_paralogs: bool,
    pub threads: usize,
    pub permutations: usize,
    pub seed: u64,
    pub max_core_genes: usize,
    pub min_aa_len: usize,
    pub orfcaller: OrfCallerMode,
    pub title: String,
    pub quiet: bool,
}

impl Default for BuildConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            out_dir: PathBuf::from("pangenome_out"),
            svg_path: None,
            ident: 0.95,
            cov: 0.80,
            core_thresh: 0.95,
            split_paralogs: false,
            threads: 2,
            permutations: 100,
            seed: 42,
            max_core_genes: 0,
            min_aa_len: 10,
            orfcaller: OrfCallerMode::Auto,
            title: "pangenome-rs Analysis Report".to_string(),
            quiet: false,
        }
    }
}

/// Summary metrics returned by `run_build`.
#[derive(Clone, Debug)]
pub struct BuildSummary {
    pub n_genomes: usize,
    pub total_genes: usize,
    pub unique_proteins: usize,
    pub tiers: TierCounts,
    pub paralog_clusters_detected: usize,
    pub paralog_clusters_split: usize,
    pub paralog_subclusters_created: usize,
    pub openness: OpennessFit,
    pub core_aln: CoreAlignmentStats,
    pub elapsed_s: f64,
}

/// Executes the complete 4-stage `pangenome-rs` pipeline and writes all output files.
pub fn run_build(cfg: &BuildConfig) -> stdio::Result<BuildSummary> {
    let t0 = Instant::now();
    fs::create_dir_all(&cfg.out_dir)?;

    // Stage 0: Load genomes & genes.
    let genomes = load_genomes(&cfg.inputs, cfg.orfcaller, cfg.threads, cfg.min_aa_len)?;
    let total_genes: usize = genomes.iter().map(|g| g.genes.len()).sum();

    // Flatten genes indexed directly by `global_id` (`0..total_genes`).
    let mut flat_genes: Vec<Gene> = Vec::with_capacity(total_genes);
    for g in &genomes {
        for gene in &g.genes {
            debug_assert_eq!(gene.global_id, flat_genes.len());
            flat_genes.push(gene.clone());
        }
    }

    if !cfg.quiet {
        eprintln!(
            "[pangenome-rs] Loaded {} genomes, {} genes (ident={:.2}, cov={:.2}, core_thresh={:.2}, split_paralogs={}, threads={})",
            genomes.len(),
            total_genes,
            cfg.ident,
            cfg.cov,
            cfg.core_thresh,
            cfg.split_paralogs,
            cfg.threads
        );
    }

    // Stage 1: O(N) Linclust protein clustering with banded Gotoh BLOSUM62 verification.
    let cl_out = cluster_proteins(&flat_genes, cfg.ident, cfg.cov, cfg.threads);
    if !cfg.quiet {
        eprintln!(
            "[pangenome-rs] Stage 1 clustering: {} unique proteins -> {} raw clusters ({} candidate pairs, {} verified edges)",
            cl_out.unique_proteins,
            cl_out.clusters.len(),
            cl_out.candidate_pairs_checked,
            cl_out.verified_edges
        );
    }

    // Stage 2: Optional Panaroo/Roary synteny-aware paralog splitting.
    let (final_clusters, paralog_detected, paralog_split, subclusters_created) =
        if cfg.split_paralogs {
            let split = split_paralogs_by_synteny(
                &genomes,
                &flat_genes,
                &cl_out.clusters,
                &cl_out.gene_to_cluster,
            );
            if !cfg.quiet {
                eprintln!(
                    "[pangenome-rs] Stage 2 paralog splitting: {} multi-copy clusters detected, {} split into {} orthologous sub-clusters -> {} total clusters",
                    split.paralog_clusters_detected,
                    split.paralog_clusters_split,
                    split.subclusters_created,
                    split.clusters.len()
                );
            }
            (
                split.clusters,
                split.paralog_clusters_detected,
                split.paralog_clusters_split,
                split.subclusters_created,
            )
        } else {
            (cl_out.clusters, 0, 0, 0)
        };

    // Stage 3: Roary tier classification + Heaps' law openness & Tettelin core decay.
    let (rows, tiers) = build_cluster_rows(&genomes, &flat_genes, &final_clusters, cfg.core_thresh);
    let openness = compute_rarefaction_and_openness(
        genomes.len(),
        &rows,
        cfg.permutations,
        cfg.seed,
    );

    if !cfg.quiet {
        eprintln!(
            "[pangenome-rs] Stage 3 tiers: Core={}, Soft-core={}, Shell={}, Cloud={}, Total={} | Heaps gamma={:.4} ({}), alpha={:.4}, R2={:.4}",
            tiers.core,
            tiers.soft_core,
            tiers.shell,
            tiers.cloud,
            tiers.total,
            openness.heaps_gamma,
            openness.status,
            openness.heaps_alpha,
            openness.heaps_r2
        );
    }

    // Write Roary-compatible summary tables.
    write_summary_statistics(
        &cfg.out_dir.join("summary_statistics.txt"),
        &tiers,
        cfg.core_thresh,
    )?;
    write_rtab(
        &cfg.out_dir.join("gene_presence_absence.Rtab"),
        &genomes,
        &rows,
    )?;
    write_presence_absence_csv(
        &cfg.out_dir.join("gene_presence_absence.csv"),
        &genomes,
        &flat_genes,
        &rows,
    )?;

    // Stage 4a: Core-genome concatenated single-copy alignment.
    let core_aln = write_core_gene_alignment(
        &cfg.out_dir.join("core_gene_alignment.aln"),
        &genomes,
        &flat_genes,
        &rows,
        cfg.core_thresh,
        cfg.max_core_genes,
        cfg.threads,
    )?;

    // Stage 4b: Standalone inline SVG report.
    let svg_dest = cfg
        .svg_path
        .clone()
        .unwrap_or_else(|| cfg.out_dir.join("pangenome_report.svg"));
    if let Some(parent) = svg_dest.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    write_pangenome_svg(
        &svg_dest,
        &SvgReportParams {
            genomes: &genomes,
            rows: &rows,
            tiers: &tiers,
            openness: &openness,
            core_aln: &core_aln,
            paralog_clusters_split: paralog_split,
            title: &cfg.title,
        },
    )?;

    let elapsed_s = t0.elapsed().as_secs_f64();
    write_summary_json(
        &cfg.out_dir.join("pangenome_summary.json"),
        &SummaryJsonParams {
            genomes: &genomes,
            total_genes,
            unique_proteins: cl_out.unique_proteins,
            ident_thresh: cfg.ident,
            cov_thresh: cfg.cov,
            core_thresh: cfg.core_thresh,
            split_paralogs: cfg.split_paralogs,
            paralog_clusters_detected: paralog_detected,
            paralog_clusters_split: paralog_split,
            paralog_subclusters_created: subclusters_created,
            tiers: &tiers,
            openness: &openness,
            core_aln: &core_aln,
            elapsed_s,
            threads: cfg.threads,
        },
    )?;

    if !cfg.quiet {
        eprintln!(
            "[pangenome-rs] Done in {:.3}s | Core MSA: {} genes ({} aa, {} variable sites) | SVG: {}",
            elapsed_s,
            core_aln.core_genes_aligned,
            core_aln.alignment_length_aa,
            core_aln.variable_sites,
            svg_dest.display()
        );
    }

    Ok(BuildSummary {
        n_genomes: genomes.len(),
        total_genes,
        unique_proteins: cl_out.unique_proteins,
        tiers,
        paralog_clusters_detected: paralog_detected,
        paralog_clusters_split: paralog_split,
        paralog_subclusters_created: subclusters_created,
        openness,
        core_aln,
        elapsed_s,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{align_family_star, banded_gotoh_global, verify_pair};
    use crate::zlib::gzip_compress;
    use std::process::Command;
    use std::sync::atomic::{AtomicUsize, Ordering};

    static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

    fn make_temp_dir(tag: &str) -> PathBuf {
        let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "pangenome_rs_test_{}_{}_{}",
            std::process::id(),
            tag,
            id
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// Generates a deterministic distinct synthetic protein sequence of length `len` for seed `id`.
    fn synth_protein(id: usize, len: usize) -> String {
        const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
        let mut x = (id as u64).wrapping_mul(0x9e3779b97f4a7c15) ^ 0x517cc1b727220a95;
        let mut out = String::with_capacity(len);
        out.push('M');
        for _ in 1..len {
            x = x.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^= z >> 31;
            out.push(AA[(z as usize) % AA.len()] as char);
        }
        out
    }

    /// Introduces `n_subs` point mutations deterministically into a protein sequence.
    fn mutate_protein(seq: &str, strain_id: usize, n_subs: usize) -> String {
        const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
        let mut bytes = seq.as_bytes().to_vec();
        let l = bytes.len();
        for k in 0..n_subs {
            let pos = 2 + ((strain_id * 17 + k * 29) % (l.saturating_sub(4).max(1)));
            let cur = bytes[pos];
            let next = AA[((cur as usize) + strain_id + k + 1) % AA.len()];
            bytes[pos] = if next == cur { b'A' } else { next };
        }
        String::from_utf8(bytes).unwrap()
    }

    /// Encodes a synthetic protein as a bacterial coding DNA sequence (table 11) ending with TAA.
    fn protein_to_dna(prot: &str) -> String {
        let mut dna = String::with_capacity((prot.len() + 1) * 3);
        for ch in prot.chars() {
            let codon = match ch {
                'M' => "ATG",
                'A' => "GCG",
                'C' => "TGC",
                'D' => "GAT",
                'E' => "GAA",
                'F' => "TTC",
                'G' => "GGC",
                'H' => "CAT",
                'I' => "ATC",
                'K' => "AAA",
                'L' => "CTG",
                'N' => "AAC",
                'P' => "CCG",
                'Q' => "CAG",
                'R' => "CGT",
                'S' => "AGC",
                'T' => "ACC",
                'V' => "GTG",
                'W' => "TGG",
                'Y' => "TAC",
                _ => "GCG",
            };
            dna.push_str(codon);
        }
        dna.push_str("TAA");
        dna
    }

    #[test]
    fn test_synthetic_5genome_tiers_exact_recovery() {
        let dir = make_temp_dir("tiers5");
        let in_dir = dir.join("in");
        let out_dir = dir.join("out");
        fs::create_dir_all(&in_dir).unwrap();

        // 20 core genes (5/5), 10 shell genes (2-4/5), 15 cloud genes (3 unique per genome) = 45 total.
        let core_prots: Vec<String> = (0..20).map(|i| synth_protein(100 + i, 120)).collect();
        let shell_prots: Vec<String> = (0..10).map(|i| synth_protein(200 + i, 110)).collect();

        for g in 0..5 {
            let mut faa = String::new();
            let mut coord = 100usize;
            for (i, p) in core_prots.iter().enumerate() {
                let mut_p = mutate_protein(p, g, 2); // 98.3% identity >= 95%
                faa.push_str(&format!(
                    ">ctg1_{} # {} # {} # 1 # ID=1_{}\n{}\n",
                    i + 1,
                    coord,
                    coord + 360,
                    i + 1,
                    mut_p
                ));
                coord += 400;
            }
            // Shell presence patterns: 0..5 in genomes {0,1,2}, 5..10 in genomes {2,3,4}
            for (i, p) in shell_prots.iter().enumerate() {
                let present = if i < 5 { g <= 2 } else { g >= 2 };
                if present {
                    let mut_p = mutate_protein(p, g, 1);
                    faa.push_str(&format!(
                        ">ctg1_{} # {} # {} # 1 # ID=1_s{}\n{}\n",
                        100 + i,
                        coord,
                        coord + 330,
                        i,
                        mut_p
                    ));
                    coord += 400;
                }
            }
            // 3 cloud singletons per genome
            for c in 0..3 {
                let p = synth_protein(500 + g * 10 + c, 100);
                faa.push_str(&format!(
                    ">ctg1_{} # {} # {} # 1 # ID=1_c{}\n{}\n",
                    200 + c,
                    coord,
                    coord + 300,
                    c,
                    p
                ));
                coord += 400;
            }
            fs::write(in_dir.join(format!("strain_{}.faa", g + 1)), faa).unwrap();
        }

        let cfg = BuildConfig {
            inputs: vec![in_dir],
            out_dir,
            ident: 0.95,
            cov: 0.80,
            core_thresh: 0.95,
            split_paralogs: true,
            threads: 2,
            quiet: true,
            ..Default::default()
        };
        let summary = run_build(&cfg).unwrap();
        assert_eq!(summary.n_genomes, 5);
        assert_eq!(summary.tiers.core, 20);
        assert_eq!(summary.tiers.soft_core, 0);
        assert_eq!(summary.tiers.shell, 10);
        assert_eq!(summary.tiers.cloud, 15);
        assert_eq!(summary.tiers.total, 45);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_synteny_aware_paralog_splitting() {
        let dir = make_temp_dir("paralogs");
        let in_dir = dir.join("in");
        fs::create_dir_all(&in_dir).unwrap();

        // Two distinct genomic neighborhoods flanking an IDENTICAL duplicated gene `parX`.
        let left_a1 = synth_protein(1001, 100);
        let left_a2 = synth_protein(1002, 100);
        let right_a1 = synth_protein(1003, 100);
        let right_a2 = synth_protein(1004, 100);

        let left_b1 = synth_protein(2001, 100);
        let left_b2 = synth_protein(2002, 100);
        let right_b1 = synth_protein(2003, 100);
        let right_b2 = synth_protein(2004, 100);

        let identical_paralog = synth_protein(9999, 130);

        for g in 0..5 {
            // Contig order: [left_a1, left_a2, parX_copyA, right_a1, right_a2, left_b1, left_b2, parX_copyB, right_b1, right_b2]
            let ordered = [
                ("la1", &left_a1),
                ("la2", &left_a2),
                ("tuf", &identical_paralog),
                ("ra1", &right_a1),
                ("ra2", &right_a2),
                ("lb1", &left_b1),
                ("lb2", &left_b2),
                ("tuf", &identical_paralog),
                ("rb1", &right_b1),
                ("rb2", &right_b2),
            ];
            let mut gff = String::from("##gff-version 3\n");
            let mut faa = String::new();
            for (idx, (gname, seq)) in ordered.iter().enumerate() {
                let st = idx * 500 + 1;
                let en = st + 389;
                let locus = format!("G{}_{}_{}", g + 1, gname, idx + 1);
                gff.push_str(&format!(
                    "chr1\ttest\tCDS\t{}\t{}\t.\t+\t0\tID={};locus_tag={};gene={};product=test protein\n",
                    st, en, locus, locus, gname
                ));
                faa.push_str(&format!(">{}\n{}\n", locus, seq));
            }
            fs::write(in_dir.join(format!("genome_{}.gff3", g + 1)), gff).unwrap();
            fs::write(in_dir.join(format!("genome_{}.faa", g + 1)), faa).unwrap();
        }

        // Without paralog splitting: 8 flanking core genes + 1 collapsed multi-copy `tuf` = 9 clusters.
        let out_nosplit = dir.join("out_nosplit");
        let res_nosplit = run_build(&BuildConfig {
            inputs: vec![in_dir.clone()],
            out_dir: out_nosplit,
            split_paralogs: false,
            threads: 2,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_nosplit.tiers.total, 9);
        assert_eq!(res_nosplit.core_aln.core_genes_aligned, 8); // multi-copy `tuf` excluded from single-copy core MSA

        // With synteny-aware paralog splitting: `tuf` splits into `tuf_1` and `tuf_2` -> 10 single-copy core clusters!
        let out_split = dir.join("out_split");
        let res_split = run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir: out_split.clone(),
            split_paralogs: true,
            threads: 2,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(res_split.paralog_clusters_detected, 1);
        assert_eq!(res_split.paralog_clusters_split, 1);
        assert_eq!(res_split.paralog_subclusters_created, 2);
        assert_eq!(res_split.tiers.core, 10);
        assert_eq!(res_split.tiers.total, 10);
        assert_eq!(res_split.core_aln.core_genes_aligned, 10);

        let rtab = fs::read_to_string(out_split.join("gene_presence_absence.Rtab")).unwrap();
        assert!(rtab.contains("tuf_1\t1\t1\t1\t1\t1"));
        assert!(rtab.contains("tuf_2\t1\t1\t1\t1\t1"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_heaps_law_open_vs_closed_cohorts() {
        let dir = make_temp_dir("heaps");
        let closed_in = dir.join("closed_in");
        let open_in = dir.join("open_in");
        fs::create_dir_all(&closed_in).unwrap();
        fs::create_dir_all(&open_in).unwrap();

        let shared: Vec<String> = (0..25).map(|i| synth_protein(3000 + i, 90)).collect();

        // Closed cohort: 6 genomes with identical 25 genes, 0 unique genes.
        for g in 0..6 {
            let mut faa = String::new();
            for (i, p) in shared.iter().enumerate() {
                faa.push_str(&format!(">g{}_{}\n{}\n", g, i, p));
            }
            fs::write(closed_in.join(format!("cl_{}.faa", g)), faa).unwrap();
        }

        // Open cohort: 6 genomes sharing 20 core genes + 18 unique accessory genes per genome.
        for g in 0..6 {
            let mut faa = String::new();
            for (i, p) in shared.iter().take(20).enumerate() {
                faa.push_str(&format!(">og{}_c{}\n{}\n", g, i, p));
            }
            for u in 0..18 {
                let p = synth_protein(4000 + g * 50 + u, 90);
                faa.push_str(&format!(">og{}_u{}\n{}\n", g, u, p));
            }
            fs::write(open_in.join(format!("op_{}.faa", g)), faa).unwrap();
        }

        let closed_res = run_build(&BuildConfig {
            inputs: vec![closed_in],
            out_dir: dir.join("closed_out"),
            permutations: 100,
            seed: 42,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(closed_res.openness.status, "closed");
        assert!(closed_res.openness.heaps_gamma < 1e-6);
        assert!((closed_res.openness.tettelin_omega - 25.0).abs() < 0.5);

        let open_res = run_build(&BuildConfig {
            inputs: vec![open_in],
            out_dir: dir.join("open_out"),
            permutations: 100,
            seed: 42,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(open_res.openness.status, "open");
        assert!(open_res.openness.heaps_gamma > 0.30);
        assert!(open_res.openness.heaps_alpha < 0.70);
        assert!(open_res.openness.heaps_r2 > 0.95);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_rtab_and_csv_schema_exact() {
        let dir = make_temp_dir("schema");
        let in_dir = dir.join("in");
        let out_dir = dir.join("out");
        fs::create_dir_all(&in_dir).unwrap();

        let core_p = synth_protein(7001, 100);
        for g in 0..4 {
            let acc_p = synth_protein(7100 + g, 80);
            let faa = format!(
                ">g{}_1 gene=dnaA product=replication_initiator\n{}\n>g{}_2\n{}\n",
                g, core_p, g, acc_p
            );
            fs::write(in_dir.join(format!("s{}.faa", g + 1)), faa).unwrap();
        }

        run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir: out_dir.clone(),
            quiet: true,
            ..Default::default()
        })
        .unwrap();

        // Check Rtab header and exact 0/1 columns.
        let rtab = fs::read_to_string(out_dir.join("gene_presence_absence.Rtab")).unwrap();
        let rlines: Vec<&str> = rtab.lines().collect();
        assert_eq!(rlines[0], "Gene\ts1\ts2\ts3\ts4");
        assert_eq!(rlines.len(), 6); // header + 1 core + 4 cloud
        for line in &rlines[1..] {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 5);
            for &c in &cols[1..] {
                assert!(c == "0" || c == "1");
            }
        }

        // Check CSV has exact 14 Roary metadata columns + 4 genome columns = 18 columns.
        let csv = fs::read_to_string(out_dir.join("gene_presence_absence.csv")).unwrap();
        let clines: Vec<&str> = csv.lines().collect();
        assert_eq!(clines.len(), 6);
        let hdr_cols: Vec<&str> = clines[0].split(',').collect();
        assert_eq!(hdr_cols.len(), 18);
        assert_eq!(hdr_cols[0], "\"Gene\"");
        assert_eq!(hdr_cols[13], "\"Avg group size nuc\"");
        assert_eq!(hdr_cols[14], "\"s1\"");

        // Check summary_statistics.txt has 5 standard Roary lines.
        let stats = fs::read_to_string(out_dir.join("summary_statistics.txt")).unwrap();
        let slines: Vec<&str> = stats.lines().collect();
        assert_eq!(slines.len(), 5);
        assert!(slines[0].starts_with("Core genes\t(99% <= strains <= 100%)\t1"));
        assert!(slines[4].starts_with("Total genes\t(0% <= strains <= 100%)\t5"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_core_alignment_valid_and_phylotree_compatible() {
        let dir = make_temp_dir("phylo");
        let in_dir = dir.join("in");
        let out_dir = dir.join("out");
        fs::create_dir_all(&in_dir).unwrap();

        // Create 5 strains with nested evolutionary divergences across 15 core genes.
        let base_genes: Vec<String> = (0..15).map(|i| synth_protein(8000 + i, 140)).collect();
        let names = ["StrainA", "StrainB", "StrainC", "StrainD", "StrainE"];
        for (g, name) in names.iter().enumerate() {
            let mut faa = String::new();
            for (i, seq) in base_genes.iter().enumerate() {
                // Strains A/B share clade-1 mutation; C/D/E share clade-2 mutations.
                let mut s = if g <= 1 {
                    mutate_protein(seq, 10, 2)
                } else {
                    mutate_protein(seq, 20, 3)
                };
                if g == 1 || g == 3 || g == 4 {
                    s = mutate_protein(&s, g + 1, 1);
                }
                faa.push_str(&format!(">{}_{}\n{}\n", name, i, s));
            }
            fs::write(in_dir.join(format!("{}.faa", name)), faa).unwrap();
        }

        let summary = run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir: out_dir.clone(),
            ident: 0.90,
            cov: 0.80,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(summary.core_aln.core_genes_aligned, 15);
        assert_eq!(summary.core_aln.alignment_length_aa, 15 * 140);
        assert!(summary.core_aln.variable_sites > 10);

        let aln_path = out_dir.join("core_gene_alignment.aln");
        let recs = io::parse_fasta_file(&aln_path).unwrap();
        assert_eq!(recs.len(), 5);
        for (_, seq) in &recs {
            assert_eq!(seq.len(), 15 * 140);
        }

        // If phylotree-rs is available via DANASEQ_BIN_DIR or PATH, verify end-to-end Newick tree build.
        let phylo_opt = std::env::var_os("DANASEQ_BIN_DIR")
            .map(|d| PathBuf::from(d).join("phylotree-rs"))
            .filter(|p| p.is_file())
            .or_else(|| {
                std::env::var_os("PATH").and_then(|pv| {
                    std::env::split_paths(&pv)
                        .map(|d| d.join("phylotree-rs"))
                        .find(|p| p.is_file())
                })
            });
        if let Some(phylo) = phylo_opt {
            let nwk_path = out_dir.join("core_tree.nwk");
            let st = Command::new(&phylo)
                .args([
                    "from-msa",
                    "--msa",
                    aln_path.to_str().unwrap(),
                    "-o",
                    nwk_path.to_str().unwrap(),
                ])
                .status()
                .unwrap();
            assert!(st.success(), "phylotree-rs from-msa failed on core_gene_alignment.aln");
            let nwk = fs::read_to_string(&nwk_path).unwrap();
            for name in &names {
                assert!(nwk.contains(name), "Newick missing taxon {}", name);
            }
            assert!(nwk.trim().ends_with(';'));
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_gzipped_gff3_embedded_fasta_and_faa_gz() {
        let dir = make_temp_dir("gz_io");
        let in_dir = dir.join("in");
        let out_dir = dir.join("out");
        fs::create_dir_all(&in_dir).unwrap();

        let p1 = synth_protein(6001, 60);
        let p2 = synth_protein(6002, 55);
        let d1 = protein_to_dna(&p1);
        let d2 = protein_to_dna(&p2);
        let d2_rc = String::from_utf8(io::revcomp_dna(d2.as_bytes())).unwrap();
        let spacer = "CCCCCCCCCC";
        let contig = format!("{}{}{}", d1, spacer, d2_rc);
        let d2_start = d1.len() + spacer.len() + 1;
        let d2_end = d2_start + d2_rc.len() - 1;

        // Genome 1: `.gff3.gz` with embedded `##FASTA` (tests both `+` and `-` strand translation!).
        let gff_content = format!(
            "##gff-version 3\nctg1\tprokka\tCDS\t1\t{}\t.\t+\t0\tID=G1_1;gene=gyrB;product=DNA gyrase\nctg1\tprokka\tCDS\t{}\t{}\t.\t-\t0\tID=G1_2;gene=rpoB;product=RNA polymerase\n##FASTA\n>ctg1\n{}\n",
            d1.len(),
            d2_start,
            d2_end,
            contig
        );
        fs::write(
            in_dir.join("g1_embedded.gff3.gz"),
            gzip_compress(gff_content.as_bytes()).unwrap(),
        )
        .unwrap();

        // Genome 2 & 3: `.faa.gz` proteomes sharing p1 and p2 plus 1 unique gene each.
        for g in 2..=3 {
            let uniq = synth_protein(6100 + g, 50);
            let faa = format!(
                ">g{}_1\n{}\n>g{}_2\n{}\n>g{}_3\n{}\n",
                g, p1, g, p2, g, uniq
            );
            fs::write(
                in_dir.join(format!("g{}_prot.faa.gz", g)),
                gzip_compress(faa.as_bytes()).unwrap(),
            )
            .unwrap();
        }

        let summary = run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(summary.n_genomes, 3);
        assert_eq!(summary.tiers.core, 2); // Both + strand and - strand CDS from .gff3.gz matched .faa.gz!
        assert_eq!(summary.tiers.cloud, 2);
        assert_eq!(summary.tiers.total, 4);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_inline_svg_valid_xml_no_external_urls() {
        let dir = make_temp_dir("svg");
        let in_dir = dir.join("in");
        let out_dir = dir.join("out");
        fs::create_dir_all(&in_dir).unwrap();

        let shared: Vec<String> = (0..8).map(|i| synth_protein(9000 + i, 80)).collect();
        for g in 0..4 {
            let mut faa = String::new();
            for (i, p) in shared.iter().enumerate() {
                faa.push_str(&format!(">s{}_c{}\n{}\n", g, i, p));
            }
            for u in 0..3 {
                faa.push_str(&format!(">s{}_u{}\n{}\n", g, u, synth_protein(9500 + g * 10 + u, 70)));
            }
            fs::write(in_dir.join(format!("genome_{}.faa", g + 1)), faa).unwrap();
        }

        run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir: out_dir.clone(),
            quiet: true,
            ..Default::default()
        })
        .unwrap();

        let svg = fs::read_to_string(out_dir.join("pangenome_report.svg")).unwrap();
        assert!(svg.starts_with("<?xml version=\"1.0\""));
        assert!(svg.contains("<svg "));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert!(svg.contains("Rarefaction"));
        assert!(svg.contains("Presence / Absence Matrix"));
        // Verify zero external resource URLs (strip standard SVG namespace URI before scanning).
        let stripped = svg.replace("xmlns=\"http://www.w3.org/2000/svg\"", "");
        assert!(!stripped.contains("http://"), "unexpected http:// URL in SVG");
        assert!(!stripped.contains("https://"), "unexpected https:// URL in SVG");
        assert!(!stripped.contains("@import"), "unexpected CSS @import in SVG");
        assert!(!stripped.contains("<script"), "unexpected <script in SVG");
        assert!(!stripped.contains("<image"), "unexpected <image in SVG");
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_multithreaded_determinism_t1_vs_t2() {
        let dir = make_temp_dir("det");
        let in_dir = dir.join("in");
        fs::create_dir_all(&in_dir).unwrap();

        let core_p: Vec<String> = (0..25).map(|i| synth_protein(11000 + i, 110)).collect();
        for g in 0..5 {
            let mut faa = String::new();
            for (i, p) in core_p.iter().enumerate() {
                let mp = mutate_protein(p, g, i % 3);
                faa.push_str(&format!(">ctg1_{} # {} # {} # 1 # ID=1_{}\n{}\n", i + 1, i * 400 + 1, i * 400 + 330, i + 1, mp));
            }
            for u in 0..5 {
                let up = synth_protein(12000 + g * 20 + u, 95);
                let idx = 30 + u;
                faa.push_str(&format!(">ctg1_{} # {} # {} # 1 # ID=1_{}\n{}\n", idx, idx * 400 + 1, idx * 400 + 285, idx, up));
            }
            fs::write(in_dir.join(format!("m_{}.faa", g)), faa).unwrap();
        }

        let out1 = dir.join("t1");
        let out2 = dir.join("t2");
        run_build(&BuildConfig {
            inputs: vec![in_dir.clone()],
            out_dir: out1.clone(),
            split_paralogs: true,
            threads: 1,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir: out2.clone(),
            split_paralogs: true,
            threads: 2,
            quiet: true,
            ..Default::default()
        })
        .unwrap();

        for fname in &[
            "summary_statistics.txt",
            "gene_presence_absence.Rtab",
            "gene_presence_absence.csv",
            "core_gene_alignment.aln",
            "pangenome_report.svg",
        ] {
            let a = fs::read(out1.join(fname)).unwrap();
            let b = fs::read(out2.join(fname)).unwrap();
            assert_eq!(a, b, "mismatch between --threads 1 and --threads 2 in {}", fname);
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_builtin_orf_caller_raw_fasta_genomes() {
        let dir = make_temp_dir("rawfa");
        let in_dir = dir.join("in");
        let out_dir = dir.join("out");
        fs::create_dir_all(&in_dir).unwrap();

        let core_dna: Vec<String> = (0..4)
            .map(|i| protein_to_dna(&synth_protein(15000 + i, 90)))
            .collect();

        for g in 0..3 {
            let mut contig = String::new();
            for (i, d) in core_dna.iter().enumerate() {
                if i % 2 == 0 {
                    contig.push_str("NNNNNNAGGAGGAAAAAA");
                    contig.push_str(d);
                    contig.push_str("TTAATTNNNNNN");
                } else {
                    let rc = String::from_utf8(io::revcomp_dna(d.as_bytes())).unwrap();
                    contig.push_str("NNNNNNTTAATT");
                    contig.push_str(&rc);
                    contig.push_str("TTTTTTCCTCCTNNNNNN");
                }
            }
            // Add 1 unique ORF per genome
            let uniq_dna = protein_to_dna(&synth_protein(16000 + g, 85));
            contig.push_str("NNNNNNAGGAGGAAAAAA");
            contig.push_str(&uniq_dna);
            contig.push_str("TTAATTNNNNNN");
            fs::write(in_dir.join(format!("raw_{}.fa", g + 1)), format!(">ctg1\n{}\n", contig)).unwrap();
        }

        let summary = run_build(&BuildConfig {
            inputs: vec![in_dir],
            out_dir,
            orfcaller: OrfCallerMode::Builtin,
            threads: 2,
            quiet: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(summary.n_genomes, 3);
        assert_eq!(summary.tiers.core, 4);
        assert_eq!(summary.tiers.cloud, 3);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_banded_gotoh_indels_and_star_msa() {
        let a = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALE";
        // Insert 2 residues and delete 1 residue relative to `a`.
        let mut b = a[..25].to_vec();
        b.extend_from_slice(b"GG");
        b.extend_from_slice(&a[25..60]);
        b.extend_from_slice(&a[61..]);

        let aln = banded_gotoh_global(a, &b);
        assert_eq!(aln.aln_a.len(), aln.aln_b.len());
        assert!(aln.stats.identity > 0.94);
        assert!(aln.stats.cov_a > 0.98);
        assert!(aln.stats.cov_b > 0.98);

        let verified = verify_pair(a, &b, 0.94, 0.80);
        assert!(verified.is_some());

        let (msa, cols) = align_family_star(&[Some(a.as_slice()), Some(b.as_slice()), None]);
        assert_eq!(msa.len(), 3);
        assert_eq!(msa[0].len(), cols);
        assert_eq!(msa[1].len(), cols);
        assert_eq!(msa[2].len(), cols);
        assert!(msa[2].iter().all(|&c| c == b'-'));
    }

    #[test]
    fn test_split_paralogs_scales_past_256_genomes() {
        // 300 genomes sharing a 7-gene syntenic operon, with an ectopic copy of gene 3 in genome 0.
        let n_genomes = 300usize;
        let operon: Vec<Vec<u8>> = (0..7)
            .map(|i| synth_protein(21000 + i, 90).into_bytes())
            .collect();
        let mut genomes = Vec::with_capacity(n_genomes);
        let mut genes = Vec::with_capacity(n_genomes * 7 + 1);
        for g in 0..n_genomes {
            let mut ctg_gids = Vec::with_capacity(8);
            for i in 0..7 {
                let gid = genes.len();
                genes.push(io::Gene {
                    global_id: gid,
                    genome_id: g,
                    contig_id: "ctg1".to_string(),
                    contig_gene_idx: i,
                    start: i * 400 + 1,
                    end: i * 400 + 270,
                    strand: 1,
                    locus_tag: format!("g{}_gene{}", g, i),
                    gene_name: format!("gene{}", i),
                    product: String::new(),
                    aa: operon[i].clone(),
                });
                ctg_gids.push(gid);
            }
            let mut contigs = vec![("ctg1".to_string(), ctg_gids)];
            if g == 0 {
                // Ectopic copy of gene 3 on a separate contig with no shared flanks.
                let gid = genes.len();
                genes.push(io::Gene {
                    global_id: gid,
                    genome_id: g,
                    contig_id: "ctg2".to_string(),
                    contig_gene_idx: 0,
                    start: 1,
                    end: 270,
                    strand: 1,
                    locus_tag: "g0_ectopic3".to_string(),
                    gene_name: "gene3".to_string(),
                    product: String::new(),
                    aa: operon[3].clone(),
                });
                contigs.push(("ctg2".to_string(), vec![gid]));
            }
            genomes.push(io::Genome {
                id: g,
                name: format!("G{:03}", g),
                source_path: PathBuf::new(),
                genes: Vec::new(),
                contigs,
            });
        }

        let cl_out = cluster_proteins(&genes, 0.90, 0.80, 2);
        assert_eq!(cl_out.clusters.len(), 7);

        let split = split_paralogs_by_synteny(&genomes, &genes, &cl_out.clusters, &cl_out.gene_to_cluster);
        assert_eq!(split.paralog_clusters_detected, 1);
        assert_eq!(split.paralog_clusters_split, 1);
        assert_eq!(split.subclusters_created, 2);
        assert_eq!(split.clusters.len(), 8);

        let (_, tiers) = build_cluster_rows(&genomes, &genes, &split.clusters, 0.99);
        assert_eq!(tiers.core, 7);
        assert_eq!(tiers.cloud, 1);
        assert_eq!(tiers.total, 8);

        // Also test >256 distinct flank profiles sharing only one conserved neighbor (exercises hub/chain Phase 2).
        let n_div = 280usize;
        let anchor_aa = synth_protein(22000, 90).into_bytes();
        let target_aa = synth_protein(22001, 90).into_bytes();
        let mut d_genomes = Vec::with_capacity(n_div);
        let mut d_genes = Vec::with_capacity(n_div * 3 + 1);
        for g in 0..n_div {
            let uniq_aa = synth_protein(23000 + g, 90).into_bytes();
            let mut ctg1 = Vec::with_capacity(3);
            for (pos, (aa, tag)) in [
                (anchor_aa.clone(), "anc"),
                (target_aa.clone(), "tgt"),
                (uniq_aa, "unq"),
            ]
            .into_iter()
            .enumerate()
            {
                let gid = d_genes.len();
                d_genes.push(io::Gene {
                    global_id: gid,
                    genome_id: g,
                    contig_id: "c1".to_string(),
                    contig_gene_idx: pos,
                    start: pos * 400 + 1,
                    end: pos * 400 + 270,
                    strand: 1,
                    locus_tag: format!("d{}_{}", g, tag),
                    gene_name: String::new(),
                    product: String::new(),
                    aa,
                });
                ctg1.push(gid);
            }
            let mut contigs = vec![("c1".to_string(), ctg1)];
            if g == 0 {
                let gid = d_genes.len();
                d_genes.push(io::Gene {
                    global_id: gid,
                    genome_id: g,
                    contig_id: "c2".to_string(),
                    contig_gene_idx: 0,
                    start: 1,
                    end: 270,
                    strand: 1,
                    locus_tag: "d0_ectopic".to_string(),
                    gene_name: String::new(),
                    product: String::new(),
                    aa: target_aa.clone(),
                });
                contigs.push(("c2".to_string(), vec![gid]));
            }
            d_genomes.push(io::Genome {
                id: g,
                name: format!("D{:03}", g),
                source_path: PathBuf::new(),
                genes: Vec::new(),
                contigs,
            });
        }
        let d_cl = cluster_proteins(&d_genes, 0.90, 0.80, 2);
        let d_split = split_paralogs_by_synteny(&d_genomes, &d_genes, &d_cl.clusters, &d_cl.gene_to_cluster);
        assert_eq!(d_split.paralog_clusters_split, 1);
        assert_eq!(d_split.subclusters_created, 2);
        let (_, d_tiers) = build_cluster_rows(&d_genomes, &d_genes, &d_split.clusters, 0.99);
        assert_eq!(d_tiers.core, 2);
    }

    #[test]
    fn test_linclust_clusters_2000_distinct_alleles_without_fragmentation() {
        // 2000 distinct alleles (2 substitutions each, ~99.3% identity) of one 300-aa protein
        // must cluster into a single core family without dropping k-mer groups > 512.
        let parent = synth_protein(25000, 300);
        let aa_chars = b"ACDEFGHIKLMNPQRSTVWY";
        let n_alleles = 2000usize;
        let mut genes = Vec::with_capacity(n_alleles);
        for g in 0..n_alleles {
            let mut bytes = parent.as_bytes().to_vec();
            let p1 = (g * 7 + 3) % 300;
            let p2 = (g * 13 + 17) % 300;
            for p in [p1, p2] {
                let cur = bytes[p];
                let idx = aa_chars.iter().position(|&c| c == cur).unwrap_or(0);
                bytes[p] = aa_chars[(idx + 1 + (g % 19)) % 20];
            }
            genes.push(io::Gene {
                global_id: g,
                genome_id: g,
                contig_id: "ctg1".to_string(),
                contig_gene_idx: 0,
                start: 1,
                end: 900,
                strand: 1,
                locus_tag: format!("a{:04}_1", g),
                gene_name: String::new(),
                product: String::new(),
                aa: bytes,
            });
        }

        let cl = cluster_proteins(&genes, 0.95, 0.80, 2);
        assert_eq!(
            cl.clusters.len(),
            1,
            "2000 alleles at >99% identity must form 1 cluster, got {}",
            cl.clusters.len()
        );
        assert_eq!(cl.clusters[0].members.len(), n_alleles);
    }

    #[test]
    fn test_closed_pangenome_with_finite_accessory_pool() {
        // 20 genomes with 40 core genes + a finite pool of 20 accessory genes present at p = 0.5.
        // Pan-genome saturates near 60 genes well before n = 20; Tettelin/micropan alpha > 1 -> closed.
        let n_genomes = 20usize;
        let core_genes: Vec<Vec<u8>> = (0..40)
            .map(|i| synth_protein(30000 + i, 80).into_bytes())
            .collect();
        let acc_pool: Vec<Vec<u8>> = (0..20)
            .map(|i| synth_protein(31000 + i, 80).into_bytes())
            .collect();

        let mut genomes = Vec::with_capacity(n_genomes);
        let mut genes = Vec::new();
        let mut state: u64 = 0xCAFE_BABE_1234_5678;
        let mut next_bit = || -> bool {
            state = state.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            ((z ^ (z >> 31)) & 1) == 1
        };

        for g in 0..n_genomes {
            let mut ctg = Vec::new();
            for (i, aa) in core_genes.iter().enumerate() {
                let gid = genes.len();
                genes.push(io::Gene {
                    global_id: gid,
                    genome_id: g,
                    contig_id: "c1".to_string(),
                    contig_gene_idx: ctg.len(),
                    start: i * 300 + 1,
                    end: i * 300 + 240,
                    strand: 1,
                    locus_tag: format!("g{}_c{}", g, i),
                    gene_name: String::new(),
                    product: String::new(),
                    aa: aa.clone(),
                });
                ctg.push(gid);
            }
            for (i, aa) in acc_pool.iter().enumerate() {
                if next_bit() {
                    let gid = genes.len();
                    genes.push(io::Gene {
                        global_id: gid,
                        genome_id: g,
                        contig_id: "c1".to_string(),
                        contig_gene_idx: ctg.len(),
                        start: (40 + i) * 300 + 1,
                        end: (40 + i) * 300 + 240,
                        strand: 1,
                        locus_tag: format!("g{}_a{}", g, i),
                        gene_name: String::new(),
                        product: String::new(),
                        aa: aa.clone(),
                    });
                    ctg.push(gid);
                }
            }
            genomes.push(io::Genome {
                id: g,
                name: format!("C{:02}", g),
                source_path: PathBuf::new(),
                genes: Vec::new(),
                contigs: vec![("c1".to_string(), ctg)],
            });
        }

        let cl = cluster_proteins(&genes, 0.95, 0.80, 2);
        let (rows, _) = build_cluster_rows(&genomes, &genes, &cl.clusters, 0.99);
        let openness = compute_rarefaction_and_openness(n_genomes, &rows, 200, 42);
        assert!(
            openness.heaps_alpha > 1.0,
            "finite accessory pool should yield heaps_alpha > 1.0, got {:.4}",
            openness.heaps_alpha
        );
        assert_eq!(
            openness.status, "closed",
            "finite accessory pool must be classified as closed (alpha={:.4})",
            openness.heaps_alpha
        );
    }

    #[test]
    fn test_paralog_split_preserves_exact_matches_under_reversed_copy_order() {
        let make_gene = |gid: usize, genome_id: usize, pos: usize, aa: &[u8]| io::Gene {
            global_id: gid,
            genome_id,
            contig_id: "c1".to_string(),
            contig_gene_idx: pos,
            start: pos * 100 + 1,
            end: pos * 100 + 50,
            strand: 1,
            locus_tag: format!("L{gid}"),
            gene_name: String::new(),
            product: String::new(),
            aa: aa.to_vec(),
        };

        let genomes = vec![
            io::Genome {
                id: 0,
                name: "G0".to_string(),
                source_path: PathBuf::new(),
                genes: Vec::new(),
                contigs: vec![("c1".to_string(), vec![0, 1, 2])],
            },
            io::Genome {
                id: 1,
                name: "G1".to_string(),
                source_path: PathBuf::new(),
                genes: Vec::new(),
                contigs: vec![("c1".to_string(), vec![3, 4, 5])],
            },
        ];
        let genes = vec![
            make_gene(0, 0, 0, &[0]),
            make_gene(1, 0, 1, &[1]),
            make_gene(2, 0, 2, &[2]),
            make_gene(3, 1, 0, &[0]),
            make_gene(4, 1, 1, &[2]),
            make_gene(5, 1, 2, &[1]),
        ];
        let clusters = vec![
            cluster::GeneCluster {
                id: 0,
                name: "anchor".to_string(),
                annotation: String::new(),
                members: vec![0, 3],
                rep_gene_id: 0,
            },
            cluster::GeneCluster {
                id: 1,
                name: "paralog".to_string(),
                annotation: String::new(),
                members: vec![1, 2, 4, 5],
                rep_gene_id: 1,
            },
        ];
        let gene_to_cluster = vec![0, 1, 1, 0, 1, 1];

        let split = split_paralogs_by_synteny(&genomes, &genes, &clusters, &gene_to_cluster);
        let mut member_sets: Vec<Vec<usize>> = split
            .clusters
            .iter()
            .map(|c| {
                let mut m = c.members.clone();
                m.sort_unstable();
                m
            })
            .collect();
        member_sets.sort();
        assert_eq!(member_sets, vec![vec![0, 3], vec![1, 5], vec![2, 4]]);
    }

    #[test]
    fn test_cluster_ids_deterministic_on_tied_singletons() {
        let genes = vec![
            io::Gene {
                global_id: 0,
                genome_id: 0,
                contig_id: "c1".to_string(),
                contig_gene_idx: 0,
                start: 1,
                end: 30,
                strand: 1,
                locus_tag: "SAME".to_string(),
                gene_name: String::new(),
                product: String::new(),
                aa: vec![b'A'],
            },
            io::Gene {
                global_id: 1,
                genome_id: 1,
                contig_id: "c1".to_string(),
                contig_gene_idx: 0,
                start: 1,
                end: 30,
                strand: 1,
                locus_tag: "SAME".to_string(),
                gene_name: String::new(),
                product: String::new(),
                aa: vec![b'C'],
            },
        ];
        let baseline = cluster_proteins(&genes, 0.95, 0.80, 1).gene_to_cluster;
        for _ in 0..20 {
            let cur = cluster_proteins(&genes, 0.95, 0.80, 1).gene_to_cluster;
            assert_eq!(cur, baseline, "cluster IDs must be invariant across runs");
        }
    }

    #[test]
    fn test_deduplicate_cluster_name_avoids_suffix_collisions() {
        let mut used = std::collections::HashMap::new();
        let out1: Vec<String> = ["a", "a", "a_2"]
            .iter()
            .map(|s| cluster::deduplicate_cluster_name(s, &mut used))
            .collect();
        assert_eq!(out1, vec!["a", "a_2", "a_2_2"]);

        let mut used2 = std::collections::HashMap::new();
        let out2: Vec<String> = ["a_2", "a", "a"]
            .iter()
            .map(|s| cluster::deduplicate_cluster_name(s, &mut used2))
            .collect();
        assert_eq!(out2, vec!["a_2", "a", "a_3"]);
    }
}
