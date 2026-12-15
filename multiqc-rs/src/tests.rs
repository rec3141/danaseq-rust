//! Comprehensive unit and integration tests for `multiqc-rs`.

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::charts::{render_funnel_svg, render_kegg_heatmap_svg, render_mag_scatter_svg};
use crate::html::render_html_report;
use crate::io::GzWriter;
use crate::json::parse_json;
use crate::krona::{build_sunburst_layout, render_krona_svg};
use crate::model::MagTier;
use crate::parsers::scan_paths;

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let n = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "multiqc_rs_test_{}_{}_{}",
        tag,
        std::process::id(),
        n
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn write_fixture(dir: &std::path::Path, rel: &str, content: &str) -> PathBuf {
    let p = dir.join(rel);
    if let Some(par) = p.parent() {
        fs::create_dir_all(par).unwrap();
    }
    fs::write(&p, content.as_bytes()).unwrap();
    p
}

#[test]
fn test_all_16_tool_parsers_end_to_end() {
    let dir = temp_dir("all_tools");

    // 1. fastqc_data.txt
    write_fixture(
        &dir,
        "qc/s1_fastqc/fastqc_data.txt",
        "##FastQC\t0.12.1\n\
         >>Basic Statistics\tpass\n\
         #Measure\tValue\n\
         Filename\tsample1_R1.fastq.gz\n\
         Total Sequences\t500000\n\
         Total Bases\t75.5 Mbp\n\
         Sequences flagged as poor quality\t12\n\
         Sequence length\t150-151\n\
         %GC\t49\n\
         >>END_MODULE\n\
         >>Per base sequence quality\tpass\n\
         #Base\tMean\n\
         1\t36.0\n\
         2\t37.0\n\
         >>END_MODULE\n",
    );

    // 2. fastqc_summary.json
    write_fixture(
        &dir,
        "qc/s2_fastqc/fastqc_summary.json",
        r#"{
          "tool": "fastqc-rs",
          "version": "0.1.0",
          "basic_statistics": {
            "filename": "sample2_R1.fq.gz",
            "total_sequences": 400000,
            "total_bases": 60000000,
            "poor_quality_sequences": 0,
            "min_length": 150,
            "max_length": 150,
            "gc_pct": 51.2,
            "q20_pct": 98.1,
            "q30_pct": 94.5,
            "mean_q": 36.2
          },
          "module_statuses": {"Basic Statistics": "PASS"},
          "per_base_mean_q": [36.1, 36.3]
        }"#,
    );

    // 3. fastprep-rs qc.json
    write_fixture(
        &dir,
        "fastprep/sample1/qc.json",
        r#"{
          "tool": "fastprep-rs",
          "version": "0.1.0",
          "stages": {
            "raw_pairs": 100000,
            "pairs_after_dedupe": 92000,
            "pairs_after_filter": 88000,
            "pairs_after_qtrim": 85000,
            "merged_pairs": 30000,
            "unmerged_pairs": 55000,
            "duplication_rate": 0.08,
            "adapter_hit_rate": 0.03,
            "phix_artifact_hit_rate": 0.005,
            "low_entropy_rate": 0.01,
            "pair_survival_rate": 0.85,
            "merge_rate": 0.3529,
            "insert_size_mean": 245.5
          },
          "pre_qc": {"q30_pct": 91.2, "gc_pct": 50.1},
          "post_qc": {"q30_pct": 95.8, "gc_pct": 50.4}
        }"#,
    );

    // 4. filtlong-rs stats json
    write_fixture(
        &dir,
        "filtlong/ont1.stats.json",
        r#"{
          "total_reads": 50000,
          "input_bases": 450000000,
          "excluded_reads": 0,
          "duplicate_reads": 120,
          "short_reads": 4500,
          "long_reads": 0,
          "low_mean_q_reads": 3200,
          "low_window_q_reads": 100,
          "nano_hq_unfit_reads": 7800,
          "nano_hq_unfit_bases": 25000000,
          "passing_reads": 42200,
          "passing_bases": 425000000,
          "kept_reads": 40000,
          "kept_bases": 400000000,
          "score_threshold": 18.42
        }"#,
    );

    // 5. rrna-sort-rs stats json
    write_fixture(
        &dir,
        "rrna/sample1.stats.json",
        r#"{
          "paired_mode": true,
          "paired_in": true,
          "input_reads": 170000,
          "input_pairs": 85000,
          "input_bases": 25500000,
          "rrna_reads": 6800,
          "rrna_pairs": 3400,
          "rrna_pct": 4.0,
          "other_reads": 163200,
          "other_pairs": 81600,
          "rrna_type_counts": {"16S_rRNA": 4200, "23S_rRNA": 2600}
        }"#,
    );

    // 6. samtools flagstat
    write_fixture(
        &dir,
        "mapping/sample1.flagstat.txt",
        "163200 + 0 in total (QC-passed reads + QC-failed reads)\n\
         160000 + 0 primary\n\
         3200 + 0 secondary\n\
         0 + 0 supplementary\n\
         1200 + 0 duplicates\n\
         150000 + 0 mapped (91.91% : N/A)\n\
         146800 + 0 primary mapped (91.75% : N/A)\n\
         160000 + 0 paired in sequencing\n\
         140000 + 0 properly paired (87.50% : N/A)\n\
         2000 + 0 singletons (1.25% : N/A)\n",
    );

    // 7. bbmap covstats.txt
    write_fixture(
        &dir,
        "mapping/sample1.covstats.txt",
        "#ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\tPlus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev\n\
         contig_1\t20.0\t10000\t0.50\t99.5\t9950\t700\t700\t0.50\t20\t2.1\n\
         contig_2\t10.0\t10000\t0.60\t80.5\t8050\t350\t350\t0.60\t10\t1.5\n",
    );

    // 8. featcount-rs .summary
    write_fixture(
        &dir,
        "counts/genes.tsv.summary",
        "Status\tsample1.bam\tsample2.bam\n\
         Assigned\t90000\t80000\n\
         Unassigned_Unmapped\t5000\t4000\n\
         Unassigned_MultiMapping\t2000\t1000\n\
         Unassigned_NoFeatures\t3000\t15000\n",
    );

    // 9. dedupe-rs / statswrapper format=3 assembly stats (`*_N50` = count, `*_L50` = bp)
    write_fixture(
        &dir,
        "asm/sample1.assembly_stats.txt",
        "n_scaffolds\tn_contigs\tscaf_bp\tcontig_bp\tgap_pct\tscaf_N50\tscaf_L50\tctg_N50\tctg_L50\tscaf_N90\tscaf_L90\tctg_N90\tctg_L90\tscaf_max\tctg_max\tscaf_n_gt50K\tscaf_pct_gt50K\tgc_avg\tgc_std\tfilename\n\
         1200\t1200\t5400000\t5400000\t0.000\t48\t25000\t48\t25000\t210\t8000\t210\t8000\t180000\t180000\t5\t12.5\t0.542\t0.05\tsample1.dedupe.fasta\n",
    );

    // 10. CheckM2 quality_report.tsv
    write_fixture(
        &dir,
        "checkm2/quality_report.tsv",
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n\
         mag_001\t96.50\t1.80\tNeural Network\t11\t0.91\t48000\t310\t3100000\t0.54\t2950\t45\t180000\tNone\n\
         mag_002\t78.20\t4.10\tGradient Boost\t11\t0.88\t12000\t280\t2200000\t0.49\t2100\t190\t55000\tNone\n\
         mag_003\t32.10\t14.50\tGradient Boost\t11\t0.84\t4200\t250\t950000\t0.61\t980\t240\t14000\tNone\n",
    );

    // 11. checkm-rs mimag_report.tsv
    write_fixture(
        &dir,
        "checkm_rs/mimag_report.tsv",
        "Name\tCompleteness\tContamination\tDomain\tCoding_Density\tGenome_Size\tContigs\tN50\tGC\tHas_16S\tHas_23S\tHas_5S\tUnique_tRNA_AA\tTotal_tRNA\tMIMAG_Tier\n\
         mag_001\t95.40\t1.50\tBacteria\t0.91\t3100000\t45\t48000\t0.54\ttrue\ttrue\ttrue\t20\t44\tHQ\n\
         mag_002\t77.00\t3.90\tBacteria\t0.88\t2200000\t190\t12000\t0.49\tfalse\tfalse\ttrue\t14\t22\tMQ\n",
    );

    // 12. eukscreen-rs / tiara TSV
    write_fixture(
        &dir,
        "euk/eukscreen.tsv",
        "sequence_id\tclass_fst_stage\tprob_prok\tprob_euk\tprob_org\tcoding_density\tmean_orf_bp\tgc\n\
         c1\tprokarya\t0.98\t0.01\t0.01\t0.90\t920\t0.52\n\
         c2\tprokarya\t0.95\t0.04\t0.01\t0.88\t850\t0.54\n\
         c3\teukarya\t0.05\t0.93\t0.02\t0.42\t410\t0.46\n\
         c4\torganelle\t0.10\t0.10\t0.80\t0.70\t600\t0.38\n",
    );

    // 13. vizprep-rs star_metrics.json
    write_fixture(
        &dir,
        "vizprep/star_metrics.json",
        r#"{
          "schema_version": "1.0",
          "min_contig_len": 1000,
          "primary_binner": "binette",
          "primary": {
            "binner": "binette",
            "hq": 1, "mq": 1, "lq": 1, "mq_plus": 2,
            "contigs_total": 1000, "contigs_in_hqmq": 235, "contigs_out_hqmq": 765,
            "contigs_in_pct": 23.5, "contigs_out_pct": 76.5,
            "bp_total": 10000000, "bp_in_hqmq": 5300000, "bp_out_hqmq": 4700000,
            "bp_in_pct": 53.0, "bp_out_pct": 47.0,
            "depth_proxy_in_pct": 61.5, "depth_proxy_out_pct": 38.5,
            "binned_any_bp_pct": 62.5
          },
          "by_binner": {
            "binette": {
              "binner": "binette",
              "hq": 1, "mq": 1, "lq": 1, "mq_plus": 2,
              "contigs_total": 1000, "contigs_in_hqmq": 235, "contigs_out_hqmq": 765,
              "contigs_in_pct": 23.5, "contigs_out_pct": 76.5,
              "bp_total": 10000000, "bp_in_hqmq": 5300000, "bp_out_hqmq": 4700000,
              "bp_in_pct": 53.0, "bp_out_pct": 47.0,
              "depth_proxy_in_pct": 61.5, "depth_proxy_out_pct": 38.5,
              "binned_any_bp_pct": 62.5
            }
          }
        }"#,
    );

    // 14. taxkmer-rs / kraken2 6-col .report
    write_fixture(
        &dir,
        "tax/sample1.kraken2.report",
        " 20.00\t2000\t2000\tU\t0\tunclassified\n\
          80.00\t8000\t0\tR\t1\troot\n\
          70.00\t7000\t100\tD\t2\t  Bacteria\n\
          50.00\t5000\t0\tP\t1224\t    Pseudomonadota\n\
          45.00\t4500\t500\tC\t1236\t      Gammaproteobacteria\n\
          40.00\t4000\t4000\tG\t286\t        Pseudomonas\n\
          19.00\t1900\t1900\tP\t976\t    Bacteroidota\n\
          10.00\t1000\t1000\tD\t2157\t  Archaea\n",
    );

    // 15. mge-scan-rs classify + islands + integrons
    write_fixture(
        &dir,
        "mge_sample1/classify.tsv",
        "seq_name\tlength\ttopology\tchromosome_score\tplasmid_score\tvirus_score\tclassification\tn_hallmarks\n\
         c1\t50000\tlinear\t0.92\t0.05\t0.03\tchromosome\t0\n\
         c2\t18000\tcircular\t0.05\t0.91\t0.04\tplasmid\t3\n\
         c3\t42000\tdtr\t0.02\t0.04\t0.94\tvirus\t5\n",
    );
    write_fixture(
        &dir,
        "mge_sample1/islands.tsv",
        "island_id\tcontig\tstart\tend\tlength\tmean_delta\tmax_z\tn_mobility_genes\tn_is_tir\tgc_diff\n\
         GI_1\tc1\t1000\t16000\t15000\t2.8\t4.1\t3\t1\t-0.06\n",
    );
    write_fixture(
        &dir,
        "mge_sample1/integrons_summary.tsv",
        "ID_replicon\tCALIN\tcomplete\tIn0\ttopology\tsize\n\
         c2\t1\t2\t0\tcirc\t18000\n",
    );

    // 16. bgc-defense-rs mag_summary.tsv
    write_fixture(
        &dir,
        "bgc/mag_summary.tsv",
        "bin_id\tcontigs\tcds_count\tdefense_count\tdefense_types\tmacsy_count\tmacsy_types\tconjugative_flag\tbgc_count\tbgc_products\n\
         mag_001\t45\t2950\t4\tRM(2),CRISPR(1),CBASS(1)\t2\tT4SS_CONJ(1),T6SS(1)\ttrue\t3\tNRPS(1),terpene(2)\n\
         mag_002\t190\t2100\t1\tRM(1)\t0\t-\tfalse\t1\tripp(1)\n",
    );

    // 17. keggpath-rs wide matrix
    write_fixture(
        &dir,
        "kegg/modules.tsv",
        "mag_id\tM00001:Glycolysis\tM00009:Citrate cycle\tM00175:Nitrogen fixation\n\
         mag_001\t1.000\t0.875\t0.000\n\
         mag_002\t0.750\t1.000\t0.500\n",
    );

    let r1 = scan_paths(&[dir.clone()], 1, 6, "All Tools Test".to_string());
    let r2 = scan_paths(&[dir.clone()], 2, 6, "All Tools Test".to_string());

    // Determinism across thread counts
    assert_eq!(r1.to_json(), r2.to_json());
    assert_eq!(render_html_report(&r1), render_html_report(&r2));

    // Verify all 16 module categories populated accurately
    assert_eq!(r1.fastqc.len(), 2);
    assert_eq!(r1.fastprep.len(), 1);
    assert_eq!(r1.filtlong.len(), 1);
    assert_eq!(r1.rrna_sort.len(), 1);
    assert_eq!(r1.flagstat.len(), 1);
    assert_eq!(r1.covstats.len(), 1);
    assert_eq!(r1.featcount.len(), 2);
    assert_eq!(r1.assembly_stats.len(), 1);
    assert_eq!(r1.checkm2.len(), 3);
    assert_eq!(r1.mimag.len(), 2);
    assert_eq!(r1.eukscreen.len(), 1);
    assert_eq!(r1.star_metrics.len(), 1);
    assert_eq!(r1.kraken.len(), 1);
    assert_eq!(r1.mge.len(), 1);
    assert_eq!(r1.bgc_defense.len(), 2);
    assert_eq!(r1.kegg.len(), 1);

    // Spot-check numerical accuracy
    assert!((r1.covstats[0].weighted_mean_fold - 15.0).abs() < 1e-6);
    assert_eq!(r1.covstats[0].total_mapped_reads, 2100);
    assert!((r1.flagstat[0].mapped_pct - 91.91).abs() < 1e-6);
    assert!((r1.eukscreen[0].euk_pct - 25.0).abs() < 1e-6);
    assert_eq!(r1.mge[0].plasmid, 1);
    assert_eq!(r1.mge[0].virus, 1);
    assert_eq!(r1.mge[0].total_islands, 1);
    assert_eq!(r1.mge[0].integron_complete, 2);
    assert_eq!(r1.kegg[0].complete_cells, 2);

    // Executive MAG synthesis fuses CheckM2 + MIMAG + BGC + KEGG
    let exec = r1.executive_mags();
    assert_eq!(exec.len(), 3);
    assert_eq!(exec[0].mag_id, "mag_001");
    assert_eq!(exec[0].tier, MagTier::Hq);
    assert_eq!(exec[0].defense_count, Some(4));
    assert_eq!(exec[0].bgc_count, Some(3));
    assert_eq!(exec[0].complete_kegg_modules, Some(1));
    assert_eq!(exec[0].rrna_summary.as_deref(), Some("16S+23S+5S"));

    // JSON round-trip validity
    let json_str = r1.to_json();
    let parsed = parse_json(&json_str).expect("generated multiqc_data.json must be valid JSON");
    assert_eq!(parsed.get_str("tool"), Some("multiqc-rs"));

    // HTML self-containment & validity checks
    let html = render_html_report(&r1);
    assert!(html.starts_with("<!DOCTYPE html>"));
    assert!(html.contains("<svg "));
    assert!(html.contains("krona-wedge"));
    assert!(html.contains("scatter-pt"));
    assert!(html.contains("funnel-bar"));
    assert!(html.contains("hm-cell"));
    assert!(!html.contains("http://"));
    assert!(!html.contains("https://"));
    assert!(html.len() < 200_000, "HTML exceeded 200 KB: {}", html.len());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_krona_sunburst_angular_conservation() {
    let dir = temp_dir("krona_math");
    write_fixture(
        &dir,
        "polar.kraken2.report",
        " 15.00\t1500\t1500\tU\t0\tunclassified\n\
          85.00\t8500\t200\tR\t1\troot\n\
          83.00\t8300\t100\tR1\t131567\t  cellular organisms\n\
          70.00\t7000\t300\tD\t2\t    Bacteria\n\
          40.00\t4000\t100\tP\t1224\t      Pseudomonadota\n\
          30.00\t3000\t50\tC\t1236\t        Gammaproteobacteria\n\
          29.50\t2950\t2950\tO\t72274\t          Pseudomonadales\n\
           9.00\t900\t900\tC\t28211\t        Alphaproteobacteria\n\
          26.00\t2600\t2600\tP\t976\t      Bacteroidota\n\
           1.00\t100\t100\tP\t201174\t      Actinomycetota\n\
          12.00\t1200\t1200\tD\t2157\t    Archaea\n",
    );

    let report = scan_paths(&[dir.clone()], 1, 4, "Krona Test".to_string());
    assert_eq!(report.kraken.len(), 1);
    let kr = &report.kraken[0];
    let layout = build_sunburst_layout(kr, 5);

    // Ring 1 must strictly conserve 360.0 degrees and 100.0%
    let r1_deg = layout.ring_angle_sum(1);
    let r1_pct = layout.ring_pct_sum(1);
    assert!(
        (r1_deg - 360.0).abs() < 1e-6,
        "Ring 1 angle sum should be 360.0, got {r1_deg}"
    );
    assert!(
        (r1_pct - 100.0).abs() < 1e-6,
        "Ring 1 pct sum should be 100.0, got {r1_pct}"
    );

    // Every parent that has child wedges must have child spans strictly inside parent bounds
    // and summing exactly to parent span.
    for (pi, parent) in layout.wedges.iter().enumerate() {
        let children: Vec<_> = layout
            .wedges
            .iter()
            .filter(|w| w.parent_index == Some(pi))
            .collect();
        if children.is_empty() {
            continue;
        }
        let mut child_span = 0.0;
        for ch in &children {
            assert!(
                ch.start_deg >= parent.start_deg - 1e-6 && ch.end_deg <= parent.end_deg + 1e-6,
                "Child {} [{}, {}] escapes parent {} [{}, {}]",
                ch.name,
                ch.start_deg,
                ch.end_deg,
                parent.name,
                parent.start_deg,
                parent.end_deg
            );
            assert!(ch.end_deg >= ch.start_deg);
            child_span += ch.end_deg - ch.start_deg;
        }
        let parent_span = parent.end_deg - parent.start_deg;
        assert!(
            (child_span - parent_span).abs() < 1e-5,
            "Children of {} sum to {child_span} deg != parent {parent_span} deg",
            parent.name
        );
    }

    let svg = render_krona_svg(kr, 5);
    assert!(svg.contains("<svg "));
    assert!(svg.contains("</svg>"));
    assert!(svg.contains("Pseudomonadota"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_transparent_parsing_and_kegg_long_and_star_tsv() {
    let dir = temp_dir("gz_and_variants");

    // Gzipped CheckM2 quality_report.tsv.gz
    let gz_path = dir.join("quality_report.tsv.gz");
    {
        let mut gzw = GzWriter::create(&gz_path, 6).unwrap();
        gzw.write_all(
            b"Name\tCompleteness\tContamination\tCompleteness_Model_Used\tGenome_Size\tGC_Content\tContig_N50\tTotal_Contigs\n\
              gz_mag_1\t93.4\t2.1\tNeural Network\t2500000\t0.51\t42000\t60\n",
        )
        .unwrap();
    }

    // Long-form KEGG completeness table
    write_fixture(
        &dir,
        "kegg_long.tsv",
        "mag_id\tmodule_id\tname\tcategory\tsteps_present\ttotal_steps\tcompleteness\tstatus\n\
         gz_mag_1\tM00001\tGlycolysis\tCarbohydrate\t10.00\t10\t1.000\tcomplete\n\
         gz_mag_1\tM00009\tCitrate cycle\tCarbohydrate\t6.00\t8\t0.750\tpartial_high\n",
    );

    // TSV star-metric.tsv
    write_fixture(
        &dir,
        "star-metric.tsv",
        "binner\thq\tmq\tlq\tcontigs_total\tcontigs_out_pct\tbp_total\tbp_out_pct\tdepth_proxy_out_pct\n\
         binette\t1\t0\t0\t500\t40.0\t4000000\t35.0\t30.0\n",
    );

    let report = scan_paths(&[dir.clone()], 2, 4, "GZ Test".to_string());
    assert_eq!(report.checkm2.len(), 1);
    assert_eq!(report.checkm2[0].name, "gz_mag_1");
    assert_eq!(report.checkm2[0].tier, MagTier::Hq);
    assert_eq!(report.kegg.len(), 1);
    assert_eq!(report.kegg[0].complete_cells, 1);
    assert_eq!(report.kegg[0].partial_high_cells, 1);
    assert_eq!(report.star_metrics.len(), 1);
    assert!((report.star_metrics[0].primary.bp_in_pct - 65.0).abs() < 1e-6);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_html_json_escaping_and_empty_partial_resilience() {
    let empty_dir = temp_dir("empty");
    let empty_report = scan_paths(&[empty_dir.clone()], 2, 4, "Empty <script>alert(1)</script> & \"Test\"".to_string());
    assert_eq!(empty_report.files_scanned, 0);
    assert_eq!(empty_report.files_parsed, 0);

    let json = empty_report.to_json();
    let parsed = parse_json(&json).expect("empty report JSON must be valid");
    assert_eq!(
        parsed.get_str("title"),
        Some("Empty <script>alert(1)</script> & \"Test\"")
    );

    let html = render_html_report(&empty_report);
    assert!(!html.contains("<script>alert(1)</script>"));
    assert!(html.contains("&lt;script&gt;alert(1)&lt;/script&gt;"));
    assert!(html.contains("No Recognized QC Reports Discovered"));

    // Partial + malformed directory should not panic
    let messy_dir = temp_dir("messy");
    write_fixture(&messy_dir, "corrupt.json", "{not valid json!!!");
    write_fixture(&messy_dir, "random.txt", "hello world\nnot a report\n");
    write_fixture(
        &messy_dir,
        "quality_report.tsv",
        "Name\tCompleteness\tContamination\tGenome_Size\tGC_Content\n\
         bin_<bad>&\"1\"\t91.0\t2.0\t2000000\t0.5\n",
    );
    let messy_report = scan_paths(&[messy_dir.clone()], 2, 4, "Messy".to_string());
    assert_eq!(messy_report.checkm2.len(), 1);
    let messy_json = messy_report.to_json();
    parse_json(&messy_json).expect("escaped MAG name must produce valid JSON");
    let messy_html = render_html_report(&messy_report);
    assert!(messy_html.contains("bin_&lt;bad&gt;&amp;&quot;1&quot;"));
    assert!(!messy_html.contains("bin_<bad>"));

    // Empty chart guards
    assert!(render_mag_scatter_svg(&[]).contains("No MAG"));
    assert!(render_funnel_svg(&[]).contains("No read-level"));
    assert!(render_kegg_heatmap_svg(&crate::model::KeggMatrix {
        sample: "empty".into(),
        source_file: "".into(),
        mags: vec![],
        modules: vec![],
        values: vec![],
        complete_cells: 0,
        partial_high_cells: 0,
    })
    .contains("No KEGG"));

    let _ = fs::remove_dir_all(&empty_dir);
    let _ = fs::remove_dir_all(&messy_dir);
}

#[test]
fn test_krona_single_clade_full_circle_and_zero_unclassified() {
    let dir = temp_dir("krona_full");
    write_fixture(
        &dir,
        "pure_bac.report",
        "100.00\t5000\t0\tR\t1\troot\n\
         100.00\t5000\t0\tD\t2\t  Bacteria\n\
         100.00\t5000\t5000\tP\t1224\t    Pseudomonadota\n",
    );
    let report = scan_paths(&[dir.clone()], 1, 4, "Pure".to_string());
    assert_eq!(report.kraken.len(), 1);
    let layout = build_sunburst_layout(&report.kraken[0], 4);
    assert!((layout.ring_angle_sum(1) - 360.0).abs() < 1e-6);
    assert!((layout.ring_angle_sum(2) - 360.0).abs() < 1e-6);

    // Full-circle path splits into two 180-degree arcs so SVG never degenerates
    let svg = render_krona_svg(&report.kraken[0], 4);
    assert!(svg.contains("100.0%"));
    assert!(svg.contains("Bacteria"));
    assert!(svg.contains("Pseudomonadota"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multi_directory_multi_sample_aggregation_and_dedup() {
    let d1 = temp_dir("multi_a");
    let d2 = temp_dir("multi_b");

    write_fixture(
        &d1,
        "sA.flagstat.txt",
        "1000 + 0 in total (QC-passed reads + QC-failed reads)\n\
         900 + 0 mapped (90.00% : N/A)\n\
         850 + 0 properly paired (85.00% : N/A)\n",
    );
    write_fixture(
        &d2,
        "sB.flagstat.txt",
        "2000 + 0 in total (QC-passed reads + QC-failed reads)\n\
         1800 + 0 mapped (90.00% : N/A)\n\
         1700 + 0 properly paired (85.00% : N/A)\n",
    );
    write_fixture(
        &d2,
        "mge/integrons_detail.tsv",
        "ID_integron\tID_replicon\telement\tpos_beg\tpos_end\tstrand\tevalue\ttype_elt\tannotation\tmodel\ttype\tdefault\tdistance_2attC\tconsidered_topology\n\
         integron_01\tc1\tattC\t100\t160\t1\t1e-5\tattC\tattC\tattc_4\tcomplete\tYes\tNA\tlin\n\
         integron_01\tc1\tintI\t200\t1100\t1\t1e-9\tprotein\tintI\tphage_int\tcomplete\tYes\tNA\tlin\n\
         integron_02\tc2\tattC\t50\t110\t1\t1e-4\tattC\tattC\tattc_4\tCALIN\tYes\tNA\tlin\n",
    );

    // Passing d1 twice verifies canonical path deduplication
    let report = scan_paths(&[d1.clone(), d2.clone(), d1.clone()], 2, 4, "Multi".to_string());
    assert_eq!(report.flagstat.len(), 2);
    assert_eq!(report.mge.len(), 1);
    assert_eq!(report.mge[0].integron_replicons, 2);
    assert_eq!(report.mge[0].integron_complete, 1);
    assert_eq!(report.mge[0].integron_calin, 1);

    let funnel = report.read_qc_funnel();
    assert_eq!(funnel.len(), 2);
    assert_eq!(funnel[0].count, 3000);
    assert_eq!(funnel[1].count, 2700);
    assert!((funnel[1].pct_of_initial - 90.0).abs() < 1e-6);

    let _ = fs::remove_dir_all(&d1);
    let _ = fs::remove_dir_all(&d2);
}

#[test]
fn test_json_parser_escapes_unicode_and_scientific_numbers() {
    let raw = r#"{"text":"line1\nline2\t\"quoted\"\\slash\u0041","sci":1.25e3,"neg":-4.5,"arr":[true,false,null,42]}"#;
    let v = parse_json(raw).unwrap();
    assert_eq!(v.get_str("text"), Some("line1\nline2\t\"quoted\"\\slashA"));
    assert_eq!(v.get_f64("sci"), Some(1250.0));
    assert_eq!(v.get_f64("neg"), Some(-4.5));
    let arr = v.get("arr").unwrap().as_array().unwrap();
    assert_eq!(arr.len(), 4);
    assert_eq!(arr[0].as_bool(), Some(true));
    assert_eq!(arr[3].as_u64(), Some(42));
}

#[test]
fn test_html_structural_tag_balance() {
    let dir = temp_dir("html_balance");
    write_fixture(
        &dir,
        "quality_report.tsv",
        "Name\tCompleteness\tContamination\tGenome_Size\tGC_Content\tContig_N50\tTotal_Contigs\n\
         bin_a\t94.0\t2.0\t2400000\t0.52\t30000\t80\n\
         bin_b\t65.0\t6.0\t1900000\t0.48\t12000\t150\n",
    );
    let report = scan_paths(&[dir.clone()], 2, 4, "Balance".to_string());
    let html = render_html_report(&report);
    assert_eq!(html.matches("<svg ").count(), html.matches("</svg>").count());
    assert_eq!(
        html.matches("<table").count(),
        html.matches("</table>").count()
    );
    assert_eq!(
        html.matches("<section").count(),
        html.matches("</section>").count()
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_fastqc_dedup_weighted_mean_q_bbtools_n50_multi_sample_mags_and_kraken_8col() {
    let dir = temp_dir("regressions_4a");

    // 1. Sibling fastqc_data.txt + fastqc_summary.json in the same directory -> counted once (3000 reads).
    write_fixture(
        &dir,
        "mq1/b_fastqc/fastqc_data.txt",
        "##FastQC\t0.12.1\n\
         >>Basic Statistics\tpass\n\
         #Measure\tValue\n\
         Filename\tb.fastq\n\
         Total Sequences\t3000\n\
         Total Bases\t450 kbp\n\
         Sequences flagged as poor quality\t0\n\
         Sequence length\t150\n\
         %GC\t50\n\
         >>END_MODULE\n\
         >>Per base sequence quality\tpass\n\
         #Base\tMean\n\
         1\t30.0\n\
         >>END_MODULE\n",
    );
    write_fixture(
        &dir,
        "mq1/b_fastqc/fastqc_summary.json",
        r#"{
          "tool": "fastqc-rs",
          "version": "0.1.0",
          "basic_statistics": {
            "filename": "b.fastq",
            "total_sequences": 3000,
            "total_bases": 450000,
            "poor_quality_sequences": 0,
            "min_length": 150,
            "max_length": 150,
            "gc_pct": 50.0,
            "q20_pct": 99.0,
            "q30_pct": 95.0,
            "mean_q": 30.0
          },
          "module_statuses": {"Basic Statistics": "PASS"},
          "per_base_mean_q": [30.0]
        }"#,
    );
    let r_mq1 = scan_paths(&[dir.join("mq1")], 2, 4, "MQ1".to_string());
    assert_eq!(r_mq1.fastqc.len(), 1);
    assert_eq!(r_mq1.fastqc[0].q30_pct, Some(95.0));
    let funnel = r_mq1.read_qc_funnel();
    assert_eq!(funnel.len(), 1);
    assert_eq!(funnel[0].count, 3000);

    // 2. Variable-length fastqc_data.txt base-weighted mean_q (99x100 bp @ Q40 + 1x10000 bp @ Q5 => 22.412).
    let mut mix_data = String::from(
        "##FastQC\t0.12.1\n\
         >>Basic Statistics\tpass\n\
         #Measure\tValue\n\
         Filename\tmix.fastq\n\
         Total Sequences\t100\n\
         Total Bases\t19.9 kbp\n\
         Sequences flagged as poor quality\t0\n\
         Sequence length\t100-10000\n\
         %GC\t50\n\
         >>END_MODULE\n\
         >>Per base sequence quality\tpass\n\
         #Base\tMean\n",
    );
    mix_data.push_str("1-100\t39.65\n101-10000\t5.0\n>>END_MODULE\n");
    mix_data.push_str(
        ">>Sequence Length Distribution\twarn\n\
         #Length\tCount\n\
         100\t99.0\n\
         10000\t1.0\n\
         >>END_MODULE\n",
    );
    write_fixture(&dir, "mq2/mix_fastqc/fastqc_data.txt", &mix_data);
    let r_mq2 = scan_paths(&[dir.join("mq2")], 1, 4, "MQ2".to_string());
    assert_eq!(r_mq2.fastqc.len(), 1);
    let mq = r_mq2.fastqc[0].mean_q.unwrap();
    assert!((mq - 22.41206).abs() < 0.05, "expected ~22.412, got {mq}");

    // 3. BBTools statswrapper format=3: contigs 100k, 50k, 10k -> scaf_N50=1 (count), scaf_L50=100000 (bp).
    write_fixture(
        &dir,
        "mq3/asm/asmA.assembly_stats.txt",
        "n_scaffolds\tn_contigs\tscaf_bp\tcontig_bp\tgap_pct\tscaf_N50\tscaf_L50\tctg_N50\tctg_L50\tscaf_N90\tscaf_L90\tctg_N90\tctg_L90\tscaf_max\tctg_max\tscaf_n_gt50K\tscaf_pct_gt50K\tgc_avg\tgc_std\tfilename\n\
         3\t3\t160000\t160000\t0.000\t1\t100000\t1\t100000\t2\t50000\t2\t50000\t100000\t100000\t2\t93.75\t0.50\t0.01\tasmA.fa\n",
    );
    let r_mq3 = scan_paths(&[dir.join("mq3")], 1, 4, "MQ3".to_string());
    assert_eq!(r_mq3.assembly_stats.len(), 1);
    assert_eq!(r_mq3.assembly_stats[0].scaf_n50, 100_000);
    assert_eq!(r_mq3.assembly_stats[0].scaf_l50, 1);
    assert_eq!(r_mq3.assembly_stats[0].ctg_n50, 100_000);

    // 4. Multi-sample colliding MAG bin names (`bin.1` in s1 and s2) must remain distinct rows.
    write_fixture(
        &dir,
        "mq4/s1/checkm2/quality_report.tsv",
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tGenome_Size\tGC_Content\tContig_N50\n\
         bin.1\t97.0\t1.0\tNeural Network\t3000000\t0.50\t50000\n",
    );
    write_fixture(
        &dir,
        "mq4/s2/checkm2/quality_report.tsv",
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tGenome_Size\tGC_Content\tContig_N50\n\
         bin.1\t20.0\t30.0\tNeural Network\t500000\t0.45\t3000\n",
    );
    let r_mq4 = scan_paths(&[dir.join("mq4")], 2, 5, "MQ4".to_string());
    let exec = r_mq4.executive_mags();
    assert_eq!(exec.len(), 2, "expected 2 qualified rows, got {:?}", exec);
    assert_eq!(exec[0].mag_id, "s1/bin.1");
    assert_eq!(exec[0].tier, MagTier::Hq);
    assert_eq!(exec[1].mag_id, "s2/bin.1");
    assert_eq!(exec[1].tier, MagTier::Lq);

    // 5. Kraken2 8-column `--report-minimizer-data` parsed alongside standard 6-column report.
    write_fixture(
        &dir,
        "mq5/s_6col.kraken2.report",
        "20.00\t200\t200\tU\t0\tunclassified\n\
         80.00\t800\t0\tR\t1\troot\n\
         80.00\t800\t800\tD\t2\t  Bacteria\n",
    );
    write_fixture(
        &dir,
        "mq5/s_8col.kraken2.report",
        "20.00\t200\t200\t0\t0\tU\t0\tunclassified\n\
         80.00\t800\t0\t15000\t4200\tR\t1\troot\n\
         80.00\t800\t800\t15000\t4200\tD\t2\t  Bacteria\n",
    );
    let r_mq5 = scan_paths(&[dir.join("mq5")], 2, 4, "MQ5".to_string());
    assert_eq!(r_mq5.kraken.len(), 2);
    assert_eq!(r_mq5.kraken[0].total_reads, 1000);
    assert_eq!(r_mq5.kraken[1].total_reads, 1000);
    assert_eq!(r_mq5.kraken[1].classified_reads, 800);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_independent_flat_fastqc_jsons_preserved_and_relative_dot_merges_mags() {
    let dir = temp_dir("flat_and_rel");

    // 1. Two independent FastQC JSON reports for inputs both named `reads.fq` in one folder.
    write_fixture(
        &dir,
        "flat/A.fastqc_summary.json",
        r#"{
          "tool": "fastqc-rs",
          "version": "0.1.0",
          "basic_statistics": {
            "filename": "reads.fq",
            "total_sequences": 1,
            "total_bases": 100,
            "poor_quality_sequences": 0,
            "min_length": 100,
            "max_length": 100,
            "gc_pct": 50.0,
            "q20_pct": 100.0,
            "q30_pct": 100.0,
            "mean_q": 40.0
          },
          "module_statuses": {"Basic Statistics": "PASS"},
          "per_base_mean_q": [40.0]
        }"#,
    );
    write_fixture(
        &dir,
        "flat/B.fastqc_summary.json",
        r#"{
          "tool": "fastqc-rs",
          "version": "0.1.0",
          "basic_statistics": {
            "filename": "reads.fq",
            "total_sequences": 2,
            "total_bases": 200,
            "poor_quality_sequences": 0,
            "min_length": 100,
            "max_length": 100,
            "gc_pct": 50.0,
            "q20_pct": 100.0,
            "q30_pct": 100.0,
            "mean_q": 38.0
          },
          "module_statuses": {"Basic Statistics": "PASS"},
          "per_base_mean_q": [38.0]
        }"#,
    );
    let r_flat = scan_paths(&[dir.join("flat")], 2, 4, "Flat".to_string());
    assert_eq!(r_flat.files_parsed, 2);
    assert_eq!(r_flat.fastqc.len(), 2, "independent JSON reports must both be kept");
    let funnel = r_flat.read_qc_funnel();
    assert_eq!(funnel[0].count, 3, "raw count should sum 1 + 2 = 3");

    // 2. Relative `./checkm2/quality_report.tsv` and `./checkm_rs/mimag_report.tsv` must merge
    // into one executive MAG row matching the absolute path scan.
    let sample_dir = dir.join("sample");
    write_fixture(
        &sample_dir,
        "checkm2/quality_report.tsv",
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tGenome_Size\tGC_Content\tContig_N50\n\
         x\t96\t1\tNN\t200\t0.5\t50\n",
    );
    write_fixture(
        &sample_dir,
        "checkm_rs/mimag_report.tsv",
        "Name\tCompleteness\tContamination\tDomain\tCoding_Density\tGenome_Size\tContigs\tN50\tGC\tHas_16S\tHas_23S\tHas_5S\tUnique_tRNA_AA\tTotal_tRNA\tMIMAG_Tier\n\
         x\t95\t2\tA\t0.9\t200\t4\t50\t0.5\ttrue\ttrue\ttrue\t20\t22\tHQ\n",
    );
    let abs_rep = scan_paths(&[sample_dir.clone()], 1, 4, "Abs".to_string());
    let abs_mags: Vec<String> = abs_rep.executive_mags().into_iter().map(|r| r.mag_id).collect();
    assert_eq!(abs_mags, vec!["x".to_string()]);

    // Build an in-memory ReportData using relative `./checkm2/...` and `./checkm_rs/...` paths
    // (avoiding process-wide `set_current_dir` races with parallel tests).
    let mut rel_rep = abs_rep.clone();
    rel_rep.checkm2[0].source_file = "./checkm2/quality_report.tsv".to_string();
    rel_rep.mimag[0].source_file = "./checkm_rs/mimag_report.tsv".to_string();
    let rel_mags: Vec<String> = rel_rep.executive_mags().into_iter().map(|r| r.mag_id).collect();
    assert_eq!(rel_mags, vec!["x".to_string()]);

    let _ = fs::remove_dir_all(&dir);
}

