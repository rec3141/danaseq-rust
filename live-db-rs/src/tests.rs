//! Comprehensive unit and integration tests for `live-db-rs`.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::ingest::{run_ingest, IngestConfig};
use crate::json::parse_json;
use crate::merge_runs::{run_merge_runs, MergeRunsConfig};
use crate::parsers::{cigar_aligned_len, parse_kraken_tsv, parse_mapping_file};
use crate::sqlite::{ensure_schema, SqliteDb, CANONICAL_TETRA_COLS};
use crate::viz_export::{run_viz_export, VizExportConfig};

static NEXT_TMP_ID: AtomicU64 = AtomicU64::new(1);

fn temp_dir(label: &str) -> PathBuf {
    let id = NEXT_TMP_ID.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "live_db_rs_test_{}_{}_{}",
        label,
        std::process::id(),
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn write_file(path: &Path, content: &str) {
    if let Some(p) = path.parent() {
        fs::create_dir_all(p).unwrap();
    }
    fs::write(path, content).unwrap();
}

/// Populate a realistic barcode chunk with kraken, krakenreport, sendsketch, tetra,
/// bakta TSV+GFF3+FA, mapping (SAM .txt + PAF), and protein HMM hits.
fn write_synthetic_chunk(barcode_dir: &Path, flowcell: &str, barcode: &str, chunk_idx: usize) {
    let cid = format!("{}_pass_{}_chunk_{}", flowcell, barcode, chunk_idx);
    let r1 = format!("{}_{}_read_1", barcode, chunk_idx);
    let r2 = format!("{}_{}_read_2", barcode, chunk_idx);
    let r3 = format!("{}_{}_read_3", barcode, chunk_idx);

    // 1. kraken/*.tsv
    write_file(
        &barcode_dir.join("kraken").join(format!("{}.tsv", cid)),
        &format!(
            "{r1}\tColwellia_sp._(taxid_28228)\n\
             {r2}\tVibrio_sp. (taxid 662)\n",
        ),
    );

    // 2. kraken/*.report
    write_file(
        &barcode_dir.join("kraken").join(format!("{}.report", cid)),
        "33.33\t1\t1\tU\t0\tunclassified\n\
         66.67\t2\t0\tR\t1\troot\n\
         66.67\t2\t0\tD\t2\t    Bacteria\n\
         66.67\t2\t0\tP\t1224\t      Pseudomonadota\n\
         66.67\t2\t0\tC\t1236\t        Gammaproteobacteria\n\
         33.33\t1\t0\tO\t135622\t          Alteromonadales\n\
         33.33\t1\t0\tF\t267889\t            Colwelliaceae\n\
         33.33\t1\t1\tG\t28228\t              Colwellia\n\
         33.33\t1\t0\tO\t135623\t          Vibrionales\n\
         33.33\t1\t0\tF\t641\t            Vibrionaceae\n\
         33.33\t1\t1\tG\t662\t              Vibrio\n",
    );

    // 3. sketch/*.sendsketch_reads.tsv (including FASTA header tail to verify UUID stripping)
    write_file(
        &barcode_dir
            .join("sketch")
            .join(format!("{}.sendsketch_reads.tsv", cid)),
        &format!(
            "read_id\tstatus\tANI\tref_name\tlineage\n\
             {r1} qs:f:14.2\tC\t96.5\tColwellia sp.\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Alteromonadales;f__Colwelliaceae;g__Colwellia;s__Colwellia sp.\n\
             {r2}\tC\t92.1\tVibrio sp.\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Vibrionales;f__Vibrionaceae;g__Vibrio;s__Vibrio sp.\n\
             {r3}\tU\t0\tUnclassified\tUnclassified\n"
        ),
    );

    // 4. tnfs.txt + tetra/*.lrn + tetra/*.lengths
    write_file(
        &barcode_dir.join("tnfs.txt"),
        &format!("{}\n", CANONICAL_TETRA_COLS.join("\t")),
    );
    let freqs: String = (0..136).map(|i| format!("{:.6}", (i + 1) as f64 / 9316.0)).collect::<Vec<_>>().join("\t");
    write_file(
        &barcode_dir.join("tetra").join(format!("{}.lrn", cid)),
        &format!("% 3\n% 136\n{r1}\t{freqs}\n{r2}\t{freqs}\n{r3}\t{freqs}\n"),
    );
    write_file(
        &barcode_dir.join("tetra").join(format!("{}.lengths", cid)),
        &format!("{r1}\t3000\t15.5\n{r2}\t2500\t14.0\n{r3}\t1500\t12.5\n"),
    );

    // 5. fa/<cid>.fa + bakta/<cid>/<cid>.tsv + .gff3
    write_file(
        &barcode_dir.join("fa").join(format!("{}.fa", cid)),
        &format!(">{r1}\nACGT\n>{r2}\nACGT\n>{r3}\nACGT\n"),
    );
    let lt1 = format!("L{}_{}_001", barcode, chunk_idx);
    let lt2 = format!("L{}_{}_002", barcode, chunk_idx);
    let lt3 = format!("L{}_{}_003", barcode, chunk_idx);
    write_file(
        &barcode_dir.join("bakta").join(&cid).join(format!("{}.tsv", cid)),
        &format!(
            "# Annotated with Bakta\n\
             #Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n\
             contig_1\tcds\t100\t999\t+\t{lt1}\thgcA\tMercury methylase\tEC:2.1.1.13 COG:COG1234\n\
             contig_1\tcds\t1050\t1549\t+\t{lt2}\thgcB\tFerredoxin\tCOG:COG5678\n\
             contig_2\tcds\t50\t449\t-\t{lt3}\t\thypothetical protein\t\n"
        ),
    );
    write_file(
        &barcode_dir.join("bakta").join(&cid).join(format!("{}.gff3", cid)),
        &format!(
            "##gff-version 3\n\
             ##sequence-region contig_1 1 3000\n\
             contig_1\tPyrodigal\tCDS\t100\t999\t.\t+\t0\tID={lt1};locus_tag={lt1}\n\
             contig_1\tPyrodigal\tCDS\t1050\t1549\t.\t+\t0\tID={lt2};locus_tag={lt2}\n\
             ##sequence-region contig_2 1 2500\n\
             contig_2\tPyrodigal\tCDS\t50\t449\t.\t-\t0\tID={lt3};locus_tag={lt3}\n\
             ##sequence-region contig_3 1 1500\n\
             ##FASTA\n\
             >contig_1\nACGT\n"
        ),
    );

    // 6. map/<cid>/zebra_mussel.txt (SAM-like) and map/<cid>/crassphage.paf (PAF)
    write_file(
        &barcode_dir
            .join("map")
            .join(&cid)
            .join("zebra_mussel.txt"),
        &format!("{r1}\t0\tchr1\t500\t60\t1000M2I500M\tNM:i:30\tAS:i:2800\tde:f:0.045\n"),
    );
    write_file(
        &barcode_dir.join("map").join(&cid).join("crassphage.paf"),
        &format!("{r2}\t2500\t0\t2000\t+\tcrass_ctg1\t97000\t10000\t12000\t1920\t2000\t60\tNM:i:80\tAS:i:3600\tde:f:0.04\n"),
    );

    // 7. hmm/<cid>.Hg-MATE.tsv (includes hgcA + hgcA_nomotif on same read + hgcB on same read!)
    write_file(
        &barcode_dir.join("hmm").join(format!("{}.Hg-MATE.tsv", cid)),
        &format!(
            "#db=Hg-MATE\tmethod=hmmsearch\tcutoff=tc\tn_proteins=300\n\
             gene_id\tdb\ttarget\tgene\tcategory\tpathway\tsubpathway\tevalue\tscore\tpident\tqcov\tscov\n\
             {lt1}\tHg-MATE\tHgcA\thgcA\tMercury\tHg methylation\tHg methylation\t1e-80\t260.0\t\t\t\n\
             {lt1}\tHg-MATE\tHgcA_nomotif\thgcA_nomotif\tMercury\tHg methylation\tHg methylation\t1e-40\t120.0\t\t\t\n\
             {lt2}\tHg-MATE\tHgcB\thgcB\tMercury\tHg methylation\tHg methylation\t1e-35\t110.0\t\t\t\n"
        ),
    );
}

#[test]
fn test_sqlite_wal_roundtrip() {
    let dir = temp_dir("wal");
    let db_path = dir.join("test.sqlite");
    let db = SqliteDb::open(&db_path).unwrap();
    ensure_schema(&db).unwrap();

    // Verify WAL mode is active
    let mut st = db.prepare("PRAGMA journal_mode").unwrap();
    assert!(st.step_row().unwrap());
    assert_eq!(st.col_string(0).to_lowercase(), "wal");
    drop(st);

    // Transaction commit + rollback
    db.begin().unwrap();
    {
        let mut ins = db
            .prepare("INSERT INTO kraken (seqid, taxid, taxa_name) VALUES (?1, ?2, ?3)")
            .unwrap();
        ins.bind_text(1, "read_a").unwrap();
        ins.bind_opt_i64(2, Some(1224)).unwrap();
        ins.bind_text(3, "Pseudomonadota").unwrap();
        ins.step_done().unwrap();

        ins.reset();
        ins.bind_text(1, "read_b").unwrap();
        ins.bind_null(2).unwrap();
        ins.bind_text(3, "Unknown").unwrap();
        ins.step_done().unwrap();
    }
    db.commit().unwrap();

    db.begin().unwrap();
    db.exec("INSERT INTO kraken VALUES ('read_rollback', 1, 'root')").unwrap();
    db.rollback();
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM kraken").unwrap(), 2);

    // Read-only roundtrip verification
    drop(db);
    let ro = SqliteDb::open_readonly(&db_path).unwrap();
    let mut q = ro.prepare("SELECT seqid, taxid, taxa_name FROM kraken ORDER BY seqid").unwrap();
    assert!(q.step_row().unwrap());
    assert_eq!(q.col_string(0), "read_a");
    assert_eq!(q.col_opt_i64(1), Some(1224));
    assert_eq!(q.col_string(2), "Pseudomonadota");
    assert!(q.step_row().unwrap());
    assert_eq!(q.col_string(0), "read_b");
    assert_eq!(q.col_opt_i64(1), None);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_idempotent_incremental_chunk_ingestion() {
    let dir = temp_dir("idempotent");
    let bc_dir = dir.join("FC01").join("barcode01");
    write_synthetic_chunk(&bc_dir, "FC01", "barcode01", 0);

    let cfg = IngestConfig {
        input: bc_dir.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };

    // Pass 1: ingest chunk 0
    let s1 = run_ingest(&cfg).unwrap();
    assert_eq!(s1.kraken_rows, 2);
    assert_eq!(s1.sketch_rows, 3);
    assert_eq!(s1.tetra_rows, 3);
    assert_eq!(s1.annot_rows, 3);
    assert_eq!(s1.mapping_rows, 2);
    assert_eq!(s1.protein_hit_rows, 3);

    let db = SqliteDb::open_readonly(bc_dir.join("dana.sqlite")).unwrap();
    let counts_after_c0 = (
        db.query_i64("SELECT COUNT(*) FROM kraken").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM krakenreport").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM sendsketch").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM tetra_data").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM prokka_annotations").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM mapping").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM protein_hits").unwrap(),
        db.query_i64("SELECT COUNT(*) FROM chunks").unwrap(),
    );
    drop(db);
    assert_eq!(counts_after_c0, (2, 11, 3, 3, 3, 2, 3, 1));

    // Pass 2: re-ingesting chunk 0 must be a complete no-op with identical row counts
    let s2 = run_ingest(&cfg).unwrap();
    assert_eq!(s2.files_imported, 0);
    let db = SqliteDb::open_readonly(bc_dir.join("dana.sqlite")).unwrap();
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM kraken").unwrap(), 2);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM krakenreport").unwrap(), 11);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM mapping").unwrap(), 2);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM protein_hits").unwrap(), 3);
    drop(db);

    // Pass 3: force-reparse of chunk 0 must ALSO produce identical row counts
    let mut cfg_force = cfg.clone();
    cfg_force.force_reparse = true;
    run_ingest(&cfg_force).unwrap();
    let db = SqliteDb::open_readonly(bc_dir.join("dana.sqlite")).unwrap();
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM kraken").unwrap(), 2);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM krakenreport").unwrap(), 11);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM sendsketch").unwrap(), 3);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM tetra_data").unwrap(), 3);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM mapping").unwrap(), 2);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM protein_hits").unwrap(), 3);
    drop(db);

    // Pass 4: add chunk 1 and incrementally ingest -> exact 2x row counts
    write_synthetic_chunk(&bc_dir, "FC01", "barcode01", 1);
    let s4 = run_ingest(&cfg).unwrap();
    assert!(s4.files_imported > 0);
    let db = SqliteDb::open_readonly(bc_dir.join("dana.sqlite")).unwrap();
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM kraken").unwrap(), 4);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM krakenreport").unwrap(), 22);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM sendsketch").unwrap(), 6);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM tetra_data").unwrap(), 6);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM prokka_annotations").unwrap(), 6);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM mapping").unwrap(), 4);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM protein_hits").unwrap(), 6);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM chunks").unwrap(), 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_mapping_protein_hmm_and_join_integrity() {
    let dir = temp_dir("joins");
    let bc_dir = dir.join("FC02").join("barcode02");
    write_synthetic_chunk(&bc_dir, "FC02", "barcode02", 0);

    // Also add a standalone raw HMMER --tblout file and a DIAMOND .m8 file
    write_file(
        &bc_dir.join("hmm").join("FC02_pass_barcode02_chunk_0.CANT-HYD.tbl"),
        "# target name  accession  query name  accession  E-value  score  bias\n\
         Lbarcode02_0_003  -  AlkB  -  2.5e-42  145.3  0.1  1e-42  145.0  0.1  1.0  1  0  0  1  1  1  1  alkane monooxygenase\n",
    );
    write_file(
        &bc_dir.join("protdb").join("FC02_pass_barcode02_chunk_0.HADEG.m8"),
        "Lbarcode02_0_003\tHADEG_PETase\t88.5\t240\t27\t0\t1\t240\t1\t240\t1.2e-90\t310.5\n",
    );

    let cfg = IngestConfig {
        input: bc_dir.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    run_ingest(&cfg).unwrap();

    let db = SqliteDb::open_readonly(bc_dir.join("dana.sqlite")).unwrap();
    // Verify read_contig_map -> locus_index -> prokka_annotations -> sendsketch join!
    let joined = db
        .query_i64(
            "SELECT COUNT(*) FROM prokka_annotations pa \
             JOIN locus_index l ON l.locus_tag = pa.locus_tag \
             JOIN read_contig_map m ON m.contig_id = l.seqid \
             JOIN sendsketch s ON s.read_id = m.read_id \
             WHERE s.status = 'C'",
        )
        .unwrap();
    assert_eq!(joined, 3);

    // Verify PAF + SAM mapping rows loaded with exact aligned_len and identity_pct
    assert_eq!(cigar_aligned_len("1000M2I500M"), 1500);
    let mut ms = db
        .prepare("SELECT reference, aligned_len, identity_pct FROM mapping ORDER BY reference")
        .unwrap();
    assert!(ms.step_row().unwrap());
    assert_eq!(ms.col_string(0), "crassphage");
    assert_eq!(ms.col_i64(1), 2000);
    assert!((ms.col_f64(2) - 96.0).abs() < 1e-6);
    assert!(ms.step_row().unwrap());
    assert_eq!(ms.col_string(0), "zebra_mussel");
    assert_eq!(ms.col_i64(1), 1500);
    assert!((ms.col_f64(2) - 95.5).abs() < 1e-6);

    // Verify all 3 protein DBs ingested (Hg-MATE, CANT-HYD tblout, HADEG m8)
    assert_eq!(db.query_i64("SELECT COUNT(DISTINCT db) FROM protein_hits").unwrap(), 3);
    assert_eq!(db.query_i64("SELECT COUNT(*) FROM protein_hits").unwrap(), 5);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multi_barcode_merge_runs_and_viz_export_rfc8259() {
    let dir = temp_dir("e2e");
    let run_dir = dir.join("run_live");
    for b in 1..=3 {
        let bc = format!("barcode{:02}", b);
        let bdir = run_dir.join("FBA99999").join(&bc);
        write_synthetic_chunk(&bdir, "FBA99999", &bc, 0);
        write_synthetic_chunk(&bdir, "FBA99999", &bc, 1);
    }

    // Ingest entire run root in one command + emit snapshots
    let snap_dir = dir.join("snapshots");
    let icfg = IngestConfig {
        input: run_dir.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: Some(snap_dir.clone()),
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    let istats = run_ingest(&icfg).unwrap();
    assert_eq!(istats.barcodes, 3);
    assert_eq!(istats.chunks_updated, 6);
    assert!(snap_dir.join("FBA99999_barcode01").join("chunks.tsv").exists());
    assert!(snap_dir.join("FBA99999_barcode01").join("reads.tsv").exists());
    assert!(snap_dir.join("FBA99999_barcode01").join("ingest_summary.jsonl").exists());

    // Merge runs -> wide TSV matrices + merged_abundance.json + merged SQLite DB
    let merge_out = dir.join("merged");
    let merged_db_path = merge_out.join("merged.sqlite");
    let mcfg = MergeRunsConfig {
        inputs: vec![run_dir.clone()],
        output_dir: merge_out.clone(),
        db_name: "dana.sqlite".to_string(),
        ranks: vec!["P".into(), "C".into(), "G".into()],
        threads: 2,
        filter_mode: "none".to_string(),
        min_reads: 0,
        min_rpm: 0.0,
        min_prevalence: 0.0,
        filter_contaminants: true,
        merged_db: Some(merged_db_path.clone()),
    };
    let mstats = run_merge_runs(&mcfg).unwrap();
    assert_eq!(mstats.n_barcodes, 3);
    assert_eq!(mstats.n_matrices, 12);
    assert!(mstats.merged_db_rows > 0);
    assert!(merge_out.join("matrix_p_reads.tsv").exists());
    assert!(merge_out.join("matrix_g_relpct.tsv").exists());
    assert!(merge_out.join("lca_rank_breakdown.tsv").exists());
    assert!(merge_out.join("taxon_summary.tsv").exists());

    let merged_json_txt = fs::read_to_string(merge_out.join("merged_abundance.json")).unwrap();
    let mj = parse_json(&merged_json_txt).unwrap();
    assert_eq!(mj.get("n_barcodes").unwrap().as_i64(), Some(3));
    assert_eq!(mj.get("total_reads").unwrap().as_i64(), Some(18));

    let mdb = SqliteDb::open_readonly(&merged_db_path).unwrap();
    assert_eq!(mdb.query_i64("SELECT COUNT(*) FROM kraken").unwrap(), 12);
    assert_eq!(mdb.query_i64("SELECT COUNT(*) FROM chunks").unwrap(), 6);
    drop(mdb);

    // Prepare metadata, sketch distances, and mapping_refs for viz-export
    let meta_tsv = dir.join("metadata.tsv");
    write_file(
        &meta_tsv,
        "flowcell\tbarcode\tlatitude\tlongitude\tsite\n\
         FBA99999\t1\t50.1\t-97.2\tSiteA\n\
         FBA99999\t2\t50.2\t-97.3\tSiteB\n\
         FBA99999\t3\t50.3\t-97.4\tSiteC\n",
    );
    let sketch_dist = dir.join("sketch_distances.tsv");
    write_file(
        &sketch_dist,
        "#Query\tRef\tANI\n\
         FBA99999_barcode01.fa\tFBA99999_barcode02.fa\t95.0\n\
         FBA99999_barcode01.fa\tFBA99999_barcode03.fa\t80.0\n\
         FBA99999_barcode02.fa\tFBA99999_barcode03.fa\t85.0\n",
    );
    let refs_dir = dir.join("mapping_refs");
    write_file(
        &refs_dir.join("zebra_mussel").join("meta.json"),
        r#"{"category":"AIS","common_name":"Zebra mussel","species":"Dreissena polymorpha"}"#,
    );
    write_file(
        &refs_dir.join("zebra_mussel").join("zebra_mussel.contigs.json"),
        r#"{"total_length":10000,"contigs":[{"name":"chr1","offset":0,"length":10000}]}"#,
    );
    write_file(
        &refs_dir.join("crassphage").join("meta.json"),
        r#"{"category":"Pollutant-fecal","common_name":"crAssphage","species":"Carjivirus communis"}"#,
    );

    let viz_out = dir.join("viz");
    let vcfg = VizExportConfig {
        input: run_dir.clone(),
        output_dir: viz_out.clone(),
        db_name: "dana.sqlite".to_string(),
        metadata_path: Some(meta_tsv),
        sketch_distances_path: Some(sketch_dist),
        mapping_refs_dir: Some(refs_dir),
        threads: 2,
    };
    let vstats = run_viz_export(&vcfg).unwrap();
    assert_eq!(vstats.n_samples, 3);
    assert_eq!(vstats.total_reads, 18);
    assert_eq!(vstats.n_refs, 2);
    assert_eq!(vstats.n_chunks, 6);

    // Strictly validate EVERY emitted JSON file as RFC 8259!
    let expected_files = [
        "overview.json",
        "samples.json",
        "sample_tsne.json",
        "sample_taxonomy.json",
        "taxonomy_sunburst.json",
        "sample_function.json",
        "metadata.json",
        "pollutants.json",
        "ais_zebra_mussel.json",
        "pollutant_crassphage.json",
        "run_summary.json",
        "barcodes.json",
        "taxonomy.json",
        "mapping.json",
        "proteins.json",
        "chunks.json",
    ];
    for fname in expected_files {
        let p = viz_out.join(fname);
        assert!(p.exists(), "missing expected viz JSON: {}", fname);
        let text = fs::read_to_string(&p).unwrap();
        let parsed = parse_json(&text)
            .unwrap_or_else(|e| panic!("RFC 8259 parse failed for {}: {}", fname, e));
        if fname == "run_summary.json" {
            assert_eq!(parsed.get("total_reads").unwrap().as_i64(), Some(18));
            assert_eq!(parsed.get("n_barcodes").unwrap().as_i64(), Some(3));
        }
        if fname == "pollutants.json" {
            // Verify hgcA_nomotif was suppressed on same read as hgcA, hgcAB pair was detected,
            // and crAssphage mapping marker was included!
            let feats = parsed.get("features").unwrap().as_arr().unwrap();
            let feat_genes: Vec<&str> = feats
                .iter()
                .map(|f| f.as_arr().unwrap()[3].as_str().unwrap())
                .collect();
            assert!(feat_genes.contains(&"hgcA"));
            assert!(feat_genes.contains(&"hgcB"));
            assert!(feat_genes.contains(&"hgcAB pair (same read)"));
            assert!(feat_genes.contains(&"crAssphage"));
            assert!(!feat_genes.contains(&"hgcA_nomotif"));
            let carriers = parsed.get("carriers").unwrap();
            assert!(carriers.get("Hg-MATE|hgcA").is_some());
        }
        if fname == "sample_tsne.json" {
            assert!(parsed.get("grid").is_some());
            assert!(parsed.get("tsne").is_some());
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kraken_formats_and_prokka_annotations() {
    let dir = temp_dir("formats");
    let kpath = dir.join("k.tsv");
    write_file(
        &kpath,
        "C\tread_5col_1\t1224\t3500\t1224:45\n\
         U\tread_5col_u\t0\t1200\t0:10\n\
         read_2col_u\tXanthomonas_(taxid_338)\n\
         read_2col_s\tVibrio sp. (taxid 662)\n",
    );
    let rows = parse_kraken_tsv(&kpath).unwrap();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0].seqid, "read_5col_1");
    assert_eq!(rows[0].taxid, Some(1224));
    assert_eq!(rows[1].taxid, Some(338));
    assert_eq!(rows[1].taxa_name, "Xanthomonas");
    assert_eq!(rows[2].taxid, Some(662));
    assert_eq!(rows[2].taxa_name, "Vibrio sp.");

    // Test SAM mapping without de:f tag (fallback to NM:i / aligned_len)
    let mpath = dir.join("ref.sam");
    write_file(
        &mpath,
        "@HD\tVN:1.6\n\
         read_sam1\t0\tctg1\t10\t60\t100M\tNM:i:5\tAS:i:180\n",
    );
    let mrows = parse_mapping_file(&mpath, "myref").unwrap();
    assert_eq!(mrows.len(), 1);
    assert_eq!(mrows[0].aligned_len, 100);
    assert!((mrows[0].identity_pct.unwrap() - 95.0).abs() < 1e-6);

    // Test Prokka annotation ingestion + --no-sqlite pure snapshot mode
    let bc_dir = dir.join("FC03").join("barcode03");
    write_file(
        &bc_dir.join("prokka").join("chunk0").join("PROKKA_chunk0.tsv"),
        "locus_tag\tftype\tlength_bp\tgene\tEC_number\tCOG\tproduct\n\
         PROK_00001\tCDS\t900\tdnaA\t\tCOG0593\tChromosomal replication initiator\n\
         PROK_00002\trRNA\t1500\t\t\t\t16S ribosomal RNA\n",
    );
    write_file(
        &bc_dir.join("prokka").join("chunk0").join("PROKKA_chunk0.gff"),
        "##gff-version 3\n\
         ##sequence-region read_p1 1 2600\n\
         read_p1\tProdigal\tCDS\t100\t999\t.\t+\t0\tlocus_tag=PROK_00001\n\
         read_p1\tbarrnap\trRNA\t1050\t2549\t.\t+\t0\tlocus_tag=PROK_00002\n",
    );
    let snap = dir.join("snap_only");
    let cfg = IngestConfig {
        input: bc_dir.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: Some(snap.clone()),
        no_sqlite: true,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    let st = run_ingest(&cfg).unwrap();
    assert_eq!(st.annot_rows, 2);
    assert_eq!(st.stats_rows, 1);
    assert!(!bc_dir.join("dana.sqlite").exists());
    assert!(snap.join("FC03_barcode03").join("chunks.tsv").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_legacy_hmm_faa_count_and_strict_merge_filter() {
    let dir = temp_dir("legacy_strict");
    let run_dir = dir.join("run_qc");
    for b in 1..=2 {
        let bc = format!("barcode{:02}", b);
        let bdir = run_dir.join("FCQC").join(&bc);
        write_synthetic_chunk(&bdir, "FCQC", &bc, 0);
        let cid = format!("FCQC_pass_{}_chunk_0", bc);
        // Add legacy 4-col HMM file + bakta .faa so n_proteins is counted from .faa
        write_file(
            &bdir.join("bakta").join(&cid).join(format!("{}.faa", cid)),
            ">p1\nMAAA\n>p2\nMCCC\n>p3\nMGGG\n>p4\nMTTT\n",
        );
        write_file(
            &bdir.join("hmm").join(format!("{}.LEGACYDB.tsv", cid)),
            "gene_id\thmm_name\tevalue\tscore\n\
             L_leg_1\tAlkB_leg\t1e-20\t88.5\n",
        );
        // Add a Homo sapiens contaminant row to krakenreport to verify strict filtering
        let rep_path = bdir.join("kraken").join(format!("{}.report", cid));
        let mut rep = fs::read_to_string(&rep_path).unwrap();
        rep.push_str("10.00\t100\t100\tS\t9606\t              Homo sapiens\n");
        rep.push_str("50.00\t500\t500\tS\t1816219\t              Colwellia sp.\n");
        write_file(&rep_path, &rep);
    }

    let icfg = IngestConfig {
        input: run_dir.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    run_ingest(&icfg).unwrap();

    let db1 = SqliteDb::open_readonly(run_dir.join("FCQC/barcode01/dana.sqlite")).unwrap();
    let n_prot = db1
        .query_i64("SELECT n_proteins FROM protein_db_searches WHERE db = 'LEGACYDB'")
        .unwrap();
    assert_eq!(n_prot, 4);
    drop(db1);

    let mout = dir.join("merged_strict");
    let mcfg = MergeRunsConfig {
        inputs: vec![run_dir.clone()],
        output_dir: mout.clone(),
        db_name: "dana.sqlite".to_string(),
        ranks: vec!["S".into()],
        threads: 2,
        filter_mode: "strict".to_string(),
        min_reads: 20,
        min_rpm: 10.0,
        min_prevalence: 0.5,
        filter_contaminants: true,
        merged_db: None,
    };
    run_merge_runs(&mcfg).unwrap();
    assert!(mout.join("filter_log.tsv").exists());
    let mat = fs::read_to_string(mout.join("matrix_s_reads.tsv")).unwrap();
    assert!(mat.contains("Colwellia sp."));
    assert!(!mat.contains("Homo sapiens"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_json_rfc8259_escaping_and_non_finite() {
    use crate::json::{push_json_f64, push_json_str};
    let mut s = String::new();
    push_json_str(&mut s, "line1\n\"quoted\"\\tab\t\x01ok");
    let parsed = parse_json(&s).unwrap();
    assert_eq!(parsed.as_str(), Some("line1\n\"quoted\"\\tab\t\x01ok"));

    let mut nf = String::new();
    push_json_f64(&mut nf, f64::NAN);
    assert_eq!(nf, "0");
    nf.clear();
    push_json_f64(&mut nf, f64::INFINITY);
    assert_eq!(nf, "0");
}

#[test]
fn test_gzip_input_transparent_parsing() {
    use std::process::Command;
    let dir = temp_dir("gzip");
    let bc = dir.join("FCGZ").join("barcode04");
    let paf_plain = bc.join("map/chunk0/refA.paf");
    write_file(
        &paf_plain,
        "read_gz1\t3000\t0\t2500\t+\tctg1\t50000\t100\t2600\t2400\t2500\t60\tde:f:0.04\n",
    );
    let status = Command::new("gzip").arg("-f").arg(&paf_plain).status();
    if let Ok(st) = status {
        if st.success() {
            let cfg = IngestConfig {
                input: bc.clone(),
                db_name: "dana.sqlite".to_string(),
                threads: 2,
                snapshot_dir: None,
                no_sqlite: false,
                force_reparse: false,
                watch_secs: None,
                min_file_age_secs: 0,
            };
            let res = run_ingest(&cfg).unwrap();
            assert_eq!(res.mapping_rows, 1);
            let db = SqliteDb::open_readonly(bc.join("dana.sqlite")).unwrap();
            assert_eq!(db.query_i64("SELECT COUNT(*) FROM mapping").unwrap(), 1);
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_split_pass_chunk_counts_lengths_before_gff_mapping_flags_and_file_settle() {
    let dir = temp_dir("regressions_4a");

    // 1. Split-pass mapping ingest + SAM unmapped/secondary/supplementary & PAF tp:A:S filtering.
    let bc_a = dir.join("FC1").join("barcodeA");
    let bc_b = dir.join("FC1").join("barcodeB");
    let mut ref_a_sam = String::from("@HD\tVN:1.6\n");
    for i in 0..10 {
        ref_a_sam.push_str(&format!("r{i}\t0\tchr1\t{}\t60\t100M\tNM:i:1\tAS:i:190\n", i * 100 + 1));
    }
    // Add unmapped (flag 4), secondary (flag 256), and supplementary (flag 2048) records.
    ref_a_sam.push_str("r_unmap\t4\t*\t0\t0\t*\n");
    ref_a_sam.push_str("r_sec\t256\tchr1\t50\t10\t100M\tNM:i:20\n");
    ref_a_sam.push_str("r_supp\t2048\tchr1\t50\t10\t100M\tNM:i:20\n");

    let mut ref_b_paf = String::new();
    for i in 0..6 {
        ref_b_paf.push_str(&format!(
            "p{i}\t1000\t0\t1000\t+\tctg1\t50000\t{}\t{}\t990\t1000\t60\ttp:A:P\tde:f:0.01\n",
            i * 1000,
            (i + 1) * 1000
        ));
    }
    // Add secondary PAF alignment (tp:A:S).
    ref_b_paf.push_str("p_sec\t1000\t0\t1000\t+\tctg1\t50000\t0\t1000\t700\t1000\t0\ttp:A:S\tde:f:0.30\n");

    // Barcode A: both files ingested in one pass (with read lengths so viz-export includes the sample).
    write_file(&bc_a.join("tetra/chunk1.lengths"), "r0\t1000\t15.0\n");
    write_file(&bc_a.join("map/chunk1/refA.sam"), &ref_a_sam);
    write_file(&bc_a.join("map/chunk1/refB.paf"), &ref_b_paf);
    let cfg_a = IngestConfig {
        input: bc_a.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    run_ingest(&cfg_a).unwrap();

    // Barcode B: refA ingested first, then refB in a second pass.
    write_file(&bc_b.join("map/chunk1/refA.sam"), &ref_a_sam);
    let cfg_b = IngestConfig {
        input: bc_b.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 2,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    run_ingest(&cfg_b).unwrap();
    write_file(&bc_b.join("map/chunk1/refB.paf"), &ref_b_paf);
    run_ingest(&cfg_b).unwrap();

    let db_a = SqliteDb::open_readonly(bc_a.join("dana.sqlite")).unwrap();
    let db_b = SqliteDb::open_readonly(bc_b.join("dana.sqlite")).unwrap();
    assert_eq!(db_a.query_i64("SELECT COUNT(*) FROM mapping").unwrap(), 16);
    assert_eq!(db_b.query_i64("SELECT COUNT(*) FROM mapping").unwrap(), 16);
    assert_eq!(db_a.query_i64("SELECT n_mappings FROM chunks WHERE chunk_id='chunk1'").unwrap(), 16);
    assert_eq!(db_b.query_i64("SELECT n_mappings FROM chunks WHERE chunk_id='chunk1'").unwrap(), 16);
    drop(db_a);
    drop(db_b);

    // Verify viz-export reports exact 10 hits & 99.0% mean identity for refA.
    let viz_dir = dir.join("viz_a");
    run_viz_export(&VizExportConfig {
        input: bc_a.clone(),
        output_dir: viz_dir.clone(),
        db_name: "dana.sqlite".to_string(),
        metadata_path: None,
        sketch_distances_path: None,
        mapping_refs_dir: None,
        threads: 2,
    })
    .unwrap();
    let map_json = parse_json(&fs::read_to_string(viz_dir.join("mapping.json")).unwrap()).unwrap();
    let ref_a_obj = map_json.get("references").unwrap().get("refA").unwrap();
    assert_eq!(ref_a_obj.get("total_hits").unwrap().as_i64(), Some(10));
    let sample_st = ref_a_obj
        .get("payload")
        .unwrap()
        .get("stats")
        .unwrap()
        .get("FC1:barcodeA")
        .unwrap();
    let mean_id = match sample_st.get("mean_identity").unwrap() {
        crate::json::JsonVal::Float(v) => *v,
        crate::json::JsonVal::Int(v) => *v as f64,
        other => panic!("unexpected mean_identity: {:?}", other),
    };
    assert!((mean_id - 99.0).abs() < 0.05, "got mean_id={mean_id}");

    // 2. `.lengths` arriving before Prokka/Bakta must NOT double-count reads or bases.
    let bc_c = dir.join("FC2").join("barcodeC");
    let bc_d = dir.join("FC2").join("barcodeD");
    let lengths_txt = "u1\t1000\t15.0\nu2\t2000\t14.0\nu3\t1500\t13.0\n";
    let prokka_tsv = "locus_tag\tftype\tlength_bp\tgene\tEC_number\tCOG\tproduct\nP1\tCDS\t600\tdnaA\t\t\tinit\n";
    let prokka_gff = "##gff-version 3\n\
        ##sequence-region c1 1 1000\n\
        c1\tProdigal\tCDS\t1\t600\t.\t+\t0\tlocus_tag=P1\n\
        ##sequence-region c2 1 2000\n\
        ##sequence-region c3 1 1500\n";

    // C: single pass.
    write_file(&bc_c.join("tetra/chunk1.lengths"), lengths_txt);
    write_file(&bc_c.join("prokka/chunk1/chunk1.tsv"), prokka_tsv);
    write_file(&bc_c.join("prokka/chunk1/chunk1.gff"), prokka_gff);
    run_ingest(&IngestConfig {
        input: bc_c.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 1,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    })
    .unwrap();

    // D: lengths ingested in pass 1, prokka in pass 2.
    write_file(&bc_d.join("tetra/chunk1.lengths"), lengths_txt);
    let cfg_d = IngestConfig {
        input: bc_d.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 1,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    run_ingest(&cfg_d).unwrap();
    write_file(&bc_d.join("prokka/chunk1/chunk1.tsv"), prokka_tsv);
    write_file(&bc_d.join("prokka/chunk1/chunk1.gff"), prokka_gff);
    run_ingest(&cfg_d).unwrap();

    let db_c = SqliteDb::open_readonly(bc_c.join("dana.sqlite")).unwrap();
    let db_d = SqliteDb::open_readonly(bc_d.join("dana.sqlite")).unwrap();
    assert_eq!(db_c.query_i64("SELECT COUNT(*) FROM stats").unwrap(), 3);
    assert_eq!(db_d.query_i64("SELECT COUNT(*) FROM stats").unwrap(), 3);
    assert_eq!(db_c.query_i64("SELECT SUM(length) FROM stats").unwrap(), 4500);
    assert_eq!(db_d.query_i64("SELECT SUM(length) FROM stats").unwrap(), 4500);
    drop(db_c);
    drop(db_d);

    let merge_d = dir.join("merge_d");
    run_merge_runs(&MergeRunsConfig {
        inputs: vec![bc_d.clone()],
        output_dir: merge_d.clone(),
        db_name: "dana.sqlite".to_string(),
        ranks: vec!["G".into()],
        threads: 1,
        filter_mode: "none".to_string(),
        min_reads: 0,
        min_rpm: 0.0,
        min_prevalence: 0.0,
        filter_contaminants: false,
        merged_db: None,
    })
    .unwrap();
    let mj = parse_json(&fs::read_to_string(merge_d.join("merged_abundance.json")).unwrap()).unwrap();
    assert_eq!(mj.get("total_reads").unwrap().as_i64(), Some(3));

    // 3. Unsettled freshly written files are deferred under min_file_age_secs and temp files ignored.
    let bc_e = dir.join("FC3").join("barcodeE");
    write_file(&bc_e.join("tetra/chunk1.lengths"), lengths_txt);
    write_file(&bc_e.join("tetra/chunk2.lengths.tmp"), lengths_txt);
    let st_fresh = run_ingest(&IngestConfig {
        input: bc_e.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 1,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 60,
    })
    .unwrap();
    assert_eq!(st_fresh.files_imported, 0);
    let db_e = SqliteDb::open_readonly(bc_e.join("dana.sqlite")).unwrap();
    assert_eq!(db_e.query_i64("SELECT COUNT(*) FROM import_log").unwrap(), 0);
    drop(db_e);

    // Once settled (min_file_age_secs = 0), real file imports while .tmp remains ignored.
    let st_settled = run_ingest(&IngestConfig {
        input: bc_e.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 1,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    })
    .unwrap();
    assert_eq!(st_settled.files_imported, 1);
    assert_eq!(st_settled.length_rows, 3);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_disjoint_chunks_arrival_order_watch_settlement_and_force_reparse() {
    use crate::ingest::{ingest_barcode_dir_with_watch, FileStamp};
    use std::collections::HashMap;

    let dir = temp_dir("live_db_4a6_4a9");
    let prokka_tsv = "locus_tag\tftype\tlength_bp\tgene\tEC_number\tCOG\tproduct\nL1\tCDS\t150\tgenA\t\t\tprot\n";
    let prokka_gff_200 = "##gff-version 3\n\
        ##sequence-region r2 1 200\n\
        r2\tProdigal\tCDS\t1\t150\t.\t+\t0\tlocus_tag=L1\n";

    // 4a.6: Disjoint chunks — chunk a has only lengths (100 bp), chunk b has only annotation (200 bp).
    // Both merge-runs (barcode_summary.tsv) and viz-export (run_summary.json) must report 2 reads / 300 bases.
    let bc_disjoint = dir.join("FC_DISJOINT").join("barcode01");
    write_file(&bc_disjoint.join("tetra/a.lengths"), "r1\t100\t15.0\n");
    write_file(&bc_disjoint.join("prokka/b/b.tsv"), prokka_tsv);
    write_file(&bc_disjoint.join("prokka/b/b.gff"), prokka_gff_200);
    let cfg_dis = IngestConfig {
        input: bc_disjoint.clone(),
        db_name: "dana.sqlite".to_string(),
        threads: 1,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: false,
        watch_secs: None,
        min_file_age_secs: 0,
    };
    run_ingest(&cfg_dis).unwrap();

    let db_dis = SqliteDb::open_readonly(bc_disjoint.join("dana.sqlite")).unwrap();
    assert_eq!(db_dis.query_i64("SELECT SUM(n_reads) FROM chunks").unwrap(), 2);
    assert_eq!(db_dis.query_i64("SELECT SUM(total_bases) FROM chunks").unwrap(), 300);
    drop(db_dis);

    let m_out = dir.join("merge_disjoint");
    run_merge_runs(&MergeRunsConfig {
        inputs: vec![bc_disjoint.clone()],
        output_dir: m_out.clone(),
        db_name: "dana.sqlite".to_string(),
        ranks: vec!["G".into()],
        threads: 1,
        filter_mode: "none".to_string(),
        min_reads: 0,
        min_rpm: 0.0,
        min_prevalence: 0.0,
        filter_contaminants: false,
        merged_db: None,
    })
    .unwrap();
    let bc_sum = fs::read_to_string(m_out.join("barcode_summary.tsv")).unwrap();
    let data_line = bc_sum.lines().nth(1).unwrap();
    let cols: Vec<&str> = data_line.split('\t').collect();
    assert_eq!(cols[4], "2", "barcode_summary total_reads: {data_line}");
    assert_eq!(cols[5], "300", "barcode_summary total_bases: {data_line}");

    let v_out = dir.join("viz_disjoint");
    run_viz_export(&VizExportConfig {
        input: bc_disjoint.clone(),
        output_dir: v_out.clone(),
        db_name: "dana.sqlite".to_string(),
        metadata_path: None,
        sketch_distances_path: None,
        mapping_refs_dir: None,
        threads: 1,
    })
    .unwrap();
    let run_json = parse_json(&fs::read_to_string(v_out.join("run_summary.json")).unwrap()).unwrap();
    assert_eq!(run_json.get("total_reads").unwrap().as_i64(), Some(2));
    assert_eq!(run_json.get("total_bases").unwrap().as_i64(), Some(300));

    // 4a.7: Arrival-order invariance — chunk a has lengths (100 + 200) and annotation (200).
    // All three arrival orders (together, lengths-first, annotation-first) must yield (2, 300).
    let len_two = "r1\t100\t15.0\nr2\t200\t16.0\n";
    let make_cfg = |p: PathBuf, force: bool| IngestConfig {
        input: p,
        db_name: "dana.sqlite".to_string(),
        threads: 1,
        snapshot_dir: None,
        no_sqlite: false,
        force_reparse: force,
        watch_secs: None,
        min_file_age_secs: 0,
    };

    // Together
    let bc_tog = dir.join("FC_ORD").join("barcode_tog");
    write_file(&bc_tog.join("tetra/a.lengths"), len_two);
    write_file(&bc_tog.join("prokka/a/a.tsv"), prokka_tsv);
    write_file(&bc_tog.join("prokka/a/a.gff"), prokka_gff_200);
    run_ingest(&make_cfg(bc_tog.clone(), false)).unwrap();

    // Lengths first, then annotation
    let bc_lf = dir.join("FC_ORD").join("barcode_lf");
    write_file(&bc_lf.join("tetra/a.lengths"), len_two);
    run_ingest(&make_cfg(bc_lf.clone(), false)).unwrap();
    write_file(&bc_lf.join("prokka/a/a.tsv"), prokka_tsv);
    write_file(&bc_lf.join("prokka/a/a.gff"), prokka_gff_200);
    run_ingest(&make_cfg(bc_lf.clone(), false)).unwrap();

    // Annotation first, then lengths
    let bc_af = dir.join("FC_ORD").join("barcode_af");
    write_file(&bc_af.join("prokka/a/a.tsv"), prokka_tsv);
    write_file(&bc_af.join("prokka/a/a.gff"), prokka_gff_200);
    run_ingest(&make_cfg(bc_af.clone(), false)).unwrap();
    write_file(&bc_af.join("tetra/a.lengths"), len_two);
    run_ingest(&make_cfg(bc_af.clone(), false)).unwrap();

    for bdir in [&bc_tog, &bc_lf, &bc_af] {
        let db = SqliteDb::open_readonly(bdir.join("dana.sqlite")).unwrap();
        assert_eq!(db.query_i64("SELECT n_reads FROM chunks WHERE chunk_id='a'").unwrap(), 2);
        assert_eq!(db.query_i64("SELECT total_bases FROM chunks WHERE chunk_id='a'").unwrap(), 300);
    }

    // 4a.8: Watch mode must require a matching prior observation before committing and
    // must re-ingest a logged file once its size/mtime changes and settles.
    let bc_watch = dir.join("FC_WATCH").join("barcodeW");
    let len_path = bc_watch.join("tetra/a.lengths");
    write_file(&len_path, "r1\t100\t10.0\n");
    let wcfg = make_cfg(bc_watch.clone(), false);
    let mut prev: HashMap<PathBuf, FileStamp> = HashMap::new();
    let mut next: HashMap<PathBuf, FileStamp> = HashMap::new();

    // Scan 1: first observation is deferred even with min_file_age_secs=0.
    let s1 = ingest_barcode_dir_with_watch(&bc_watch, &wcfg, Some(&prev), Some(&mut next)).unwrap();
    assert_eq!(s1.files_imported, 0);
    prev = std::mem::take(&mut next);

    // Append row 2 before scan 2.
    write_file(&len_path, "r1\t100\t10.0\nr2\t200\t12.0\n");
    let s2 = ingest_barcode_dir_with_watch(&bc_watch, &wcfg, Some(&prev), Some(&mut next)).unwrap();
    assert_eq!(s2.files_imported, 0, "changed file must not commit on scan 2");
    prev = std::mem::take(&mut next);

    // Scan 3: unchanged since scan 2 -> commits both rows!
    let s3 = ingest_barcode_dir_with_watch(&bc_watch, &wcfg, Some(&prev), Some(&mut next)).unwrap();
    assert_eq!(s3.files_imported, 1);
    assert_eq!(s3.length_rows, 2);
    prev = std::mem::take(&mut next);

    let db_w = SqliteDb::open_readonly(bc_watch.join("dana.sqlite")).unwrap();
    assert_eq!(db_w.query_i64("SELECT COUNT(*) FROM read_lengths").unwrap(), 2);
    assert_eq!(db_w.query_i64("SELECT total_bases FROM chunks WHERE chunk_id='a'").unwrap(), 300);
    drop(db_w);

    // Later growth on already-logged file: scan 4 defers, scan 5 re-ingests cleanly.
    write_file(&len_path, "r1\t100\t10.0\nr2\t200\t12.0\nr3\t400\t18.0\n");
    let s4 = ingest_barcode_dir_with_watch(&bc_watch, &wcfg, Some(&prev), Some(&mut next)).unwrap();
    assert_eq!(s4.files_imported, 0);
    prev = std::mem::take(&mut next);
    let s5 = ingest_barcode_dir_with_watch(&bc_watch, &wcfg, Some(&prev), Some(&mut next)).unwrap();
    assert_eq!(s5.files_imported, 1);
    let db_w2 = SqliteDb::open_readonly(bc_watch.join("dana.sqlite")).unwrap();
    assert_eq!(db_w2.query_i64("SELECT COUNT(*) FROM read_lengths").unwrap(), 3);
    assert_eq!(db_w2.query_i64("SELECT total_bases FROM chunks WHERE chunk_id='a'").unwrap(), 700);
    drop(db_w2);

    // 4a.9: --force-reparse replaces detail rows and summaries atomically without stale conflicts.
    let bc_fp = dir.join("FC_FP").join("barcodeFP");
    write_file(&bc_fp.join("tetra/a.lengths"), "r1\t100\t10.0\n");
    run_ingest(&make_cfg(bc_fp.clone(), false)).unwrap();

    // Update same read ID from 100/Q10 to 300/Q20 and run --force-reparse.
    write_file(&bc_fp.join("tetra/a.lengths"), "r1\t300\t20.0\n");
    run_ingest(&make_cfg(bc_fp.clone(), true)).unwrap();

    let db_fp = SqliteDb::open_readonly(bc_fp.join("dana.sqlite")).unwrap();
    assert_eq!(db_fp.query_i64("SELECT length FROM read_lengths WHERE seqid='r1'").unwrap(), 300);
    let mut st_q = db_fp.prepare("SELECT mean_q FROM read_lengths WHERE seqid='r1'").unwrap();
    assert!(st_q.step_row().unwrap());
    assert!((st_q.col_f64(0) - 20.0).abs() < 1e-6);
    drop(st_q);
    assert_eq!(db_fp.query_i64("SELECT total_bases FROM chunks WHERE chunk_id='a'").unwrap(), 300);
    drop(db_fp);

    let _ = fs::remove_dir_all(&dir);
}
