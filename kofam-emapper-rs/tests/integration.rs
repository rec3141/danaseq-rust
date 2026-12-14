//! Integration and unit test suite for `kofam-emapper-rs`.

use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use kofam_emapper_rs::emapper::{execute_emapper, EmapperConfig};
use kofam_emapper_rs::kegg_decoder::{
    evaluate_genomes, execute_kegg_decoder, DecoderConfig, MatrixLayout,
};
use kofam_emapper_rs::kegg_decoder_db::{KeggExpr, DECODER_PATHWAYS};
use kofam_emapper_rs::kofam::{
    execute_kofam, gate_hits, parse_domtblout, parse_ko_list, parse_tblout, KofamConfig,
    KofamFormat, ScoreType,
};

fn tmp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "kofam_emapper_rs_test_{}_{}",
        tag,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn test_kofam_ko_list_full_vs_domain_and_star_flag() {
    let dir = tmp_dir("kofam_gating");
    let ko_list_path = dir.join("ko_list");
    fs::write(
        &ko_list_path,
        "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n\
         K00001\t200.00\tdomain\ttrim\t0.85\t100\t90\t400\t380\t5.0\t0.59\talcohol dehydrogenase [EC:1.1.1.1]\n\
         K00005\t300.00\tfull\tall\t0.97\t100\t90\t380\t370\t2.2\t0.59\tglycerol dehydrogenase [EC:1.1.1.6]\n\
         K00492\t-\t-\t-\t-\t1\t1\t396\t396\t0.39\t0.59\t1,3,7-trimethyluric acid monooxygenase\n",
    )
    .unwrap();

    // geneA hits K00001 (domain threshold 200): full_score=250, dom_score=210 -> significant (*)
    // geneB hits K00001 (domain threshold 200): full_score=250, dom_score=180 -> NOT significant (full>=200 but domain<200!)
    // geneC hits K00005 (full threshold 300): full_score=315, dom_score=150 -> significant (*)
    // geneD hits K00492 (score_type='-'): full_score=500, evalue=1e-50 -> NOT significant (no threshold)
    let tbl_path = dir.join("hits.tbl");
    fs::write(
        &tbl_path,
        "# target acc query qacc full_E full_score full_bias dom_E dom_score dom_bias exp reg clu ov env dom rep inc desc\n\
         geneA - K00001 - 1e-70 250.0 0.1 1e-60 210.0 0.1 1.0 1 0 0 1 1 1 1 desc\n\
         geneB - K00001 - 1e-70 250.0 0.1 1e-40 180.0 0.1 1.0 1 0 0 1 1 1 1 desc\n\
         geneC - K00005 - 1e-95 315.0 0.1 1e-40 150.0 0.1 1.0 1 0 0 1 1 1 1 desc\n\
         geneD - K00492 - 1e-50 500.0 0.1 1e-50 500.0 0.1 1.0 1 0 0 1 1 1 1 desc\n",
    )
    .unwrap();

    let ko_map = parse_ko_list(&ko_list_path).unwrap();
    assert_eq!(ko_map.len(), 3);
    assert_eq!(ko_map["K00001"].score_type, ScoreType::Domain);
    assert_eq!(ko_map["K00005"].score_type, ScoreType::Full);
    assert_eq!(ko_map["K00492"].score_type, ScoreType::None);

    let raw = parse_tblout(&tbl_path, &ko_map).unwrap();
    let gated = gate_hits(&raw, &ko_map, 1.0, 0.01, false);
    assert_eq!(gated.len(), 4);

    let by_gene: BTreeMap<&str, &kofam_emapper_rs::kofam::KofamHit> =
        gated.iter().map(|h| (h.gene.as_str(), h)).collect();
    assert!(by_gene["geneA"].significant);
    assert!((by_gene["geneA"].score - 210.0).abs() < 1e-6);
    assert!(!by_gene["geneB"].significant);
    assert!((by_gene["geneB"].score - 180.0).abs() < 1e-6);
    assert!(by_gene["geneC"].significant);
    assert!((by_gene["geneC"].score - 315.0).abs() < 1e-6);
    assert!(!by_gene["geneD"].significant);

    // threshold_scale = 0.85 lowers K00001 threshold to 170.0 -> geneB becomes significant!
    let gated_scaled = gate_hits(&raw, &ko_map, 0.85, 0.01, false);
    let b_scaled = gated_scaled.iter().find(|h| h.gene == "geneB").unwrap();
    assert!(b_scaled.significant);

    // Check detail-tsv and mapper outputs via execute_kofam.
    let out_detail = dir.join("out.detail.tsv");
    let cfg = KofamConfig {
        ko_list: ko_list_path.clone(),
        tblout: Some(tbl_path.clone()),
        output: Some(out_detail.clone()),
        format: KofamFormat::DetailTsv,
        ..Default::default()
    };
    let stats = execute_kofam(&cfg).unwrap();
    assert_eq!(stats.significant_hits, 2);
    assert_eq!(stats.annotated_genes, 2);
    let detail_txt = fs::read_to_string(&out_detail).unwrap();
    assert!(detail_txt.contains("*\tgeneA\tK00001\t200.00\t210.0"));
    assert!(detail_txt.contains("\n\tgeneB\tK00001\t200.00\t180.0"));
    assert!(detail_txt.contains("*\tgeneC\tK00005\t300.00\t315.0"));

    let out_mapper = dir.join("out.mapper.tsv");
    let cfg_m = KofamConfig {
        ko_list: ko_list_path.clone(),
        tblout: Some(tbl_path),
        output: Some(out_mapper.clone()),
        format: KofamFormat::Mapper,
        ..Default::default()
    };
    execute_kofam(&cfg_m).unwrap();
    let mapper_txt = fs::read_to_string(&out_mapper).unwrap();
    assert_eq!(mapper_txt, "geneA\tK00001\ngeneC\tK00005\n");

    // Verify domtblout multi-domain max aggregation.
    let dom_path = dir.join("hits.domtbl");
    fs::write(
        &dom_path,
        "geneX - 400 K00001 - 380 1e-70 260.0 0.0 1 2 1e-20 1e-18 110.0 0.0 1 100 1 100 1 100 0.90 desc\n\
         geneX - 400 K00001 - 380 1e-70 260.0 0.0 2 2 1e-65 1e-62 225.0 0.0 150 380 150 380 150 380 0.95 desc\n",
    )
    .unwrap();
    let dom_raw = parse_domtblout(&dom_path, &ko_map).unwrap();
    assert_eq!(dom_raw.len(), 1);
    assert!((dom_raw[0].dom_score - 225.0).abs() < 1e-6);
    let dom_gated = gate_hits(&dom_raw, &ko_map, 1.0, 0.01, false);
    assert!(dom_gated[0].significant);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_emapper_21_col_schema_and_orthology_transfer() {
    let dir = tmp_dir("emapper_schema");
    let hits_path = dir.join("hits.m8");
    // q1 has two hits: ref2 (bitscore 450) beats ref1 (bitscore 310).
    // q2 fails evalue cutoff (0.05 > 1e-3).
    // q3 passes and transfers from ref_builtin via description fallback.
    fs::write(
        &hits_path,
        "q1\tref1\t70.0\t200\t60\t0\t1\t200\t1\t200\t1e-50\t310.0\n\
         q1\tref2\t92.5\t300\t20\t1\t1\t300\t1\t300\t1e-120\t450.0\n\
         q2\tref1\t40.0\t80\t48\t0\t1\t80\t1\t80\t0.05\t42.0\n\
         q3\tref3\t88.0\t250\t30\t0\t1\t250\t1\t250\t1e-80\t320.0\n",
    )
    .unwrap();

    let annot_path = dir.join("annot.tsv");
    fs::write(
        &annot_path,
        "seed_ortholog\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tPFAMs\n\
         ref2\tCOG0376@2|Bacteria\t2|Bacteria\tP\tCatalase-peroxidase\tkatG\tGO:0004096\t1.11.1.21\tK03782\tko00380\t-\tperoxidase\n\
         ref3\t-\t-\t-\tCitrate synthase\tgltA\t-\t-\t-\t-\t-\t-\n",
    )
    .unwrap();

    let out_path = dir.join("out.emapper.annotations");
    let seed_path = dir.join("out.emapper.seed_orthologs");
    let cfg = EmapperConfig {
        hits: Some(hits_path),
        annot_tsv: Some(annot_path),
        output: Some(out_path.clone()),
        seed_orthologs_out: Some(seed_path.clone()),
        max_evalue: 1e-3,
        ..Default::default()
    };
    let stats = execute_emapper(&cfg).unwrap();
    assert_eq!(stats.seed_orthologs_selected, 2);
    assert_eq!(stats.annotated_with_ko, 2);

    let txt = fs::read_to_string(&out_path).unwrap();
    let data_lines: Vec<&str> = txt
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .collect();
    assert_eq!(data_lines.len(), 2);

    // Every data row must have exactly 21 tab-separated columns matching eggNOG-mapper v2.
    for line in &data_lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 21, "expected 21 columns, got {}", cols.len());
    }
    let q1_cols: Vec<&str> = data_lines[0].split('\t').collect();
    assert_eq!(q1_cols[0], "q1");
    assert_eq!(q1_cols[1], "ref2");
    assert_eq!(q1_cols[6], "P");
    assert_eq!(q1_cols[8], "katG");
    assert_eq!(q1_cols[11], "ko:K03782");
    assert_eq!(q1_cols[20], "peroxidase");

    // q3 had Citrate synthase description -> enriched with ko:K01647 from built-in dictionary.
    let q3_cols: Vec<&str> = data_lines[1].split('\t').collect();
    assert_eq!(q3_cols[0], "q3");
    assert_eq!(q3_cols[11], "ko:K01647");
    assert_eq!(q3_cols[6], "C");

    assert!(fs::read_to_string(&seed_path).unwrap().contains("q1\tref2\t"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_emapper_native_spaced_seed_search_and_determinism() {
    let dir = tmp_dir("emapper_native");
    let db_path = dir.join("ref.faa");
    let faa_path = dir.join("query.faa");
    let seq1 = "MIRMAWHSAGSYRTADGRGGGGTGNQRFAPLNSWPDNVNLDKARRLLWPVKKKYGNKVSWADLMILAGNIAYESFGLKTFGFGFGRADIWHPETDIYWGSEKEWLEPSESRYENVDDASTMENPLAAVQMGLIYVNPEGVNGNPDPLKTAQHVRETFARMAMNDEETVALTAGGHTVGKMHGAGRAENLEATPEAAGLHEAGLGWMNHTTRGVGNQTVSSGLEGAWTTNPTRWDNEYFYLLFTYEWENVK";
    let seq2 = "MKLAVIGAGVAGLAAALRLAGHEVTILEKGDRVGGRLHTDTLNGEELDFGPDVPAEDLIWQDPVPAGSKDYDLKALKAKIAAAGLSAEDMVSTAWDSARTFRGSDLRGGANGARIRLEPQRSWEGNEPERLERVLSVLEPIAESSNASVADVIVLAGNLGVEMAAKAAGHDIEVPFAPGRGDATAEWTDAESFAPLEPIHDAFRNWVKKDYTVSPEELMLDRAQLMRLTAPEMTALVGGLRAIGANHAGTK";

    fs::write(
        &db_path,
        format!(
            ">REF_KATG Catalase-peroxidase\n{}\n>REF_GLTA Citrate synthase\n{}\n",
            seq1, seq2
        ),
    )
    .unwrap();
    // Mutate a few residues in queries so spaced-seed alignment must bridge mismatches.
    let qseq1 = seq1.replacen("WPVKKKY", "WPVKKRF", 1);
    let qseq2 = seq2.replacen("RLAGHEV", "KLAGHDV", 1);
    fs::write(&faa_path, format!(">Q_1\n{}\n>Q_2\n{}\n", qseq1, qseq2)).unwrap();

    let out1 = dir.join("t1.annotations");
    let out2 = dir.join("t2.annotations");
    for (t, out) in [(1usize, &out1), (2usize, &out2)] {
        let cfg = EmapperConfig {
            faa: Some(faa_path.clone()),
            db: Some(db_path.clone()),
            output: Some(out.clone()),
            threads: t,
            ..Default::default()
        };
        let stats = execute_emapper(&cfg).unwrap();
        assert_eq!(stats.seed_orthologs_selected, 2);
        assert_eq!(stats.annotated_with_ko, 2);
    }

    let s1 = fs::read_to_string(&out1).unwrap();
    let s2 = fs::read_to_string(&out2).unwrap();
    assert_eq!(s1, s2, "threads=1 and threads=2 emapper outputs must be identical");
    assert!(s1.contains("Q_1\tREF_KATG\t"));
    assert!(s1.contains("ko:K03782"));
    assert!(s1.contains("Q_2\tREF_GLTA\t"));
    assert!(s1.contains("ko:K01647"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_fractional_completeness_partial_vs_full() {
    // Nitrogen fixation: K02588+K02586+K02591 (3-subunit complex).
    let nif = KeggExpr::parse("K02588+K02586+K02591");
    let empty: HashSet<String> = HashSet::new();
    assert!((nif.evaluate(&empty) - 0.0).abs() < 1e-9);

    let partial_nif: HashSet<String> = ["K02588", "K02586"]
        .into_iter()
        .map(String::from)
        .collect();
    assert!((nif.evaluate(&partial_nif) - (2.0 / 3.0)).abs() < 1e-9);

    let full_nif: HashSet<String> = ["K02588", "K02586", "K02591"]
        .into_iter()
        .map(String::from)
        .collect();
    assert!((nif.evaluate(&full_nif) - 1.0).abs() < 1e-9);

    // Alternative complexes: nitric oxide reduction (K04561+K02305,K15877)
    let nor = KeggExpr::parse("(K04561+K02305,K15877)");
    let half_norbc: HashSet<String> = ["K04561"].into_iter().map(String::from).collect();
    assert!((nor.evaluate(&half_norbc) - 0.5).abs() < 1e-9);
    let norz: HashSet<String> = ["K15877"].into_iter().map(String::from).collect();
    assert!((nor.evaluate(&norz) - 1.0).abs() < 1e-9);

    // Sequential steps with complex: dissimilatory sulfate reduction
    // K00958 (K00394+K00395) (K11180+K11181) -> 3 steps: sat=1.0, apr=0.5, dsr=1.0 => 2.5/3.0
    let dsr = KeggExpr::parse("K00958 (K00394+K00395) (K11180+K11181)");
    let dsr_kos: HashSet<String> = ["K00958", "K00394", "K11180", "K11181"]
        .into_iter()
        .map(String::from)
        .collect();
    assert!((dsr.evaluate(&dsr_kos) - (2.5 / 3.0)).abs() < 1e-9);
}

#[test]
fn test_kegg_decoder_catalog_size_and_full_coverage() {
    assert!(
        DECODER_PATHWAYS.len() >= 80,
        "expected >= 80 pathways, found {}",
        DECODER_PATHWAYS.len()
    );
    let mut ids = HashSet::new();
    let mut all_kos = HashSet::new();
    for pw in DECODER_PATHWAYS {
        assert!(ids.insert(pw.id), "duplicate pathway id: {}", pw.id);
        for tok in pw
            .definition
            .split(|c: char| matches!(c, ' ' | ',' | '+' | '-' | '(' | ')'))
        {
            if tok.starts_with('K') && tok.len() == 6 {
                all_kos.insert(tok.to_string());
            }
        }
    }
    let mut gmap = BTreeMap::new();
    gmap.insert("FULL_GENOME".to_string(), all_kos);
    let profs = evaluate_genomes(&gmap, 2);
    assert_eq!(profs.len(), 1);
    for (pi, &sc) in profs[0].scores.iter().enumerate() {
        assert!(
            (sc - 1.0).abs() < 1e-9,
            "pathway {} scored {} instead of 1.0 with all KOs present",
            DECODER_PATHWAYS[pi].id,
            sc
        );
    }
}

#[test]
fn test_kegg_decoder_svg_heatmap_validity() {
    let dir = tmp_dir("decoder_svg");
    let dec_in = dir.join("in.tsv");
    fs::write(
        &dec_in,
        "MAG1_g1\tK02588\nMAG1_g2\tK02586\nMAG1_g3\tK02591\nMAG1_g4\tK03704\nMAG1_g5\tK03782\n\
         MAG2_g1\tK00958\nMAG2_g2\tK00394\nMAG2_g3\tK00395\nMAG2_g4\tK11180\nMAG2_g5\tK11181\n\
         MAG3_g1\tK00845\nMAG3_g2\tK01810\nMAG3_g3\tK00850\nMAG3_g4\tK01624\nMAG3_g5\tK01803\n",
    )
    .unwrap();

    let out_tsv = dir.join("matrix.tsv");
    let out_svg = dir.join("heatmap.svg");
    let out_json = dir.join("summary.json");
    let cfg = DecoderConfig {
        input: Some(dec_in),
        output: Some(out_tsv.clone()),
        svg_out: Some(out_svg.clone()),
        json_out: Some(out_json.clone()),
        threads: 2,
        ..Default::default()
    };
    let stats = execute_kegg_decoder(&cfg).unwrap();
    assert_eq!(stats.n_genomes, 3);
    assert!(stats.svg_written);

    let svg = fs::read_to_string(&out_svg).unwrap();
    assert!(svg.starts_with("<?xml version=\"1.0\" encoding=\"UTF-8\"?>"));
    assert!(svg.contains("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    assert!(svg.trim_end().ends_with("</svg>"));
    assert!(svg.contains("<linearGradient id=\"kd_grad\""));
    assert!(svg.contains("<title>MAG1 | Nitrogen fixation (nifHDK) (Nitrogen): 100.0%"));
    assert!(svg.contains("<title>MAG2 | Dissimilatory sulfate red. (Sulfur): 100.0%"));

    let json = fs::read_to_string(&out_json).unwrap();
    assert!(json.contains("\"n_genomes\": 3"));
    assert!(json.contains("\"nitrogen_fixation\""));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_kofam_bins_transpose_and_determinism() {
    let dir = tmp_dir("decoder_kofam_bins");
    let kofam_path = dir.join("kofam.tsv");
    fs::write(
        &kofam_path,
        "#\tgene name\tKO\tthrshld\tscore\tE-value\tKO definition\n\
         *\tc1_1\tK02588\t200.0\t400.0\t1e-120\tnifH\n\
         *\tc1_2\tK02586\t200.0\t400.0\t1e-120\tnifD\n\
         \tc1_3\tK02591\t200.0\t50.0\t0.001\tnifK below threshold\n\
         *\tc2_1\tK00376\t200.0\t500.0\t1e-140\tnosZ\n",
    )
    .unwrap();
    let bins_path = dir.join("bins.tsv");
    fs::write(&bins_path, "contig_id\tbin_id\nc1\tBIN_A\nc2\tBIN_B\n").unwrap();

    let out_t1 = dir.join("t1.tsv");
    let out_t2 = dir.join("t2.tsv");
    let dec_in_out = dir.join("decoder_in.tsv");
    for (t, out) in [(1usize, &out_t1), (2usize, &out_t2)] {
        let cfg = DecoderConfig {
            kofam: Some(kofam_path.clone()),
            bins: Some(bins_path.clone()),
            output: Some(out.clone()),
            write_decoder_input: if t == 1 { Some(dec_in_out.clone()) } else { None },
            layout: MatrixLayout::PathwayRows,
            include_community: true,
            threads: t,
            ..Default::default()
        };
        execute_kegg_decoder(&cfg).unwrap();
    }

    let s1 = fs::read_to_string(&out_t1).unwrap();
    let s2 = fs::read_to_string(&out_t2).unwrap();
    assert_eq!(s1, s2);
    assert!(s1.starts_with("Function\tBIN_A\tBIN_B\tCOMMUNITY\n"));
    // BIN_A has 2/3 nifHDK (c1_3 is below threshold so excluded).
    let nif_line = s1.lines().find(|l| l.starts_with("nitrogen_fixation\t")).unwrap();
    assert_eq!(nif_line, "nitrogen_fixation\t0.6667\t0.0000\t0.6667");
    let nos_line = s1
        .lines()
        .find(|l| l.starts_with("nitrous_oxide_reduction\t"))
        .unwrap();
    assert_eq!(nos_line, "nitrous_oxide_reduction\t0.0000\t1.0000\t1.0000");

    // Verify sanitized decoder input file (underscores in MAG ID converted to hyphens).
    let din = fs::read_to_string(&dec_in_out).unwrap();
    assert!(din.contains("BIN-A_c1_1\tK02588"));
    assert!(din.contains("BIN-B_c2_1\tK00376"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gzip_transparent_reading() {
    let dir = tmp_dir("gzip_inputs");
    let ko_plain = dir.join("ko_list");
    fs::write(
        &ko_plain,
        "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n\
         K00376\t150.00\tfull\tall\t0.99\t100\t100\t500\t500\t2.0\t0.59\tnitrous-oxide reductase\n",
    )
    .unwrap();
    let tbl_plain = dir.join("hits.tbl");
    fs::write(
        &tbl_plain,
        "gene1 - K00376 - 1e-80 250.0 0.0 1e-75 245.0 0.0 1.0 1 0 0 1 1 1 1 desc\n",
    )
    .unwrap();
    let dec_plain = dir.join("dec.tsv");
    fs::write(&dec_plain, "MAG1_g1\tko:K00376\n").unwrap();

    for p in [&ko_plain, &tbl_plain, &dec_plain] {
        let st = Command::new("gzip").arg("-k").arg("-f").arg(p).status().unwrap();
        assert!(st.success(), "gzip failed on {}", p.display());
    }

    let out_kofam = dir.join("kofam_gz.tsv");
    let cfg = KofamConfig {
        ko_list: PathBuf::from(format!("{}.gz", ko_plain.display())),
        tblout: Some(PathBuf::from(format!("{}.gz", tbl_plain.display()))),
        output: Some(out_kofam.clone()),
        ..Default::default()
    };
    let ks = execute_kofam(&cfg).unwrap();
    assert_eq!(ks.significant_hits, 1);

    let out_dec = dir.join("dec_gz.tsv");
    let dcfg = DecoderConfig {
        input: Some(PathBuf::from(format!("{}.gz", dec_plain.display()))),
        output: Some(out_dec.clone()),
        ..Default::default()
    };
    let ds = execute_kegg_decoder(&dcfg).unwrap();
    assert_eq!(ds.n_genomes, 1);
    assert!(fs::read_to_string(&out_dec).unwrap().contains("1.0000"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_community_and_per_mag_dir() {
    let dir = tmp_dir("decoder_comm_permag");
    let comm_path = dir.join("community_annotations.tsv");
    fs::write(
        &comm_path,
        "protein_id\tcontig_id\tbin_id\tKO\n\
         p1\tc1\tMAG_X\tko:K03782\n\
         p2\tc1\tMAG_X\tK04564\n\
         p3\tc1\tMAG_X\tK03386\n\
         p4\tc2\tMAG_Y\tK03704,K00507\n",
    )
    .unwrap();

    let out_comm = dir.join("comm_matrix.tsv");
    let cfg = DecoderConfig {
        community_annotations: Some(comm_path),
        output: Some(out_comm.clone()),
        layout: MatrixLayout::PathwayRows,
        ..Default::default()
    };
    let st = execute_kegg_decoder(&cfg).unwrap();
    assert_eq!(st.n_genomes, 2);
    let txt = fs::read_to_string(&out_comm).unwrap();
    let ros = txt.lines().find(|l| l.starts_with("oxidative_stress_ros\t")).unwrap();
    assert_eq!(ros, "oxidative_stress_ros\t1.0000\t0.0000");
    let csp = txt.lines().find(|l| l.starts_with("cold_shock_desaturase\t")).unwrap();
    assert_eq!(csp, "cold_shock_desaturase\t0.0000\t1.0000");

    // Also test --per-mag-dir mode.
    let pm_dir = dir.join("per_mag");
    fs::create_dir_all(&pm_dir).unwrap();
    fs::write(pm_dir.join("MAG_Z.tsv"), "protein_id\tKO\ng1\tK00108\ng2\tK00130\n").unwrap();
    let out_pm = dir.join("pm_matrix.tsv");
    let cfg_pm = DecoderConfig {
        per_mag_dir: Some(pm_dir),
        output: Some(out_pm.clone()),
        layout: MatrixLayout::PathwayRows,
        ..Default::default()
    };
    execute_kegg_decoder(&cfg_pm).unwrap();
    let pm_txt = fs::read_to_string(&out_pm).unwrap();
    let bet = pm_txt
        .lines()
        .find(|l| l.starts_with("glycine_betaine_synthesis\t"))
        .unwrap();
    assert_eq!(bet, "glycine_betaine_synthesis\t1.0000");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kofam_native_plan7_real_profile_determinism() {
    let (Ok(kofam_dir), Ok(faa_env)) = (
        std::env::var("KOFAM_DB_DIR"),
        std::env::var("DANASEQ_TEST_FAA"),
    ) else {
        return;
    };
    let hmm_path = Path::new(&kofam_dir).join("profiles/K03782.hmm");
    let ko_list = Path::new(&kofam_dir).join("ko_list");
    let faa_real = Path::new(&faa_env);
    if !hmm_path.exists() || !ko_list.exists() || !faa_real.exists() {
        return;
    }

    let dir = tmp_dir("kofam_native_real");
    // Extract first 20 proteins (first protein OMGMHN_0000001 is real Catalase-peroxidase K03782!).
    let raw_faa = fs::read_to_string(faa_real).unwrap();
    let mut sub = String::new();
    let mut n_rec = 0usize;
    for line in raw_faa.lines() {
        if line.starts_with('>') {
            n_rec += 1;
            if n_rec > 20 {
                break;
            }
        }
        sub.push_str(line);
        sub.push('\n');
    }
    let sub_faa = dir.join("sub20.faa");
    fs::write(&sub_faa, sub).unwrap();

    let out1 = dir.join("t1.tsv");
    let out2 = dir.join("t2.tsv");
    for (t, out) in [(1usize, &out1), (2usize, &out2)] {
        let cfg = KofamConfig {
            ko_list: ko_list.to_path_buf(),
            faa: Some(sub_faa.clone()),
            profiles: Some(hmm_path.to_path_buf()),
            output: Some(out.clone()),
            threads: t,
            ..Default::default()
        };
        let stats = execute_kofam(&cfg).unwrap();
        assert_eq!(stats.profiles_searched, 1);
        assert!(
            stats.significant_hits >= 1,
            "expected OMGMHN_0000001 Catalase-peroxidase to pass K03782 threshold"
        );
    }

    let s1 = fs::read_to_string(&out1).unwrap();
    let s2 = fs::read_to_string(&out2).unwrap();
    assert_eq!(s1, s2, "threads=1 and threads=2 kofam outputs must be identical");
    assert!(s1.contains("*\tOMGMHN_0000001\tK03782\t"));

    let _ = fs::remove_dir_all(&dir);
}
