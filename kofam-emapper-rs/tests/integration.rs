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
    let gated = gate_hits(&raw, &ko_map, 1.0, Some(0.01), false);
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
    let gated_scaled = gate_hits(&raw, &ko_map, 0.85, Some(0.01), false);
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
    assert!(detail_txt.contains("*\tgeneA\tK00001\t200.00\t210.0\t1e-60\t\"alcohol dehydrogenase [EC:1.1.1.1]\""));
    assert!(detail_txt.contains("\n\tgeneB\tK00001\t200.00\t180.0"));
    assert!(detail_txt.contains("*\tgeneC\tK00005\t300.00\t315.0"));

    let out_mapper = dir.join("out.mapper.tsv");
    let cfg_m = KofamConfig {
        ko_list: ko_list_path.clone(),
        tblout: Some(tbl_path),
        output: Some(out_mapper.clone()),
        format: KofamFormat::Mapper,
        report_unannotated: Some(false),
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
    let dom_gated = gate_hits(&dom_raw, &ko_map, 1.0, Some(0.01), false);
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
    // ref3 in annot.tsv explicitly has KEGG_ko = `-` and must NOT be overwritten with a guessed KO.
    assert_eq!(stats.annotated_with_ko, 1);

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

    // q3 came from annot.tsv with KEGG_ko = `-`, which is preserved faithfully.
    let q3_cols: Vec<&str> = data_lines[1].split('\t').collect();
    assert_eq!(q3_cols[0], "q3");
    assert_eq!(q3_cols[11], "-");
    assert_eq!(q3_cols[7], "Citrate synthase");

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
fn test_kegg_decoder_strict_complexes_and_stepwise_completeness() {
    // Nitrogen fixation: K02588 K02586 K02591 (3 independent steps matching upstream KEGG_decoder.py).
    let nif = KeggExpr::parse("K02588 K02586 K02591");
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

    // Obligate complex: nitric oxide reduction K04561+K02305 requires BOTH subunits (strict AND).
    let nor = KeggExpr::parse("K04561+K02305");
    let half_norbc: HashSet<String> = ["K04561"].into_iter().map(String::from).collect();
    assert!((nor.evaluate(&half_norbc) - 0.0).abs() < 1e-9);
    let full_norbc: HashSet<String> = ["K04561", "K02305"].into_iter().map(String::from).collect();
    assert!((nor.evaluate(&full_norbc) - 1.0).abs() < 1e-9);

    // Sequential steps with obligate complexes: dissimilatory sulfate reduction
    // K00958 (K00394+K00395) (K11180+K11181) -> 3 steps: sat=1.0, apr=0.0 (incomplete), dsr=1.0 => 2/3
    let dsr = KeggExpr::parse("K00958 (K00394+K00395) (K11180+K11181)");
    let dsr_kos: HashSet<String> = ["K00958", "K00394", "K11180", "K11181"]
        .into_iter()
        .map(String::from)
        .collect();
    assert!((dsr.evaluate(&dsr_kos) - (2.0 / 3.0)).abs() < 1e-9);

    // Upstream KEGG_decoder.tca_cycle() parity on the 8 KOs (4 of 8 steps complete = 0.5000).
    let tca = DECODER_PATHWAYS.iter().find(|p| p.id == "TCA_cycle").unwrap();
    let tca_expr = KeggExpr::parse(tca.definition);
    let tca_8: HashSet<String> = [
        "K01647", "K01681", "K00031", "K00164", "K01902", "K00239", "K01679", "K00024",
    ]
    .into_iter()
    .map(String::from)
    .collect();
    assert!(
        (tca_expr.evaluate(&tca_8) - 0.5).abs() < 1e-9,
        "TCA_cycle must equal upstream KEGG_decoder.py (0.5)"
    );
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

#[test]
fn test_kofam_evalue_gating_order_unannotated_and_detail_tsv_format() {
    let dir = tmp_dir("kofam_spec_parity");
    let ko_list = dir.join("ko_list");
    fs::write(
        &ko_list,
        "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n\
         K00001\t100.00\tfull\tall\t0.9\t10\t10\t100\t100\t1.0\t0.5\tfirst KO \"quoted\"\n\
         K00002\t200.00\tfull\tall\t0.9\t10\t10\t100\t100\t1.0\t0.5\tsecond KO\n\
         K00004\t15.00\tfull\tall\t0.9\t10\t10\t100\t100\t1.0\t0.5\tweak threshold KO\n",
    )
    .unwrap();
    // Query order is intentionally non-lexicographic: g_z, g_unannot, g_a.
    let faa = dir.join("q.faa");
    fs::write(
        &faa,
        ">g_z\nMKTAYIAKQRQISFVKSHFSRQ\n>g_unannot\nMKLAVIGAGVAGLAAALRLAGH\n>g_a\nMIRMAWHSAGSYRTADGRGGGG\n",
    )
    .unwrap();
    // g_z hits K00001 (score 220, ratio 2.2) and K00002 (score 250, ratio 1.25): raw score order puts K00002 first.
    // g_a hits K00004 (score 19.0 >= 15.0, E = 2.7e-6): with -E 1e-6 it loses `*` but stays in detail-tsv.
    let tbl = dir.join("hits.tbl");
    fs::write(
        &tbl,
        "g_z - K00001 - 1e-50 220.0 0.0 1e-49 218.0 0.0 1.0 1 0 0 1 1 1 1 d\n\
         g_z - K00002 - 1e-60 250.0 0.0 1e-59 248.0 0.0 1.0 1 0 0 1 1 1 1 d\n\
         g_a - K00004 - 2.7e-6 19.0 0.0 2.7e-6 19.0 0.0 1.0 1 0 0 1 1 1 1 d\n",
    )
    .unwrap();

    let out_detail = dir.join("detail.tsv");
    let cfg_d = KofamConfig {
        ko_list: ko_list.clone(),
        tblout: Some(tbl.clone()),
        faa: Some(faa.clone()),
        output: Some(out_detail.clone()),
        format: KofamFormat::DetailTsv,
        max_evalue: Some(1e-6),
        ..Default::default()
    };
    execute_kofam(&cfg_d).unwrap();
    let dtxt = fs::read_to_string(&out_detail).unwrap();
    let drows: Vec<&str> = dtxt.lines().skip(2).collect();
    assert_eq!(drows.len(), 3, "non-significant row must remain in detail-tsv: {:?}", drows);
    // Query order: g_z before g_a; within g_z, K00002 (250.0) before K00001 (220.0).
    assert!(drows[0].starts_with("*\tg_z\tK00002\t200.00\t250.0\t1e-60\t\"second KO\""));
    assert!(drows[1].starts_with("*\tg_z\tK00001\t100.00\t220.0\t1e-50\t\"first KO \"\"quoted\"\"\""));
    // g_a has E = 2.7e-6 > 1e-6 -> no `*`, formatted as 2.7e-06.
    assert!(drows[2].starts_with("\tg_a\tK00004\t15.00\t19.0\t2.7e-06\t\"weak threshold KO\""));

    // Mapper-one-line defaults to reporting unannotated genes in query-FASTA order, and respects -E.
    let out_m1 = dir.join("m1.tsv");
    let cfg_m1 = KofamConfig {
        ko_list,
        tblout: Some(tbl),
        faa: Some(faa),
        output: Some(out_m1.clone()),
        format: KofamFormat::MapperOneLine,
        max_evalue: Some(1e-6),
        ..Default::default()
    };
    execute_kofam(&cfg_m1).unwrap();
    let m1txt = fs::read_to_string(&out_m1).unwrap();
    assert_eq!(m1txt, "g_z\tK00002\tK00001\ng_unannot\ng_a\n");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_emapper_builtin_no_false_positive_fabrications() {
    let dir = tmp_dir("emapper_no_fp");
    let faa = dir.join("q.faa");
    fs::write(
        &faa,
        ">q1 malate dehydrogenase (oxaloacetate-decarboxylating)\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q2 2,3-bisphosphoglycerate-independent phosphoglycerate mutase\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q3 assimilatory nitrate reductase NasA\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q4 type II NADH dehydrogenase Ndh\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q5 dihydrolipoamide acetyltransferase of PDH complex\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q6 SAT domain-containing protein\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q7 mandelate racemase enolase superfamily\nMKTAYIAKQRQISFVKSHFSRQ\n\
         >q8 succinate dehydrogenase iron-sulfur subunit SdhB\nMKTAYIAKQRQISFVKSHFSRQ\n",
    )
    .unwrap();
    let out = dir.join("out.annotations");
    let cfg = EmapperConfig {
        faa: Some(faa),
        output: Some(out.clone()),
        ..Default::default()
    };
    let stats = execute_emapper(&cfg).unwrap();
    assert_eq!(
        stats.annotated_with_ko, 0,
        "confusing/non-exact descriptions must not receive fabricated KOs"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_mapper_one_line_4plus_kos_and_per_mag_eggnog_header() {
    let dir = tmp_dir("decoder_4kos_permag");
    let m1l = dir.join("m1l.txt");
    fs::write(&m1l, "c1_1\tK00370\tK00371\tK00374\tK02567\nc1_2\tK02568\n").unwrap();
    let bins = dir.join("bins.tsv");
    fs::write(&bins, "contig_id\tbin_id\nc1\tBIN1\n").unwrap();
    let out = dir.join("mat.tsv");
    let cfg = DecoderConfig {
        kofam: Some(m1l),
        bins: Some(bins),
        output: Some(out.clone()),
        layout: MatrixLayout::PathwayRows,
        ..Default::default()
    };
    let stats = execute_kegg_decoder(&cfg).unwrap();
    assert_eq!(stats.total_ko_assignments, 5, "all 5 KOs across 4-KO mapper-one-line row must be loaded");
    let txt = fs::read_to_string(&out).unwrap();
    let nar = txt.lines().find(|l| l.starts_with("nitrate_reduction_nar\t")).unwrap();
    assert_eq!(nar, "nitrate_reduction_nar\t1.0000");
    let nap = txt.lines().find(|l| l.starts_with("nitrate_reduction_nap\t")).unwrap();
    assert_eq!(nap, "nitrate_reduction_nap\t1.0000");

    // Per-MAG directory with eggNOG `#query...KEGG_ko` header and headerless `g1\tKO` file.
    let pmd = dir.join("pmd");
    fs::create_dir_all(&pmd).unwrap();
    fs::write(
        pmd.join("MAG_EGG.tsv"),
        "## emapper-2.1\n#query\tseed\tKEGG_ko\tdesc\ng1\ts1\tko:K00376\tnosZ\n",
    )
    .unwrap();
    fs::write(pmd.join("MAG_HDRLESS.tsv"), "g1\tK00376\n").unwrap();
    let out_pm = dir.join("pm.tsv");
    let cfg_pm = DecoderConfig {
        per_mag_dir: Some(pmd),
        output: Some(out_pm.clone()),
        layout: MatrixLayout::PathwayRows,
        ..Default::default()
    };
    let st_pm = execute_kegg_decoder(&cfg_pm).unwrap();
    assert_eq!(st_pm.n_genomes, 2);
    let pm_txt = fs::read_to_string(&out_pm).unwrap();
    let nos = pm_txt.lines().find(|l| l.starts_with("nitrous_oxide_reduction\t")).unwrap();
    assert_eq!(nos, "nitrous_oxide_reduction\t1.0000\t1.0000");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_protein_db_rejects_duplicate_and_empty_ids() {
    let dir = tmp_dir("protdb_validation");
    let dup = dir.join("dup.faa");
    fs::write(&dup, ">g1\nMKTAY\n>g1\nMKLAV\n").unwrap();
    assert!(
        kofam_emapper_rs::fasta::ProteinDb::from_path(&dup).is_err(),
        "duplicate FASTA IDs must be rejected"
    );

    let unnamed = dir.join("unnamed.faa");
    fs::write(&unnamed, ">\nMKTAY\n").unwrap();
    assert!(
        kofam_emapper_rs::fasta::ProteinDb::from_path(&unnamed).is_err(),
        "unnamed FASTA records must be rejected"
    );
    let _ = fs::remove_dir_all(&dir);
}

fn write_synthetic_hmmer3_profile(name: &str, consensus: &str) -> String {
    const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let m = consensus.len();
    let mut out = String::new();
    out.push_str("HMMER3/f [3.4 | Aug 2023]\n");
    out.push_str(&format!("NAME  {name}\n"));
    out.push_str(&format!("LENG  {m}\n"));
    out.push_str("ALPH  amino\n");
    out.push_str("STATS LOCAL MSV      -9.5000  0.71000\n");
    out.push_str("STATS LOCAL VITERBI  -10.2000  0.71000\n");
    out.push_str("STATS LOCAL FORWARD  -4.0000  0.71000\n");
    out.push_str("HMM          A        C        D        E        F        G        H        I        K        L        M        N        P        Q        R        S        T        V        W        Y\n");
    out.push_str("            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n");
    out.push_str("  COMPO   2.68618  4.42225  2.77519  2.73123  3.46354  2.40513  3.72494  3.29354  2.67741  2.69355  4.24690  2.90347  2.73739  3.18146  2.89801  2.37887  2.77519  2.98518  4.58477  3.61503\n");
    out.push_str("          2.68618  4.42225  2.77519  2.73123  3.46354  2.40513  3.72494  3.29354  2.67741  2.69355  4.24690  2.90347  2.73739  3.18146  2.89801  2.37887  2.77519  2.98518  4.58477  3.61503\n");
    out.push_str("          0.01500  4.60000  5.50000  0.61958  0.77255  0.00000        *\n");
    for (idx, &ch) in consensus.as_bytes().iter().enumerate() {
        let k = idx + 1;
        out.push_str(&format!("{k:>7} "));
        for &a in AA {
            // Strong emission on consensus residue (~0.75), uniform ~0.01316 elsewhere.
            let cost = if a == ch { 0.28768 } else { 4.33060 };
            out.push_str(&format!(" {cost:7.5}"));
        }
        out.push_str(&format!("      {k} {} - - -\n", (ch as char).to_ascii_lowercase()));
        out.push_str("          2.68618  4.42225  2.77519  2.73123  3.46354  2.40513  3.72494  3.29354  2.67741  2.69355  4.24690  2.90347  2.73739  3.18146  2.89801  2.37887  2.77519  2.98518  4.58477  3.61503\n");
        if k < m {
            out.push_str("          0.01500  4.60000  5.50000  0.61958  0.77255  0.48576  0.95510\n");
        } else {
            out.push_str("          0.01500  4.60000        *  0.61958  0.77255  0.00000        *\n");
        }
    }
    out.push_str("//\n");
    out
}

#[test]
fn test_plan7_multidomain_and_biased_fusion_null2_scoring() {
    use kofam_emapper_rs::dp::{evaluate_hit_full, evaluate_hit_full_scalar, DpWorkspace};
    use kofam_emapper_rs::fasta::encode_aa;
    use kofam_emapper_rs::hmm::{parse_hmm_reader, Profile};

    let encode = |s: &str| -> Vec<u8> { s.bytes().map(encode_aa).collect() };

    let cons = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQT";
    let hmm_txt = write_synthetic_hmmer3_profile("K99901", cons);
    let models = parse_hmm_reader(hmm_txt.as_bytes()).unwrap();
    let prof = Profile::from_model(&models[0], 0);
    let mut ws = DpWorkspace::new(prof.length);

    let single = encode(cons);
    let biased_tail = "AAAAQSQQ".repeat(30);
    let fusion_biased = encode(&format!("{cons}{biased_tail}"));
    let linker = "VNPDFGHTYKLMWQRSACDEIKLNPQSTVWYFGHMRSTVNP";
    let tandem = encode(&format!("{cons}{linker}{cons}"));

    let ev_s = evaluate_hit_full(&prof, &single, 10, true, None, &mut ws);
    let ev_b = evaluate_hit_full(&prof, &fusion_biased, 10, true, None, &mut ws);
    let ev_t = evaluate_hit_full(&prof, &tandem, 10, true, None, &mut ws);

    // Verify AVX2+FMA probability-space Forward/Backward matches scalar log-space reference tightly.
    for (label, seq, fast) in [
        ("single", &single, &ev_s),
        ("biased", &fusion_biased, &ev_b),
        ("tandem", &tandem, &ev_t),
    ] {
        let ref_ev = evaluate_hit_full_scalar(&prof, seq, 10, true, None, &mut ws);
        assert_eq!(fast.env, ref_ev.env, "{label}: envelope count mismatch");
        assert!(
            (fast.raw_fwd_bits - ref_ev.raw_fwd_bits).abs() < 0.15,
            "{label}: raw_fwd drift fast={:.4} vs scalar={:.4}",
            fast.raw_fwd_bits,
            ref_ev.raw_fwd_bits
        );
        assert!(
            (fast.seq_score - ref_ev.seq_score).abs() < 0.15,
            "{label}: seq_score drift fast={:.4} vs scalar={:.4}",
            fast.seq_score,
            ref_ev.seq_score
        );
        assert!(
            (fast.dom_score - ref_ev.dom_score).abs() < 0.15,
            "{label}: dom_score drift fast={:.4} vs scalar={:.4}",
            fast.dom_score,
            ref_ev.dom_score
        );
        assert!(
            (fast.seq_bias - ref_ev.seq_bias).abs() < 0.15,
            "{label}: seq_bias drift fast={:.4} vs scalar={:.4}",
            fast.seq_bias,
            ref_ev.seq_bias
        );
    }

    assert_eq!(ev_s.env, 1);
    assert_eq!(ev_b.env, 1);
    assert!(
        (ev_b.dom_score - ev_s.dom_score).abs() < 6.0,
        "biased tail must not crush domain score: single={:.1}, fusion_biased={:.1}",
        ev_s.dom_score,
        ev_b.dom_score
    );
    assert!(
        (ev_b.seq_score - ev_b.dom_score).abs() < 3.0,
        "single-domain biased fusion seq_score ({:.1}) and dom_score ({:.1}) must agree closely",
        ev_b.seq_score,
        ev_b.dom_score
    );
    assert_eq!(ev_t.env, 2, "tandem two-copy protein must resolve 2 envelopes");
    assert!(
        (ev_t.dom_score - ev_s.dom_score).abs() < 6.0,
        "tandem single-domain score ({:.1}) must match isolated domain ({:.1})",
        ev_t.dom_score,
        ev_s.dom_score
    );
    assert!(
        ev_t.seq_score > 1.75 * ev_s.dom_score,
        "tandem full-sequence score ({:.1}) must accumulate both domains (~2x {:.1})",
        ev_t.seq_score,
        ev_s.dom_score
    );
}

#[test]
fn test_kofam_external_hmmsearch_dir_hal_and_hmm_parity() {
    // Run only when both hmmbuild and hmmsearch are available on PATH.
    let have_tools = Command::new("hmmbuild").arg("-h").output().is_ok()
        && Command::new("hmmsearch").arg("-h").output().is_ok();
    if !have_tools {
        return;
    }

    let dir = tmp_dir("kofam_ext_parity");
    let cons_a = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTKLVNPDYFTEMIGRSWQC";
    let cons_b = "GVFDEKLMRNPQSTVWYAICFHQKDGLVREPNTYWMACSQFHDKILVNPRSTEGYMWCAQFHNKLVDPRTEYISWMCGQFHKLNDRTEVPACWYMIFG";

    let build_hmm = |name: &str, cons: &str| -> PathBuf {
        let msa = dir.join(format!("{name}.msa"));
        let mut s = String::new();
        let bytes = cons.as_bytes();
        let aa = b"ACDEFGHIKLMNPQRSTVWY";
        for i in 0..10usize {
            let mut row = bytes.to_vec();
            for j in (i..row.len()).step_by(9) {
                row[j] = aa[(j * 7 + i * 3) % aa.len()];
            }
            s.push_str(&format!(">{name}_{i}\n{}\n", std::str::from_utf8(&row).unwrap()));
        }
        fs::write(&msa, s).unwrap();
        let hmm = dir.join(format!("{name}.hmm"));
        let st = Command::new("hmmbuild")
            .args(["--amino", "-n", name])
            .arg(&hmm)
            .arg(&msa)
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null())
            .status()
            .unwrap();
        assert!(st.success());
        hmm
    };

    let hmm_a = build_hmm("K00001", cons_a);
    let hmm_b = build_hmm("K00002", cons_b);
    let pdir = dir.join("profiles");
    fs::create_dir_all(&pdir).unwrap();
    fs::copy(&hmm_a, pdir.join("K00001.hmm")).unwrap();
    fs::copy(&hmm_b, pdir.join("K00002.hmm")).unwrap();
    let hal = pdir.join("prokaryote.hal");
    fs::write(&hal, "K00001.hmm\nK00002.hmm\n").unwrap();

    let faa = dir.join("query.faa");
    let biased = "AAAAQSQQ".repeat(25);
    let linker = "VNPDFGHTYKLMWQRSACDEIKLNPQSTVWYFGHMRST";
    fs::write(
        &faa,
        format!(
            ">g_single\n{cons_a}\n>g_biased\n{cons_a}{biased}{cons_b}\n>g_tandem\n{cons_a}{linker}{cons_a}\n>g_none\n{}\n",
            "ACDEFGHIKLMNPQRSTVWY".repeat(6)
        ),
    )
    .unwrap();

    let ko_list = dir.join("ko_list");
    fs::write(
        &ko_list,
        "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre_pos\tdefinition\n\
         K00001\t80.00\tdomain\ttrim\t0.9\t10\t10\t100\t100\t2.0\t0.5\talpha enzyme\n\
         K00002\t80.00\tfull\ttrim\t0.9\t10\t10\t100\t100\t2.0\t0.5\tbeta enzyme\n",
    )
    .unwrap();

    // External hmmsearch via directory and .hal must succeed and match identically.
    let out_dir = dir.join("ext_dir.tsv");
    let out_hal = dir.join("ext_hal.tsv");
    let out_native = dir.join("native.tsv");
    for (prof_arg, out_arg, bin) in [
        (&pdir, &out_dir, Some(PathBuf::from("hmmsearch"))),
        (&hal, &out_hal, Some(PathBuf::from("hmmsearch"))),
        (&hal, &out_native, None),
    ] {
        let cfg = KofamConfig {
            ko_list: ko_list.clone(),
            faa: Some(faa.clone()),
            profiles: Some(prof_arg.clone()),
            hmmscan_bin: bin,
            output: Some(out_arg.clone()),
            format: KofamFormat::DetailTsv,
            max_evalue: Some(1e-6),
            ..Default::default()
        };
        execute_kofam(&cfg).unwrap();
    }

    let txt_dir = fs::read_to_string(&out_dir).unwrap();
    let txt_hal = fs::read_to_string(&out_hal).unwrap();
    let txt_nat = fs::read_to_string(&out_native).unwrap();
    assert_eq!(txt_dir, txt_hal, "external hmmsearch on dir and .hal must match");
    assert!(txt_dir.starts_with("#\tgene name\tKO\tthrshld\tscore\tE-value\t\"KO definition\"\n"));

    let parse_sig_scores = |txt: &str| -> BTreeMap<(String, String), f64> {
        txt.lines()
            .filter(|l| l.starts_with("*\t"))
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                ((c[1].to_string(), c[2].to_string()), c[4].parse::<f64>().unwrap())
            })
            .collect()
    };
    let ext_scores = parse_sig_scores(&txt_hal);
    let nat_scores = parse_sig_scores(&txt_nat);
    assert_eq!(ext_scores.len(), 4);
    assert_eq!(nat_scores.len(), 4);
    for (key, up_sc) in &ext_scores {
        let rs_sc = nat_scores.get(key).copied().expect("native hit missing");
        assert!(
            (rs_sc - up_sc).abs() <= 6.0,
            "native vs hmmsearch score drift for {key:?}: native={rs_sc:.1}, hmmsearch={up_sc:.1}"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kofam_significant_only_agrees_with_default_mapper_on_duplicate_pair() {
    let dir = tmp_dir("kofam_sig_only_parity");
    let ko_list = dir.join("ko_list");
    let tblout = dir.join("hits.tbl");
    let out_default = dir.join("default.tsv");
    let out_sig_only = dir.join("sig_only.tsv");

    fs::write(
        &ko_list,
        "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre_pos\tdefinition\n\
         K90001\t1.00\tfull\tall\t0.99\t10\t10\t100\t100\t2.0\t0.5\tsynthetic test KO\n",
    )
    .unwrap();
    // Same (rowA, K90001) pair with one high-score failing E-value and one passing row.
    fs::write(
        &tblout,
        "rowA - K90001 - 1.0 20.0 0.0 1.0 20.0 0.0 1.0 1 0 0 1 1 1 1 desc\n\
         rowA - K90001 - 0.01 5.0 0.0 0.01 5.0 0.0 1.0 1 0 0 1 1 1 1 desc\n",
    )
    .unwrap();

    let stats_default = execute_kofam(&KofamConfig {
        ko_list: ko_list.clone(),
        tblout: Some(tblout.clone()),
        output: Some(out_default.clone()),
        format: KofamFormat::Mapper,
        max_evalue: Some(0.1),
        significant_only: false,
        ..Default::default()
    })
    .unwrap();

    let stats_sig_only = execute_kofam(&KofamConfig {
        ko_list,
        tblout: Some(tblout),
        output: Some(out_sig_only.clone()),
        format: KofamFormat::Mapper,
        max_evalue: Some(0.1),
        significant_only: true,
        ..Default::default()
    })
    .unwrap();

    assert_eq!(stats_default.significant_hits, 1);
    assert_eq!(stats_sig_only.significant_hits, 1);
    assert_eq!(
        fs::read_to_string(&out_default).unwrap(),
        "rowA\tK90001\n"
    );
    assert_eq!(
        fs::read_to_string(&out_sig_only).unwrap(),
        "rowA\tK90001\n"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_per_mag_dir_respects_kofam_markers_and_headerless_gene_col() {
    let dir = tmp_dir("decoder_per_mag_schemas");
    let detail_dir = dir.join("detaildir");
    fs::create_dir_all(&detail_dir).unwrap();
    fs::write(
        detail_dir.join("X.tsv"),
        "#\tgene name\tKO\tthrshld\tscore\tE-value\t\"KO definition\"\n\
         #\t---------\t------\t-------\t------\t---------\t-------------\n\
         \trowB\tK90001\t100.00\t50.0\t0.1\t\"unmarked\"\n\
         *\trowC\tK90002\t100.00\t200.0\t1e-50\t\"starred\"\n",
    )
    .unwrap();

    let via_dir = dir.join("via_dir.tsv");
    let mat_out = dir.join("mat.tsv");
    let stats = execute_kegg_decoder(&DecoderConfig {
        per_mag_dir: Some(detail_dir),
        output: Some(mat_out),
        write_decoder_input: Some(via_dir.clone()),
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(stats.total_ko_assignments, 1);
    let exported = fs::read_to_string(&via_dir).unwrap();
    assert_eq!(exported, "X_rowC\tK90002\n");

    let mapper_dir = dir.join("mapperdir");
    fs::create_dir_all(&mapper_dir).unwrap();
    fs::write(mapper_dir.join("MAG_1.tsv"), "K90111\tK90001\n").unwrap();
    let mapper_export = dir.join("mapper_export.tsv");
    let mapper_stats = execute_kegg_decoder(&DecoderConfig {
        per_mag_dir: Some(mapper_dir),
        output: Some(dir.join("mat2.tsv")),
        write_decoder_input: Some(mapper_export.clone()),
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(mapper_stats.total_ko_assignments, 1);
    assert_eq!(
        fs::read_to_string(&mapper_export).unwrap(),
        "MAG-1_K90111\tK90001\n"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_community_annotations_supports_ko_ids_and_rejects_missing_ko_col() {
    let dir = tmp_dir("decoder_comm_ko_ids");
    let direct = dir.join("direct.tsv");
    fs::write(
        &direct,
        "gene_id\tcontig_id\tko_ids\tcog\tpfam\tcazy\tec\tproduct\tsource\tbin_id\n\
         g1\tctg1\tK00376\t\t\t\t\tnosZ\tkofamscan\tZ\n",
    )
    .unwrap();

    let out = dir.join("matrix.tsv");
    let stats = execute_kegg_decoder(&DecoderConfig {
        community_annotations: Some(direct),
        output: Some(out.clone()),
        threads: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(stats.n_genomes, 1);
    assert_eq!(stats.total_ko_assignments, 1);
    let mat = fs::read_to_string(&out).unwrap();
    assert!(mat.lines().any(|l| l.starts_with("Z\t")));

    let bad = dir.join("bad.tsv");
    fs::write(&bad, "gene_id\tbin_id\tother_col\ng1\tZ\tK00376\n").unwrap();
    let err = execute_kegg_decoder(&DecoderConfig {
        community_annotations: Some(bad),
        output: Some(dir.join("bad_out.tsv")),
        threads: 1,
        ..Default::default()
    })
    .unwrap_err();
    assert!(err.contains("KO column"), "unexpected error: {err}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_kegg_decoder_write_decoder_input_rejects_sanitization_collisions() {
    let dir = tmp_dir("decoder_sanitize_collision");
    let pmd = dir.join("m");
    fs::create_dir_all(&pmd).unwrap();
    fs::write(pmd.join("MAG_1.tsv"), "g1\tK90001\n").unwrap();
    fs::write(pmd.join("MAG-1.tsv"), "g2\tK90002\n").unwrap();

    let dec_out = dir.join("sanitized.tsv");
    let err = execute_kegg_decoder(&DecoderConfig {
        per_mag_dir: Some(pmd),
        output: Some(dir.join("mat.tsv")),
        write_decoder_input: Some(dec_out.clone()),
        threads: 1,
        ..Default::default()
    })
    .unwrap_err();
    assert!(err.contains("collide"), "unexpected error: {err}");
    assert!(
        !dec_out.exists(),
        "colliding --write-decoder-input must fail before creating output file"
    );

    let _ = fs::remove_dir_all(&dir);
}
