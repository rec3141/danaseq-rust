//! `keggpath-rs`: zero-dependency Rust replacement for danaSeq's post-search
//! metabolic annotation, bin mapping, KEGG module/decoder evaluation, MinPath
//! parsimony pathway reconstruction, and EcoSSDB ecosystem-service scoring stack.

mod ecossdb;
mod io;
mod kegg_db;
mod kegg_expr;
mod map_bins;
mod merge;
mod minpath;
mod modules;

use std::env;

fn print_top_help() {
    eprintln!(
        "keggpath-rs {} — zero-dependency metabolic annotation & pathway reconstruction suite\n\
         \n\
         Usage: keggpath-rs <SUBCOMMAND> [OPTIONS]\n\
         \n\
         Subcommands:\n\
           merge      Merge KOfamScan, eggNOG-mapper, dbCAN, Bakta/Prokka TSV, and GFF3 annotations\n\
           map-bins   Map merged gene annotations + contig2bin + optional gene depths to MAGs\n\
           modules    Evaluate KEGG module Boolean definitions + KEGG-Decoder matrix per MAG\n\
           minpath    MinPath parsimony pathway reconstruction (exact set-cover solver)\n\
           ecossdb    Map annotations to EcoSSDB trait tables and score MAG/community traits\n\
         \n\
         Run `keggpath-rs <SUBCOMMAND> --help` for subcommand-specific options.",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_top_help();
        std::process::exit(1);
    }

    let sub = args[1].as_str();
    let rest = &args[2..];

    let result: Result<(), String> = match sub {
        "merge" => merge::parse_merge_args(rest).and_then(|c| merge::run_merge(&c).map(|_| ())),
        "map-bins" => {
            map_bins::parse_map_bins_args(rest).and_then(|c| map_bins::run_map_bins(&c).map(|_| ()))
        }
        "modules" => {
            modules::parse_modules_args(rest).and_then(|c| modules::run_modules(&c).map(|_| ()))
        }
        "minpath" => {
            minpath::parse_minpath_args(rest).and_then(|c| minpath::run_minpath(&c).map(|_| ()))
        }
        "ecossdb" => {
            ecossdb::parse_ecossdb_args(rest).and_then(|c| ecossdb::run_ecossdb(&c).map(|_| ()))
        }
        "-h" | "--help" | "help" => {
            print_top_help();
            Ok(())
        }
        "-V" | "--version" => {
            println!("keggpath-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        other => Err(format!("Unknown subcommand '{other}'. Run --help for usage.")),
    };

    if let Err(e) = result {
        eprintln!("[ERROR] {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kegg_db::DECODER_FUNCTIONS;
    use crate::kegg_expr::{ComplexMode, KeggExpr, KoSet};
    use crate::minpath::{solve_minpath_for_kos, PathwayDef};
    use std::fs;
    use std::io::Write;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn ko_set(items: &[&str]) -> KoSet {
        let mut s = KoSet::new();
        for &k in items {
            s.insert(k);
        }
        s
    }

    fn temp_dir(tag: &str) -> PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("keggpath_rs_test_{tag}_{nanos}"));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_decoder_functions_parse_and_missing_modules_errors() {
        for f in DECODER_FUNCTIONS {
            let expr = KeggExpr::parse(f.definition)
                .unwrap_or_else(|e| panic!("Failed to parse decoder {}: {}", f.name, e));
            let empty = KoSet::new();
            assert_eq!(expr.evaluate(&empty, ComplexMode::Strict).completeness, 0.0);
        }
        if std::env::var_os("KEGG_MODULES_PATH").is_none() {
            let err = modules::load_module_definitions(None, false).unwrap_err();
            assert!(err.contains("--modules"), "unexpected error: {err}");
            assert!(err.contains("KEGG_MODULES_PATH"), "unexpected error: {err}");
        }
        if std::env::var_os("KEGG_PATHWAYS_PATH").is_none() {
            let err = minpath::load_pathway_graph(None).unwrap_err();
            assert!(err.contains("--pathway-map"), "unexpected error: {err}");
            assert!(err.contains("KEGG_PATHWAYS_PATH"), "unexpected error: {err}");
        }
    }

    #[test]
    fn test_kegg_expr_nested_alternative_paths() {
        // Synthetic TEST_M01 with nested 2-step vs 1-step bypass: ((K90006,K90007) K90008,K90009)
        let def = "(K90001,K90002) K90003 K90004 K90005 \
                   ((K90006,K90007) K90008,K90009) \
                   (K90010,K90011) K90012";
        let expr = KeggExpr::parse(def).unwrap();

        // 8-step branch using K90006 + K90008.
        let kos_branch_a = ko_set(&[
            "K90001", "K90003", "K90004", "K90005", "K90006", "K90008", "K90010", "K90012",
        ]);
        let ev1 = expr.evaluate(&kos_branch_a, ComplexMode::Strict);
        assert_eq!(ev1.total_steps, 8);
        assert!((ev1.steps_present - 8.0).abs() < 1e-9);
        assert!((ev1.completeness - 1.0).abs() < 1e-9);

        // 7-step bypass branch using K90009.
        let kos_bypass = ko_set(&[
            "K90002", "K90003", "K90004", "K90005", "K90009", "K90011", "K90012",
        ]);
        let ev2 = expr.evaluate(&kos_bypass, ComplexMode::Strict);
        assert_eq!(ev2.total_steps, 7);
        assert!((ev2.steps_present - 7.0).abs() < 1e-9);
        assert!((ev2.completeness - 1.0).abs() < 1e-9);

        // Partial path: 4 fixed + 2-step branch => 6/8 = 0.750 beats 4/7 = 0.571.
        let kos_partial = ko_set(&["K90001", "K90003", "K90004", "K90005", "K90006", "K90008"]);
        let ev3 = expr.evaluate(&kos_partial, ComplexMode::Strict);
        assert_eq!(ev3.total_steps, 8);
        assert!((ev3.completeness - 0.75).abs() < 1e-9);
    }

    #[test]
    fn test_kegg_expr_obligate_and_optional_subunits() {
        // Synthetic TEST_M02 with obligate '+' and optional '-' subunits.
        let def = "K90101 (K90102,K90103) (K90104,K90105) \
                   (K90106+K90107+K90108,K90109+K90110-K90111-K90112)";
        let expr = KeggExpr::parse(def).unwrap();

        // Missing optional K90111 and K90112 must NOT penalize completeness.
        let kos_minimal = ko_set(&["K90101", "K90102", "K90104", "K90109", "K90110"]);
        let ev = expr.evaluate(&kos_minimal, ComplexMode::Strict);
        assert_eq!(ev.total_steps, 4);
        assert!((ev.completeness - 1.0).abs() < 1e-9);

        // Missing obligate K90110 fails step 4 in strict mode (3/4 = 0.75).
        let kos_missing_req = ko_set(&["K90101", "K90102", "K90104", "K90109", "K90112"]);
        let ev_strict = expr.evaluate(&kos_missing_req, ComplexMode::Strict);
        assert!((ev_strict.completeness - 0.75).abs() < 1e-9);

        // In fractional mode, 1/2 required subunits gives (3 + 0.5)/4 = 0.875.
        let ev_frac = expr.evaluate(&kos_missing_req, ComplexMode::Fractional);
        assert!((ev_frac.completeness - 0.875).abs() < 1e-9);
    }

    #[test]
    fn test_kegg_expr_complex_steps_and_strict_mode() {
        let test_m03 = KeggExpr::parse(
            "(K90201+K90202+K90203,K90204+K90205) (K90206,K90207) (K90208+K90209,K90210) K90211",
        )
        .unwrap();
        let kos_full = ko_set(&["K90204", "K90205", "K90207", "K90210", "K90211"]);
        assert!((test_m03.evaluate(&kos_full, ComplexMode::Strict).completeness - 1.0).abs() < 1e-9);

        // Missing obligate K90203 in first alternative => step 1 incomplete => 3/4 = 0.75.
        let kos_partial = ko_set(&["K90201", "K90202", "K90206", "K90208", "K90209", "K90211"]);
        assert!(
            (test_m03
                .evaluate(&kos_partial, ComplexMode::Strict)
                .completeness
                - 0.75)
                .abs()
                < 1e-9
        );

        let test_m04 = KeggExpr::parse("K90301 (K90302+K90303) (K90304+K90305)").unwrap();
        let kos_m04_full = ko_set(&["K90301", "K90302", "K90303", "K90304", "K90305"]);
        assert!((test_m04.evaluate(&kos_m04_full, ComplexMode::Strict).completeness - 1.0).abs() < 1e-9);

        let kos_m04_partial = ko_set(&["K90301", "K90302", "K90304", "K90305"]);
        assert!(
            (test_m04
                .evaluate(&kos_m04_partial, ComplexMode::Strict)
                .completeness
                - (2.0 / 3.0))
                .abs()
                < 1e-9
        );
    }

    #[test]
    fn test_kegg_expr_multiline_and_gap() {
        let multiline = "K90401+K90402,K90403+K90404\nK90405,K90406\n(K90407,--)";
        let expr = KeggExpr::parse(multiline).unwrap();
        let kos = ko_set(&["K90403", "K90404", "K90405"]);
        // Gap '--' must NOT satisfy step 3 -> 2/3.
        let ev = expr.evaluate(&kos, ComplexMode::Strict);
        assert_eq!(ev.total_steps, 3);
        assert!((ev.completeness - (2.0 / 3.0)).abs() < 1e-9);
    }

    #[test]
    fn test_minpath_eliminates_promiscuous_decoy_pathway() {
        // Two true pathways P1 & P2, plus a decoy pathway P3 that shares only promiscuous KOs
        // K00001 (from P1) and K00006 (from P2) along with unobserved KOs K00010..K00012.
        let pathways = vec![
            PathwayDef {
                id: "map_true_1".to_string(),
                name: "True Pathway 1".to_string(),
                families: vec!["K00001", "K00002", "K00003", "K00004", "K00005"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
            PathwayDef {
                id: "map_true_2".to_string(),
                name: "True Pathway 2".to_string(),
                families: vec!["K00006", "K00007", "K00008", "K00009"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
            PathwayDef {
                id: "map_decoy".to_string(),
                name: "Promiscuous Decoy Pathway".to_string(),
                families: vec!["K00001", "K00006", "K00010", "K00011", "K00012"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
        ];

        let obs = ko_set(&[
            "K00001", "K00002", "K00003", "K00004", "K00005", "K00006", "K00007", "K00008",
            "K00009",
        ]);
        let res = solve_minpath_for_kos(&obs, &pathways, 10_000);
        assert_eq!(res.len(), 3);

        let by_id: std::collections::HashMap<&str, &minpath::PathwayResult> =
            res.iter().map(|r| (r.pathway_id.as_str(), r)).collect();
        assert!(by_id["map_true_1"].naive && by_id["map_true_1"].minpath);
        assert!(by_id["map_true_2"].naive && by_id["map_true_2"].minpath);
        assert!(by_id["map_decoy"].naive && !by_id["map_decoy"].minpath);
    }

    #[test]
    fn test_minpath_exact_bnb_beats_greedy_trap() {
        // Classic greedy set-cover trap:
        // Universe = {K00001..K00006}.
        // Greedy decoy covers 4 items: {K00001, K00002, K00004, K00005} (forces 2 extra sets => size 3).
        // Exact optimum uses 2 disjoint pathways: A = {K00001,K00002,K00003}, B = {K00004,K00005,K00006} (size 2).
        // Add extra overlap pathways so no family has degree 1 (forces BnB, bypassing Rule 1).
        let pathways = vec![
            PathwayDef {
                id: "map_A".into(),
                name: "True A".into(),
                families: vec!["K00001", "K00002", "K00003"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
            PathwayDef {
                id: "map_B".into(),
                name: "True B".into(),
                families: vec!["K00004", "K00005", "K00006"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
            PathwayDef {
                id: "map_greedy_trap".into(),
                name: "Greedy Trap".into(),
                families: vec!["K00001", "K00002", "K00004", "K00005", "K00099", "K00098"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
            PathwayDef {
                id: "map_alt_1".into(),
                name: "Alt 1".into(),
                families: vec!["K00003", "K00004", "K00097"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
            PathwayDef {
                id: "map_alt_2".into(),
                name: "Alt 2".into(),
                families: vec!["K00001", "K00006", "K00096"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
            },
        ];

        let obs = ko_set(&["K00001", "K00002", "K00003", "K00004", "K00005", "K00006"]);
        let res = solve_minpath_for_kos(&obs, &pathways, 10_000);
        let chosen: Vec<&str> = res
            .iter()
            .filter(|r| r.minpath)
            .map(|r| r.pathway_id.as_str())
            .collect();
        assert_eq!(chosen.len(), 2, "Expected exact cover of size 2, got {:?}", chosen);
        assert!(chosen.contains(&"map_A"));
        assert!(chosen.contains(&"map_B"));
    }

    #[test]
    fn test_merge_and_map_bins_join_integrity() {
        let dir = temp_dir("merge_map");
        let kofam = dir.join("kofam.tsv");
        let emapper = dir.join("emapper.tsv");
        let dbcan = dir.join("dbcan.txt");
        let bakta = dir.join("bakta.tsv");
        let c2b = dir.join("contig2bin.tsv");
        let depths = dir.join("gene_depths.tsv");
        let merged = dir.join("merged.tsv");
        let per_mag = dir.join("per_mag");
        let community = dir.join("community.tsv");
        let summary = dir.join("summary.tsv");

        fs::write(
            &kofam,
            "# gene\tKO\tthrshld\tscore\tE-value\tKO definition\n\
             *\tG_0001\tK00844\t100.0\t250.0\t1e-50\thexokinase\n\
             \tG_0002\tK99999\t100.0\t50.0\t0.1\tbelow threshold\n",
        )
        .unwrap();

        let mut em_row = vec!["-"; 21];
        em_row[0] = "G_0002";
        em_row[6] = "G";
        em_row[7] = "glucose-6-phosphate isomerase";
        em_row[10] = "5.3.1.9";
        em_row[11] = "ko:K01810";
        em_row[20] = "PGI";
        fs::write(&emapper, format!("#query\n{}\n", em_row.join("\t"))).unwrap();

        fs::write(
            &dbcan,
            "Gene ID\tHMMER\tdbCAN_sub\tDIAMOND\t#ofTools\n\
             G_0001\tGH13\tGH13_20\t-\t2\n\
             G_0002\tGT2\t-\t-\t1\n",
        )
        .unwrap();

        fs::write(
            &bakta,
            "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n\
             ctg1\tcds\t1\t900\t+\tG_0001\thxk\tHexokinase\tPFAM:PF00349.24\n\
             ctg1\tcds\t1000\t2000\t+\tG_0002\tpgi\tGPI\t\n\
             ctg2\tcds\t1\t500\t-\tG_0003\t\thypothetical protein\t\n",
        )
        .unwrap();

        fs::write(&c2b, "ctg1\tbin_A\nctg1\tbin_B\n").unwrap();
        fs::write(
            &depths,
            "locus_tag\tcontig\tstart\tend\tmean_depth\n\
             G_0001\tctg1\t1\t900\t12.5\n\
             G_0002\tctg1\t1000\t2000\t17.5\n\
             G_0003\tctg2\t1\t500\t2.0\n",
        )
        .unwrap();

        let m_cfg = merge::MergeArgs {
            kofamscan: Some(kofam.to_string_lossy().into_owned()),
            emapper: Some(emapper.to_string_lossy().into_owned()),
            dbcan: Some(dbcan.to_string_lossy().into_owned()),
            bakta: Some(bakta.to_string_lossy().into_owned()),
            gff: None,
            output: merged.to_string_lossy().into_owned(),
            schema: merge::MergeSchema::Unified,
            dbcan_min_tools: 2,
            kofam_all: false,
        };
        let n_merged = merge::run_merge(&m_cfg).unwrap();
        assert_eq!(n_merged, 3);

        let merged_txt = fs::read_to_string(&merged).unwrap();
        assert!(merged_txt.contains("G_0001\tctg1\tK00844\t\tPF00349\tGH13,GH13_20\t\tHexokinase\tkofamscan,dbcan,bakta"));
        assert!(merged_txt.contains("G_0002\tctg1\tK01810\tG\tPGI\t\t5.3.1.9\tglucose-6-phosphate isomerase\temapper,bakta"));

        let mb_cfg = map_bins::MapBinsArgs {
            annotations: merged.to_string_lossy().into_owned(),
            contig2bin: vec![c2b.to_string_lossy().into_owned()],
            gff: None,
            depths: Some(depths.to_string_lossy().into_owned()),
            outdir: per_mag.to_string_lossy().into_owned(),
            community: Some(community.to_string_lossy().into_owned()),
            summary: Some(summary.to_string_lossy().into_owned()),
            cazy_matrix: None,
            ko_table: None,
            threads: 2,
        };
        let stats = map_bins::run_map_bins(&mb_cfg).unwrap();
        assert_eq!(stats.total_genes, 3);
        assert_eq!(stats.n_bins, 2);
        assert_eq!(stats.binned_assignments, 4); // 2 genes x 2 bins
        assert_eq!(stats.unbinned_genes, 1);

        let sum_txt = fs::read_to_string(&summary).unwrap();
        assert!(sum_txt.contains("bin_A\t1\t2\t2\t2\t1\t2\t1\t15.000\tK00844,K01810\tGH13:1,GH13_20:1"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_ecossdb_scoring_and_completeness() {
        let dir = temp_dir("ecossdb");
        let annot = dir.join("annot.tsv");
        let traits = dir.join("traits.tsv");
        let c2b = dir.join("c2b.tsv");
        let outdir = dir.join("out");

        fs::write(
            &annot,
            "protein_id\tcontig_id\tKO\tPFAMs\tCAZy\n\
             p1\tctg1\tK00370\t\t\n\
             p2\tctg1\tK00368\t\t\n\
             p3\tctg2\tK00399\t\t\n\
             p4\tctg2\t\tPF00384.20\tGH13\n",
        )
        .unwrap();

        fs::write(
            &traits,
            "es_code\tes_name\tgene_id\tgene_id_type\tconfidence\tevidence_source\tfunctional_role\tpathway_context\n\
             2.2.5.1\tNitrogen cycling\tK00370\tKO\t0.90\ttest\tproducer\tstep_nitrate\n\
             2.2.5.1\tNitrogen cycling\tK00368\tKO\t0.80\ttest\tproducer\tstep_nitrite\n\
             2.2.5.1\tNitrogen cycling\tK00376\tKO\t0.95\ttest\tproducer\tstep_n2o\n\
             2.2.6.1\tClimate regulation\tK00399\tKO\t1.00\ttest\tinhibitor\tmethanogenesis\n\
             2.2.4.1\tCarbon decomposition\tGH13\tCAZy\t0.70\ttest\ttransformer\t\n",
        )
        .unwrap();

        fs::write(&c2b, "ctg1\tMAG_1\nctg2\tMAG_2\n").unwrap();

        let cfg = ecossdb::EcossdbArgs {
            annotations: annot.to_string_lossy().into_owned(),
            traits: traits.to_string_lossy().into_owned(),
            contig2bin: Some(c2b.to_string_lossy().into_owned()),
            outdir: Some(outdir.to_string_lossy().into_owned()),
            ..Default::default()
        };
        let stats = ecossdb::run_ecossdb(&cfg).unwrap();
        assert_eq!(stats.total_proteins, 4);
        assert_eq!(stats.mapped_proteins, 4);
        assert_eq!(stats.n_mags_scored, 2);

        let scores = fs::read_to_string(outdir.join("es_scores.tsv")).unwrap();
        // MAG_1 has 2 of 3 nitrogen steps (0.667), raw_score = (0.90 + 0.80)/2 = 0.8500, weighted = 0.85 * 2/3 = 0.5667.
        assert!(scores.contains("MAG_1\t2.2.5.1\tNitrogen cycling\t2\t0.5667\t0.8500\t0.667"));
        // MAG_2 has inhibitor K00399 (1.0 * -0.5 = -0.5000, completeness 1.000).
        assert!(scores.contains("MAG_2\t2.2.6.1\tClimate regulation\t1\t-0.5000\t-0.5000\t1.000"));
        // MAG_2 has transformer GH13 (0.70 * 0.7 = 0.4900, completeness 1.000).
        assert!(scores.contains("MAG_2\t2.2.4.1\tCarbon decomposition\t1\t0.4900\t0.4900\t1.000"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_gzip_roundtrip_and_external_module_definitions() {
        let dir = temp_dir("gz_ext_mods");
        let ko_gz = dir.join("mag_kos.tsv.gz");
        let defs_tsv = dir.join("custom_defs.tsv");
        let mod_out = dir.join("kegg_modules.tsv");
        let dec_out = dir.join("kegg_decoder_matrix.tsv");

        {
            let mut w = io::open_writer(&ko_gz.to_string_lossy()).unwrap();
            w.write_all(
                b"MAG_1\tK90501\n\
                  MAG_1\tK90502\n\
                  MAG_1\tK90503\n\
                  MAG_1\tK90504\n\
                  MAG_1\tK90505\n\
                  MAG_2\tK90501\n\
                  MAG_2\tK90502\n",
            )
            .unwrap();
            w.finish().unwrap();
        }

        fs::write(
            &defs_tsv,
            "module_id\tname\tcategory\tdefinition\n\
             TEST_M01\tSynthetic three-step module\tTest\tK90501 (K90502+K90503) (K90504+K90505)\n",
        )
        .unwrap();

        let cfg = modules::ModulesArgs {
            input: ko_gz.to_string_lossy().into_owned(),
            input_format: modules::PairInputMode::MagKo,
            output: mod_out.to_string_lossy().into_owned(),
            long_out: None,
            decoder_out: Some(dec_out.to_string_lossy().into_owned()),
            definitions: Some(defs_tsv.to_string_lossy().into_owned()),
            complex_mode: ComplexMode::Strict,
            compat_danaseq: false,
            threads: 2,
        };
        let (n_mags, n_mods) = modules::run_modules(&cfg).unwrap();
        assert_eq!(n_mags, 2);
        assert_eq!(n_mods, 1);

        let mod_txt = fs::read_to_string(&mod_out).unwrap();
        assert!(mod_txt.contains("MAG_1\t1.000"));
        assert!(mod_txt.contains("MAG_2\t0.333"));

        let dec_txt = fs::read_to_string(&dec_out).unwrap();
        assert!(dec_txt.starts_with("Function\t"));
        assert!(dec_txt.contains("MAG_1\t"));

        // Also verify JSON module definitions loader.
        let defs_json = dir.join("custom_defs.json");
        fs::write(
            &defs_json,
            "[{\"id\": \"TEST_M02\", \"name\": \"Synthetic JSON\", \"category\": \"Test\", \"definition\": \"K90501 K90502\"}]",
        )
        .unwrap();
        let json_mods = modules::load_module_definitions(Some(&defs_json.to_string_lossy()), false).unwrap();
        assert_eq!(json_mods.len(), 1);
        assert_eq!(json_mods[0].id, "TEST_M02");

        let mut collected = std::collections::HashSet::new();
        KeggExpr::parse("K90501 (K90502+K90503) -K99999")
            .unwrap()
            .collect_kos(&mut collected);
        assert_eq!(collected.len(), 4);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_kegg_flat_file_parser_and_complex_nesting() {
        let dir = temp_dir("kegg_flat");
        let flat = dir.join("modules.kegg");
        fs::write(
            &flat,
            "ENTRY       TEST_M05          Module\n\
             NAME        Synthetic complex nesting\n\
             CLASS       Test modules; Synthetic\n\
             DEFINITION  (K90601+K90602,K90603)+K90604+K90605\n\
             ///\n",
        )
        .unwrap();
        let mods = modules::load_module_definitions(Some(&flat.to_string_lossy()), false).unwrap();
        assert_eq!(mods.len(), 1);
        let m = &mods[0];
        assert_eq!(m.id, "TEST_M05");

        // K90603 + K90604 + K90605 satisfies nested OR inside complex.
        let ok = ko_set(&["K90603", "K90604", "K90605"]);
        assert!((m.expr.evaluate(&ok, ComplexMode::Strict).completeness - 1.0).abs() < 1e-9);
        // Only K90601 (missing K90602) fails nested complex even with K90604 + K90605.
        let fail = ko_set(&["K90601", "K90604", "K90605"]);
        assert!((m.expr.evaluate(&fail, ComplexMode::Strict).completeness - 0.0).abs() < 1e-9);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_decoder_tca_matches_upstream_and_headerless_mag_protein_input() {
        let dir = temp_dir("decoder_tca_mag_prot");
        let dec_in = dir.join("dec_in.tsv");
        let mods_tsv = dir.join("mods.tsv");
        let mod_out = dir.join("mods_out.tsv");
        let dec_out = dir.join("dec_out.tsv");

        // Headerless KEGG-Decoder `<mag>_<protein>\tKO` with the 8 KOs where upstream
        // KEGG_decoder.tca_cycle() scores exactly 0.5 (4 of 8 steps strictly satisfied).
        fs::write(
            &dec_in,
            "binA_g1\tK01647\n\
             binA_g2\tK01681\n\
             binA_g3\tK00031\n\
             binA_g4\tK00164\n\
             binA_g5\tK01902\n\
             binA_g6\tK00239\n\
             binA_g7\tK01679\n\
             binA_g8\tK00024\n",
        )
        .unwrap();
        fs::write(&mods_tsv, "M00001\tTest\tCat\tK01647\n").unwrap();

        let cfg = modules::ModulesArgs {
            input: dec_in.to_string_lossy().into_owned(),
            input_format: modules::PairInputMode::Decoder,
            output: mod_out.to_string_lossy().into_owned(),
            long_out: None,
            decoder_out: Some(dec_out.to_string_lossy().into_owned()),
            definitions: Some(mods_tsv.to_string_lossy().into_owned()),
            complex_mode: ComplexMode::Strict,
            compat_danaseq: false,
            threads: 1,
        };
        let (n_mags, _) = modules::run_modules(&cfg).unwrap();
        assert_eq!(n_mags, 1, "binA_g1..binA_g8 must collapse into 1 MAG 'binA'");

        let dec_txt = fs::read_to_string(&dec_out).unwrap();
        let mut lines = dec_txt.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
        assert_eq!(row[0], "binA");
        let tca_idx = header.iter().position(|&h| h == "TCA_cycle").unwrap();
        assert_eq!(row[tca_idx], "0.500", "TCA_cycle must match upstream KEGG_decoder.py (0.500)");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_per_mag_dir_headerless_tsv_and_eggnog_hash_header() {
        let dir = temp_dir("per_mag_dir_formats");
        let pmd = dir.join("pmd");
        fs::create_dir_all(&pmd).unwrap();
        // Headerless 2-column TSV (gene\tKO)
        fs::write(pmd.join("binA.tsv"), "g1\tK01647\ng2\tK01681\n").unwrap();
        // Plain 1-column KO list
        fs::write(pmd.join("binB.tsv"), "K01647\nK01681\n").unwrap();
        // eggNOG-mapper style with `##` comments and `#query\t...\tKEGG_ko` header
        fs::write(
            pmd.join("binC.tsv"),
            "## emapper-2.1.12\n\
             #query\tseed_ortholog\tKEGG_ko\tdescription\n\
             g1\ts1\tko:K01647\tcitrate synthase\n\
             g2\ts2\tko:K01681\taconitate hydratase\n",
        )
        .unwrap();

        let loaded = modules::load_mag_ko_sets(&pmd.to_string_lossy()).unwrap();
        for mag in ["binA", "binB", "binC"] {
            let kos = loaded.get(mag).expect("missing MAG");
            assert!(kos.contains("K01647"), "{mag} missing K01647");
            assert!(kos.contains("K01681"), "{mag} missing K01681");
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_composite_modules_defined_by_other_modules() {
        let m1 = modules::CompiledModule {
            id: "M00161".to_string(),
            name: "PSII".to_string(),
            category: "Photo".to_string(),
            expr: KeggExpr::parse("K02703 K02704").unwrap(),
        };
        let m2 = modules::CompiledModule {
            id: "M00163".to_string(),
            name: "PSI".to_string(),
            category: "Photo".to_string(),
            expr: KeggExpr::parse("K02689 K02690").unwrap(),
        };
        // Put composite module FIRST to verify fixed-point resolution does not depend on order.
        let m_comp = modules::CompiledModule {
            id: "M00611".to_string(),
            name: "Photosynthesis composite".to_string(),
            category: "Photo".to_string(),
            expr: KeggExpr::parse("M00161 M00163").unwrap(),
        };
        let mods = vec![m_comp, m1, m2];

        let kos_full = ko_set(&["K02703", "K02704", "K02689", "K02690"]);
        let evals_full = modules::evaluate_modules_with_composites(&mods, &kos_full, ComplexMode::Strict);
        assert!((evals_full[0].completeness - 1.0).abs() < 1e-9, "composite module M00611 must be 1.0");

        let kos_half = ko_set(&["K02703", "K02704", "K02689"]);
        let evals_half = modules::evaluate_modules_with_composites(&mods, &kos_half, ComplexMode::Strict);
        assert!((evals_half[0].completeness - 0.5).abs() < 1e-9, "half-complete composite module M00611 must be 0.5");
    }

    #[test]
    fn test_minpath_reports_unproven_optimality_when_max_nodes_exhausted() {
        // Irreducible cyclic 6-element / 6-pathway 3-regular cover (cannot be reduced by
        // forced/dominance rules): max_nodes=0 exhausts budget immediately, while sufficient
        // budget proves exact optimality (cardinality 2).
        let pws: Vec<minpath::PathwayDef> = (0..6usize)
            .map(|i| minpath::PathwayDef {
                id: format!("map0000{i}"),
                name: format!("pw_{i}"),
                families: vec![
                    format!("K9000{}", i),
                    format!("K9000{}", (i + 1) % 6),
                    format!("K9000{}", (i + 2) % 6),
                ],
            })
            .collect();
        let kos = ko_set(&["K90000", "K90001", "K90002", "K90003", "K90004", "K90005"]);
        let (_rows_lim, opt_lim) = minpath::solve_minpath_for_kos_checked(&kos, &pws, 0);
        assert!(!opt_lim, "exhausted max_nodes budget must flag optimality as unproven");
        let (rows_full, opt_full) = minpath::solve_minpath_for_kos_checked(&kos, &pws, 10_000);
        assert!(opt_full, "sufficient node budget must prove optimality");
        assert_eq!(rows_full.iter().filter(|r| r.minpath).count(), 2);
    }

    #[test]
    fn test_headerless_pair_modes_preserve_direct_ids_and_group_decoder_duplicates() {
        let dir = temp_dir("pair_modes");
        let pairs = dir.join("pairs.tsv");
        fs::write(&pairs, "MAG_1\tK90001\nMAG_2\tK90002\n").unwrap();

        let direct = modules::load_mag_ko_sets_with_mode(
            &pairs.to_string_lossy(),
            modules::PairInputMode::MagKo,
        )
        .unwrap();
        assert_eq!(direct.len(), 2, "direct mode preserves MAG_1 and MAG_2");
        assert!(direct["MAG_1"].contains("K90001"));
        assert!(!direct["MAG_1"].contains("K90002"));
        assert!(direct["MAG_2"].contains("K90002"));
        assert!(!direct["MAG_2"].contains("K90001"));

        let multi = dir.join("multi.tsv");
        fs::write(
            &multi,
            "Z_g1\tK90001\nZ_g1\tK90002\nZ_g2\tK90003\nZ_g2\tK90004\n",
        )
        .unwrap();
        let decoder = modules::load_mag_ko_sets_with_mode(
            &multi.to_string_lossy(),
            modules::PairInputMode::Decoder,
        )
        .unwrap();
        assert_eq!(decoder.len(), 1, "decoder mode groups repeated Z_g1/Z_g2 under Z");
        for k in ["K90001", "K90002", "K90003", "K90004"] {
            assert!(decoder["Z"].contains(k), "missing {k}");
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_per_mag_dir_respects_kofam_markers_and_ignores_gene_id_column() {
        let dir = temp_dir("per_mag_schemas");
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

        let loaded_detail = modules::load_mag_ko_sets(&detail_dir.to_string_lossy()).unwrap();
        assert!(loaded_detail["X"].contains("K90002"));
        assert!(
            !loaded_detail["X"].contains("K90001"),
            "unmarked KofamScan detail-tsv rows must be excluded"
        );

        let mapper_dir = dir.join("mapperdir");
        fs::create_dir_all(&mapper_dir).unwrap();
        fs::write(mapper_dir.join("MAG_1.tsv"), "K90111\tK90001\n").unwrap();
        let loaded_mapper = modules::load_mag_ko_sets(&mapper_dir.to_string_lossy()).unwrap();
        assert!(loaded_mapper["MAG_1"].contains("K90001"));
        assert!(
            !loaded_mapper["MAG_1"].contains("K90111"),
            "left-hand gene ID column must not be counted as a KO"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_composite_module_chain_longer_than_16_converges() {
        let mut mods = Vec::new();
        for i in 1..=16 {
            mods.push(modules::CompiledModule {
                id: format!("M900{:02}", i),
                name: format!("Step {i}"),
                category: "Chain".to_string(),
                expr: KeggExpr::parse(&format!("M900{:02}", i + 1)).unwrap(),
            });
        }
        mods.push(modules::CompiledModule {
            id: "M90017".to_string(),
            name: "Leaf".to_string(),
            category: "Chain".to_string(),
            expr: KeggExpr::parse("K90001").unwrap(),
        });

        let kos = ko_set(&["K90001"]);
        let evals = modules::evaluate_modules_with_composites(&mods, &kos, ComplexMode::Strict);
        assert_eq!(evals.len(), 17);
        for (idx, ev) in evals.iter().enumerate() {
            assert!(
                (ev.completeness - 1.0).abs() < 1e-9,
                "module M900{:02} completeness should be 1.0, got {}",
                idx + 1,
                ev.completeness
            );
        }
    }

    #[test]
    fn test_gzip_writer_finish_propagates_dev_full_error() {
        let dev_full = std::path::Path::new("/dev/full");
        if !dev_full.exists() {
            return;
        }
        let mut gz = io::GzWriter::create(dev_full).unwrap();
        gz.write_all(b"example").unwrap();
        let err = gz.finish();
        assert!(err.is_err(), "GzWriter::finish must surface /dev/full ENOSPC");

        let dir = temp_dir("dev_full_modules");
        let pairs = dir.join("pairs.tsv");
        let defs = dir.join("defs.tsv");
        let full_gz = dir.join("full.gz");
        fs::write(&pairs, "MAG_1\tK90001\n").unwrap();
        fs::write(&defs, "M90001\tK90001\n").unwrap();
        #[cfg(unix)]
        std::os::unix::fs::symlink(dev_full, &full_gz).unwrap();

        let cfg = modules::ModulesArgs {
            input: pairs.to_string_lossy().into_owned(),
            output: full_gz.to_string_lossy().into_owned(),
            definitions: Some(defs.to_string_lossy().into_owned()),
            threads: 1,
            ..Default::default()
        };
        assert!(
            modules::run_modules(&cfg).is_err(),
            "run_modules must fail when gzip sink is /dev/full"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}
