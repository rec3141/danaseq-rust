//! checkm2-rs: Zero-dependency pure-Rust drop-in replacement for CheckM2 1.1.0.

mod features;
mod json;
mod lgbm;
mod pipeline;
mod specific;
mod zlib;

use std::env;
use std::path::PathBuf;
use std::process;

use pipeline::{run_predict, GeneCaller, ModelMode, PredictConfig};

const VERSION: &str = "0.1.0 (CheckM2 1.1.0 compatible)";

fn print_main_help() {
    println!("checkm2-rs {} - Pure-Rust drop-in replacement for CheckM2 1.1.0", VERSION);
    println!();
    println!("USAGE:");
    println!("  checkm2-rs predict -i <bins_dir_or_files...> -o <out_dir> [OPTIONS]");
    println!("  checkm2-rs --version");
    println!();
    println!("SUBCOMMANDS:");
    println!("  predict    Predict MAG completeness and contamination");
    println!();
    println!("Run `checkm2-rs predict --help` for full option details.");
}

fn print_predict_help() {
    println!("checkm2-rs predict - Predict MAG completeness and contamination");
    println!();
    println!("REQUIRED:");
    println!("  -i, --input <PATH...>                Folder of bins or list of FASTA/FAA files (.gz supported)");
    println!("  -o, --output-directory <DIR>         Output directory for quality_report.tsv");
    println!();
    println!("OPTIONS:");
    println!("  -x, --extension <EXT>                Input file extension when -i is a folder [default: .fna]");
    println!("  --genes                              Treat input files as protein FASTA (.faa)");
    println!("  --diamond-results <TSV>              Use precomputed DIAMOND outfmt-6 KO results");
    println!("  --protein-dir <DIR>                  Precomputed protein_files directory (with --diamond-results)");
    println!("  --models-dir <DIR>                   Directory containing CheckM2 .gbm / .keras / scaler.sav");
    println!("  --data-dir <DIR>                     Directory containing CheckM2 feature JSONs and reference .npz");
    println!("  --database_path <FILE>               DIAMOND (.dmnd) or protalign-rs (.pdbidx) KO database");
    println!("  --gene-caller <auto|prodigal|orfcall-rs>  ORF caller for nucleotide bins [default: auto (prefers prodigal, falls back to orfcall-rs)]");
    println!("  -t, --threads <N>                    Number of worker threads [default: 1]");
    println!("  --general                            Force General (LightGBM) completeness model");
    println!("  --specific                           Force Specific (1D CNN) completeness model");
    println!("  --allmodels                          Output both General and Specific completeness columns");
    println!("  --ttable <N>                         Force a specific translation table (e.g. 11 or 4)");
    println!("  --euk-guard                          Flag likely-eukaryotic bins in Additional_Notes");
    println!("  --lowmem                             Use DIAMOND block-size 0.5");
    println!("  --force                              Overwrite existing non-empty output directory");
    println!("  --resume                             Reuse protein_files/ and diamond_output/ in output dir");
    println!("  --stdout                             Also print quality_report.tsv to stdout");
    println!("  --remove_intermediates               Remove intermediate protein_files/ and diamond_output/");
    println!("  --dbg_cos                            Include Cosine_Similarity column in output");
    println!("  --quiet, --debug                     Control diagnostic output");
    println!("  -h, --help                           Print help");
    println!();
    println!("NOTES:");
    println!("  - `--gene-caller auto` prefers `prodigal` on PATH for CheckM2 1.1.0 feature parity and falls back to `orfcall-rs`.");
    println!("  - Passing a `.pdbidx` database routes KO search to `protalign-rs`, an approximate DIAMOND alternative");
    println!("    whose spaced-seed hit set and KO counts can deviate slightly from CheckM2+DIAMOND.");
    println!("    For strict CheckM2 parity use a `.dmnd` database with `diamond`, or build `.pdbidx` with `--sensitive`.");
}

fn parse_predict_args(args: &[String]) -> Result<PredictConfig, String> {
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut output_dir: Option<PathBuf> = None;
    let mut extension = ".fna".to_string();
    let mut genes_supplied = false;
    let mut diamond_results: Option<PathBuf> = None;
    let mut protein_dir: Option<PathBuf> = None;
    let mut models_dir: Option<PathBuf> = None;
    let mut data_dir: Option<PathBuf> = None;
    let mut database_path: Option<PathBuf> = None;
    let mut threads: usize = 1;
    let mut general = false;
    let mut specific = false;
    let mut allmodels = false;
    let mut gene_caller = GeneCaller::Auto;
    let mut ttable: Option<u8> = None;
    let mut lowmem = false;
    let mut force = false;
    let mut resume = false;
    let mut stdout = false;
    let mut remove_intermediates = false;
    let mut dbg_cos = false;
    let mut euk_guard = false;
    let mut quiet = false;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_predict_help();
                process::exit(0);
            }
            "-i" | "--input" => {
                i += 1;
                if i >= args.len() {
                    return Err("Missing value for --input".to_string());
                }
                while i < args.len() && !args[i].starts_with('-') {
                    inputs.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                continue;
            }
            "-o" | "--output-directory" | "--output_directory" => {
                i += 1;
                output_dir = Some(PathBuf::from(
                    args.get(i)
                        .ok_or_else(|| "Missing value for --output-directory".to_string())?,
                ));
            }
            "-x" | "--extension" => {
                i += 1;
                extension = args
                    .get(i)
                    .ok_or_else(|| "Missing value for --extension".to_string())?
                    .clone();
            }
            "--genes" => genes_supplied = true,
            "--diamond-results" | "--diamond_results" => {
                i += 1;
                diamond_results = Some(PathBuf::from(
                    args.get(i)
                        .ok_or_else(|| "Missing value for --diamond-results".to_string())?,
                ));
            }
            "--protein-dir" | "--protein_dir" => {
                i += 1;
                protein_dir = Some(PathBuf::from(
                    args.get(i)
                        .ok_or_else(|| "Missing value for --protein-dir".to_string())?,
                ));
            }
            "--models-dir" | "--models_dir" => {
                i += 1;
                models_dir = Some(PathBuf::from(
                    args.get(i)
                        .ok_or_else(|| "Missing value for --models-dir".to_string())?,
                ));
            }
            "--data-dir" | "--data_dir" => {
                i += 1;
                data_dir = Some(PathBuf::from(
                    args.get(i)
                        .ok_or_else(|| "Missing value for --data-dir".to_string())?,
                ));
            }
            "--database_path" | "--database-path" => {
                i += 1;
                database_path = Some(PathBuf::from(
                    args.get(i)
                        .ok_or_else(|| "Missing value for --database_path".to_string())?,
                ));
            }
            "--gene-caller" | "--gene_caller" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "Missing value for --gene-caller".to_string())?;
                gene_caller = match v.as_str() {
                    "auto" => GeneCaller::Auto,
                    "orfcall-rs" | "orfcall" => GeneCaller::OrfcallRs,
                    "prodigal" => GeneCaller::Prodigal,
                    other => {
                        return Err(format!(
                            "Invalid --gene-caller '{}' (expected auto, orfcall-rs, prodigal)",
                            other
                        ))
                    }
                };
            }
            "-t" | "--threads" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "Missing value for --threads".to_string())?;
                threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --threads value '{}'", v))?
                    .max(1);
            }
            "--general" => general = true,
            "--specific" => specific = true,
            "--allmodels" => allmodels = true,
            "--ttable" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "Missing value for --ttable".to_string())?;
                ttable = Some(
                    v.parse::<u8>()
                        .map_err(|_| format!("Invalid --ttable value '{}'", v))?,
                );
            }
            "--tmpdir" => {
                i += 1;
                let _ = args.get(i);
            }
            "--lowmem" => lowmem = true,
            "--force" => force = true,
            "--resume" => resume = true,
            "--stdout" => stdout = true,
            "--remove_intermediates" | "--remove-intermediates" => remove_intermediates = true,
            "--dbg_cos" | "--dbg-cos" => dbg_cos = true,
            "--dbg_vectors" | "--dbg-vectors" => {}
            "--euk-guard" | "--euk_guard" => euk_guard = true,
            "--quiet" | "-q" => quiet = true,
            "--debug" => {}
            other => {
                return Err(format!("Unknown argument '{}'", other));
            }
        }
        i += 1;
    }

    let mode_count = (general as u8) + (specific as u8) + (allmodels as u8);
    if mode_count > 1 {
        return Err("Only one of --general, --specific, --allmodels can be specified".to_string());
    }
    let mode = if general {
        ModelMode::General
    } else if specific {
        ModelMode::Specific
    } else if allmodels {
        ModelMode::AllModels
    } else {
        ModelMode::Auto
    };

    if inputs.is_empty() && !resume {
        return Err("Missing required --input (-i) argument".to_string());
    }
    let output_dir =
        output_dir.ok_or_else(|| "Missing required --output-directory (-o) argument".to_string())?;

    Ok(PredictConfig {
        inputs,
        output_dir,
        extension,
        genes_supplied,
        diamond_results,
        protein_dir,
        models_dir,
        data_dir,
        database_path,
        threads,
        mode,
        gene_caller,
        ttable,
        lowmem,
        force,
        resume,
        stdout,
        remove_intermediates,
        dbg_cos,
        euk_guard,
        quiet,
    })
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || matches!(args[0].as_str(), "-h" | "--help" | "help") {
        print_main_help();
        return;
    }
    if matches!(args[0].as_str(), "-V" | "--version" | "version") {
        println!("checkm2-rs {}", VERSION);
        return;
    }

    match args[0].as_str() {
        "predict" => match parse_predict_args(&args[1..]) {
            Ok(cfg) => {
                if let Err(e) = run_predict(&cfg) {
                    eprintln!("[ERROR] {}", e);
                    process::exit(1);
                }
            }
            Err(e) => {
                eprintln!("[ERROR] {}", e);
                process::exit(2);
            }
        },
        other => {
            eprintln!("[ERROR] Unknown subcommand '{}'. Use `checkm2-rs predict`.", other);
            process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::{
        calculate_checkm2_n50, compute_coding_density_from_gff_reader,
        compute_genome_stats_from_reader, compute_protein_metadata_from_reader,
        parse_diamond_results, KeggSchema,
    };
    use crate::json::parse_json;
    use crate::lgbm::{LgbmModel, Objective};
    use crate::pipeline::{
        evaluate_euk_guard, format_quality_report, pdbidx_notice, resolve_gene_caller_with,
        PredictionRow,
    };
    use crate::specific::{cosine_decider, divergence_note};
    use std::collections::HashMap;
    use std::io::Write;
    use std::process::Command;

    #[test]
    fn test_lgbm_parser_traversal_missing_and_sqrt() {
        // Two-tree LightGBM text model with negative leaf indices, shrinkage, missing-value
        // handling (decision_type 2=None/default_left, 6=Zero/default_left, 8=NaN/default_right),
        // and regression sqrt objective.
        let model_txt = "\
tree
version=v3
num_class=1
num_tree_per_iteration=1
label_index=0
max_feature_idx=3
objective=regression sqrt

Tree=0
num_leaves=3
num_cat=0
split_feature=0 1
threshold=5.0 2.5
decision_type=2 6
left_child=1 -1
right_child=-3 -2
leaf_value=1.5 2.5 3.5
shrinkage=1

Tree=1
num_leaves=2
num_cat=0
split_feature=2
threshold=10.0
decision_type=8
left_child=-1
right_child=-2
leaf_value=0.5 1.0
shrinkage=0.2

end of trees
";
        let m = LgbmModel::from_str(model_txt).unwrap();
        assert_eq!(m.objective, Objective::RegressionSqrt);
        assert_eq!(m.trees.len(), 2);
        assert!((m.trees[1].shrinkage - 0.2).abs() < 1e-12);

        // Case 1: f0=3.0 <= 5.0 -> node 1; f1=0.0 (MissingType::Zero + default_left=true) -> leaf 0 (-1 -> 1.5).
        // Tree 1: f2=NaN (MissingType::NaN + default_left=false -> right) -> leaf 1 (-2 -> 1.0).
        // Raw sum = 2.5 -> regression sqrt = 2.5^2 = 6.25.
        let f1 = vec![3.0, 0.0, f64::NAN];
        assert!((m.predict_raw(&f1) - 2.5).abs() < 1e-12);
        assert!((m.predict_one(&f1) - 6.25).abs() < 1e-12);

        // Case 2: f0=6.0 > 5.0 -> right -> leaf 2 (-3 -> 3.5); f2=5.0 <= 10.0 -> leaf 0 (-1 -> 0.5).
        // Raw sum = 4.0 -> regression sqrt = 16.0.
        let f2 = vec![6.0, 10.0, 5.0];
        assert!((m.predict_raw(&f2) - 4.0).abs() < 1e-12);
        assert!((m.predict_one(&f2) - 16.0).abs() < 1e-12);

        // Case 3: f0=NaN with MissingType::None -> treated as 0.0 <= 5.0 -> node 1; f1=3.0 > 2.5 -> leaf 1 (-2 -> 2.5).
        // Tree 1: f2=11.0 > 10.0 -> leaf 1 (-2 -> 1.0). Sum = 3.5 -> 12.25.
        let f3 = vec![f64::NAN, 3.0, 11.0];
        assert!((m.predict_one(&f3) - 12.25).abs() < 1e-12);
    }

    #[test]
    fn test_protein_and_genome_feature_stats() {
        let faa = ">prot_1 # 1 # 30 # 1\nMACDEF*\n>prot_2 # 40 # 70 # 1\nGHIKLMNPQRSTVWY*\n";
        let pm = compute_protein_metadata_from_reader(faa.as_bytes()).unwrap();
        assert_eq!(pm.cds_count, 2);
        // Includes trailing '*' just as CheckM2's metadata.py does.
        assert_eq!(pm.aa_length, 7 + 16);
        assert!((pm.avg_gene_len - 11.5).abs() < 1e-12);
        // Every canonical AA except M appears once; M appears twice.
        assert_eq!(pm.aa_counts[0], 1); // A
        assert_eq!(pm.aa_counts[10], 2); // M
        assert_eq!(pm.aa_counts[19], 1); // Y

        let fna = ">c1\nGGCCAAATTT\n>c2\nGCGCGCGCGCGCGCGCGCGC\n";
        let gs = compute_genome_stats_from_reader(fna.as_bytes()).unwrap();
        assert_eq!(gs.genome_size, 30);
        assert_eq!(gs.total_contigs, 2);
        assert_eq!(gs.max_contig_length, 20);
        assert_eq!(gs.contig_n50, 20);
        // GC = 4 + 20 = 24, AT = 6, GC / (AT + GC + 1) = 24 / 31
        assert!((gs.gc_content - (24.0 / 31.0)).abs() < 1e-12);

        // Weighted median N50 check with even total weight.
        let mut lens = vec![10, 20, 30];
        assert_eq!(calculate_checkm2_n50(&mut lens), 25);

        // GFF coding density with overlapping genes matching CheckM2 NumPy slice semantics.
        let gff = "##gff-version 3\nc1\tprod\tCDS\t1\t50\t.\t+\t0\tID=1\nc1\tprod\tCDS\t41\t100\t.\t+\t0\tID=2\n";
        let cd = compute_coding_density_from_gff_reader(gff.as_bytes(), 100).unwrap();
        // Mask len=100, marks [1..51) U [41..100) = [1..100) = 99 bases.
        assert!((cd - 0.99).abs() < 1e-12);
    }

    #[test]
    fn test_kegg_pathway_module_category_aggregation() {
        let fo = parse_json(
            r#"{
                "Metadata": ["A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y","AALength","CDS"],
                "KO_Genes": ["K00001", "K00002", "K00003"],
                "KO_Pathways": ["00010 Glycolysis"],
                "KO_Modules": ["M00001"],
                "KO_Categories": ["09101 Carbohydrate"]
            }"#,
        )
        .unwrap();
        let pcm = parse_json(
            r#"{
                "Kegg_ID": {"0": "K00001", "1": "K00002", "2": "K00003"},
                "KO_Pathways": {"0": "00010 Glycolysis", "1": "00010 Glycolysis", "2": "other"},
                "KO_Categories": {"0": "09101 Carbohydrate", "1": "09101 Carbohydrate", "2": "09101 Carbohydrate"}
            }"#,
        )
        .unwrap();
        // Module M00001 has 3 KOs including one not in KO_Genes (K99999) to test raw sum / orig_len.
        let md = parse_json(r#"{"M00001": ["K00001", "K00002", "K99999"]}"#).unwrap();

        let schema = KeggSchema::from_json(&fo, &pcm, &md).unwrap();
        assert_eq!(schema.total_features, 22 + 3 + 1 + 1 + 1);
        assert_eq!(schema.specific_len, 25);

        let pm = compute_protein_metadata_from_reader(">p1\nAAA\n".as_bytes()).unwrap();
        let mut kos = HashMap::new();
        kos.insert(0, 3); // K00001 count = 3
        kos.insert(2, 1); // K00003 count = 1
        let vec = schema.build_feature_vector(&pm, &kos);

        assert_eq!(vec[0], 3.0); // A
        assert_eq!(vec[20], 3.0); // AALength
        assert_eq!(vec[21], 1.0); // CDS
        assert_eq!(vec[22], 3.0); // K00001
        assert_eq!(vec[23], 0.0); // K00002
        assert_eq!(vec[24], 1.0); // K00003
        // Pathway 00010: K00001 present (1), K00002 absent (0) -> 1/2 = 0.5 (presence/absence)
        assert!((vec[25] - 0.5).abs() < 1e-12);
        // Module M00001: raw sum (3 + 0) / 3 = 1.0 (CheckM2 keggData.py:74 semantics)
        assert!((vec[26] - 1.0).abs() < 1e-12);
        // Category 09101: K00001 present (1), K00003 present (1) out of 3 -> 2/3
        assert!((vec[27] - (2.0 / 3.0)).abs() < 1e-12);
    }

    #[test]
    fn test_quality_report_exact_14_column_schema() {
        let rows = vec![PredictionRow {
            name: "mag_001".to_string(),
            completeness: 98.765,
            completeness_general: 97.1,
            completeness_specific: 98.765,
            contamination: 1.234,
            model_used: "Neural Network (Specific Model)".to_string(),
            cosine_similarity: 0.91,
            ttable: Some(11),
            coding_density: Some(0.9126),
            contig_n50: Some(45000),
            avg_gene_len: Some(305.5),
            genome_size: Some(2_400_000),
            gc_content: Some(0.546),
            total_cds: Some(2200),
            total_contigs: Some(42),
            max_contig_len: Some(180000),
            additional_notes: "None".to_string(),
        }];
        let tsv = format_quality_report(&rows, ModelMode::Auto, true, false);
        let lines: Vec<&str> = tsv.lines().collect();
        assert_eq!(lines.len(), 2);
        assert_eq!(
            lines[0],
            "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes"
        );
        let cols: Vec<&str> = lines[1].split('\t').collect();
        assert_eq!(cols.len(), 14);
        assert_eq!(cols[0], "mag_001");
        assert_eq!(cols[1], "98.77");
        assert_eq!(cols[2], "1.23");
        assert_eq!(cols[3], "Neural Network (Specific Model)");
        assert_eq!(cols[4], "11");
        assert_eq!(cols[5], "0.913");
        assert_eq!(cols[9], "0.55");
        assert_eq!(cols[13], "None");
    }

    #[test]
    fn test_gzip_fasta_and_diamond_parsing() {
        let tmp = std::env::temp_dir().join(format!("checkm2_rs_test_gz_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&tmp);
        let fa_path = tmp.join("bin_gz.fa");
        std::fs::write(&fa_path, ">c1\nATGCATGCGC\n").unwrap();
        let st = Command::new("gzip").arg("-f").arg(&fa_path).status().unwrap();
        assert!(st.success());
        let gz_path = tmp.join("bin_gz.fa.gz");
        let gs = crate::features::compute_genome_stats(&gz_path).unwrap();
        assert_eq!(gs.genome_size, 10);
        assert_eq!(gs.total_contigs, 1);

        // Test gzipped DIAMOND TSV parsing.
        let tsv_path = tmp.join("DIAMOND_RESULTS.tsv");
        {
            let mut f = std::fs::File::create(&tsv_path).unwrap();
            writeln!(f, "bin_gzΩc1_1\tUniRef100_P12345~K00001\t80.0\t100\t10\t0\t1\t100\t1\t100\t1e-50\t200").unwrap();
            writeln!(f, "bin_gzΩc1_2\tUniRef100_P99999~K00001\t70.0\t100\t20\t0\t1\t100\t1\t100\t1e-40\t180").unwrap();
        }
        let st2 = Command::new("gzip").arg("-f").arg(&tsv_path).status().unwrap();
        assert!(st2.success());
        let tsv_gz = tmp.join("DIAMOND_RESULTS.tsv.gz");

        let fo = parse_json(
            r#"{"Metadata":["A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y","AALength","CDS"],"KO_Genes":["K00001"],"KO_Pathways":[],"KO_Modules":[],"KO_Categories":[]}"#,
        ).unwrap();
        let pcm = parse_json(r#"{"Kegg_ID":{},"KO_Pathways":{},"KO_Categories":{}}"#).unwrap();
        let md = parse_json(r#"{}"#).unwrap();
        let schema = KeggSchema::from_json(&fo, &pcm, &md).unwrap();
        let parsed = parse_diamond_results(&[tsv_gz.as_path()], &schema, None).unwrap();
        assert_eq!(parsed.ko_counts_by_genome["bin_gz"][&0], 2);
        assert_eq!(parsed.total_hits_by_genome["bin_gz"], 2);
        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_cosine_decider_and_divergence_note() {
        // High completeness, low novelty_ratio -> Specific
        let (c, lbl) = cosine_decider(95.0, 96.0, 0.85, 500_000.0);
        assert!((c - 96.0).abs() < 1e-12);
        assert_eq!(lbl, "Neural Network (Specific Model)");

        // High completeness, very low cosine -> high novelty_ratio -> General
        let (c2, lbl2) = cosine_decider(95.0, 92.0, 0.50, 500_000.0);
        assert!((c2 - 95.0).abs() < 1e-12);
        assert_eq!(lbl2, "Gradient Boost (General Model)");

        // Reduced genome with meancomp < 55 and aa_ratio < 1500 -> General
        let (c3, lbl3) = cosine_decider(40.0, 50.0, 0.90, 50_000.0);
        assert!((c3 - 40.0).abs() < 1e-12);
        assert_eq!(lbl3, "Gradient Boost (General Model)");

        assert_eq!(divergence_note(80.0, 70.0), "None");
        assert!(divergence_note(40.0, 75.0).contains("substantial (35%)"));
    }

    #[test]
    fn test_lgbm_multithread_determinism() {
        let model_txt = "\
tree
version=v3
objective=regression sqrt

Tree=0
num_leaves=2
split_feature=0
threshold=5.0
decision_type=2
left_child=-1
right_child=-2
leaf_value=2.0 4.0

Tree=1
num_leaves=2
split_feature=1
threshold=1.0
decision_type=2
left_child=-1
right_child=-2
leaf_value=0.5 1.5

end of trees
";
        let m = LgbmModel::from_str(model_txt).unwrap();
        let rows: Vec<Vec<f64>> = (0..16)
            .map(|i| vec![(i % 10) as f64, ((i / 3) % 3) as f64])
            .collect();
        let t1 = m.predict_batch(&rows, 1);
        let t2 = m.predict_batch(&rows, 2);
        assert_eq!(t1, t2);
    }

    #[test]
    fn test_euk_guard_flags_yeast_and_clears_bacteria() {
        let fo = parse_json(
            r#"{
                "Metadata": ["A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y","AALength","CDS"],
                "KO_Genes": ["K00001","K00002","K00003","K00004","K00005","K00006","K00007","K00008","K00009","K00010","K00011","K00012","K00013","K00014","K00015","K00016"],
                "KO_Pathways": [
                    "03040 Spliceosome [PATH:ko03040]",
                    "03008 Ribosome biogenesis in eukaryotes [PATH:ko03008]",
                    "04111 Cell cycle - yeast [PATH:ko04111]"
                ],
                "KO_Modules": [],
                "KO_Categories": []
            }"#,
        )
        .unwrap();
        let pcm = parse_json(
            r#"{
                "Kegg_ID": {"0":"K00001","1":"K00002","2":"K00003","3":"K00004","4":"K00005","5":"K00006","6":"K00007","7":"K00008","8":"K00009","9":"K00010","10":"K00011","11":"K00012","12":"K00013","13":"K00014","14":"K00015","15":"K00016"},
                "KO_Pathways": {"0":"03040 Spliceosome [PATH:ko03040]","1":"03040 Spliceosome [PATH:ko03040]","2":"03040 Spliceosome [PATH:ko03040]","3":"03040 Spliceosome [PATH:ko03040]","4":"03040 Spliceosome [PATH:ko03040]","5":"03040 Spliceosome [PATH:ko03040]","6":"03008 Ribosome biogenesis in eukaryotes [PATH:ko03008]","7":"03008 Ribosome biogenesis in eukaryotes [PATH:ko03008]","8":"03008 Ribosome biogenesis in eukaryotes [PATH:ko03008]","9":"03008 Ribosome biogenesis in eukaryotes [PATH:ko03008]","10":"03008 Ribosome biogenesis in eukaryotes [PATH:ko03008]","11":"04111 Cell cycle - yeast [PATH:ko04111]","12":"04111 Cell cycle - yeast [PATH:ko04111]","13":"04111 Cell cycle - yeast [PATH:ko04111]","14":"04111 Cell cycle - yeast [PATH:ko04111]","15":"04111 Cell cycle - yeast [PATH:ko04111]"},
                "KO_Categories": {"0":"c","1":"c","2":"c","3":"c","4":"c","5":"c","6":"c","7":"c","8":"c","9":"c","10":"c","11":"c","12":"c","13":"c","14":"c","15":"c"}
            }"#,
        )
        .unwrap();
        let md = parse_json(r#"{}"#).unwrap();
        let schema = KeggSchema::from_json(&fo, &pcm, &md).unwrap();

        let pm = compute_protein_metadata_from_reader(">p1\nAAA\n".as_bytes()).unwrap();
        // Simulated yeast genome (e.g. S. cerevisiae / C. albicans): hits 16 euk KOs across 3 pathways + 12 Mb + low prok CD.
        let mut yeast_kos = HashMap::new();
        for idx in 0..16 {
            yeast_kos.insert(idx, 1);
        }
        let yeast_vec = schema.build_feature_vector(&pm, &yeast_kos);
        let flag = evaluate_euk_guard(&schema, &yeast_vec, 1200, 9000, Some(0.68), Some(12_000_000));
        assert!(flag.is_some());
        assert!(flag.unwrap().contains("EUK_GUARD"));

        // Simulated bacterial genome: 0 euk KOs, 3.2 Mb, high coding density 0.90, 60% KO hit rate.
        let bact_vec = schema.build_feature_vector(&pm, &HashMap::new());
        let no_flag = evaluate_euk_guard(&schema, &bact_vec, 1800, 3000, Some(0.90), Some(3_200_000));
        assert!(no_flag.is_none());

        // Structural eukaryote fallback (even with 0 euk pathway hits in prokaryotic DB): 11 Mb, CD 0.65, 10% KO rate.
        let struct_flag = evaluate_euk_guard(&schema, &bact_vec, 900, 9000, Some(0.65), Some(11_000_000));
        assert!(struct_flag.is_some());
    }

    #[test]
    fn test_real_checkm2_models_load_and_score_if_present() {
        let (Ok(models_env), Ok(data_env)) = (
            std::env::var("CHECKM2_MODELS_DIR"),
            std::env::var("CHECKM2_DATA_DIR"),
        ) else {
            return;
        };
        let models_dir = PathBuf::from(models_env);
        let data_dir = PathBuf::from(data_env);
        if !models_dir.join("general_model_COMP.gbm").is_file() {
            return;
        }
        let schema = KeggSchema::load(&data_dir).unwrap();
        assert_eq!(schema.total_features, 21241);
        assert_eq!(schema.specific_len, 20021);

        let g_comp = LgbmModel::from_file(&models_dir.join("general_model_COMP.gbm")).unwrap();
        let cont = LgbmModel::from_file(&models_dir.join("model_CONT.gbm")).unwrap();
        assert_eq!(g_comp.trees.len(), 450);
        assert_eq!(cont.trees.len(), 450);

        let sc = crate::specific::MinMaxScaler::from_pickle_file(&models_dir.join("scaler.sav")).unwrap();
        assert_eq!(sc.scale.len(), 21241);

        let cnn = crate::specific::SpecificCnn::from_keras_file(&models_dir.join("specific_model_COMP.keras")).unwrap();
        assert_eq!(cnn.input_len, 20021);

        let ref_m = crate::specific::SparseRefMatrix::from_npz_file(&data_dir.join("min_ref_rsdata_v1.npz"), 20021).unwrap();
        assert_eq!(ref_m.num_rows, 5300);

        // Verify zero-vector LightGBM outputs match CheckM2 LightGBM C++ (6.38209629 & 4.30374482).
        let zero = vec![0.0f64; 21241];
        assert!((g_comp.predict_one(&zero) - 6.38209629).abs() < 1e-6);
        assert!((cont.predict_one(&zero) - 4.30374482).abs() < 1e-6);

        // Verify Specific CNN and SparseRefMatrix determinism across threads=1 vs threads=2.
        let mut alt = vec![0.0f64; 21241];
        alt[0] = 5000.0;
        alt[20] = 80000.0;
        alt[21] = 250.0;
        alt[22] = 1.0;
        alt[25] = 2.0;
        let scaled_rows = vec![sc.transform(&zero), sc.transform(&alt)];
        assert_eq!(cnn.predict_batch(&scaled_rows, 1), cnn.predict_batch(&scaled_rows, 2));
        assert_eq!(ref_m.max_cosine_batch(&scaled_rows, 1), ref_m.max_cosine_batch(&scaled_rows, 2));
    }

    #[test]
    fn test_cli_predict_arg_parsing() {
        let args: Vec<String> = vec![
            "-i", "bins_dir", "-o", "out_dir", "-x", "fa", "--threads", "4",
            "--general", "--euk-guard", "--diamond-results", "hits.tsv",
        ]
        .into_iter()
        .map(String::from)
        .collect();
        let cfg = parse_predict_args(&args).unwrap();
        assert_eq!(cfg.inputs, vec![PathBuf::from("bins_dir")]);
        assert_eq!(cfg.output_dir, PathBuf::from("out_dir"));
        assert_eq!(cfg.extension, "fa");
        assert_eq!(cfg.threads, 4);
        assert_eq!(cfg.mode, ModelMode::General);
        assert!(cfg.euk_guard);
        assert_eq!(cfg.diamond_results, Some(PathBuf::from("hits.tsv")));

        // Conflicting model flags must fail.
        let bad: Vec<String> = vec!["-i", "a", "-o", "b", "--general", "--specific"]
            .into_iter()
            .map(String::from)
            .collect();
        assert!(parse_predict_args(&bad).is_err());

        // Explicit --gene-caller orfcall-rs must parse cleanly.
        let explicit_orf: Vec<String> = vec!["-i", "a", "-o", "b", "--gene-caller", "orfcall-rs"]
            .into_iter()
            .map(String::from)
            .collect();
        assert_eq!(
            parse_predict_args(&explicit_orf).unwrap().gene_caller,
            GeneCaller::OrfcallRs
        );
    }

    #[test]
    fn test_gene_caller_auto_prefers_prodigal_and_falls_back() {
        let both = |name: &str, _: &[&str]| match name {
            "prodigal" => Some(PathBuf::from("/usr/bin/prodigal")),
            "orfcall-rs" => Some(PathBuf::from("/usr/local/bin/orfcall-rs")),
            _ => None,
        };
        let only_orfcall = |name: &str, _: &[&str]| match name {
            "orfcall-rs" => Some(PathBuf::from("/usr/local/bin/orfcall-rs")),
            _ => None,
        };
        let neither = |_name: &str, _: &[&str]| None;

        // Auto prefers prodigal when both are available.
        let (caller, bin) = resolve_gene_caller_with(GeneCaller::Auto, both).unwrap();
        assert_eq!(caller, GeneCaller::Prodigal);
        assert_eq!(bin, PathBuf::from("/usr/bin/prodigal"));

        // Auto falls back to orfcall-rs when prodigal is absent.
        let (caller, bin) = resolve_gene_caller_with(GeneCaller::Auto, only_orfcall).unwrap();
        assert_eq!(caller, GeneCaller::OrfcallRs);
        assert_eq!(bin, PathBuf::from("/usr/local/bin/orfcall-rs"));

        // Explicit orfcall-rs still selects orfcall-rs even when prodigal is present.
        let (caller, bin) = resolve_gene_caller_with(GeneCaller::OrfcallRs, both).unwrap();
        assert_eq!(caller, GeneCaller::OrfcallRs);
        assert_eq!(bin, PathBuf::from("/usr/local/bin/orfcall-rs"));

        // Missing requested or auto binaries return errors.
        assert!(resolve_gene_caller_with(GeneCaller::Auto, neither).is_err());
        assert!(resolve_gene_caller_with(GeneCaller::Prodigal, only_orfcall).is_err());
    }

    #[test]
    fn test_pdbidx_notice_emitted_only_for_pdbidx_databases() {
        let msg = pdbidx_notice(std::path::Path::new("uniref100.KO.1.pdbidx"))
            .expect("expected notice for .pdbidx");
        assert!(msg.contains("protalign-rs"));
        assert!(msg.contains("approximate DIAMOND alternative"));
        assert!(msg.contains("KO counts may deviate slightly"));

        assert!(pdbidx_notice(std::path::Path::new("DB.PDBIDX")).is_some());
        assert!(pdbidx_notice(std::path::Path::new("uniref100.KO.1.dmnd")).is_none());
    }
}
