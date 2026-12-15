//! CLI entrypoint for `linclust-rs` (`cluster` and `derep-genes` subcommands).

use linclust_rs::align::CovMode;
use linclust_rs::fasta::{SeqDb, SeqTypeMode};
use linclust_rs::io::{
    summarize_clusters, validate_io_paths, write_cluster_outputs, write_derep_outputs,
};
use linclust_rs::linclust::{run_linclust, ClusterMode, LinclustConfig};
use std::collections::HashSet;
use std::env;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_usage() {
    eprintln!(
        concat!(
            "linclust-rs {} — Zero-dependency pure-Rust O(N) sequence clustering engine\n\n",
            "USAGE:\n",
            "  linclust-rs cluster -i <seqs.faa|ffn|fa[.gz]> -o <out_prefix> [OPTIONS]\n",
            "  linclust-rs derep-genes -i <s1.faa> [-i <s2.faa> ...] -o <out_dir> [OPTIONS]\n\n",
            "OPTIONS:\n",
            "  -i, --input <PATH>          Input FASTA(.gz) (repeatable or comma-separated in derep-genes)\n",
            "  -o, --output <PATH>         Output prefix (`cluster`) or output directory (`derep-genes`)\n",
            "  --seq-type <auto|prot|nucl> Sequence alphabet [default: auto]\n",
            "  --min-seq-id <FLOAT>        Minimum exact alignment identity (0.0-1.0) [default: 0.90]\n",
            "  -c, --cov <FLOAT>           Minimum aligned coverage fraction (0.0-1.0) [default: 0.80]\n",
            "  --cov-mode <0|1|2>          0: bidirectional, 1: target (member/fragment), 2: query (rep) [default: 0]\n",
            "  --kmer-per-seq <INT>        Lowest-hash k-mers extracted per sequence [default: 20]\n",
            "  --kmer-per-seq-scale <FLT>  Length-proportional extra k-mers per residue [default: auto]\n",
            "  --cluster-mode <MODE>       greedy | set-cover | connected [default: greedy]\n",
            "  --cascaded                  Enable 2nd rescue pass on cluster representatives [default: on]\n",
            "  --no-cascaded               Disable 2nd rescue pass\n",
            "  --sample-names <A,B,...>    Explicit sample names for `derep-genes`\n",
            "  -t, --threads <INT>         Worker threads [default: 1]\n",
            "  -h, --help                  Show help\n",
            "  -V, --version               Show version\n"
        ),
        VERSION
    );
}

fn die(msg: &str) -> ! {
    eprintln!("error: {}", msg);
    process::exit(2);
}

fn next_arg(args: &[String], idx: &mut usize, flag: &str) -> String {
    *idx += 1;
    if *idx >= args.len() {
        die(&format!("missing value for {}", flag));
    }
    args[*idx].clone()
}

fn parse_seq_type(s: &str) -> SeqTypeMode {
    match s.to_ascii_lowercase().as_str() {
        "auto" => SeqTypeMode::Auto,
        "prot" | "protein" | "aa" => SeqTypeMode::Protein,
        "nucl" | "nucleotide" | "dna" | "rna" => SeqTypeMode::Nucleotide,
        _ => die(&format!("invalid --seq-type '{}', expected auto|prot|nucl", s)),
    }
}

/// Derives clean, unique sample names from input paths when `--sample-names` is omitted.
fn derive_sample_names(paths: &[PathBuf]) -> Vec<String> {
    let strip_ext = |name: &str| -> String {
        let s = name.strip_suffix(".gz").unwrap_or(name);
        for ext in [".fasta", ".faa", ".ffn", ".fna", ".fa"] {
            if let Some(stem) = s.strip_suffix(ext) {
                return stem.to_string();
            }
        }
        s.to_string()
    };

    let stems: Vec<String> = paths
        .iter()
        .map(|p| {
            p.file_name()
                .map(|f| strip_ext(&f.to_string_lossy()))
                .unwrap_or_else(|| "sample".to_string())
        })
        .collect();

    let unique_stems: HashSet<&String> = stems.iter().collect();
    if unique_stems.len() == paths.len() {
        return stems;
    }

    // Disambiguate identical basenames (e.g., `annotation.faa`) using the highest differing ancestor.
    let comps: Vec<Vec<String>> = paths
        .iter()
        .map(|p| {
            p.components()
                .map(|c| c.as_os_str().to_string_lossy().to_string())
                .collect()
        })
        .collect();

    let min_len = comps.iter().map(|c| c.len()).min().unwrap_or(0);
    let mut diff_idx: Option<usize> = None;
    for k in 0..min_len {
        let first = &comps[0][k];
        if comps.iter().any(|c| &c[k] != first) {
            diff_idx = Some(k);
            break;
        }
    }

    if let Some(k) = diff_idx {
        let names: Vec<String> = comps
            .iter()
            .enumerate()
            .map(|(i, c)| {
                if k < c.len() {
                    strip_ext(&c[k])
                } else {
                    format!("{}_{}", stems[i], i + 1)
                }
            })
            .collect();
        let uniq: HashSet<&String> = names.iter().collect();
        if uniq.len() == paths.len() {
            return names;
        }
    }

    stems
        .into_iter()
        .enumerate()
        .map(|(i, s)| format!("{}_{}", s, i + 1))
        .collect()
}

fn run_cli(subcmd: &str, args: &[String]) {
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut output: Option<String> = None;
    let mut seq_type_mode = SeqTypeMode::Auto;
    let mut cfg = LinclustConfig::default();
    let mut explicit_samples: Option<Vec<String>> = None;

    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-h" | "--help" => {
                print_usage();
                return;
            }
            "-i" | "--input" => {
                let v = next_arg(args, &mut i, arg);
                if subcmd == "derep-genes" && v.contains(',') {
                    for part in v.split(',') {
                        if !part.is_empty() {
                            inputs.push(PathBuf::from(part));
                        }
                    }
                } else {
                    inputs.push(PathBuf::from(v));
                }
            }
            "-o" | "--output" => {
                output = Some(next_arg(args, &mut i, arg));
            }
            "--seq-type" => {
                let v = next_arg(args, &mut i, arg);
                seq_type_mode = parse_seq_type(&v);
            }
            "--min-seq-id" => {
                let v = next_arg(args, &mut i, arg);
                let parsed: f64 = v
                    .parse()
                    .unwrap_or_else(|_| die(&format!("invalid --min-seq-id '{}'", v)));
                if !(0.0..=1.0).contains(&parsed) {
                    die("--min-seq-id must be in [0.0, 1.0]");
                }
                cfg.min_seq_id = parsed;
            }
            "-c" | "--cov" => {
                let v = next_arg(args, &mut i, arg);
                let parsed: f64 = v
                    .parse()
                    .unwrap_or_else(|_| die(&format!("invalid -c/--cov '{}'", v)));
                if !(0.0..=1.0).contains(&parsed) {
                    die("-c/--cov must be in [0.0, 1.0]");
                }
                cfg.min_cov = parsed;
            }
            "--cov-mode" => {
                let v = next_arg(args, &mut i, arg);
                let parsed: u8 = v
                    .parse()
                    .unwrap_or_else(|_| die(&format!("invalid --cov-mode '{}'", v)));
                cfg.cov_mode = CovMode::from_u8(parsed)
                    .unwrap_or_else(|| die("--cov-mode must be 0, 1, or 2"));
            }
            "--kmer-per-seq" | "-k" => {
                let v = next_arg(args, &mut i, arg);
                cfg.kmer_per_seq = v
                    .parse()
                    .unwrap_or_else(|_| die(&format!("invalid --kmer-per-seq '{}'", v)));
                if cfg.kmer_per_seq == 0 {
                    die("--kmer-per-seq must be >= 1");
                }
            }
            "--kmer-per-seq-scale" => {
                let v = next_arg(args, &mut i, arg);
                let parsed: f64 = v
                    .parse()
                    .unwrap_or_else(|_| die(&format!("invalid --kmer-per-seq-scale '{}'", v)));
                if !parsed.is_finite() || parsed < 0.0 {
                    die("--kmer-per-seq-scale must be a finite number >= 0.0");
                }
                cfg.kmer_per_seq_scale = Some(parsed);
            }
            "--cluster-mode" | "-m" => {
                let v = next_arg(args, &mut i, arg);
                cfg.cluster_mode = ClusterMode::parse(&v).unwrap_or_else(|| {
                    die(&format!(
                        "invalid --cluster-mode '{}', expected greedy|set-cover|connected",
                        v
                    ))
                });
            }
            "--cascaded" => {
                cfg.cascaded = true;
            }
            "--no-cascaded" => {
                cfg.cascaded = false;
            }
            "--sample-names" => {
                let v = next_arg(args, &mut i, arg);
                explicit_samples = Some(v.split(',').map(|s| s.trim().to_string()).collect());
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, arg);
                cfg.threads = v
                    .parse()
                    .unwrap_or_else(|_| die(&format!("invalid --threads '{}'", v)));
                if cfg.threads == 0 {
                    die("--threads must be >= 1");
                }
            }
            other if !other.starts_with('-') && subcmd == "derep-genes" => {
                inputs.push(PathBuf::from(other));
            }
            other => {
                die(&format!("unknown argument '{}'", other));
            }
        }
        i += 1;
    }

    if inputs.is_empty() {
        die("at least one input FASTA (-i) is required");
    }
    let out_target = output.unwrap_or_else(|| die("output path (-o) is required"));

    let path_refs: Vec<&Path> = inputs.iter().map(|p| p.as_path()).collect();
    let planned_outputs: Vec<PathBuf> = match subcmd {
        "cluster" => vec![
            PathBuf::from(format!("{}_cluster.tsv", out_target)),
            PathBuf::from(format!("{}_rep.fa", out_target)),
            PathBuf::from(format!("{}_summary.json", out_target)),
        ],
        "derep-genes" => {
            let out_dir = Path::new(&out_target);
            vec![
                out_dir.join("gene_catalog.fa"),
                out_dir.join("sample_to_cluster.tsv"),
                out_dir.join("derep_summary.json"),
            ]
        }
        _ => Vec::new(),
    };
    let out_refs: Vec<&Path> = planned_outputs.iter().map(|p| p.as_path()).collect();
    validate_io_paths(&path_refs, &out_refs).unwrap_or_else(|e| die(&e.to_string()));

    let t0 = Instant::now();
    let db = SeqDb::from_fasta_files(&path_refs, seq_type_mode)
        .unwrap_or_else(|e| die(&format!("failed to read input FASTA: {}", e)));

    let result = run_linclust(&db, &cfg);
    let stats = summarize_clusters(&db, &result);
    let wall_s = t0.elapsed().as_secs_f64();

    match subcmd {
        "cluster" => {
            let in_strs: Vec<String> = inputs
                .iter()
                .map(|p| p.to_string_lossy().to_string())
                .collect();
            write_cluster_outputs(&out_target, &in_strs, &db, &cfg, &result, &stats, wall_s)
                .unwrap_or_else(|e| die(&format!("failed to write cluster outputs: {}", e)));
            eprintln!(
                "[linclust-rs] {} seqs ({}) -> {} clusters ({:.2}x compression, {:.1}% reduction) in {:.3}s",
                stats.input_seqs,
                db.seq_type.as_str(),
                stats.num_clusters,
                stats.compression_ratio,
                stats.reduction_pct,
                wall_s
            );
        }
        "derep-genes" => {
            let sample_names = match explicit_samples {
                Some(names) => {
                    if names.len() != inputs.len() {
                        die(&format!(
                            "--sample-names count ({}) does not match input files count ({})",
                            names.len(),
                            inputs.len()
                        ));
                    }
                    names
                }
                None => derive_sample_names(&inputs),
            };
            write_derep_outputs(
                Path::new(&out_target),
                &sample_names,
                &db,
                &cfg,
                &result,
                &stats,
                wall_s,
            )
            .unwrap_or_else(|e| die(&format!("failed to write derep-genes outputs: {}", e)));
            eprintln!(
                "[linclust-rs derep-genes] {} samples, {} seqs ({}) -> {} catalog clusters ({:.2}x compression) in {:.3}s",
                sample_names.len(),
                stats.input_seqs,
                db.seq_type.as_str(),
                stats.num_clusters,
                stats.compression_ratio,
                wall_s
            );
        }
        _ => unreachable!(),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(2);
    }
    match args[1].as_str() {
        "-h" | "--help" => print_usage(),
        "-V" | "--version" => println!("linclust-rs {}", VERSION),
        "cluster" => run_cli("cluster", &args[2..]),
        "derep-genes" => run_cli("derep-genes", &args[2..]),
        other => {
            die(&format!(
                "unknown subcommand '{}', expected 'cluster' or 'derep-genes'",
                other
            ));
        }
    }
}
