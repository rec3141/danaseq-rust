//! CLI entry point for `pangenome-rs`.

use std::env;
use std::path::PathBuf;
use std::process;

use pangenome_rs::io::OrfCallerMode;
use pangenome_rs::{run_build, BuildConfig};

fn print_usage() {
    eprintln!(
        "pangenome-rs v{} — Zero-dependency pure-Rust microbial pangenome analysis engine (Roary / Panaroo)

USAGE:
    pangenome-rs build -i <dir_or_files> -o <out_dir> [OPTIONS]

SUBCOMMANDS:
    build          Build microbial pangenome, paralog-split orthologs, Heaps' law openness,
                   core-genome alignment, and inline SVG report

OPTIONS (for `build`):
    -i, --input <PATH>         Input directory of .gff3/.faa/.fa[.gz] files (repeatable or comma-separated)
    -o, --out <DIR>            Output directory (default: pangenome_out)
    --ident <FLOAT>            Minimum protein identity in [0,1] or [0,100] (default: 0.95)
    --cov <FLOAT>              Minimum bidirectional coverage in [0,1] or [0,100] (default: 0.80)
    --core-thresh <FLOAT>      Core / soft-core threshold for tiers & core MSA (default: 0.95)
    --split-paralogs           Enable Panaroo/Roary 2-gene synteny-aware paralog splitting
    --no-split-paralogs        Disable paralog splitting
    --orfcaller <MODE>         ORF caller for raw .fa genomes: auto|orfcall-rs|builtin (default: auto)
    --perms <INT>              Random genome permutations for Heaps' law (default: 100)
    --seed <INT>               PRNG seed for rarefaction permutations (default: 42)
    --max-core-genes <INT>     Optional cap on single-copy core genes in MSA (0 = all, default: 0)
    --min-aa <INT>             Minimum protein length in amino acids (default: 10)
    --svg <FILE>               Custom path for standalone SVG report (default: <out_dir>/pangenome_report.svg)
    --title <TEXT>             Title for SVG report
    -t, --threads <INT>        Worker threads (default: 2)
    -q, --quiet                Suppress stderr progress logs
    -V, --version              Print version and exit
    -h, --help                 Print help and exit",
        env!("CARGO_PKG_VERSION")
    );
}

fn parse_fraction(raw: &str, flag: &str) -> Result<f64, String> {
    let v: f64 = raw
        .parse()
        .map_err(|_| format!("invalid float '{}' for {}", raw, flag))?;
    let norm = if v > 1.0 && v <= 100.0 { v / 100.0 } else { v };
    if !(0.0..=1.0).contains(&norm) {
        return Err(format!("{} value {} out of range [0,1] (or [0,100])", flag, v));
    }
    Ok(norm)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    match args[1].as_str() {
        "-h" | "--help" | "help" => {
            print_usage();
            return;
        }
        "-V" | "--version" => {
            println!("pangenome-rs {}", env!("CARGO_PKG_VERSION"));
            return;
        }
        "build" => {}
        other => {
            eprintln!("error: unknown subcommand '{}'\n", other);
            print_usage();
            process::exit(1);
        }
    }

    let mut cfg = BuildConfig::default();
    let mut i = 2usize;
    while i < args.len() {
        let arg = args[i].as_str();
        let next_val = |idx: &mut usize, name: &str| -> String {
            if *idx + 1 >= args.len() {
                eprintln!("error: missing value for {}", name);
                process::exit(1);
            }
            *idx += 1;
            args[*idx].clone()
        };

        match arg {
            "-h" | "--help" => {
                print_usage();
                return;
            }
            "-V" | "--version" => {
                println!("pangenome-rs {}", env!("CARGO_PKG_VERSION"));
                return;
            }
            "-i" | "--input" => {
                let val = next_val(&mut i, arg);
                for part in val.split(',') {
                    let trimmed = part.trim();
                    if !trimmed.is_empty() {
                        cfg.inputs.push(PathBuf::from(trimmed));
                    }
                }
            }
            "-o" | "--out" | "--output" => {
                cfg.out_dir = PathBuf::from(next_val(&mut i, arg));
            }
            "--ident" | "--identity" => {
                let v = next_val(&mut i, arg);
                match parse_fraction(&v, arg) {
                    Ok(f) => cfg.ident = f,
                    Err(e) => {
                        eprintln!("error: {}", e);
                        process::exit(1);
                    }
                }
            }
            "--cov" | "--coverage" => {
                let v = next_val(&mut i, arg);
                match parse_fraction(&v, arg) {
                    Ok(f) => cfg.cov = f,
                    Err(e) => {
                        eprintln!("error: {}", e);
                        process::exit(1);
                    }
                }
            }
            "--core-thresh" | "--core-threshold" => {
                let v = next_val(&mut i, arg);
                match parse_fraction(&v, arg) {
                    Ok(f) => cfg.core_thresh = f,
                    Err(e) => {
                        eprintln!("error: {}", e);
                        process::exit(1);
                    }
                }
            }
            "--split-paralogs" => cfg.split_paralogs = true,
            "--no-split-paralogs" => cfg.split_paralogs = false,
            "--orfcaller" => {
                let v = next_val(&mut i, arg);
                match OrfCallerMode::parse(&v) {
                    Ok(m) => cfg.orfcaller = m,
                    Err(e) => {
                        eprintln!("error: {}", e);
                        process::exit(1);
                    }
                }
            }
            "--perms" | "--permutations" => {
                let v = next_val(&mut i, arg);
                cfg.permutations = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid integer '{}' for {}", v, arg);
                    process::exit(1);
                });
            }
            "--seed" => {
                let v = next_val(&mut i, arg);
                cfg.seed = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid integer '{}' for {}", v, arg);
                    process::exit(1);
                });
            }
            "--max-core-genes" => {
                let v = next_val(&mut i, arg);
                cfg.max_core_genes = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid integer '{}' for {}", v, arg);
                    process::exit(1);
                });
            }
            "--min-aa" => {
                let v = next_val(&mut i, arg);
                cfg.min_aa_len = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid integer '{}' for {}", v, arg);
                    process::exit(1);
                });
            }
            "--svg" => {
                cfg.svg_path = Some(PathBuf::from(next_val(&mut i, arg)));
            }
            "--title" => {
                cfg.title = next_val(&mut i, arg);
            }
            "-t" | "--threads" => {
                let v = next_val(&mut i, arg);
                let t: usize = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid integer '{}' for {}", v, arg);
                    process::exit(1);
                });
                cfg.threads = t.max(1);
            }
            "-q" | "--quiet" => cfg.quiet = true,
            other => {
                eprintln!("error: unknown option '{}'\n", other);
                print_usage();
                process::exit(1);
            }
        }
        i += 1;
    }

    if cfg.inputs.is_empty() {
        eprintln!("error: --input <dir_or_files> is required\n");
        print_usage();
        process::exit(1);
    }

    if let Err(e) = run_build(&cfg) {
        eprintln!("error: {}", e);
        process::exit(1);
    }
}
