//! `filtlong-rs` — zero-dependency pure-Rust Nanopore read QC, filtering,
//! validation, and statistics CLI.

mod fastq;
mod filter;
mod gzip;
mod quality;
mod stats;
mod validate;

#[cfg(test)]
mod tests;

use std::env;
use std::path::PathBuf;
use std::process;

use filter::{run_filter, FilterConfig};
use quality::parse_bp_arg;
use stats::{run_stats_cli, StatsConfig};
use validate::{run_validate_cli, ValidateConfig};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_main_help() {
    eprintln!(
        "filtlong-rs {VERSION} — Pure-Rust Nanopore read filtering, validation, and QC\n\
         \n\
         USAGE:\n\
         \tfiltlong-rs <SUBCOMMAND> [OPTIONS] [INPUT...]\n\
         \n\
         SUBCOMMANDS:\n\
         \tfilter      Filter and rank Nanopore reads by exact Phred Q, window Q, and length\n\
         \tvalidate    Strictly validate plain/gzip FASTQ integrity and emit <reads> <bases> + JSON QC\n\
         \tstats       Compute fast Nanopore run QC summary (N50, median Q, Q10/Q15/Q20%, histogram)\n\
         \n\
         Run `filtlong-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

fn print_filter_help() {
    eprintln!(
        "filtlong-rs filter — Quality/length filtering and Filtlong-style read selection\n\
         \n\
         USAGE:\n\
         \tfiltlong-rs filter [OPTIONS] [INPUT.fq[.gz] ...]\n\
         \n\
         OPTIONS:\n\
         \t-l, --min-length <N>        Minimum read length after crop (default: 0; suffixes k/m/g)\n\
         \t-L, --max-length <N>        Maximum read length after crop (optional)\n\
         \t-q, --min-mean-q <F>        Minimum exact Phred mean Q (default: 0.0; disabled)\n\
         \t    --min-window-q <F>      Minimum sliding-window Phred Q (default: 0.0; disabled)\n\
         \t    --min_mean_q <F>        Filtlong-compatible minimum mean accuracy % (0-100 scale)\n\
         \t    --min_window_q <F>      Filtlong-compatible minimum window accuracy % (0-100 scale)\n\
         \t-w, --window-size <N>       Sliding window size in bp (default: 250)\n\
         \t-t, --target-bases <N>      Keep top-scoring reads up to N bp (two-pass; suffixes k/m/g)\n\
         \t-p, --keep-percent <F>      Keep top-scoring reads up to F% of input bases (two-pass)\n\
         \t    --length-weight <F>     Weight for length score (default: 1.0)\n\
         \t    --mean-q-weight <F>     Weight for mean quality score (default: 1.0)\n\
         \t    --window-q-weight <F>   Weight for window quality score (default: 1.0)\n\
         \t    --headcrop <N>          Trim N bases from read start before filtering (default: 0)\n\
         \t    --tailcrop <N>          Trim N bases from read end before filtering (default: 0)\n\
         \t    --to-fasta              Emit FASTA (>id\\nseq\\n) instead of FASTQ\n\
         \t    --dedupe                Drop duplicate read IDs\n\
         \t-D, --no-dedupe             Disable deduplication (default)\n\
         \t    --exclude-ids <FILE>    Drop read IDs listed one per line in FILE\n\
         \t    --nano-hq               Require mean error <= 5% (Q13.01) and report nano-hq fit\n\
         \t    --nano-hq-check         Report nano-hq 5% error envelope fit without dropping\n\
         \t-o, --output <PATH>         Output file (.gz auto-compressed; default: stdout)\n\
         \t-z, --gzip-level <1-9>      Gzip compression level for .gz output (default: 3)\n\
         \t-j, --threads <N>           Worker/pipeline threads (default: 2)\n\
         \t    --json <PATH>           Write JSON filter summary to PATH\n\
         \t    --verbose               Print per-read score breakdown to stderr\n\
         \t-h, --help                  Show this help"
    );
}

fn print_validate_help() {
    eprintln!(
        "filtlong-rs validate — Strict plain/gzip FASTQ validation and salvage\n\
         \n\
         USAGE:\n\
         \tfiltlong-rs validate [OPTIONS] [INPUT.fq[.gz] ...]\n\
         \n\
         OPTIONS:\n\
         \t    --json <PATH>           Write JSON QC stats to PATH (or '-' for stdout)\n\
         \t    --salvage <PATH>        Recover intact records from damaged .fastq.gz to PATH\n\
         \t-z, --gzip-level <1-9>      Gzip compression level for --salvage .gz output (default: 3)\n\
         \t-j, --threads <N>           Worker/pipeline threads (default: 2)\n\
         \t-h, --help                  Show this help"
    );
}

fn print_stats_help() {
    eprintln!(
        "filtlong-rs stats — Fast Nanopore run QC statistics\n\
         \n\
         USAGE:\n\
         \tfiltlong-rs stats [OPTIONS] [INPUT.fq[.gz] ...]\n\
         \n\
         OPTIONS:\n\
         \t    --json                  Emit JSON summary to stdout\n\
         \t    --json-out <PATH>       Write JSON summary to PATH\n\
         \t-j, --threads <N>           Worker/pipeline threads (default: 2)\n\
         \t-h, --help                  Show this help"
    );
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("missing value for {flag}"))
}

fn parse_filter_args(args: &[String]) -> Result<Option<FilterConfig>, String> {
    let mut cfg = FilterConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_filter_help();
                return Ok(None);
            }
            "-l" | "--min-length" | "--min_length" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.min_length = parse_bp_arg(&v)? as usize;
            }
            "-L" | "--max-length" | "--max_length" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.max_length = Some(parse_bp_arg(&v)? as usize);
            }
            "-q" | "--min-mean-q" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.min_mean_q = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
            }
            "--min_mean_q" => {
                let v = next_arg(args, &mut i, a)?;
                let acc = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
                if !acc.is_finite() || !(0.0..=100.0).contains(&acc) {
                    return Err(format!("{a} must be in [0, 100] accuracy %, got {acc}"));
                }
                cfg.min_mean_acc = acc;
            }
            "--min-window-q" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.min_window_q = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
            }
            "--min_window_q" => {
                let v = next_arg(args, &mut i, a)?;
                let acc = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
                if !acc.is_finite() || !(0.0..=100.0).contains(&acc) {
                    return Err(format!("{a} must be in [0, 100] accuracy %, got {acc}"));
                }
                cfg.min_window_acc = acc;
            }
            "-w" | "--window-size" | "--window_size" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.window_size = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid integer for {a}: '{v}'"))?;
            }
            "-t" | "--target-bases" | "--target_bases" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.target_bases = Some(parse_bp_arg(&v)?);
            }
            "-p" | "--keep-percent" | "--keep_percent" => {
                let v = next_arg(args, &mut i, a)?;
                let pct = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
                if !pct.is_finite() || pct <= 0.0 || pct > 100.0 {
                    return Err(format!("{a} must be in (0, 100], got {pct}"));
                }
                cfg.keep_percent = Some(pct);
            }
            "--length-weight" | "--length_weight" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.weights.length_weight = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
            }
            "--mean-q-weight" | "--mean_q_weight" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.weights.mean_q_weight = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
            }
            "--window-q-weight" | "--window_q_weight" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.weights.window_q_weight = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float for {a}: '{v}'"))?;
            }
            "--headcrop" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.headcrop = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid integer for {a}: '{v}'"))?;
            }
            "--tailcrop" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.tailcrop = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid integer for {a}: '{v}'"))?;
            }
            "--to-fasta" | "--to_fasta" => cfg.to_fasta = true,
            "--dedupe" => cfg.dedupe = true,
            "-D" | "--no-dedupe" | "--no_dedupe" => cfg.dedupe = false,
            "--exclude-ids" | "--exclude_ids" => {
                cfg.exclude_ids = Some(PathBuf::from(next_arg(args, &mut i, a)?));
            }
            "--nano-hq" | "--nano_hq" => cfg.nano_hq = true,
            "--nano-hq-check" | "--nano_hq_check" => cfg.nano_hq_check = true,
            "-o" | "--output" => {
                cfg.output = Some(PathBuf::from(next_arg(args, &mut i, a)?));
            }
            "-z" | "--gzip-level" | "--gzip_level" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.gzip_level = v
                    .parse::<u8>()
                    .map_err(|_| format!("invalid gzip level for {a}: '{v}'"))?;
            }
            "-j" | "--threads" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid integer for {a}: '{v}'"))?
                    .max(1);
            }
            "--json" => {
                cfg.json_out = Some(PathBuf::from(next_arg(args, &mut i, a)?));
            }
            "--verbose" => cfg.verbose = true,
            "--" => {
                i += 1;
                while i < args.len() {
                    cfg.inputs.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                break;
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(format!("unknown filter option: '{s}'"));
            }
            _ => cfg.inputs.push(PathBuf::from(a)),
        }
        i += 1;
    }
    Ok(Some(cfg))
}

fn parse_validate_args(args: &[String]) -> Result<Option<ValidateConfig>, String> {
    let mut cfg = ValidateConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_validate_help();
                return Ok(None);
            }
            "--json" => {
                cfg.json_out = Some(PathBuf::from(next_arg(args, &mut i, a)?));
            }
            "--salvage" => {
                cfg.salvage_out = Some(PathBuf::from(next_arg(args, &mut i, a)?));
            }
            "-z" | "--gzip-level" | "--gzip_level" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.gzip_level = v
                    .parse::<u8>()
                    .map_err(|_| format!("invalid gzip level for {a}: '{v}'"))?;
            }
            "-j" | "--threads" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid integer for {a}: '{v}'"))?
                    .max(1);
            }
            "--" => {
                i += 1;
                while i < args.len() {
                    cfg.inputs.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                break;
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(format!("unknown validate option: '{s}'"));
            }
            _ => cfg.inputs.push(PathBuf::from(a)),
        }
        i += 1;
    }
    Ok(Some(cfg))
}

fn parse_stats_args(args: &[String]) -> Result<Option<StatsConfig>, String> {
    let mut cfg = StatsConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_stats_help();
                return Ok(None);
            }
            "--json" => cfg.json = true,
            "--json-out" | "--json_out" => {
                cfg.json_out = Some(PathBuf::from(next_arg(args, &mut i, a)?));
            }
            "-j" | "--threads" => {
                let v = next_arg(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid integer for {a}: '{v}'"))?
                    .max(1);
            }
            "--" => {
                i += 1;
                while i < args.len() {
                    cfg.inputs.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                break;
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(format!("unknown stats option: '{s}'"));
            }
            _ => cfg.inputs.push(PathBuf::from(a)),
        }
        i += 1;
    }
    Ok(Some(cfg))
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_main_help();
        process::exit(1);
    }

    match args[0].as_str() {
        "-h" | "--help" => {
            print_main_help();
            process::exit(0);
        }
        "-V" | "--version" => {
            println!("filtlong-rs {VERSION}");
            process::exit(0);
        }
        "filter" => match parse_filter_args(&args[1..]) {
            Ok(Some(cfg)) => {
                if let Err(e) = run_filter(&cfg) {
                    eprintln!("[ERROR] filter failed: {e}");
                    process::exit(1);
                }
            }
            Ok(None) => process::exit(0),
            Err(e) => {
                eprintln!("[ERROR] {e}");
                process::exit(2);
            }
        },
        "validate" => match parse_validate_args(&args[1..]) {
            Ok(Some(cfg)) => {
                if let Err(e) = run_validate_cli(&cfg) {
                    eprintln!("[ERROR] validation failed: {e}");
                    process::exit(1);
                }
            }
            Ok(None) => process::exit(0),
            Err(e) => {
                eprintln!("[ERROR] {e}");
                process::exit(2);
            }
        },
        "stats" => match parse_stats_args(&args[1..]) {
            Ok(Some(cfg)) => {
                if let Err(e) = run_stats_cli(&cfg) {
                    eprintln!("[ERROR] stats failed: {e}");
                    process::exit(1);
                }
            }
            Ok(None) => process::exit(0),
            Err(e) => {
                eprintln!("[ERROR] {e}");
                process::exit(2);
            }
        },
        other => {
            eprintln!("[ERROR] unknown subcommand: '{other}'");
            print_main_help();
            process::exit(2);
        }
    }
}
