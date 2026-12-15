//! `nclb-euk-rs`: zero-dependency pure-Rust eukaryotic/fungal MAG binner,
//! megachimera peeler, and universal marker completeness/contamination estimator.

mod bin_cmd;
mod cluster;
mod features;
mod gz;
mod io;
mod linalg;
mod peel_cmd;
mod qc;

use std::path::PathBuf;
use std::process;

use bin_cmd::{run_bin, BinArgs};
use peel_cmd::{run_peel, PeelArgs};
use qc::{run_qc, QcArgs};

const VERSION: &str = "0.1.0";

fn print_usage() {
    eprintln!(
        "nclb-euk-rs {} — pure-Rust eukaryotic/fungal MAG binner, megachimera peeler, and QC estimator

USAGE:
  nclb-euk-rs bin  --fasta <contigs.fa[.gz]> -o <contig2bin.tsv> [OPTIONS]
  nclb-euk-rs peel --fasta <contigs.fa[.gz]> --bins <contig2bin.tsv> -o <refined.tsv> [OPTIONS]
  nclb-euk-rs qc   (--fasta <fa> [--bins <tsv>] | --bins-dir <dir>) -o <qc.tsv> [OPTIONS]

BIN OPTIONS:
  -f, --fasta <PATH>          Assembly FASTA (plain or .gz)
  -d, --depths <PATH>         Optional MetaBAT2 depths.txt[.gz] or multi-sample TSV
  --euk-ids <PATH>            Optional eukscreen-rs/Tiara TSV or plain contig ID list
  -o, --out <PATH>            Output contig2bin TSV
  --bins-dir <DIR>            Optional directory to write per-bin FASTA files
  --report <PATH>             Optional JSON summary report
  --min-contig-len <INT>      Minimum contig length bp (default: 2500)
  --min-bin-bp <INT>          Minimum bin size bp (default: 2000000)
  --max-bin-bp <INT>          Maximum expected eukaryotic bin size bp (default: 80000000)
  --keep-small                Retain clusters smaller than --min-bin-bp
  --prefix <STR>              Bin ID prefix (default: euk_bin)
  -t, --threads <INT>         Worker threads (default: 2)
  --seed <INT>                Deterministic RNG seed (default: 42)

PEEL OPTIONS:
  -f, --fasta <PATH>          Assembly FASTA (plain or .gz)
  -b, --bins <PATH>           Input contig2bin TSV
  -d, --depths <PATH>         Optional MetaBAT2 depths.txt[.gz] or multi-sample TSV
  --euk-ids <PATH>            Optional eukscreen-rs/Tiara TSV to focus peeling
  -o, --out <PATH>            Output refined contig2bin TSV
  --bins-dir <DIR>            Optional directory to write refined per-bin FASTA files
  --report <PATH>             Optional JSON peel report
  --min-contig-len <INT>      Minimum contig length bp (default: 1000)
  --mega-bp <INT>             Oversized megachimera threshold bp (default: 25000000)
  --inspect-min-bp <INT>      Minimum bin size for multimodal scan bp (default: 8000000)
  --min-daughter-bp <INT>     Minimum peeled daughter size bp (default: 2000000)
  --max-bin-bp <INT>          Maximum expected eukaryotic bin size bp (default: 80000000)
  --drop-unassigned           Drop small residual fragments (default: false; preserves remainders)
  -t, --threads <INT>         Worker threads (default: 2)
  --seed <INT>                Deterministic RNG seed (default: 42)

QC OPTIONS:
  -f, --fasta <PATH>          Single genome FASTA or full assembly FASTA (with --bins)
  -b, --bins <PATH>           Optional contig2bin TSV paired with --fasta
  --bins-dir <DIR>            Directory of per-bin FASTA files
  --hits <PATH>               Optional HMMER/DIAMOND/Bakta/2-col marker hits table
  --max-evalue <FLOAT>        Max E-value for external hits (default: 1e-5)
  --min-bitscore <FLOAT>      Min bitscore for external hits (default: 30.0)
  --euk-markers <PATH>        Optional custom eukaryotic universal marker TSV (default: embedded 60-family set)
  -o, --out <PATH>            Output QC metrics TSV
  --report <PATH>             Optional JSON QC report
  --min-contig-len <INT>      Minimum contig length bp (default: 500)
  -t, --threads <INT>         Worker threads (default: 2)
",
        VERSION
    );
}

fn next_val(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn parse_bin(args: &[String]) -> Result<BinArgs, String> {
    let mut cfg = BinArgs::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "-f" | "--fasta" | "-i" | "--input" => {
                cfg.fasta = PathBuf::from(next_val(args, &mut i, flag)?);
            }
            "-d" | "--depths" => {
                cfg.depths = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--euk-ids" | "--eukscreen" => {
                cfg.euk_ids = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "-o" | "--out" | "--output" => {
                cfg.out = PathBuf::from(next_val(args, &mut i, flag)?);
            }
            "--bins-dir" => {
                cfg.bins_dir = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--report" => {
                cfg.report = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--min-contig-len" | "-m" => {
                cfg.min_contig_len = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-contig-len".to_string())?;
            }
            "--min-bin-bp" => {
                cfg.min_bin_bp = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-bin-bp".to_string())?;
            }
            "--max-bin-bp" => {
                cfg.max_bin_bp = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --max-bin-bp".to_string())?;
            }
            "--keep-small" => cfg.keep_small = true,
            "--prefix" => cfg.bin_prefix = next_val(args, &mut i, flag)?,
            "-t" | "--threads" => {
                cfg.threads = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --threads".to_string())?;
            }
            "--seed" => {
                cfg.seed = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --seed".to_string())?;
            }
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            other => return Err(format!("unknown bin argument: {}", other)),
        }
        i += 1;
    }
    if cfg.fasta.as_os_str().is_empty() {
        return Err("bin requires --fasta".to_string());
    }
    if cfg.out.as_os_str().is_empty() {
        return Err("bin requires -o/--out".to_string());
    }
    Ok(cfg)
}

fn parse_peel(args: &[String]) -> Result<PeelArgs, String> {
    let mut cfg = PeelArgs::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "-f" | "--fasta" | "-i" | "--input" => {
                cfg.fasta = PathBuf::from(next_val(args, &mut i, flag)?);
            }
            "-b" | "--bins" => {
                cfg.bins = PathBuf::from(next_val(args, &mut i, flag)?);
            }
            "-d" | "--depths" => {
                cfg.depths = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--euk-ids" | "--eukscreen" => {
                cfg.euk_ids = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "-o" | "--out" | "--output" => {
                cfg.out = PathBuf::from(next_val(args, &mut i, flag)?);
            }
            "--bins-dir" => {
                cfg.bins_dir = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--report" => {
                cfg.report = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--min-contig-len" | "-m" => {
                cfg.min_contig_len = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-contig-len".to_string())?;
            }
            "--mega-bp" => {
                cfg.mega_bp = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --mega-bp".to_string())?;
            }
            "--inspect-min-bp" => {
                cfg.inspect_min_bp = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --inspect-min-bp".to_string())?;
            }
            "--min-daughter-bp" | "--min-bin-bp" => {
                cfg.min_daughter_bp = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-daughter-bp".to_string())?;
            }
            "--max-bin-bp" => {
                cfg.max_bin_bp = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --max-bin-bp".to_string())?;
            }
            "--drop-unassigned" => cfg.drop_unassigned = true,
            "-t" | "--threads" => {
                cfg.threads = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --threads".to_string())?;
            }
            "--seed" => {
                cfg.seed = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --seed".to_string())?;
            }
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            other => return Err(format!("unknown peel argument: {}", other)),
        }
        i += 1;
    }
    if cfg.fasta.as_os_str().is_empty() {
        return Err("peel requires --fasta".to_string());
    }
    if cfg.bins.as_os_str().is_empty() {
        return Err("peel requires --bins".to_string());
    }
    if cfg.out.as_os_str().is_empty() {
        return Err("peel requires -o/--out".to_string());
    }
    Ok(cfg)
}

fn parse_qc(args: &[String]) -> Result<QcArgs, String> {
    let mut cfg = QcArgs::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "-f" | "--fasta" | "-i" | "--input" => {
                cfg.fasta = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "-b" | "--bins" => {
                cfg.bins = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--bins-dir" => {
                cfg.bins_dir = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--hits" => {
                cfg.hits = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--max-evalue" => {
                cfg.max_evalue = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --max-evalue".to_string())?;
                if !cfg.max_evalue.is_finite() || cfg.max_evalue < 0.0 {
                    return Err("invalid --max-evalue: must be finite and >= 0".to_string());
                }
            }
            "--min-bitscore" => {
                cfg.min_bitscore = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-bitscore".to_string())?;
                if !cfg.min_bitscore.is_finite() {
                    return Err("invalid --min-bitscore: must be finite".to_string());
                }
            }
            "--euk-markers" => {
                cfg.euk_markers = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "-o" | "--out" | "--output" => {
                cfg.out = PathBuf::from(next_val(args, &mut i, flag)?);
            }
            "--report" => {
                cfg.report = Some(PathBuf::from(next_val(args, &mut i, flag)?));
            }
            "--min-contig-len" | "-m" => {
                cfg.min_contig_len = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --min-contig-len".to_string())?;
            }
            "-t" | "--threads" => {
                cfg.threads = next_val(args, &mut i, flag)?
                    .parse()
                    .map_err(|_| "invalid --threads".to_string())?;
            }
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            other => return Err(format!("unknown qc argument: {}", other)),
        }
        i += 1;
    }
    if cfg.fasta.is_none() && cfg.bins_dir.is_none() {
        return Err("qc requires --fasta or --bins-dir".to_string());
    }
    if cfg.out.as_os_str().is_empty() {
        return Err("qc requires -o/--out".to_string());
    }
    Ok(cfg)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        print_usage();
        process::exit(1);
    }

    let res = match args[0].as_str() {
        "-h" | "--help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("nclb-euk-rs {}", VERSION);
            Ok(())
        }
        "bin" => parse_bin(&args[1..]).and_then(|c| run_bin(&c)),
        "peel" => parse_peel(&args[1..]).and_then(|c| run_peel(&c)),
        "qc" => parse_qc(&args[1..]).and_then(|c| run_qc(&c)),
        other => Err(format!(
            "unknown subcommand '{}' (expected: bin, peel, qc)",
            other
        )),
    };

    if let Err(e) = res {
        eprintln!("error: {}", e);
        process::exit(2);
    }
}

#[cfg(test)]
mod tests;
