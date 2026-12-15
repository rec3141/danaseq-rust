//! `live-db-rs` CLI: pure-Rust replacement for `danaSeq/nanopore_live` database
//! ingestion (`import_all.py`), multi-run R rollup (`47/48/49_*.r`), and live
//! dashboard JSON preprocessing (`viz/preprocess/preprocess.py`).

mod ingest;
mod io;
mod json;
mod merge_runs;
mod parsers;
mod sqlite;
mod viz_export;

#[cfg(test)]
mod tests;

use std::env;
use std::path::PathBuf;
use std::process;

use ingest::{run_ingest, IngestConfig};
use merge_runs::{run_merge_runs, MergeRunsConfig};
use sqlite::sqlite_version;
use viz_export::{run_viz_export, VizExportConfig};

fn usage() {
    eprintln!(
        "live-db-rs 0.1.0 (SQLite {})\n\
         Pure-Rust database ingestion, multi-run taxonomic rollup, and live dashboard exporter.\n\n\
         USAGE:\n\
         \tlive-db-rs ingest <barcode_or_run_dir> [OPTIONS]\n\
         \tlive-db-rs merge-runs --input <dir>... --output <dir> [OPTIONS]\n\
         \tlive-db-rs viz-export --input <dir> --output <dir> [OPTIONS]\n\n\
         SUBCOMMANDS:\n\
         \tingest      Ingest per-chunk Kraken2/SendSketch/Mapping/Protein/Tetramer/Bakta/Prokka outputs into SQLite WAL\n\
         \t            Options: --db-name <dana.sqlite> --threads <N> --snapshot-dir <dir> --no-sqlite --force-reparse --watch <secs> --min-file-age <secs>\n\
         \tmerge-runs  Aggregate barcode x taxon matrices (reads/bases/rel%/RPM/meanQ/meanLen/LCA) + optional merged SQLite DB\n\
         \t            Options: --input <dir> (repeatable) --output <dir> --db-name <dana.sqlite> --ranks <P,C,O,F,G,S>\n\
         \t                     --filter-mode <none|standard|strict> --min-reads <N> --min-rpm <F> --min-prevalence <F>\n\
         \t                     --filter-contaminants --merged-db <path> --threads <N>\n\
         \tviz-export  Export RFC 8259 dashboard JSON bundles (preprocess.py parity + run_summary/barcodes/taxonomy/mapping/proteins/chunks)\n\
         \t            Options: --input <dir> --output <dir> --db-name <dana.sqlite> --metadata <tsv>\n\
         \t                     --sketch-distances <tsv> --mapping-refs <dir> --threads <N>",
        sqlite_version()
    );
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    if *i + 1 >= args.len() {
        return Err(format!("missing value for {}", flag));
    }
    *i += 1;
    Ok(args[*i].clone())
}

fn cmd_ingest(args: &[String]) -> Result<(), String> {
    let mut input: Option<PathBuf> = None;
    let mut db_name = "dana.sqlite".to_string();
    let mut threads = 2usize;
    let mut snapshot_dir: Option<PathBuf> = None;
    let mut no_sqlite = false;
    let mut force_reparse = false;
    let mut watch_secs: Option<u64> = None;
    let mut min_file_age_secs: Option<u64> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" | "--input" => input = Some(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "--db-name" => db_name = next_arg(args, &mut i, "--db-name")?,
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads")?;
            }
            "--snapshot-dir" => {
                snapshot_dir = Some(PathBuf::from(next_arg(args, &mut i, "--snapshot-dir")?));
            }
            "--no-sqlite" => no_sqlite = true,
            "--force-reparse" => force_reparse = true,
            "--watch" => {
                watch_secs = Some(
                    next_arg(args, &mut i, "--watch")?
                        .parse::<u64>()
                        .map_err(|_| "invalid --watch")?,
                );
            }
            "--min-file-age" => {
                min_file_age_secs = Some(
                    next_arg(args, &mut i, "--min-file-age")?
                        .parse::<u64>()
                        .map_err(|_| "invalid --min-file-age")?,
                );
            }
            "-h" | "--help" => {
                usage();
                return Ok(());
            }
            pos if !pos.starts_with('-') && input.is_none() => {
                input = Some(PathBuf::from(pos));
            }
            other => return Err(format!("unknown ingest flag: {}", other)),
        }
        i += 1;
    }

    let input = input.ok_or_else(|| "ingest requires <barcode_or_run_dir> or --input".to_string())?;
    let effective_min_age = min_file_age_secs.unwrap_or_else(|| {
        if matches!(watch_secs, Some(s) if s > 0) {
            2
        } else {
            0
        }
    });
    let cfg = IngestConfig {
        input,
        db_name,
        threads: threads.max(1),
        snapshot_dir,
        no_sqlite,
        force_reparse,
        watch_secs,
        min_file_age_secs: effective_min_age,
    };
    run_ingest(&cfg)?;
    Ok(())
}

fn cmd_merge_runs(args: &[String]) -> Result<(), String> {
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut output_dir: Option<PathBuf> = None;
    let mut db_name = "dana.sqlite".to_string();
    let mut ranks: Vec<String> = vec!["P".into(), "C".into(), "O".into(), "F".into(), "G".into(), "S".into()];
    let mut threads = 2usize;
    let mut filter_mode = "none".to_string();
    let mut min_reads = 0i64;
    let mut min_rpm = 0.0f64;
    let mut min_prevalence = 0.0f64;
    let mut filter_contaminants = false;
    let mut merged_db: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" | "--input" => inputs.push(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "-o" | "--output" => output_dir = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--db-name" => db_name = next_arg(args, &mut i, "--db-name")?,
            "--ranks" => {
                ranks = next_arg(args, &mut i, "--ranks")?
                    .split(',')
                    .map(|s| s.trim().to_uppercase())
                    .filter(|s| !s.is_empty())
                    .collect();
            }
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads")?;
            }
            "--filter-mode" => filter_mode = next_arg(args, &mut i, "--filter-mode")?,
            "--min-reads" => {
                min_reads = next_arg(args, &mut i, "--min-reads")?
                    .parse::<i64>()
                    .map_err(|_| "invalid --min-reads")?;
            }
            "--min-rpm" => {
                min_rpm = next_arg(args, &mut i, "--min-rpm")?
                    .parse::<f64>()
                    .map_err(|_| "invalid --min-rpm")?;
            }
            "--min-prevalence" => {
                min_prevalence = next_arg(args, &mut i, "--min-prevalence")?
                    .parse::<f64>()
                    .map_err(|_| "invalid --min-prevalence")?;
            }
            "--filter-contaminants" => filter_contaminants = true,
            "--merged-db" => merged_db = Some(PathBuf::from(next_arg(args, &mut i, "--merged-db")?)),
            "-h" | "--help" => {
                usage();
                return Ok(());
            }
            pos if !pos.starts_with('-') => inputs.push(PathBuf::from(pos)),
            other => return Err(format!("unknown merge-runs flag: {}", other)),
        }
        i += 1;
    }

    if inputs.is_empty() {
        return Err("merge-runs requires at least one --input".to_string());
    }
    let output_dir = output_dir.ok_or_else(|| "merge-runs requires --output".to_string())?;
    let cfg = MergeRunsConfig {
        inputs,
        output_dir,
        db_name,
        ranks,
        threads: threads.max(1),
        filter_mode,
        min_reads,
        min_rpm,
        min_prevalence,
        filter_contaminants,
        merged_db,
    };
    run_merge_runs(&cfg)?;
    Ok(())
}

fn cmd_viz_export(args: &[String]) -> Result<(), String> {
    let mut input: Option<PathBuf> = None;
    let mut output_dir: Option<PathBuf> = None;
    let mut db_name = "dana.sqlite".to_string();
    let mut metadata_path: Option<PathBuf> = None;
    let mut sketch_distances_path: Option<PathBuf> = None;
    let mut mapping_refs_dir: Option<PathBuf> = None;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" | "--input" => input = Some(PathBuf::from(next_arg(args, &mut i, "--input")?)),
            "-o" | "--output" => output_dir = Some(PathBuf::from(next_arg(args, &mut i, "--output")?)),
            "--db-name" => db_name = next_arg(args, &mut i, "--db-name")?,
            "--metadata" => metadata_path = Some(PathBuf::from(next_arg(args, &mut i, "--metadata")?)),
            "--sketch-distances" => {
                sketch_distances_path =
                    Some(PathBuf::from(next_arg(args, &mut i, "--sketch-distances")?));
            }
            "--mapping-refs" => {
                mapping_refs_dir = Some(PathBuf::from(next_arg(args, &mut i, "--mapping-refs")?));
            }
            "-t" | "--threads" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads")?;
            }
            "-h" | "--help" => {
                usage();
                return Ok(());
            }
            other => return Err(format!("unknown viz-export flag: {}", other)),
        }
        i += 1;
    }

    let input = input.ok_or_else(|| "viz-export requires --input".to_string())?;
    let output_dir = output_dir.ok_or_else(|| "viz-export requires --output".to_string())?;
    let cfg = VizExportConfig {
        input,
        output_dir,
        db_name,
        metadata_path,
        sketch_distances_path,
        mapping_refs_dir,
        threads: threads.max(1),
    };
    run_viz_export(&cfg)?;
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        usage();
        process::exit(1);
    }
    let res = match args[1].as_str() {
        "ingest" => cmd_ingest(&args[2..]),
        "merge-runs" => cmd_merge_runs(&args[2..]),
        "viz-export" => cmd_viz_export(&args[2..]),
        "-h" | "--help" | "help" => {
            usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("live-db-rs 0.1.0 (sqlite {})", sqlite_version());
            Ok(())
        }
        other => Err(format!("unknown subcommand: {}", other)),
    };
    if let Err(e) = res {
        eprintln!("[ERROR] {}", e);
        process::exit(1);
    }
}
