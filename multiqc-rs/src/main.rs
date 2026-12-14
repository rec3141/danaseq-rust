//! CLI entrypoint for `multiqc-rs`, a zero-dependency pure-Rust unified metagenomic QC and interactive HTML/SVG report generator.

mod charts;
mod html;
mod io;
mod json;
mod krona;
mod model;
mod parsers;

#[cfg(test)]
mod tests;

use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::html::render_html_report;
use crate::parsers::scan_paths;

struct CliConfig {
    inputs: Vec<PathBuf>,
    out_html: Option<PathBuf>,
    out_json: Option<PathBuf>,
    title: String,
    threads: usize,
    max_depth: usize,
}

fn print_help() {
    eprintln!(
        "multiqc-rs v{} — Unified pure-Rust metagenomic QC & interactive HTML/SVG report generator\n\
         \n\
         USAGE:\n\
           multiqc-rs scan <DIR_OR_FILE>... [OPTIONS]\n\
           multiqc-rs <DIR_OR_FILE>... [OPTIONS]\n\
         \n\
         OPTIONS:\n\
           --out-html, -o <FILE>   Output self-contained interactive HTML5 report\n\
           --out-json, -j <FILE>   Output machine-readable multiqc_data.json\n\
           --title <STR>           Report title [default: danaSeq MultiQC Report]\n\
           --threads, -t <N>       Parallel scanning worker threads [default: 2]\n\
           --max-depth <N>         Maximum directory recursion depth [default: 6]\n\
           -h, --help              Show this help message\n\
           -V, --version           Print version\n",
        env!("CARGO_PKG_VERSION")
    );
}

fn parse_args(args: &[String]) -> Result<CliConfig, String> {
    if args.len() <= 1 {
        print_help();
        std::process::exit(0);
    }

    let mut inputs = Vec::new();
    let mut out_html: Option<PathBuf> = None;
    let mut out_json: Option<PathBuf> = None;
    let mut title = "danaSeq MultiQC Report".to_string();
    let mut threads = 2usize;
    let mut max_depth = 6usize;

    let mut i = 1usize;
    if args.get(1).map(|s| s.as_str()) == Some("scan") {
        i = 2;
    }

    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_help();
                std::process::exit(0);
            }
            "-V" | "--version" => {
                println!("multiqc-rs {}", env!("CARGO_PKG_VERSION"));
                std::process::exit(0);
            }
            "--out-html" | "-o" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "missing value for --out-html".to_string())?;
                out_html = Some(PathBuf::from(v));
            }
            "--out-json" | "-j" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "missing value for --out-json".to_string())?;
                out_json = Some(PathBuf::from(v));
            }
            "--title" => {
                i += 1;
                title = args
                    .get(i)
                    .ok_or_else(|| "missing value for --title".to_string())?
                    .clone();
            }
            "--threads" | "-t" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "missing value for --threads".to_string())?;
                threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads value: {v}"))?
                    .max(1);
            }
            "--max-depth" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "missing value for --max-depth".to_string())?;
                max_depth = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --max-depth value: {v}"))?;
            }
            arg if arg.starts_with('-') => {
                return Err(format!("unknown option: {arg}"));
            }
            path => {
                inputs.push(PathBuf::from(path));
            }
        }
        i += 1;
    }

    if inputs.is_empty() {
        return Err("at least one input directory or file is required".to_string());
    }
    if out_html.is_none() && out_json.is_none() {
        out_html = Some(PathBuf::from("multiqc_report.html"));
        out_json = Some(PathBuf::from("multiqc_data.json"));
    }

    Ok(CliConfig {
        inputs,
        out_html,
        out_json,
        title,
        threads,
        max_depth,
    })
}

fn ensure_parent(path: &Path) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {e}", parent.display()))?;
        }
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cfg = match parse_args(&args) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("[multiqc-rs] error: {e}");
            std::process::exit(2);
        }
    };

    let t0 = Instant::now();
    let report = scan_paths(&cfg.inputs, cfg.threads, cfg.max_depth, cfg.title);

    if let Some(ref html_path) = cfg.out_html {
        if let Err(e) = ensure_parent(html_path) {
            eprintln!("[multiqc-rs] error: {e}");
            std::process::exit(1);
        }
        let html_doc = render_html_report(&report);
        if let Err(e) = fs::write(html_path, html_doc.as_bytes()) {
            eprintln!(
                "[multiqc-rs] error writing {}: {e}",
                html_path.display()
            );
            std::process::exit(1);
        }
    }

    if let Some(ref json_path) = cfg.out_json {
        if let Err(e) = ensure_parent(json_path) {
            eprintln!("[multiqc-rs] error: {e}");
            std::process::exit(1);
        }
        let json_doc = report.to_json();
        if let Err(e) = fs::write(json_path, json_doc.as_bytes()) {
            eprintln!(
                "[multiqc-rs] error writing {}: {e}",
                json_path.display()
            );
            std::process::exit(1);
        }
    }

    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let mods: Vec<String> = report
        .module_counts()
        .into_iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect();
    eprintln!(
        "[multiqc-rs] scanned {} files, parsed {} across {} module(s) [{}] in {:.2} ms",
        report.files_scanned,
        report.files_parsed,
        mods.len(),
        mods.join(", "),
        elapsed_ms
    );
}
