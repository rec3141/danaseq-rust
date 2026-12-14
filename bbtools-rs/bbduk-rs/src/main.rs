//! `bbduk-rs`: Zero-dependency pure-Rust drop-in CLI for BBTools
//! `bbduk.sh`, `clumpify.sh`, `filterbytile.sh`, and `bbmerge.sh`.

mod bbduk;
mod bbmerge;
mod cli;
mod clumpify;
mod filterbytile;
mod io;
mod kmer;
mod qc;
mod refs;
#[cfg(test)]
mod tests;

use std::env;
use std::path::Path;
use std::process;

use crate::cli::ParsedArgs;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tool {
    Bbduk,
    Clumpify,
    FilterByTile,
    Bbmerge,
}

fn detect_tool_from_argv0(argv0: &str) -> Option<Tool> {
    let base = Path::new(argv0)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let trimmed = base.strip_suffix(".sh").unwrap_or(&base);
    match trimmed {
        "bbduk" => Some(Tool::Bbduk),
        "clumpify" => Some(Tool::Clumpify),
        "filterbytile" => Some(Tool::FilterByTile),
        "bbmerge" | "bbmerge-auto" => Some(Tool::Bbmerge),
        _ => None,
    }
}

fn parse_subcommand(arg: &str) -> Option<Tool> {
    match arg.to_ascii_lowercase().as_str() {
        "bbduk" | "bbduk.sh" => Some(Tool::Bbduk),
        "clumpify" | "clumpify.sh" => Some(Tool::Clumpify),
        "filterbytile" | "filterbytile.sh" => Some(Tool::FilterByTile),
        "bbmerge" | "bbmerge.sh" | "bbmerge-auto" | "bbmerge-auto.sh" => Some(Tool::Bbmerge),
        _ => None,
    }
}

fn main() {
    let raw_args: Vec<String> = env::args().collect();
    let argv0 = raw_args.first().map(String::as_str).unwrap_or("bbduk-rs");
    let rest = if raw_args.len() > 1 {
        &raw_args[1..]
    } else {
        &[]
    };

    let (tool, tool_args) = if let Some(t) = detect_tool_from_argv0(argv0) {
        (t, rest)
    } else if let Some(first) = rest.first() {
        if let Some(t) = parse_subcommand(first) {
            (t, &rest[1..])
        } else {
            (Tool::Bbduk, rest)
        }
    } else {
        print_top_help();
        return;
    };

    let parsed = match ParsedArgs::parse(tool_args) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("[ERROR] {e}");
            process::exit(2);
        }
    };

    if parsed.kv.contains_key("version") {
        println!("bbduk-rs {}", env!("CARGO_PKG_VERSION"));
        return;
    }

    let result = match tool {
        Tool::Bbduk => bbduk::run_bbduk(&parsed),
        Tool::Clumpify => clumpify::run_clumpify(&parsed),
        Tool::FilterByTile => filterbytile::run_filterbytile(&parsed),
        Tool::Bbmerge => bbmerge::run_bbmerge(&parsed),
    };

    if let Err(e) = result {
        eprintln!("[ERROR] {e}");
        process::exit(1);
    }
}

fn print_top_help() {
    eprintln!(
        "bbduk-rs {} - Pure-Rust drop-in CLI for BBTools (bbduk, clumpify, filterbytile, bbmerge)\n\
         \n\
         Usage:\n\
           bbduk-rs [bbduk]        in=<fq|fa> [in2=<fq|fa>] out=<fq|fa> [ref=...] [k=...] [qtrim=...] ...\n\
           bbduk-rs clumpify       in=<fq> [in2=<fq>] out=<fq> [dedupe] [optical] [ecc] ...\n\
           bbduk-rs filterbytile   in=<fq> [in2=<fq>] out=<fq> [qd=1.0] ...\n\
           bbduk-rs bbmerge        in=<fq> [in2=<fq>] out=<fq> [outu=<fq>] [ecco=t] [ihist=<txt>] ...\n\
         \n\
         Also supports direct symlink dispatch as bbduk.sh, clumpify.sh, filterbytile.sh, bbmerge.sh,\n\
         and bbmerge-auto.sh (note: bbmerge-auto k-mer extension flags extend2=, rem, k=, prefilter=\n\
         are not implemented; overlap-only merging is performed with a stderr warning).",
        env!("CARGO_PKG_VERSION")
    );
}
