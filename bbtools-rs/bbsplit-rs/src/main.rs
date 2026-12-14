//! `bbsplit-rs`: Zero-dependency pure-Rust drop-in CLI for BBTools
//! `bbsplit.sh`, `seal.sh`, and `bloomfilter.sh`.

mod bbsplit;
mod bloomfilter;
mod cli;
mod io;
mod seal;
mod seq;
#[cfg(test)]
mod tests;

use std::env;
use std::path::Path;
use std::process;

use crate::cli::ParsedArgs;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Tool {
    Bbsplit,
    Seal,
    BloomFilter,
}

pub(crate) fn detect_tool_from_argv0(argv0: &str) -> Option<Tool> {
    let base = Path::new(argv0)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let trimmed = base.strip_suffix(".sh").unwrap_or(&base);
    match trimmed {
        "bbsplit" => Some(Tool::Bbsplit),
        "seal" => Some(Tool::Seal),
        "bloomfilter" | "bloom" => Some(Tool::BloomFilter),
        _ => None,
    }
}

pub(crate) fn parse_subcommand(arg: &str) -> Option<Tool> {
    match arg.to_ascii_lowercase().as_str() {
        "bbsplit" | "bbsplit.sh" => Some(Tool::Bbsplit),
        "seal" | "seal.sh" => Some(Tool::Seal),
        "bloomfilter" | "bloomfilter.sh" | "bloom" => Some(Tool::BloomFilter),
        _ => None,
    }
}

fn main() {
    let raw_args: Vec<String> = env::args().collect();
    let argv0 = raw_args.first().map(String::as_str).unwrap_or("bbsplit-rs");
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
            (Tool::Bbsplit, rest)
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
        println!("bbsplit-rs {}", env!("CARGO_PKG_VERSION"));
        return;
    }

    let result = match tool {
        Tool::Bbsplit => bbsplit::run_bbsplit(&parsed),
        Tool::Seal => seal::run_seal(&parsed),
        Tool::BloomFilter => bloomfilter::run_bloomfilter(&parsed),
    };

    if let Err(e) = result {
        eprintln!("[ERROR] {e}");
        process::exit(1);
    }
}

fn print_top_help() {
    eprintln!(
        "bbsplit-rs {} - Pure-Rust drop-in CLI for BBTools (bbsplit, seal, bloomfilter)\n\
         \n\
         Usage:\n\
           bbsplit-rs [bbsplit]     ref=a.fa,b.fa in=r1.fq [in2=r2.fq] basename=out_%.fq.gz [refstats=...]\n\
           bbsplit-rs seal          ref=a.fa,b.fa in=r1.fq [in2=r2.fq] stats=stats.txt rpkm=rpkm.txt\n\
           bbsplit-rs bloomfilter   ref=host.fa in=r1.fq [in2=r2.fq] outm=hit.fq.gz outu=clean.fq.gz\n\
         \n\
         Also supports direct symlink dispatch as bbsplit.sh, seal.sh, and bloomfilter.sh.",
        env!("CARGO_PKG_VERSION")
    );
}
