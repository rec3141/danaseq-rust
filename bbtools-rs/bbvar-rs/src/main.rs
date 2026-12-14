//! `bbvar-rs`: Zero-dependency pure-Rust BBTools suite for `pileup.sh`,
//! `callvariants.sh`, and `bbcms.sh` with `argv[0]` multi-call dispatch.

mod bam_sam;
mod bbcms;
mod callvariants;
mod cli;
mod fastq;
mod pileup;
#[cfg(test)]
mod tests;
mod zlib;

use std::env;
use std::path::Path;
use std::process;

use crate::cli::ParsedArgs;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tool {
    Pileup,
    CallVariants,
    Bbcms,
}

pub fn detect_tool_from_argv0(argv0: &str) -> Option<Tool> {
    let base = Path::new(argv0)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let trimmed = base.strip_suffix(".sh").unwrap_or(&base);
    match trimmed {
        "pileup" => Some(Tool::Pileup),
        "callvariants" | "callvariants2" => Some(Tool::CallVariants),
        "bbcms" => Some(Tool::Bbcms),
        _ => None,
    }
}

pub fn parse_subcommand(arg: &str) -> Option<Tool> {
    match arg.to_ascii_lowercase().as_str() {
        "pileup" | "pileup.sh" => Some(Tool::Pileup),
        "callvariants" | "callvariants.sh" | "callvariants2" | "callvariants2.sh" => {
            Some(Tool::CallVariants)
        }
        "bbcms" | "bbcms.sh" => Some(Tool::Bbcms),
        _ => None,
    }
}

fn main() {
    let raw_args: Vec<String> = env::args().collect();
    let argv0 = raw_args.first().map(String::as_str).unwrap_or("bbvar-rs");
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
        } else if first == "-V" || first == "--version" || first == "version" {
            println!("bbvar-rs {}", env!("CARGO_PKG_VERSION"));
            return;
        } else if first == "-h" || first == "--help" || first == "help" {
            print_top_help();
            return;
        } else {
            eprintln!("[ERROR] unknown subcommand '{first}'");
            print_top_help();
            process::exit(2);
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
        println!("bbvar-rs {}", env!("CARGO_PKG_VERSION"));
        return;
    }

    let result = match tool {
        Tool::Pileup => pileup::run_pileup(&parsed),
        Tool::CallVariants => callvariants::run_callvariants(&parsed),
        Tool::Bbcms => bbcms::run_bbcms(&parsed),
    };

    if let Err(e) = result {
        eprintln!("[ERROR] {e}");
        process::exit(1);
    }
}

fn print_top_help() {
    eprintln!(
        "bbvar-rs {} - Pure-Rust drop-in CLI for BBTools (pileup, callvariants, bbcms)\n\
         \n\
         Usage:\n\
           bbvar-rs pileup        in=<bam|sam|sam.gz> [ref=<fa>] [out=<covstats.txt>] [hist=...] [rpkm=...] [bincov=...]\n\
           bbvar-rs callvariants  in=<bam|sam> ref=<fa[.gz]> [out=<vars.var>] [vcf=<out.vcf>] [minreads=2] ...\n\
           bbvar-rs bbcms         in=<fq> [in2=<fq>] out=<fq> [out2=<fq>] [outm=<fq>] [k=31] [mincount=2] [ecc=t] ...\n\
         \n\
         Also supports direct symlink dispatch as pileup.sh, callvariants.sh, and bbcms.sh.",
        env!("CARGO_PKG_VERSION")
    );
}
