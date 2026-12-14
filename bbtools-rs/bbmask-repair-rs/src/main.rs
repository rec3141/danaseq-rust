//! Multi-call BBTools (`bbmask`, `repair`, `filterbyname`, `demuxbyname`) and
//! Nanopore adapter/chimera trimmer (`poretrim`) binary.

mod bbmask;
mod cli;
mod demuxbyname;
mod filterbyname;
mod io;
mod poretrim;
mod repair;

#[cfg(test)]
mod tests;

use std::path::Path;
use std::process::ExitCode;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tool {
    BbMask,
    Repair,
    FilterByName,
    DemuxByName,
    PoreTrim,
}

/// Resolve tool identity from an `argv[0]` binary name or explicit subcommand name.
pub fn resolve_tool(name: &str) -> Option<Tool> {
    let base = Path::new(name)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(name)
        .to_ascii_lowercase();
    let trimmed = base
        .strip_suffix(".sh")
        .or_else(|| base.strip_suffix("-rs"))
        .unwrap_or(&base);
    match trimmed {
        "bbmask" => Some(Tool::BbMask),
        "repair" => Some(Tool::Repair),
        "filterbyname" => Some(Tool::FilterByName),
        "demuxbyname" => Some(Tool::DemuxByName),
        "poretrim" | "porechop" => Some(Tool::PoreTrim),
        _ => None,
    }
}

pub fn dispatch(argv0: &str, args: &[String]) -> Result<(), String> {
    if let Some(tool) = resolve_tool(argv0) {
        return run_tool(tool, args);
    }
    let Some(first) = args.first() else {
        print_usage();
        return Ok(());
    };
    if first == "-h" || first == "--help" || first == "help" {
        print_usage();
        return Ok(());
    }
    if first == "-V" || first == "--version" || first == "version" {
        println!("bbmask-repair-rs {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if let Some(tool) = resolve_tool(first) {
        run_tool(tool, &args[1..])
    } else {
        Err(format!(
            "unknown subcommand '{first}'; expected one of: bbmask, repair, filterbyname, demuxbyname, poretrim"
        ))
    }
}

fn run_tool(tool: Tool, args: &[String]) -> Result<(), String> {
    match tool {
        Tool::BbMask => bbmask::run_cli(args),
        Tool::Repair => repair::run_cli(args),
        Tool::FilterByName => filterbyname::run_cli(args),
        Tool::DemuxByName => demuxbyname::run_cli(args),
        Tool::PoreTrim => poretrim::run_cli(args),
    }
}

fn print_usage() {
    eprintln!(
        "bbmask-repair-rs {} — Zero-dependency Rust BBTools + Nanopore read-hygiene suite\n\
         \n\
         Usage:\n\
           bbmask-repair-rs <subcommand> [args...]\n\
           bbmask.sh | repair.sh | filterbyname.sh | demuxbyname.sh | poretrim [args...]\n\
         \n\
         Subcommands:\n\
           bbmask         Low-complexity Shannon entropy, tandem-repeat, and SAM coverage masker\n\
           repair         Paired-end FASTQ/FASTA pair synchronizer and singleton separator\n\
           filterbyname   Streaming exact, prefix, and substring sequence subsetting/exclusion\n\
           demuxbyname    High-throughput barcode, prefix, and delimiter demultiplexer (hdist=0|1)\n\
           poretrim       Nanopore ONT end-adapter trimmer and middle-adapter chimera splitter",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() -> ExitCode {
    let mut args_iter = std::env::args();
    let argv0 = args_iter.next().unwrap_or_default();
    let rest: Vec<String> = args_iter.collect();

    match dispatch(&argv0, &rest) {
        Ok(()) => ExitCode::SUCCESS,
        Err(msg) => {
            eprintln!("error: {msg}");
            ExitCode::FAILURE
        }
    }
}
