//! CLI entry point for `bcftools-rs`.

use std::env;
use std::io;
use std::process;

use bcftools_rs::{
    cmd_consensus, cmd_isec, cmd_merge, cmd_norm, cmd_query, cmd_stats, cmd_view_filter,
};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_usage() {
    eprintln!(
        "Program: bcftools-rs (pure-Rust VCF/BGZF variant manipulation)\n\
         Version: {VERSION} (zero Cargo deps, native libz)\n\
         \n\
         Usage:   bcftools-rs <command> [options]\n\
         \n\
         Commands:\n\
           view        VCF/VCF.GZ subsetting, filtering, and format conversion (-O v|z)\n\
           filter      Hard and soft filtering with boolean expressions (-i/-e/-s)\n\
           norm        Left-align & normalize indels (Tan et al. 2015), split/join, rm-dup\n\
           stats       Compute exact SN, TSTV, ST, IDD, QUAL, DP, PSC statistics (--json)\n\
           isec        Multi-VCF exact set intersections and precision/recall (--eval-summary)\n\
           merge       Multi-sample cohort VCF merger with ALT union and GT remapping\n\
           consensus   Apply SNPs/indels to reference FASTA (--haplotype, --mask, --chain)\n\
           query       Extract formatted tabular fields from VCF/VCF.GZ (-f)\n"
    );
}

fn dispatch(args: &[String]) -> io::Result<()> {
    if args.len() < 2 {
        print_usage();
        return Ok(());
    }
    let cmd = args[1].as_str();
    let rest = &args[2..];
    match cmd {
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "-v" | "--version" | "version" => {
            println!("bcftools-rs {VERSION}");
            Ok(())
        }
        "view" => cmd_view_filter::run(rest, cmd_view_filter::Mode::View),
        "filter" => cmd_view_filter::run(rest, cmd_view_filter::Mode::Filter),
        "norm" => cmd_norm::run(rest),
        "stats" => cmd_stats::run(rest),
        "isec" => cmd_isec::run(rest),
        "merge" => cmd_merge::run(rest),
        "consensus" => cmd_consensus::run(rest),
        "query" => cmd_query::run(rest),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unrecognized subcommand '{other}' (run `bcftools-rs --help`)"),
        )),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if let Err(e) = dispatch(&args) {
        if e.kind() == io::ErrorKind::BrokenPipe {
            process::exit(0);
        }
        eprintln!("[bcftools-rs] error: {e}");
        process::exit(1);
    }
}
