//! CLI entry point for `bedtools-rs` with drop-in `bedtools <subcommand>` flags.

use std::env;
use std::io;
use std::process;

use bedtools_rs::{
    cmd_closest, cmd_complement, cmd_coverage, cmd_genomecov, cmd_getfasta, cmd_intersect,
    cmd_maskfasta, cmd_merge, cmd_slop_flank, cmd_sort, cmd_subtract,
};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn main() {
    let raw_args: Vec<String> = env::args().skip(1).collect();
    if raw_args.is_empty() {
        print_usage();
        process::exit(1);
    }

    // Parse optional global `--threads N` before subcommand.
    let mut threads = 1usize;
    let mut idx = 0usize;
    while idx < raw_args.len() {
        match raw_args[idx].as_str() {
            "--threads" => {
                idx += 1;
                if let Some(v) = raw_args.get(idx) {
                    threads = v.parse().unwrap_or(1).max(1);
                }
                idx += 1;
            }
            "-h" | "--help" | "help" => {
                print_usage();
                return;
            }
            "-V" | "--version" | "-version" => {
                println!("bedtools-rs v{VERSION}");
                return;
            }
            _ => break,
        }
    }

    if idx >= raw_args.len() {
        print_usage();
        process::exit(1);
    }

    let subcmd = raw_args[idx].as_str();
    let sub_args = &raw_args[idx + 1..];

    let res: io::Result<()> = match subcmd {
        "sort" | "sortBed" => cmd_sort::run(sub_args),
        "merge" | "mergeBed" => cmd_merge::run(sub_args),
        "intersect" | "intersectBed" => cmd_intersect::run(sub_args),
        "subtract" | "subtractBed" => cmd_subtract::run(sub_args),
        "closest" | "closestBed" => cmd_closest::run(sub_args),
        "complement" | "complementBed" => cmd_complement::run(sub_args),
        "slop" | "slopBed" => cmd_slop_flank::run_slop(sub_args),
        "flank" | "flankBed" => cmd_slop_flank::run_flank(sub_args),
        "getfasta" | "fastaFromBed" => cmd_getfasta::run(sub_args),
        "maskfasta" | "maskFastaFromBed" => cmd_maskfasta::run(sub_args),
        "genomecov" | "genomeCoverageBed" => cmd_genomecov::run(sub_args, threads),
        "coverage" | "coverageBed" => cmd_coverage::run(sub_args, threads),
        other => {
            eprintln!("bedtools-rs: unknown subcommand '{other}'");
            print_usage();
            process::exit(1);
        }
    };

    if let Err(e) = res {
        if e.kind() == io::ErrorKind::BrokenPipe {
            process::exit(0);
        }
        eprintln!("bedtools-rs {subcmd} error: {e}");
        process::exit(1);
    }
}

fn print_usage() {
    eprintln!(
        "bedtools-rs v{VERSION} — zero-dependency pure-Rust genomic interval algebra engine\n\
         \n\
         Usage: bedtools-rs [--threads <N>] <subcommand> [OPTIONS]\n\
         \n\
         Subcommands:\n\
         \tsort        Sort BED/GFF/VCF by (chrom, start, end) or -g genome order\n\
         \tmerge       Merge overlapping/book-ended intervals with column aggregation\n\
         \tintersect   Fast sweep-line interval intersection (-wa -wb -wo -v -u -c -f -F -r -s -S)\n\
         \tsubtract    Interval set difference A \\ B (-A -N -f -s)\n\
         \tclosest     O((A+B) log B) nearest-neighbor feature finder (-d -D -io -iu -id -s -t)\n\
         \tcomplement  Generate uncovered/intergenic intervals from genome file\n\
         \tslop        Expand intervals clamped to chromosome boundaries (-b -l -r -s -pct)\n\
         \tflank       Extract upstream/downstream flanking windows (-b -l -r -s -pct)\n\
         \tgetfasta    Indexed FASTA subsequence extraction with auto .fai (-s -name -nameOnly -tab)\n\
         \tmaskfasta   Soft (lowercase) or hard (N/-mc) FASTA masking\n\
         \tgenomecov   O(reads+len) genome coverage directly from BAM or BED (-bg -bga -d -split)\n\
         \tcoverage    Exact depth & breadth of BAM or BED features over A intervals"
    );
}
