use std::env;
use std::path::PathBuf;
use std::process;

use hyb_asm_rs::align::AlignFormat;
use hyb_asm_rs::fasta::{read_fasta, write_fasta};
use hyb_asm_rs::gapclose::{
    close_gaps, write_gap_changes_tsv, write_gap_stats_json, GapCloseConfig,
};
use hyb_asm_rs::polish::{
    polish_contigs, write_changes, write_polish_stats_json, PolishConfig,
};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_main_help() {
    eprintln!(
        "hyb-asm-rs v{VERSION} — Pure-Rust hybrid long-read + Illumina short-read polisher & gap closer

USAGE:
  hyb-asm-rs <COMMAND> [OPTIONS]

COMMANDS:
  polish      Polypolish + Pilon short-read hybrid polisher (SNPs, homopolymers, indels)
  gapclose    Paired-end local de Bruijn (k=25) N-gap closer & GFA dead-end scaffolder

Run `hyb-asm-rs <COMMAND> --help` for command-specific options."
    );
}

fn print_polish_help() {
    eprintln!(
        "hyb-asm-rs polish — Polypolish + Pilon hybrid short-read polisher

USAGE:
  hyb-asm-rs polish --draft <contigs.fa[.gz]> (--bam <reads.bam> | --sam <reads.sam[.gz]>) -o <out.fa> [OPTIONS]

OPTIONS:
  --draft <FILE>            Draft long-read assembly FASTA or FASTA.gz
  --bam <FILE>              Short-read alignments in BGZF BAM format (supports multi-mapped/secondary)
  --sam <FILE>              Short-read alignments in SAM or SAM.gz format
  -o, --output <FILE>       Output polished FASTA path
  --min-depth <FLOAT>       Minimum effective pileup depth to apply edits (default: 5)
  --min-frac <FLOAT>        Minimum allele fraction to apply edits (default: 0.5)
  --max-ref-frac <FLOAT>    Maximum draft-allele fraction allowed for edits (Polypolish fraction_invalid, default: 0.2)
  --max-indel <INT>         Maximum indel size in bp (default: 50)
  --min-base-qual <INT>     Minimum Phred base quality for SNPs when QUAL present (default: 10)
  --insert-filter           Enable Polypolish empirical [p0.1, p99.9] insert-size filter (default: on)
  --no-insert-filter        Disable Polypolish insert-size filter
  --low-percentile <FLOAT>  Lower empirical insert-size percentile (default: 0.1)
  --high-percentile <FLOAT> Upper empirical insert-size percentile (default: 99.9)
  -t, --threads <INT>       Worker threads (default: 2)
  --changes <FILE>          Write edit audit log (.vcf for VCF v4.2, otherwise TSV)
  --stats <FILE>            Write summary statistics JSON
  -q, --quiet               Suppress stderr summary logs
  -h, --help                Print help"
    );
}

fn print_gapclose_help() {
    eprintln!(
        "hyb-asm-rs gapclose — Paired-end local de Bruijn gap closer & GFA dead-end scaffolder

USAGE:
  hyb-asm-rs gapclose --draft <contigs.fa[.gz]> (--bam <reads.bam> | --sam <reads.sam[.gz]>) -o <out.fa> [OPTIONS]

OPTIONS:
  --draft <FILE>            Input assembly FASTA or FASTA.gz containing N-gaps
  --bam <FILE>              Short-read alignments in BGZF BAM format
  --sam <FILE>              Short-read alignments in SAM or SAM.gz format
  --gfa <FILE>              Optional GFA v1.0 graph for dead-end mate-pair scaffolding
  -o, --output <FILE>       Output gap-closed FASTA path
  --min-gap <INT>           Minimum consecutive N bases to close (default: 10)
  -k, --kmer <INT>          Local de Bruijn k-mer size (15..31, default: 25)
  --flank <INT>             Flank window around gaps for anchoring mate pairs (1..=1000000, default: 500)
  --max-gap-len <INT>       Maximum assembled closure length in bp (default: 2000)
  --min-kmer-depth <INT>    Minimum local k-mer coverage to traverse (default: 2)
  -t, --threads <INT>       Worker threads (default: 2)
  --changes <FILE>          Write per-gap closure audit TSV
  --stats <FILE>            Write summary statistics JSON
  -q, --quiet               Suppress stderr summary logs
  -h, --help                Print help"
    );
}

fn next_val(args: &[String], i: &mut usize, flag: &str) -> String {
    *i += 1;
    if *i >= args.len() {
        eprintln!("error: missing value for {flag}");
        process::exit(2);
    }
    args[*i].clone()
}

fn run_polish(args: &[String]) {
    let mut draft: Option<PathBuf> = None;
    let mut align_path: Option<PathBuf> = None;
    let mut align_fmt: Option<AlignFormat> = None;
    let mut output: Option<PathBuf> = None;
    let mut changes: Option<PathBuf> = None;
    let mut stats_out: Option<PathBuf> = None;
    let mut cfg = PolishConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_polish_help();
                return;
            }
            "--draft" | "-d" => draft = Some(PathBuf::from(next_val(args, &mut i, "--draft"))),
            "--bam" | "-b" => {
                align_path = Some(PathBuf::from(next_val(args, &mut i, "--bam")));
                align_fmt = Some(AlignFormat::Bam);
            }
            "--sam" | "-s" => {
                align_path = Some(PathBuf::from(next_val(args, &mut i, "--sam")));
                align_fmt = Some(AlignFormat::Sam);
            }
            "-o" | "--output" => output = Some(PathBuf::from(next_val(args, &mut i, "-o"))),
            "--min-depth" => {
                let v = next_val(args, &mut i, "--min-depth");
                cfg.min_depth = v
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --min-depth '{v}' (must be a finite number >= 0)");
                        process::exit(2);
                    });
            }
            "--min-frac" => {
                let v = next_val(args, &mut i, "--min-frac");
                cfg.min_frac = v
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && (0.0..=1.0).contains(x))
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --min-frac '{v}' (must be a finite number in 0..=1)");
                        process::exit(2);
                    });
            }
            "--max-ref-frac" => {
                let v = next_val(args, &mut i, "--max-ref-frac");
                cfg.max_ref_frac = v
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && (0.0..=1.0).contains(x))
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --max-ref-frac '{v}' (must be a finite number in 0..=1)");
                        process::exit(2);
                    });
            }
            "--max-indel" => {
                let v = next_val(args, &mut i, "--max-indel");
                cfg.max_indel = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid --max-indel '{v}'");
                    process::exit(2);
                });
            }
            "--min-base-qual" => {
                let v = next_val(args, &mut i, "--min-base-qual");
                cfg.min_base_qual = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid --min-base-qual '{v}'");
                    process::exit(2);
                });
            }
            "--insert-filter" => cfg.insert_filter = true,
            "--no-insert-filter" => cfg.insert_filter = false,
            "--low-percentile" => {
                let v = next_val(args, &mut i, "--low-percentile");
                cfg.low_percentile = v
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && (0.0..=100.0).contains(x))
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --low-percentile '{v}' (must be a finite number in 0..=100)");
                        process::exit(2);
                    });
            }
            "--high-percentile" => {
                let v = next_val(args, &mut i, "--high-percentile");
                cfg.high_percentile = v
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite() && (0.0..=100.0).contains(x))
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --high-percentile '{v}' (must be a finite number in 0..=100)");
                        process::exit(2);
                    });
            }
            "-t" | "--threads" => {
                let v = next_val(args, &mut i, "--threads");
                cfg.threads = v
                    .parse::<usize>()
                    .ok()
                    .filter(|&t| t >= 1)
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --threads '{v}' (must be >= 1)");
                        process::exit(2);
                    });
            }
            "--changes" => changes = Some(PathBuf::from(next_val(args, &mut i, "--changes"))),
            "--stats" => stats_out = Some(PathBuf::from(next_val(args, &mut i, "--stats"))),
            "-q" | "--quiet" => cfg.quiet = true,
            other => {
                eprintln!("error: unknown polish argument '{other}'");
                process::exit(2);
            }
        }
        i += 1;
    }

    if cfg.low_percentile > cfg.high_percentile {
        eprintln!(
            "error: --low-percentile ({}) must not exceed --high-percentile ({})",
            cfg.low_percentile, cfg.high_percentile
        );
        process::exit(2);
    }

    let Some(draft_p) = draft else {
        eprintln!("error: --draft is required");
        process::exit(2);
    };
    let Some(aln_p) = align_path else {
        eprintln!("error: --bam or --sam is required");
        process::exit(2);
    };
    let Some(out_p) = output else {
        eprintln!("error: -o/--output is required");
        process::exit(2);
    };

    let contigs = read_fasta(&draft_p).unwrap_or_else(|e| {
        eprintln!("error reading draft FASTA '{}': {e}", draft_p.display());
        process::exit(1);
    });

    let (polished, edits, stats) = polish_contigs(&contigs, &aln_p, align_fmt, &cfg)
        .unwrap_or_else(|e| {
            eprintln!("error polishing '{}': {e}", aln_p.display());
            process::exit(1);
        });

    write_fasta(&out_p, &polished).unwrap_or_else(|e| {
        eprintln!("error writing polished FASTA '{}': {e}", out_p.display());
        process::exit(1);
    });
    if let Some(cp) = changes {
        write_changes(&cp, &contigs, &edits).unwrap_or_else(|e| {
            eprintln!("error writing changes '{}': {e}", cp.display());
            process::exit(1);
        });
    }
    if let Some(sp) = stats_out {
        write_polish_stats_json(&sp, &stats).unwrap_or_else(|e| {
            eprintln!("error writing stats '{}': {e}", sp.display());
            process::exit(1);
        });
    }

    if !cfg.quiet {
        let edits_per_kb = if stats.draft_bp > 0 {
            stats.total_edits as f64 / (stats.draft_bp as f64 / 1000.0)
        } else {
            0.0
        };
        eprintln!(
            "[hyb-asm-rs polish] contigs={} draft_bp={} polished_bp={} alns={} (kept={}, discarded={}, insert=[{},{}]) edits={} ({:.3}/kb: snps={}, ins={} [{}bp], del={} [{}bp], hp_indels={}) wall={:.3}s ({:.2} Mbp/s)",
            stats.contigs,
            stats.draft_bp,
            stats.polished_bp,
            stats.alignments_mapped_seen,
            stats.filter.alignments_kept,
            stats.filter.alignments_discarded,
            stats.filter.insert_low,
            stats.filter.insert_high,
            stats.total_edits,
            edits_per_kb,
            stats.snps_fixed,
            stats.ins_events_fixed,
            stats.ins_bp_added,
            stats.del_events_fixed,
            stats.del_bp_removed,
            stats.homopolymer_indels_fixed,
            stats.wall_s,
            stats.throughput_mbp_per_s
        );
    }
}

fn run_gapclose(args: &[String]) {
    let mut draft: Option<PathBuf> = None;
    let mut align_path: Option<PathBuf> = None;
    let mut align_fmt: Option<AlignFormat> = None;
    let mut gfa_path: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut changes: Option<PathBuf> = None;
    let mut stats_out: Option<PathBuf> = None;
    let mut cfg = GapCloseConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_gapclose_help();
                return;
            }
            "--draft" | "-d" => draft = Some(PathBuf::from(next_val(args, &mut i, "--draft"))),
            "--bam" | "-b" => {
                align_path = Some(PathBuf::from(next_val(args, &mut i, "--bam")));
                align_fmt = Some(AlignFormat::Bam);
            }
            "--sam" | "-s" => {
                align_path = Some(PathBuf::from(next_val(args, &mut i, "--sam")));
                align_fmt = Some(AlignFormat::Sam);
            }
            "--gfa" => gfa_path = Some(PathBuf::from(next_val(args, &mut i, "--gfa"))),
            "-o" | "--output" => output = Some(PathBuf::from(next_val(args, &mut i, "-o"))),
            "--min-gap" => {
                let v = next_val(args, &mut i, "--min-gap");
                cfg.min_gap = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid --min-gap '{v}'");
                    process::exit(2);
                });
            }
            "-k" | "--kmer" => {
                let v = next_val(args, &mut i, "-k");
                let parsed: usize = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid -k/--kmer '{v}'");
                    process::exit(2);
                });
                if !(15..=31).contains(&parsed) {
                    eprintln!("error: -k/--kmer must be in 15..=31, got {parsed}");
                    process::exit(2);
                }
                cfg.k = parsed;
            }
            "--flank" => {
                let v = next_val(args, &mut i, "--flank");
                let parsed: usize = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid --flank '{v}'");
                    process::exit(2);
                });
                if !(1..=1_000_000).contains(&parsed) {
                    eprintln!("error: --flank must be in 1..=1000000, got {parsed}");
                    process::exit(2);
                }
                cfg.flank = parsed;
            }
            "--max-gap-len" => {
                let v = next_val(args, &mut i, "--max-gap-len");
                cfg.max_gap_len = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid --max-gap-len '{v}'");
                    process::exit(2);
                });
            }
            "--min-kmer-depth" => {
                let v = next_val(args, &mut i, "--min-kmer-depth");
                cfg.min_kmer_depth = v.parse().unwrap_or_else(|_| {
                    eprintln!("error: invalid --min-kmer-depth '{v}'");
                    process::exit(2);
                });
            }
            "-t" | "--threads" => {
                let v = next_val(args, &mut i, "--threads");
                cfg.threads = v
                    .parse::<usize>()
                    .ok()
                    .filter(|&t| t >= 1)
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --threads '{v}' (must be >= 1)");
                        process::exit(2);
                    });
            }
            "--changes" => changes = Some(PathBuf::from(next_val(args, &mut i, "--changes"))),
            "--stats" => stats_out = Some(PathBuf::from(next_val(args, &mut i, "--stats"))),
            "-q" | "--quiet" => cfg.quiet = true,
            other => {
                eprintln!("error: unknown gapclose argument '{other}'");
                process::exit(2);
            }
        }
        i += 1;
    }

    let Some(draft_p) = draft else {
        eprintln!("error: --draft is required");
        process::exit(2);
    };
    let Some(aln_p) = align_path else {
        eprintln!("error: --bam or --sam is required");
        process::exit(2);
    };
    let Some(out_p) = output else {
        eprintln!("error: -o/--output is required");
        process::exit(2);
    };

    let contigs = read_fasta(&draft_p).unwrap_or_else(|e| {
        eprintln!("error reading draft FASTA '{}': {e}", draft_p.display());
        process::exit(1);
    });

    let (closed, recs, stats) =
        close_gaps(&contigs, &aln_p, align_fmt, gfa_path.as_deref(), &cfg).unwrap_or_else(|e| {
            eprintln!("error closing gaps '{}': {e}", aln_p.display());
            process::exit(1);
        });

    write_fasta(&out_p, &closed).unwrap_or_else(|e| {
        eprintln!("error writing output FASTA '{}': {e}", out_p.display());
        process::exit(1);
    });
    if let Some(cp) = changes {
        write_gap_changes_tsv(&cp, &recs).unwrap_or_else(|e| {
            eprintln!("error writing gap changes '{}': {e}", cp.display());
            process::exit(1);
        });
    }
    if let Some(sp) = stats_out {
        write_gap_stats_json(&sp, &stats).unwrap_or_else(|e| {
            eprintln!("error writing gap stats '{}': {e}", sp.display());
            process::exit(1);
        });
    }

    if !cfg.quiet {
        eprintln!(
            "[hyb-asm-rs gapclose] contigs={}->{} n_gaps={}/{} closed ({} N-bp resolved) gfa_joins={}/{} wall={:.3}s",
            stats.contigs_in,
            stats.contigs_out,
            stats.n_gaps_closed,
            stats.n_gaps_found,
            stats.n_bases_resolved,
            stats.gfa_joins_closed,
            stats.gfa_joins_attempted,
            stats.wall_s
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_main_help();
        process::exit(2);
    }
    match args[0].as_str() {
        "-h" | "--help" => print_main_help(),
        "-V" | "--version" => println!("hyb-asm-rs {VERSION}"),
        "polish" => run_polish(&args[1..]),
        "gapclose" => run_gapclose(&args[1..]),
        other => {
            eprintln!("error: unknown command '{other}'");
            print_main_help();
            process::exit(2);
        }
    }
}
