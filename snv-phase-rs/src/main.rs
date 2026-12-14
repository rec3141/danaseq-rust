use std::collections::HashMap;
use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use snv_phase_rs::compare::{run_compare, write_compare_outputs};
use snv_phase_rs::fasta::{load_bins, load_fasta};
use snv_phase_rs::phase::{run_phase, write_phase_outputs, PhaseConfig};
use snv_phase_rs::pileup::{run_profile, write_profile_outputs, ProfileConfig};

const VERSION: &str = "0.1.0";

fn print_usage() {
    eprintln!(
        "snv-phase-rs {VERSION} - Pure-Rust intra-bin SNV VAF strain profiler, read-backed phaser & popANI/conANI comparator

USAGE:
  snv-phase-rs profile --bam <BAM|SAM> --fasta <FASTA> --outdir <DIR> [OPTIONS]
  snv-phase-rs phase   --bam <BAM|SAM> --fasta <FASTA> --outdir <DIR> [OPTIONS]
  snv-phase-rs compare --bam1 <BAM|SAM> --bam2 <BAM|SAM> --fasta <FASTA> --outdir <DIR> [OPTIONS]

COMMON OPTIONS:
  --bins <TSV|DIR>         Contig-to-bin TSV (`contig\\tbin`) or directory of bin FASTAs
  --only-binned            Restrict analysis to contigs present in --bins
  --min-depth <INT>        Minimum base-Q filtered depth per site [default: 10]
  --min-minor-count <INT>  Minimum minor allele count [default: 3]
  --min-vaf <FLOAT>        Minimum minor allele frequency [default: 0.05]
  --min-baseq <INT>        Minimum Phred base quality [default: 20]
  --min-mapq <INT>         Minimum alignment MAPQ [default: 10]
  --min-poly-snv-kb <FLT>  Minimum SNVs/kb to call polyclonal [default: 2.5]
  --threads, -t <INT>      Worker threads [default: 2]

PHASE OPTIONS:
  --snvs <TSV>             Reuse existing snvs.tsv from `profile` instead of re-calling SNVs
  --min-snvs <INT>         Minimum biallelic SNVs per contig to phase [default: 5]
  --min-edge-reads <INT>   Minimum spanning fragments per co-occurrence edge [default: 1]

  -h, --help               Show this help message
  -V, --version            Show version"
    );
}

fn next_arg(args: &[String], idx: &mut usize, flag: &str) -> String {
    *idx += 1;
    if *idx >= args.len() {
        eprintln!("error: missing value for {}", flag);
        process::exit(2);
    }
    args[*idx].clone()
}

fn parse_usize(val: &str, flag: &str) -> usize {
    val.parse().unwrap_or_else(|_| {
        eprintln!("error: invalid integer '{}' for {}", val, flag);
        process::exit(2);
    })
}

fn parse_u8(val: &str, flag: &str) -> u8 {
    val.parse().unwrap_or_else(|_| {
        eprintln!("error: invalid u8 '{}' for {}", val, flag);
        process::exit(2);
    })
}

fn parse_u32(val: &str, flag: &str) -> u32 {
    val.parse().unwrap_or_else(|_| {
        eprintln!("error: invalid u32 '{}' for {}", val, flag);
        process::exit(2);
    })
}

fn parse_f64(val: &str, flag: &str) -> f64 {
    val.parse().unwrap_or_else(|_| {
        eprintln!("error: invalid float '{}' for {}", val, flag);
        process::exit(2);
    })
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    match args[1].as_str() {
        "-h" | "--help" => {
            print_usage();
            return;
        }
        "-V" | "--version" => {
            println!("snv-phase-rs {}", VERSION);
            return;
        }
        "profile" => cmd_profile(&args[2..]),
        "phase" => cmd_phase(&args[2..]),
        "compare" => cmd_compare(&args[2..]),
        other => {
            eprintln!("error: unknown subcommand '{}'", other);
            print_usage();
            process::exit(2);
        }
    }
}

fn cmd_profile(args: &[String]) {
    let t0 = Instant::now();
    let mut bam: Option<PathBuf> = None;
    let mut fasta: Option<PathBuf> = None;
    let mut bins: Option<PathBuf> = None;
    let mut outdir: Option<PathBuf> = None;
    let mut cfg = ProfileConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--bam" => bam = Some(PathBuf::from(next_arg(args, &mut i, "--bam"))),
            "--fasta" => fasta = Some(PathBuf::from(next_arg(args, &mut i, "--fasta"))),
            "--bins" => bins = Some(PathBuf::from(next_arg(args, &mut i, "--bins"))),
            "--outdir" | "-o" => outdir = Some(PathBuf::from(next_arg(args, &mut i, "--outdir"))),
            "--only-binned" => cfg.only_binned = true,
            "--min-depth" => cfg.min_depth = parse_usize(&next_arg(args, &mut i, "--min-depth"), "--min-depth"),
            "--min-minor-count" => cfg.min_minor_count = parse_usize(&next_arg(args, &mut i, "--min-minor-count"), "--min-minor-count"),
            "--min-vaf" => cfg.min_vaf = parse_f64(&next_arg(args, &mut i, "--min-vaf"), "--min-vaf"),
            "--min-baseq" => cfg.min_baseq = parse_u8(&next_arg(args, &mut i, "--min-baseq"), "--min-baseq"),
            "--min-mapq" => cfg.min_mapq = parse_u8(&next_arg(args, &mut i, "--min-mapq"), "--min-mapq"),
            "--min-poly-snv-kb" => cfg.min_poly_snv_kb = parse_f64(&next_arg(args, &mut i, "--min-poly-snv-kb"), "--min-poly-snv-kb"),
            "--threads" | "-t" => cfg.threads = parse_usize(&next_arg(args, &mut i, "--threads"), "--threads").max(1),
            "-h" | "--help" => {
                print_usage();
                return;
            }
            other => {
                eprintln!("error: unknown argument '{}' for profile", other);
                process::exit(2);
            }
        }
        i += 1;
    }

    let bam_path = bam.unwrap_or_else(|| {
        eprintln!("error: --bam is required");
        process::exit(2);
    });
    let fasta_path = fasta.unwrap_or_else(|| {
        eprintln!("error: --fasta is required");
        process::exit(2);
    });
    let out_path = outdir.unwrap_or_else(|| {
        eprintln!("error: --outdir is required");
        process::exit(2);
    });

    let contigs = load_fasta(&fasta_path).unwrap_or_else(|e| {
        eprintln!("error loading FASTA {}: {}", fasta_path.display(), e);
        process::exit(1);
    });
    let bins_map = match bins {
        Some(p) => load_bins(&p).unwrap_or_else(|e| {
            eprintln!("error loading bins {}: {}", p.display(), e);
            process::exit(1);
        }),
        None => HashMap::new(),
    };

    let result = run_profile(&bam_path, &contigs, &bins_map, &cfg).unwrap_or_else(|e| {
        eprintln!("error profiling {}: {}", bam_path.display(), e);
        process::exit(1);
    });

    write_profile_outputs(&out_path, &result).unwrap_or_else(|e| {
        eprintln!("error writing profile outputs to {}: {}", out_path.display(), e);
        process::exit(1);
    });

    let dt = t0.elapsed().as_secs_f64();
    eprintln!(
        "[snv-phase-rs] profile: {} contigs, {} bins, {} SNVs, {} alignments ({:.2}s)",
        result.contigs.len(),
        result.bins.len(),
        result.snvs.len(),
        result.reads_processed,
        dt
    );
}

fn cmd_phase(args: &[String]) {
    let t0 = Instant::now();
    let mut bam: Option<PathBuf> = None;
    let mut fasta: Option<PathBuf> = None;
    let mut bins: Option<PathBuf> = None;
    let mut snvs: Option<PathBuf> = None;
    let mut outdir: Option<PathBuf> = None;
    let mut cfg = PhaseConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--bam" => bam = Some(PathBuf::from(next_arg(args, &mut i, "--bam"))),
            "--fasta" => fasta = Some(PathBuf::from(next_arg(args, &mut i, "--fasta"))),
            "--bins" => bins = Some(PathBuf::from(next_arg(args, &mut i, "--bins"))),
            "--snvs" => snvs = Some(PathBuf::from(next_arg(args, &mut i, "--snvs"))),
            "--outdir" | "-o" => outdir = Some(PathBuf::from(next_arg(args, &mut i, "--outdir"))),
            "--only-binned" => cfg.profile.only_binned = true,
            "--min-depth" => cfg.profile.min_depth = parse_usize(&next_arg(args, &mut i, "--min-depth"), "--min-depth"),
            "--min-minor-count" => cfg.profile.min_minor_count = parse_usize(&next_arg(args, &mut i, "--min-minor-count"), "--min-minor-count"),
            "--min-vaf" => cfg.profile.min_vaf = parse_f64(&next_arg(args, &mut i, "--min-vaf"), "--min-vaf"),
            "--min-baseq" => cfg.profile.min_baseq = parse_u8(&next_arg(args, &mut i, "--min-baseq"), "--min-baseq"),
            "--min-mapq" => cfg.profile.min_mapq = parse_u8(&next_arg(args, &mut i, "--min-mapq"), "--min-mapq"),
            "--min-snvs" => cfg.min_snvs = parse_usize(&next_arg(args, &mut i, "--min-snvs"), "--min-snvs"),
            "--min-edge-reads" => cfg.min_edge_reads = parse_u32(&next_arg(args, &mut i, "--min-edge-reads"), "--min-edge-reads"),
            "--threads" | "-t" => cfg.profile.threads = parse_usize(&next_arg(args, &mut i, "--threads"), "--threads").max(1),
            "-h" | "--help" => {
                print_usage();
                return;
            }
            other => {
                eprintln!("error: unknown argument '{}' for phase", other);
                process::exit(2);
            }
        }
        i += 1;
    }

    let bam_path = bam.unwrap_or_else(|| {
        eprintln!("error: --bam is required");
        process::exit(2);
    });
    let fasta_path = fasta.unwrap_or_else(|| {
        eprintln!("error: --fasta is required");
        process::exit(2);
    });
    let out_path = outdir.unwrap_or_else(|| {
        eprintln!("error: --outdir is required");
        process::exit(2);
    });

    let contigs = load_fasta(&fasta_path).unwrap_or_else(|e| {
        eprintln!("error loading FASTA {}: {}", fasta_path.display(), e);
        process::exit(1);
    });
    let bins_map = match bins {
        Some(p) => load_bins(&p).unwrap_or_else(|e| {
            eprintln!("error loading bins {}: {}", p.display(), e);
            process::exit(1);
        }),
        None => HashMap::new(),
    };

    let result = run_phase(&bam_path, &contigs, &bins_map, snvs.as_deref(), &cfg).unwrap_or_else(|e| {
        eprintln!("error phasing {}: {}", bam_path.display(), e);
        process::exit(1);
    });

    write_phase_outputs(&out_path, &result).unwrap_or_else(|e| {
        eprintln!("error writing phase outputs to {}: {}", out_path.display(), e);
        process::exit(1);
    });

    let dt = t0.elapsed().as_secs_f64();
    eprintln!(
        "[snv-phase-rs] phase: {} eligible contigs, {} phased SNVs ({:.2}s)",
        result.contigs.len(),
        result.phased_snvs.len(),
        dt
    );
}

fn cmd_compare(args: &[String]) {
    let t0 = Instant::now();
    let mut bam1: Option<PathBuf> = None;
    let mut bam2: Option<PathBuf> = None;
    let mut fasta: Option<PathBuf> = None;
    let mut bins: Option<PathBuf> = None;
    let mut outdir: Option<PathBuf> = None;
    let mut cfg = ProfileConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--bam1" => bam1 = Some(PathBuf::from(next_arg(args, &mut i, "--bam1"))),
            "--bam2" => bam2 = Some(PathBuf::from(next_arg(args, &mut i, "--bam2"))),
            "--fasta" => fasta = Some(PathBuf::from(next_arg(args, &mut i, "--fasta"))),
            "--bins" => bins = Some(PathBuf::from(next_arg(args, &mut i, "--bins"))),
            "--outdir" | "-o" => outdir = Some(PathBuf::from(next_arg(args, &mut i, "--outdir"))),
            "--only-binned" => cfg.only_binned = true,
            "--min-depth" => cfg.min_depth = parse_usize(&next_arg(args, &mut i, "--min-depth"), "--min-depth"),
            "--min-minor-count" => cfg.min_minor_count = parse_usize(&next_arg(args, &mut i, "--min-minor-count"), "--min-minor-count"),
            "--min-vaf" => cfg.min_vaf = parse_f64(&next_arg(args, &mut i, "--min-vaf"), "--min-vaf"),
            "--min-baseq" => cfg.min_baseq = parse_u8(&next_arg(args, &mut i, "--min-baseq"), "--min-baseq"),
            "--min-mapq" => cfg.min_mapq = parse_u8(&next_arg(args, &mut i, "--min-mapq"), "--min-mapq"),
            "--threads" | "-t" => cfg.threads = parse_usize(&next_arg(args, &mut i, "--threads"), "--threads").max(1),
            "-h" | "--help" => {
                print_usage();
                return;
            }
            other => {
                eprintln!("error: unknown argument '{}' for compare", other);
                process::exit(2);
            }
        }
        i += 1;
    }

    let bam1_path = bam1.unwrap_or_else(|| {
        eprintln!("error: --bam1 is required");
        process::exit(2);
    });
    let bam2_path = bam2.unwrap_or_else(|| {
        eprintln!("error: --bam2 is required");
        process::exit(2);
    });
    let fasta_path = fasta.unwrap_or_else(|| {
        eprintln!("error: --fasta is required");
        process::exit(2);
    });
    let out_path = outdir.unwrap_or_else(|| {
        eprintln!("error: --outdir is required");
        process::exit(2);
    });

    let contigs = load_fasta(&fasta_path).unwrap_or_else(|e| {
        eprintln!("error loading FASTA {}: {}", fasta_path.display(), e);
        process::exit(1);
    });
    let bins_map = match bins {
        Some(p) => load_bins(&p).unwrap_or_else(|e| {
            eprintln!("error loading bins {}: {}", p.display(), e);
            process::exit(1);
        }),
        None => HashMap::new(),
    };

    let result = run_compare(&bam1_path, &bam2_path, &contigs, &bins_map, &cfg).unwrap_or_else(|e| {
        eprintln!("error comparing BAMs: {}", e);
        process::exit(1);
    });

    write_compare_outputs(&out_path, &result).unwrap_or_else(|e| {
        eprintln!("error writing compare outputs to {}: {}", out_path.display(), e);
        process::exit(1);
    });

    let dt = t0.elapsed().as_secs_f64();
    eprintln!(
        "[snv-phase-rs] compare: {} contigs, {} bins ({:.2}s)",
        result.contigs.len(),
        result.bins.len(),
        dt
    );
}
