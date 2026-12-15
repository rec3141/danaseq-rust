//! CLI entry point for `salmon-rs`: alignment-free quasi-mapping and EM/VBEM transcript quantifier.

use salmon_rs::em::{EmConfig, MAX_FRAG_LEN};
use salmon_rs::index::{IndexConfig, SqiIndex};
use salmon_rs::matrix::{run_quant_matrix, MatrixConfig};
use salmon_rs::quant::{run_quant, LibType, QuantConfig, ReadInput};
use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_root_help() {
    eprintln!(
        "salmon-rs {VERSION} — Zero-dependency pure-Rust quasi-mapping & EM/VBEM quantifier

USAGE:
    salmon-rs <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    index          Build a compact binary .sqi k-mer index from transcripts or CDS FASTA
    quant          Quasi-map reads and quantify transcripts via equivalence-class EM / VBEM
    quant-matrix   Merge multiple sample quant.sf files into counts_matrix.tsv & tpm_matrix.tsv

Run `salmon-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

fn print_index_help() {
    eprintln!(
        "salmon-rs index — Build a binary .sqi canonical k-mer index

USAGE:
    salmon-rs index -t <transcripts_or_cds.ffn[.gz]> -i <index.sqi> [OPTIONS]

REQUIRED:
    -t, --transcripts <PATH>   Transcript or CDS FASTA (plain or .gz); or assembly FASTA with --gff
    -i, --index <PATH>         Output .sqi binary index path

OPTIONS:
    -k, --kmer <INT>           Canonical k-mer length in 21..=31 [default: 31]
    -w, --window <INT>         Minimizer window size in 1..=31 (1 = every k-mer) [default: 5]
        --max-occ <INT>        Repeat k-mer occurrence cap (0 = uncapped) [default: 200]
        --gff <PATH>           Optional GFF3 annotation to extract CDS directly from an assembly FASTA
        --feature-type <STR>   Feature type to extract with --gff [default: CDS]
    -p, --threads <INT>        Worker threads [default: 2]
    -h, --help                 Show this help message"
    );
}

fn print_quant_help() {
    eprintln!(
        "salmon-rs quant — Alignment-free quasi-mapping & EM/VBEM transcript quantification

USAGE:
    salmon-rs quant -i <index.sqi> (-1 <r1.fq[.gz]> -2 <r2.fq[.gz]> | -r <reads.fq[.gz]>) -o <out_dir> [OPTIONS]

REQUIRED:
    -i, --index <PATH>         Input .sqi index path
    -1, --mates1 <PATH>        Paired-end mate 1 FASTQ (plain or .gz)
    -2, --mates2 <PATH>        Paired-end mate 2 FASTQ (plain or .gz)
    -r, --unmated <PATH>       Single-end / unpaired FASTQ (plain or .gz)
    -o, --output <DIR>         Output directory (writes quant.sf, meta_info.json[, mag_tpm.tsv])

OPTIONS:
    -l, --libtype <STR>        Library type: A | IU | ISR | ISF | U | SF | SR [default: A]
    -p, --threads <INT>        Worker threads [default: 2]
        --em-iters <INT>       Maximum EM / VBEM iterations [default: 200]
        --em-tol <FLOAT>       EM convergence tolerance [default: 1e-6]
        --vbem                 Use Variational Bayes EM (VBEM) with Dirichlet prior
        --vb-prior <FLOAT>     VBEM Dirichlet prior (per-nt unless --perTranscriptPrior) [default: 0.01]
        --perTranscriptPrior   Interpret --vb-prior per transcript instead of per nucleotide
        --fldMean <FLOAT>      Prior fragment length mean for SE / low-count PE [default: 250]
        --fldSD <FLOAT>        Prior fragment length SD for SE / low-count PE [default: 25]
        --gc-bias              Apply fragment GC-bias correction to effective lengths
        --max-frag-len <INT>   Maximum concordant paired-end fragment length [default: 1500]
        --strict-concordant    Disable orphan rescue for boundary-crossing read pairs
        --bins <PATH>          Optional contig2bin TSV (with --gff) to emit mag_tpm.tsv
        --gff <PATH>           Optional GFF3 annotation (with --bins) to emit mag_tpm.tsv
    -h, --help                 Show this help message"
    );
}

fn print_matrix_help() {
    eprintln!(
        "salmon-rs quant-matrix — Merge multiple quant.sf files into counts & TPM matrices

USAGE:
    salmon-rs quant-matrix -i <s1/quant.sf> <s2/quant.sf> ... -o <out_dir> [OPTIONS]

OPTIONS:
    -i, --inputs <PATHS...>    Input quant.sf files (also accepted positionally)
        --samples <CSV>        Optional comma-separated sample names
    -o, --out-dir <DIR>        Output directory for counts_matrix.tsv and tpm_matrix.tsv
        --counts <PATH>        Explicit output path for counts_matrix.tsv
        --tpm <PATH>           Explicit output path for tpm_matrix.tsv
        --round                Round NumReads to nearest integer in counts_matrix.tsv
    -h, --help                 Show this help message"
    );
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("Missing value for {flag}"))
}

fn cmd_index(args: &[String]) -> Result<(), String> {
    let mut transcripts: Option<PathBuf> = None;
    let mut index_out: Option<PathBuf> = None;
    let mut gff_path: Option<PathBuf> = None;
    let mut feature_type = "CDS".to_string();
    let mut cfg = IndexConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_index_help();
                return Ok(());
            }
            "-t" | "--transcripts" => {
                transcripts = Some(PathBuf::from(next_arg(args, &mut i, "-t")?));
            }
            "-i" | "--index" => {
                index_out = Some(PathBuf::from(next_arg(args, &mut i, "-i")?));
            }
            "-k" | "--kmer" => {
                let v = next_arg(args, &mut i, "-k")?;
                cfg.k = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for -k: {v}"))?;
            }
            "-w" | "--window" | "--minimizer-w" => {
                let v = next_arg(args, &mut i, "-w")?;
                cfg.w = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for -w: {v}"))?;
            }
            "--max-occ" => {
                let v = next_arg(args, &mut i, "--max-occ")?;
                cfg.max_occ = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for --max-occ: {v}"))?;
            }
            "--gff" => {
                gff_path = Some(PathBuf::from(next_arg(args, &mut i, "--gff")?));
            }
            "--feature-type" => {
                feature_type = next_arg(args, &mut i, "--feature-type")?;
            }
            "-p" | "--threads" | "-T" => {
                let v = next_arg(args, &mut i, "--threads")?;
                cfg.threads = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for --threads: {v}"))?;
            }
            other => {
                return Err(format!("Unknown argument for index: {other}"));
            }
        }
        i += 1;
    }

    let transcripts =
        transcripts.ok_or_else(|| "index requires -t <transcripts.ffn[.gz]>".to_string())?;
    let index_out = index_out.ok_or_else(|| "index requires -i <index.sqi>".to_string())?;

    let t0 = Instant::now();
    let (index, stats) =
        SqiIndex::build_from_fasta(&transcripts, gff_path.as_deref(), &feature_type, &cfg)?;
    let build_s = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    index.save(&index_out)?;
    let save_s = t1.elapsed().as_secs_f64();

    eprintln!(
        "[salmon-rs] index: {} transcripts ({} bp), k={} w={}, {} unique kmers ({} inline, {} multi, {} capped), prefix_bits={}, build {:.2}s + save {:.2}s",
        stats.n_transcripts,
        stats.total_bases,
        cfg.k,
        cfg.w,
        stats.n_unique_kmers,
        stats.n_inline_kmers,
        stats.n_multi_kmers,
        stats.n_capped_kmers,
        stats.prefix_bits,
        build_s,
        save_s
    );
    Ok(())
}

fn cmd_quant(args: &[String]) -> Result<(), String> {
    let mut index_path: Option<PathBuf> = None;
    let mut r1_path: Option<PathBuf> = None;
    let mut r2_path: Option<PathBuf> = None;
    let mut single_path: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut libtype = LibType::Auto;
    let mut threads: usize = 2;
    let mut max_frag_len: usize = MAX_FRAG_LEN;
    let mut allow_orphans = true;
    let mut em = EmConfig::default();
    let mut bins_path: Option<PathBuf> = None;
    let mut gff_path: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_quant_help();
                return Ok(());
            }
            "-i" | "--index" => {
                index_path = Some(PathBuf::from(next_arg(args, &mut i, "-i")?));
            }
            "-1" | "--mates1" => {
                r1_path = Some(PathBuf::from(next_arg(args, &mut i, "-1")?));
            }
            "-2" | "--mates2" => {
                r2_path = Some(PathBuf::from(next_arg(args, &mut i, "-2")?));
            }
            "-r" | "--unmated" => {
                single_path = Some(PathBuf::from(next_arg(args, &mut i, "-r")?));
            }
            "-o" | "--output" => {
                out_dir = Some(PathBuf::from(next_arg(args, &mut i, "-o")?));
            }
            "-l" | "--libtype" | "--libType" => {
                libtype = LibType::parse(&next_arg(args, &mut i, "--libtype")?)?;
            }
            "-p" | "--threads" | "-T" => {
                let v = next_arg(args, &mut i, "--threads")?;
                threads = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for --threads: {v}"))?;
            }
            "--em-iters" => {
                let v = next_arg(args, &mut i, "--em-iters")?;
                em.max_iters = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for --em-iters: {v}"))?;
            }
            "--em-tol" => {
                let v = next_arg(args, &mut i, "--em-tol")?;
                let parsed: f64 = v
                    .parse()
                    .map_err(|_| format!("Invalid float for --em-tol: {v}"))?;
                if !parsed.is_finite() || parsed < 0.0 {
                    return Err(format!(
                        "Invalid --em-tol value '{v}': must be a finite non-negative number"
                    ));
                }
                em.tol = parsed;
            }
            "--vbem" => {
                em.vbem = true;
            }
            "--vb-prior" | "--vbPrior" => {
                let v = next_arg(args, &mut i, "--vb-prior")?;
                let parsed: f64 = v
                    .parse()
                    .map_err(|_| format!("Invalid float for --vb-prior: {v}"))?;
                if !parsed.is_finite() || parsed < 0.0 {
                    return Err(format!(
                        "Invalid --vb-prior value '{v}': must be a finite non-negative number"
                    ));
                }
                em.vb_prior = parsed;
            }
            "--perTranscriptPrior" | "--per-transcript-prior" => {
                em.per_transcript_prior = true;
            }
            "--fldMean" | "--fld-mean" => {
                let v = next_arg(args, &mut i, "--fldMean")?;
                let parsed: f64 = v
                    .parse()
                    .map_err(|_| format!("Invalid float for --fldMean: {v}"))?;
                if !parsed.is_finite() || parsed <= 0.0 {
                    return Err(format!(
                        "Invalid --fldMean value '{v}': must be a finite positive number"
                    ));
                }
                em.fld_mean_prior = parsed;
            }
            "--fldSD" | "--fld-sd" => {
                let v = next_arg(args, &mut i, "--fldSD")?;
                let parsed: f64 = v
                    .parse()
                    .map_err(|_| format!("Invalid float for --fldSD: {v}"))?;
                if !parsed.is_finite() || parsed < 0.0 {
                    return Err(format!(
                        "Invalid --fldSD value '{v}': must be a finite non-negative number"
                    ));
                }
                em.fld_sd_prior = parsed;
            }
            "--gc-bias" => {
                em.gc_bias = true;
            }
            "--max-frag-len" => {
                let v = next_arg(args, &mut i, "--max-frag-len")?;
                max_frag_len = v
                    .parse()
                    .map_err(|_| format!("Invalid integer for --max-frag-len: {v}"))?;
            }
            "--strict-concordant" | "--no-orphans" => {
                allow_orphans = false;
            }
            "--bins" => {
                bins_path = Some(PathBuf::from(next_arg(args, &mut i, "--bins")?));
            }
            "--gff" => {
                gff_path = Some(PathBuf::from(next_arg(args, &mut i, "--gff")?));
            }
            other => {
                return Err(format!("Unknown argument for quant: {other}"));
            }
        }
        i += 1;
    }

    let index_path = index_path.ok_or_else(|| "quant requires -i <index.sqi>".to_string())?;
    let out_dir = out_dir.ok_or_else(|| "quant requires -o <out_dir>".to_string())?;

    let input = match (r1_path, r2_path, single_path) {
        (Some(r1), Some(r2), None) => ReadInput::Paired { r1, r2 },
        (None, None, Some(reads)) => ReadInput::Single { reads },
        (Some(r1), None, None) => ReadInput::Single { reads: r1 },
        _ => {
            return Err(
                "quant requires either (-1 <r1> -2 <r2>) for paired-end or (-r <reads>) for single-end"
                    .to_string(),
            );
        }
    };

    let cfg = QuantConfig {
        index_path,
        input,
        out_dir,
        libtype,
        threads,
        max_frag_len,
        allow_orphans,
        em,
        bins_path,
        gff_path,
    };

    let t0 = Instant::now();
    let summary = run_quant(&cfg)?;
    let elapsed = t0.elapsed().as_secs_f64();
    let pct = if summary.num_processed > 0 {
        100.0 * summary.num_mapped as f64 / summary.num_processed as f64
    } else {
        0.0
    };
    eprintln!(
        "[salmon-rs] quant: {}/{} mapped ({:.2}%, {} concordant, {} orphan), libtype={}, FLD={:.1}±{:.1}, {} eq_classes, {} iters (delta={:.2e}), {:.2}s",
        summary.num_mapped,
        summary.num_processed,
        pct,
        summary.num_concordant,
        summary.num_orphan_rescued,
        summary.libtype_detected.as_str(),
        summary.frag_len_mean,
        summary.frag_len_sd,
        summary.num_eq_classes,
        summary.em_iters,
        summary.em_final_delta,
        elapsed
    );
    Ok(())
}

fn cmd_quant_matrix(args: &[String]) -> Result<(), String> {
    let mut cfg = MatrixConfig {
        inputs: Vec::new(),
        sample_names: Vec::new(),
        out_dir: None,
        counts_out: None,
        tpm_out: None,
        round_counts: false,
    };

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_matrix_help();
                return Ok(());
            }
            "-i" | "--inputs" => {
                i += 1;
                while i < args.len() && !args[i].starts_with('-') {
                    cfg.inputs.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                continue;
            }
            "--samples" => {
                let v = next_arg(args, &mut i, "--samples")?;
                cfg.sample_names = v
                    .split(',')
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
            }
            "-o" | "--out-dir" | "--output" => {
                cfg.out_dir = Some(PathBuf::from(next_arg(args, &mut i, "-o")?));
            }
            "--counts" => {
                cfg.counts_out = Some(PathBuf::from(next_arg(args, &mut i, "--counts")?));
            }
            "--tpm" => {
                cfg.tpm_out = Some(PathBuf::from(next_arg(args, &mut i, "--tpm")?));
            }
            "--round" => {
                cfg.round_counts = true;
            }
            other if !other.starts_with('-') => {
                cfg.inputs.push(PathBuf::from(other));
            }
            other => {
                return Err(format!("Unknown argument for quant-matrix: {other}"));
            }
        }
        i += 1;
    }

    let summary = run_quant_matrix(&cfg)?;
    eprintln!(
        "[salmon-rs] quant-matrix: {} genes x {} samples -> {}, {}",
        summary.n_genes,
        summary.n_samples,
        summary.counts_path.display(),
        summary.tpm_path.display()
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_root_help();
        process::exit(1);
    }

    let res = match args[1].as_str() {
        "-h" | "--help" => {
            print_root_help();
            Ok(())
        }
        "-V" | "--version" => {
            println!("salmon-rs {VERSION}");
            Ok(())
        }
        "index" => cmd_index(&args[2..]),
        "quant" => cmd_quant(&args[2..]),
        "quant-matrix" => cmd_quant_matrix(&args[2..]),
        other => Err(format!(
            "Unknown subcommand '{other}'. Run `salmon-rs --help`."
        )),
    };

    if let Err(err) = res {
        eprintln!("[salmon-rs] ERROR: {err}");
        process::exit(1);
    }
}
