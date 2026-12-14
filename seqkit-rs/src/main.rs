//! CLI entry point for `seqkit-rs`.

use std::env;
use std::io;
use std::path::Path;
use std::process;

use seqkit_rs::cmd_concat::{run_concat, ConcatArgs};
use seqkit_rs::cmd_fx2tab::{run_fx2tab, Fx2TabArgs};
use seqkit_rs::cmd_grep::{run_grep, GrepArgs};
use seqkit_rs::cmd_normalize_asm::{run_normalize_asm, HeaderFormat, NormalizeAsmArgs};
use seqkit_rs::cmd_rmdup::{run_rmdup, RmdupArgs};
use seqkit_rs::cmd_sample::{run_sample, SampleArgs};
use seqkit_rs::cmd_seq::{run_seq, SeqArgs};
use seqkit_rs::cmd_sliding::{run_sliding, SlidingArgs};
use seqkit_rs::cmd_split2::{parse_length_spec, run_split2, Split2Args};
use seqkit_rs::cmd_stats::{run_stats, StatsArgs};

const VERSION: &str = "seqkit-rs 0.1.0";

fn print_main_help() {
    println!(
        "{VERSION} — Zero-dependency pure-Rust FASTA/FASTQ toolkit & assembly normalizer

Usage:
  seqkit-rs <command> [options] [files...]

Commands:
  stats          Multi-file parallel FASTA/FASTQ summary statistics (N50, N90, Q1-Q3, GC%, Q20/30%)
  seq            Streaming sequence transform and length/quality filtering
  grep           Filter records by exact ID list (-f), pattern (-p), or canonical sequence (-s)
  rmdup          Deduplicate by canonical sequence (-s) or ID/name (-n) with 128-bit streaming hash
  split2         Zero-RAM streaming split by parts (-p), record count (-s), or bases (-l)
  sample         Deterministic proportion (-p) or exact reservoir (-n) subsampling (incl. paired -1/-2)
  fx2tab         Parallel tabular export (id, length, gc, gc_skew, n_count, mean_q, sha256_seq)
  sliding        Fixed-window tiling (-W, -s, -g, -c)
  normalize-asm  Drop-in replacement for normalize_assembly.py (flye|metamdbg|myloasm|metaspades|megahit)
  concat         Concatenate sequences sharing the same ID across multiple files

Global options (accepted by subcommands):
  -j, --threads <N>     Worker thread count (default: 2)
  -o, --out-file <PATH> Output path ('-' for stdout, '.gz' for gzip)
  -w, --line-width <N>  FASTA wrap width (0 for no wrap, default: 60)
  --quiet               Suppress informational stderr logs
  -h, --help            Print help
  -V, --version         Print version"
    );
}

fn next_val(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    if *i >= args.len() {
        Err(format!("missing value for {flag}"))
    } else {
        Ok(args[*i].clone())
    }
}

fn parse_usize(val: &str, flag: &str) -> Result<usize, String> {
    val.parse::<usize>()
        .map_err(|_| format!("invalid integer for {flag}: {val}"))
}

fn parse_u64(val: &str, flag: &str) -> Result<u64, String> {
    val.parse::<u64>()
        .map_err(|_| format!("invalid integer for {flag}: {val}"))
}

fn parse_f64(val: &str, flag: &str) -> Result<f64, String> {
    val.parse::<f64>()
        .map_err(|_| format!("invalid float for {flag}: {val}"))
}

fn dispatch_stats(rest: &[String]) -> Result<(), String> {
    let mut cfg = StatsArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs stats [-a] [-T] [-b] [-j N] [-o OUT] [files...]\n\
                     Emits file, format, type, num_seqs, sum_len, min_len, avg_len, max_len, Q1, Q2, Q3, sum_gap, N50, N90, GC(%), Q20(%), Q30(%)."
                );
                return Ok(());
            }
            "-a" | "--all" | "-T" | "--tabular" | "--quiet" => {
                cfg.tabular = true;
            }
            "-b" | "--basename" => cfg.basename = true,
            "-j" | "--threads" => cfg.threads = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-G" | "--gap-letters" => cfg.gap_letters = next_val(rest, &mut i, a)?.into_bytes(),
            "-i" | "--stdin-label" => cfg.stdin_label = next_val(rest, &mut i, a)?,
            "-E" | "--fq-encoding" => {
                let enc = next_val(rest, &mut i, a)?;
                cfg.phred_offset = match enc.as_str() {
                    "sanger" | "illumina-1.8+" => 33,
                    "illumina-1.3+" | "illumina-1.5+" | "solexa" => 64,
                    _ => return Err(format!("unsupported --fq-encoding: {enc}")),
                };
            }
            other if other.starts_with("--threads=") => {
                cfg.threads = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown stats flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_stats(&cfg).map_err(|e| e.to_string())
}

fn dispatch_seq(rest: &[String]) -> Result<(), String> {
    let mut cfg = SeqArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs seq [-m MIN] [-M MAX] [-r] [-p] [-u|-l] [--rna2dna] [--dna2rna] [-g] [-n] [-i] [-s] [-q] [-w WIDTH] [-o OUT] [files...]"
                );
                return Ok(());
            }
            "-m" | "--min-len" => {
                let v = next_val(rest, &mut i, a)?;
                let n: i64 = v.parse().map_err(|_| format!("invalid integer for {a}: {v}"))?;
                cfg.min_len = if n < 0 { None } else { Some(n as usize) };
            }
            "-M" | "--max-len" => {
                let v = next_val(rest, &mut i, a)?;
                let n: i64 = v.parse().map_err(|_| format!("invalid integer for {a}: {v}"))?;
                cfg.max_len = if n < 0 { None } else { Some(n as usize) };
            }
            "-Q" | "--min-qual" => cfg.min_qual = Some(parse_f64(&next_val(rest, &mut i, a)?, a)?),
            "-R" | "--max-qual" => cfg.max_qual = Some(parse_f64(&next_val(rest, &mut i, a)?, a)?),
            "-b" | "--qual-ascii-base" => {
                cfg.phred_offset = parse_usize(&next_val(rest, &mut i, a)?, a)? as u8;
            }
            "-r" | "--reverse" => cfg.reverse = true,
            "-p" | "--complement" => cfg.complement = true,
            "-u" | "--upper-case" => {
                cfg.upper_case = true;
                cfg.lower_case = false;
            }
            "-l" | "--lower-case" => {
                cfg.lower_case = true;
                cfg.upper_case = false;
            }
            "--rna2dna" => cfg.rna2dna = true,
            "--dna2rna" => cfg.dna2rna = true,
            "-g" | "--remove-gaps" => cfg.remove_gaps = true,
            "-G" | "--gap-letters" => cfg.gap_letters = next_val(rest, &mut i, a)?.into_bytes(),
            "-n" | "--name" => cfg.name_only = true,
            "-i" | "--only-id" => cfg.only_id = true,
            "-s" | "--seq" => cfg.seq_only = true,
            "-q" | "--qual" => cfg.qual_only = true,
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => {}
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" && other.len() > 2 && !other.starts_with("--") => {
                // Support combined short boolean flags such as `-rp`, `-ni`, `-gu`.
                for ch in other[1..].chars() {
                    match ch {
                        'r' => cfg.reverse = true,
                        'p' => cfg.complement = true,
                        'u' => {
                            cfg.upper_case = true;
                            cfg.lower_case = false;
                        }
                        'l' => {
                            cfg.lower_case = true;
                            cfg.upper_case = false;
                        }
                        'g' => cfg.remove_gaps = true,
                        'n' => cfg.name_only = true,
                        'i' => cfg.only_id = true,
                        's' => cfg.seq_only = true,
                        'q' => cfg.qual_only = true,
                        _ => return Err(format!("unknown seq short flag '-{ch}' in {other}")),
                    }
                }
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown seq flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_seq(&cfg).map_err(|e| e.to_string())
}

fn dispatch_grep(rest: &[String]) -> Result<(), String> {
    let mut cfg = GrepArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs grep [-f FILE] [-p PAT] [-v] [-s] [-P] [-n] [-i] [-r] [--exact] [-w WIDTH] [-o OUT] [files...]"
                );
                return Ok(());
            }
            "-f" | "--pattern-file" => cfg.pattern_file = Some(next_val(rest, &mut i, a)?),
            "-p" | "--pattern" => cfg.patterns.push(next_val(rest, &mut i, a)?),
            "-v" | "--invert-match" => cfg.invert_match = true,
            "-n" | "--by-name" => cfg.by_name = true,
            "-s" | "--by-seq" => cfg.by_seq = true,
            "-P" | "--only-positive-strand" => cfg.only_positive_strand = true,
            "-r" | "--use-regexp" | "--substring" => cfg.use_substring = true,
            "--exact" => cfg.exact_cli_patterns = true,
            "-i" | "--ignore-case" => cfg.ignore_case = true,
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => {}
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown grep flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_grep(&cfg).map_err(|e| e.to_string())
}

fn dispatch_rmdup(rest: &[String]) -> Result<(), String> {
    let mut cfg = RmdupArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs rmdup [-s|-n] [-P] [-i] [-D DUP_LIST] [-d DUP_SEQS] [-w WIDTH] [-o OUT] [files...]"
                );
                return Ok(());
            }
            "-s" | "--by-seq" => cfg.by_seq = true,
            "-n" | "--by-name" => cfg.by_name = true,
            "-P" | "--only-positive-strand" => cfg.only_positive_strand = true,
            "-i" | "--ignore-case" => cfg.ignore_case = true,
            "-D" | "--dup-num-file" => cfg.dup_num_file = Some(next_val(rest, &mut i, a)?),
            "-d" | "--dup-seqs-file" => cfg.dup_seqs_file = Some(next_val(rest, &mut i, a)?),
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => cfg.quiet = true,
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown rmdup flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_rmdup(&cfg).map_err(|e| e.to_string())
}

fn dispatch_split2(rest: &[String]) -> Result<(), String> {
    let mut cfg = Split2Args::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs split2 (-p PARTS | -s SIZE | -l BASES) [-O OUT_DIR] [-e EXT] [-f] [-1 R1 -2 R2 | FILE]"
                );
                return Ok(());
            }
            "-p" | "--by-part" => cfg.by_part = Some(parse_usize(&next_val(rest, &mut i, a)?, a)?),
            "-s" | "--by-size" => cfg.by_size = Some(parse_usize(&next_val(rest, &mut i, a)?, a)?),
            "-l" | "--by-length" => {
                let raw = next_val(rest, &mut i, a)?;
                cfg.by_length = Some(parse_length_spec(&raw).map_err(|e| e.to_string())?);
            }
            "-1" | "--read1" => cfg.read1 = Some(next_val(rest, &mut i, a)?),
            "-2" | "--read2" => cfg.read2 = Some(next_val(rest, &mut i, a)?),
            "-O" | "--out-dir" => cfg.out_dir = Some(next_val(rest, &mut i, a)?),
            "-e" | "--extension" => cfg.extension = Some(next_val(rest, &mut i, a)?),
            "--prefix" | "--by-part-prefix" | "--by-size-prefix" | "--by-length-prefix" => {
                cfg.prefix = Some(next_val(rest, &mut i, a)?);
            }
            "-f" | "--force" => cfg.force = true,
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => cfg.quiet = true,
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown split2 flag: {other}"));
            }
            _ => {
                if cfg.file.is_none() {
                    cfg.file = Some(rest[i].clone());
                } else {
                    return Err(format!("unexpected extra argument for split2: {}", rest[i]));
                }
            }
        }
        i += 1;
    }
    run_split2(&cfg).map_err(|e| e.to_string())
}

fn dispatch_sample(rest: &[String]) -> Result<(), String> {
    let mut cfg = SampleArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs sample (-p PROP | -n NUM) [-s SEED] [-o OUT] [-1 R1 -2 R2 --out1 O1 --out2 O2] [FILE]"
                );
                return Ok(());
            }
            "-p" | "--proportion" => {
                cfg.proportion = Some(parse_f64(&next_val(rest, &mut i, a)?, a)?);
            }
            "-n" | "--number" => cfg.number = Some(parse_usize(&next_val(rest, &mut i, a)?, a)?),
            "-s" | "--rand-seed" | "--seed" => {
                cfg.seed = parse_u64(&next_val(rest, &mut i, a)?, a)?;
            }
            "-1" | "--read1" => cfg.read1 = Some(next_val(rest, &mut i, a)?),
            "-2" | "--read2" => cfg.read2 = Some(next_val(rest, &mut i, a)?),
            "-o1" | "--out1" => cfg.out1 = Some(next_val(rest, &mut i, a)?),
            "-o2" | "--out2" => cfg.out2 = Some(next_val(rest, &mut i, a)?),
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--two-pass" | "--quiet" => {}
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown sample flag: {other}"));
            }
            _ => {
                if cfg.file.is_none() {
                    cfg.file = Some(rest[i].clone());
                } else {
                    return Err(format!("unexpected extra argument for sample: {}", rest[i]));
                }
            }
        }
        i += 1;
    }
    run_sample(&cfg).map_err(|e| e.to_string())
}

fn dispatch_fx2tab(rest: &[String]) -> Result<(), String> {
    let mut cfg = Fx2TabArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs fx2tab [-H|--no-header] [--seq] [--no-hash] [-I] [-j N] [-o OUT] [files...]\n\
                     Columns: id, length, gc, gc_skew, n_count, mean_q, sha256_seq."
                );
                return Ok(());
            }
            "-H" | "--header-line" => cfg.header_line = true,
            "--no-header" => cfg.header_line = false,
            "--seq" => cfg.include_seq = true,
            "--no-hash" => cfg.skip_hash = true,
            "-I" | "--case-sensitive" => cfg.case_sensitive = true,
            "--full-name" => cfg.full_name = true,
            "-n" | "--name" | "-i" | "--only-id" | "-l" | "--length" | "-g" | "--gc" | "-G"
            | "--gc-skew" | "-q" | "--avg-qual" | "-s" | "--seq-hash" | "--quiet" => {}
            "-b" | "--qual-ascii-base" => {
                cfg.phred_offset = parse_usize(&next_val(rest, &mut i, a)?, a)? as u8;
            }
            "-j" | "--threads" => cfg.threads = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            other if other.starts_with("--threads=") => {
                cfg.threads = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown fx2tab flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_fx2tab(&cfg).map_err(|e| e.to_string())
}

fn dispatch_sliding(rest: &[String]) -> Result<(), String> {
    let mut cfg = SlidingArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs sliding -W WINDOW [-s STEP] [-g] [-c] [-w WIDTH] [-o OUT] [files...]"
                );
                return Ok(());
            }
            "-W" | "--window" => cfg.window = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-s" | "--step" => cfg.step = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-g" | "--greedy" => cfg.greedy = true,
            "-c" | "-C" | "--circular" | "--circular-genome" => cfg.circular = true,
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => {}
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown sliding flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_sliding(&cfg).map_err(|e| e.to_string())
}

fn dispatch_normalize_asm(rest: &[String]) -> Result<(), String> {
    let mut cfg = NormalizeAsmArgs::default();
    let mut assembly_info_arg: Option<String> = None;
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs normalize-asm --input IN.fa --output OUT.fa --output-info INFO.tsv --output-map MAP.tsv \\\n\
                     \t[--header-format flye|metamdbg|myloasm|metaspades|megahit|auto] [--source-info FLYE_INFO] \\\n\
                     \t[--gfa-in IN.gfa --gfa-out OUT.gfa] [--min-len 1000] [--wrap 80]"
                );
                return Ok(());
            }
            "-i" | "--input" => cfg.input = next_val(rest, &mut i, a)?,
            "-o" | "--output" | "--out-file" => cfg.output = next_val(rest, &mut i, a)?,
            "--output-info" => cfg.output_info = next_val(rest, &mut i, a)?,
            "--output-map" | "--contig-map" => cfg.output_map = next_val(rest, &mut i, a)?,
            "--source-info" => cfg.source_info = Some(next_val(rest, &mut i, a)?),
            "--assembly-info" => assembly_info_arg = Some(next_val(rest, &mut i, a)?),
            "--header-format" => {
                let raw = next_val(rest, &mut i, a)?;
                cfg.header_format = HeaderFormat::parse(&raw).map_err(|e| e.to_string())?;
            }
            "--gfa-in" => cfg.gfa_in = Some(next_val(rest, &mut i, a)?),
            "--gfa-out" => cfg.gfa_out = Some(next_val(rest, &mut i, a)?),
            "--prune-dropped-gfa" => cfg.prune_dropped_gfa = true,
            "--min-len" | "-m" => cfg.min_len = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "--wrap" | "-w" | "--line-width" => {
                cfg.wrap = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => cfg.quiet = true,
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown normalize-asm flag: {other}"));
            }
            _ => {
                if cfg.input.is_empty() {
                    cfg.input = rest[i].clone();
                } else {
                    return Err(format!(
                        "unexpected positional argument for normalize-asm: {}",
                        rest[i]
                    ));
                }
            }
        }
        i += 1;
    }

    // Disambiguate `--assembly-info`: maps to `--source-info` when `--output-info` is set or file exists.
    if let Some(ai) = assembly_info_arg {
        if !cfg.output_info.is_empty() || (cfg.source_info.is_none() && Path::new(&ai).exists()) {
            cfg.source_info = Some(ai);
        } else {
            cfg.output_info = ai;
        }
    }

    run_normalize_asm(&cfg).map_err(|e| e.to_string())
}

fn dispatch_concat(rest: &[String]) -> Result<(), String> {
    let mut cfg = ConcatArgs::default();
    let mut i = 0;
    while i < rest.len() {
        let a = rest[i].as_str();
        match a {
            "-h" | "--help" => {
                println!(
                    "Usage: seqkit-rs concat [-f|--full] [-s SEP] [-w WIDTH] [-o OUT] file1 file2 [files...]"
                );
                return Ok(());
            }
            "-f" | "--full" => cfg.full = true,
            "-s" | "--separator" => cfg.separator = next_val(rest, &mut i, a)?,
            "-w" | "--line-width" => cfg.line_width = parse_usize(&next_val(rest, &mut i, a)?, a)?,
            "-o" | "--out-file" => cfg.out_file = next_val(rest, &mut i, a)?,
            "-j" | "--threads" => {
                let _ = parse_usize(&next_val(rest, &mut i, a)?, a)?;
            }
            "--quiet" => {}
            other if other.starts_with("--threads=") => {
                let _ = parse_usize(&other[10..], "--threads")?;
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("unknown concat flag: {other}"));
            }
            _ => cfg.files.push(rest[i].clone()),
        }
        i += 1;
    }
    run_concat(&cfg).map_err(|e| e.to_string())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_main_help();
        process::exit(1);
    }

    let sub = args[1].as_str();
    let rest = &args[2..];
    let res = match sub {
        "-h" | "--help" | "help" => {
            print_main_help();
            Ok(())
        }
        "-V" | "--version" | "version" => {
            println!("{VERSION}");
            Ok(())
        }
        "stats" | "stat" => dispatch_stats(rest),
        "seq" => dispatch_seq(rest),
        "grep" => dispatch_grep(rest),
        "rmdup" => dispatch_rmdup(rest),
        "split2" => dispatch_split2(rest),
        "sample" => dispatch_sample(rest),
        "fx2tab" => dispatch_fx2tab(rest),
        "sliding" => dispatch_sliding(rest),
        "normalize-asm" | "normalize_asm" => dispatch_normalize_asm(rest),
        "concat" => dispatch_concat(rest),
        other => Err(format!("unknown subcommand '{other}' (run --help)")),
    };

    if let Err(err) = res {
        if err.contains("Broken pipe") || io::Error::last_os_error().kind() == io::ErrorKind::BrokenPipe {
            process::exit(0);
        }
        eprintln!("[ERROR] {err}");
        process::exit(1);
    }
}
