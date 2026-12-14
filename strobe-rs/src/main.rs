//! CLI entry point for `strobe-rs` (`index` and `map` subcommands, plus Strobealign-compatible flags).

use std::io::Write;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use strobe_rs::align::AlignConfig;
use strobe_rs::gz::open_writer;
use strobe_rs::index::StrobeIndex;
use strobe_rs::mapper::{estimate_read_len_for_input, run_mapping, MapConfig, ReadInput};
use strobe_rs::sam::ReadGroup;
use strobe_rs::seq::load_fasta;
use strobe_rs::strobe::StrobeParams;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    let cmdline = args.join(" ");
    let res = match args[1].as_str() {
        "index" => cmd_index(&args[2..]),
        "map" => cmd_map(&args[2..], &cmdline),
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("strobe-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        _ => {
            // Strobealign-style top-level invocation (`--create-index` or direct mapping).
            if args.iter().any(|a| a == "--create-index") {
                cmd_index(&args[1..])
            } else {
                cmd_map(&args[1..], &cmdline)
            }
        }
    };

    if let Err(e) = res {
        eprintln!("[strobe-rs] ERROR: {}", e);
        process::exit(1);
    }
}

fn print_usage() {
    eprintln!(
        "strobe-rs {} — syncmer-randstrobe short-read aligner & abundance estimator\n\
         \n\
         USAGE:\n\
           strobe-rs index [OPTIONS] <ref.fasta> [-o <out.stridx>]\n\
           strobe-rs map   [OPTIONS] <ref.stridx|ref.fasta> <reads1.fq[.gz]> [reads2.fq[.gz]]\n\
         \n\
         INDEX OPTIONS:\n\
           -o, --output <FILE>     Output .stridx path (default: <ref.fasta>.stridx)\n\
           -r, --read-len <INT>    Target read length for auto w_min/w_max (default: 150)\n\
           -k <INT>                Syncmer k-mer length (default: 20)\n\
           -s <INT>                Syncmer s-mer length (default: 16)\n\
           --syncmer-t <INT>       Open syncmer 1-based offset t (default: 3)\n\
           --w-min <INT>           Minimum randstrobe syncmer offset\n\
           --w-max <INT>           Maximum randstrobe syncmer offset\n\
           -t, --threads <INT>     Worker threads (default: 2)\n\
         \n\
         MAP OPTIONS:\n\
           -o, --output <FILE>     Output SAM or --aemb TSV path (default: stdout)\n\
           -1 <FILE> -2 <FILE>     Paired-end FASTQ inputs (alternative to positional)\n\
           --interleaved           Single FASTQ contains interleaved R1/R2 pairs\n\
           --index <FILE>          Explicit .stridx file when passing <ref.fasta>\n\
           --use-index             Load <ref.fasta>.stridx alongside <ref.fasta>\n\
           --aemb                  Alignment-free abundance estimation (per-contig mean depth TSV)\n\
           -U                      Omit unmapped reads from SAM output\n\
           --rg-id <STR>           SAM @RG ID\n\
           --rg <TAG:VAL>          Additional SAM @RG tag (repeatable)\n\
           -A <INT>                Match score (default: 2)\n\
           -B <INT>                Mismatch penalty (default: 8)\n\
           -O <INT>                Gap open penalty (default: 12)\n\
           -E <INT>                Gap extension penalty (default: 1)\n\
           -L <INT>                End soft-clip penalty (default: 10)\n\
           -M, --max-seed-occ <N>  Hard cap on seed occurrences (default: 500)\n\
           --min-score <INT>       Minimum alignment score (default: 30)\n\
           -r, --read-len <INT>    Read length hint when indexing on the fly (default: auto from first 500 reads)\n\
           -t, --threads <INT>     Worker threads (default: 2)",
        env!("CARGO_PKG_VERSION")
    );
}

fn cmd_index(args: &[String]) -> Result<(), String> {
    let mut read_len = 150usize;
    let mut k_opt: Option<usize> = None;
    let mut s_opt: Option<usize> = None;
    let mut t_opt: Option<usize> = None;
    let mut w_min_opt: Option<usize> = None;
    let mut w_max_opt: Option<usize> = None;
    let mut threads = 2usize;
    let mut output: Option<String> = None;
    let mut positional: Vec<String> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "--create-index" => {}
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-o" | "--output" => {
                i += 1;
                output = Some(next_arg(args, i, a)?);
            }
            "-r" | "--read-len" => {
                i += 1;
                read_len = parse_usize(&next_arg(args, i, a)?, a)?;
            }
            "-k" => {
                i += 1;
                k_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "-s" => {
                i += 1;
                s_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "--syncmer-t" => {
                i += 1;
                t_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "--w-min" => {
                i += 1;
                w_min_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "--w-max" => {
                i += 1;
                w_max_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "-t" | "--threads" | "-@" => {
                i += 1;
                threads = parse_usize(&next_arg(args, i, a)?, a)?;
            }
            _ if a.starts_with("--threads=") => {
                threads = parse_usize(&a["--threads=".len()..], "--threads")?;
            }
            _ if a.starts_with("--output=") => {
                output = Some(a["--output=".len()..].to_string());
            }
            _ if a.starts_with('-') => {
                return Err(format!("unknown index option: {}", a));
            }
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }

    let ref_path = positional
        .first()
        .ok_or_else(|| "missing <ref.fasta> argument".to_string())?;
    let out_path = output.unwrap_or_else(|| format!("{}.stridx", ref_path));

    let mut params = StrobeParams::from_read_len(read_len);
    if let Some(k) = k_opt {
        params.k = k;
    }
    if let Some(s) = s_opt {
        params.s = s;
    }
    if let Some(t) = t_opt {
        params.t = t;
    }
    if let Some(w_min) = w_min_opt {
        params.w_min = w_min;
    }
    if let Some(w_max) = w_max_opt {
        params.w_max = w_max;
    }
    params.validate()?;

    let t0 = Instant::now();
    let contigs = load_fasta(ref_path).map_err(|e| format!("failed to load {}: {}", ref_path, e))?;
    let total_bp: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let n_contigs = contigs.len();

    let idx = StrobeIndex::build(contigs, params, threads)
        .map_err(|e| format!("failed to build index: {}", e))?;
    idx.save(&out_path)
        .map_err(|e| format!("failed to write {}: {}", out_path, e))?;

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "[strobe-rs] indexed {} contigs ({} bp) -> {} randstrobes (buckets=2^{}, cutoff={}) in {:.2}s -> {}",
        n_contigs,
        total_bp,
        idx.entries.len(),
        idx.bucket_bits,
        idx.filter_cutoff,
        elapsed,
        out_path
    );
    Ok(())
}

fn cmd_map(args: &[String], cmdline: &str) -> Result<(), String> {
    let mut cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: cmdline.to_string(),
    };
    let mut read_len: Option<usize> = None;
    let mut k_opt: Option<usize> = None;
    let mut s_opt: Option<usize> = None;
    let mut t_opt: Option<usize> = None;
    let mut w_min_opt: Option<usize> = None;
    let mut w_max_opt: Option<usize> = None;
    let mut output = "-".to_string();
    let mut interleaved = false;
    let mut use_index = false;
    let mut explicit_idx: Option<String> = None;
    let mut r1_opt: Option<String> = None;
    let mut r2_opt: Option<String> = None;
    let mut positional: Vec<String> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-o" | "--output" => {
                i += 1;
                output = next_arg(args, i, a)?;
            }
            "-1" => {
                i += 1;
                r1_opt = Some(next_arg(args, i, a)?);
            }
            "-2" => {
                i += 1;
                r2_opt = Some(next_arg(args, i, a)?);
            }
            "--interleaved" => interleaved = true,
            "--aemb" => cfg.aemb = true,
            "-U" => cfg.omit_unmapped = true,
            "--use-index" => use_index = true,
            "--index" => {
                i += 1;
                explicit_idx = Some(next_arg(args, i, a)?);
            }
            "--rg-id" => {
                i += 1;
                cfg.rg.id = Some(next_arg(args, i, a)?);
            }
            "--rg" => {
                i += 1;
                cfg.rg.tags.push(next_arg(args, i, a)?);
            }
            "-A" => {
                i += 1;
                cfg.align.match_score = parse_usize(&next_arg(args, i, a)?, a)? as i32;
            }
            "-B" => {
                i += 1;
                cfg.align.mismatch_pen = parse_usize(&next_arg(args, i, a)?, a)? as i32;
            }
            "-O" => {
                i += 1;
                cfg.align.gap_open = parse_usize(&next_arg(args, i, a)?, a)? as i32;
            }
            "-E" => {
                i += 1;
                cfg.align.gap_ext = parse_usize(&next_arg(args, i, a)?, a)? as i32;
            }
            "-L" => {
                i += 1;
                cfg.align.clip_pen = parse_usize(&next_arg(args, i, a)?, a)? as i32;
            }
            "-M" | "--max-seed-occ" => {
                i += 1;
                cfg.align.max_seed_occ = parse_usize(&next_arg(args, i, a)?, a)?;
            }
            "--min-score" => {
                i += 1;
                cfg.align.min_score = parse_usize(&next_arg(args, i, a)?, a)? as i32;
            }
            "-r" | "--read-len" => {
                i += 1;
                read_len = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "-k" => {
                i += 1;
                k_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "-s" => {
                i += 1;
                s_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "--syncmer-t" => {
                i += 1;
                t_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "--w-min" => {
                i += 1;
                w_min_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "--w-max" => {
                i += 1;
                w_max_opt = Some(parse_usize(&next_arg(args, i, a)?, a)?);
            }
            "-t" | "--threads" | "-@" => {
                i += 1;
                cfg.threads = parse_usize(&next_arg(args, i, a)?, a)?;
            }
            _ if a.starts_with("--threads=") => {
                cfg.threads = parse_usize(&a["--threads=".len()..], "--threads")?;
            }
            _ if a.starts_with("--output=") => {
                output = a["--output=".len()..].to_string();
            }
            _ if a.starts_with("--rg-id=") => {
                cfg.rg.id = Some(a["--rg-id=".len()..].to_string());
            }
            _ if a.starts_with("--rg=") => {
                cfg.rg.tags.push(a["--rg=".len()..].to_string());
            }
            _ if a.starts_with("--index=") => {
                explicit_idx = Some(a["--index=".len()..].to_string());
            }
            _ if a.starts_with('-') => {
                return Err(format!("unknown map option: {}", a));
            }
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }

    let ref_or_idx = positional
        .first()
        .ok_or_else(|| "missing <ref.stridx|ref.fasta> argument".to_string())?;

    let read_input = if let Some(r1) = r1_opt {
        if let Some(r2) = r2_opt {
            ReadInput::PairedEnd(r1, r2)
        } else if interleaved {
            ReadInput::Interleaved(r1)
        } else {
            ReadInput::SingleEnd(r1)
        }
    } else if positional.len() == 2 {
        if interleaved {
            ReadInput::Interleaved(positional[1].clone())
        } else {
            ReadInput::SingleEnd(positional[1].clone())
        }
    } else if positional.len() >= 3 {
        ReadInput::PairedEnd(positional[1].clone(), positional[2].clone())
    } else {
        return Err("missing read FASTQ file argument(s)".to_string());
    };

    let t0 = Instant::now();
    let load_seqs = !cfg.aemb;
    let index = if let Some(idx_path) = explicit_idx {
        StrobeIndex::load(&idx_path, load_seqs)
            .map_err(|e| format!("failed to load index {}: {}", idx_path, e))?
    } else if StrobeIndex::is_stridx_file(ref_or_idx) {
        StrobeIndex::load(ref_or_idx, load_seqs)
            .map_err(|e| format!("failed to load index {}: {}", ref_or_idx, e))?
    } else if use_index {
        let sidecar = format!("{}.stridx", ref_or_idx);
        if PathBuf::from(&sidecar).exists() {
            StrobeIndex::load(&sidecar, load_seqs)
                .map_err(|e| format!("failed to load index {}: {}", sidecar, e))?
        } else {
            return Err(format!("--use-index requested but {} does not exist", sidecar));
        }
    } else {
        let est_read_len = match read_len {
            Some(r) => r,
            None => estimate_read_len_for_input(&read_input, 500)
                .map_err(|e| format!("failed to estimate read length: {}", e))?
                .unwrap_or(150),
        };
        let mut params = StrobeParams::from_read_len(est_read_len);
        if let Some(k) = k_opt {
            params.k = k;
        }
        if let Some(s) = s_opt {
            params.s = s;
        }
        if let Some(t) = t_opt {
            params.t = t;
        }
        if let Some(w_min) = w_min_opt {
            params.w_min = w_min;
        }
        if let Some(w_max) = w_max_opt {
            params.w_max = w_max;
        }
        params.validate()?;
        let contigs =
            load_fasta(ref_or_idx).map_err(|e| format!("failed to load {}: {}", ref_or_idx, e))?;
        StrobeIndex::build(contigs, params, cfg.threads)
            .map_err(|e| format!("failed to build index: {}", e))?
    };

    let t_idx = t0.elapsed().as_secs_f64();
    let t_map0 = Instant::now();

    let mut writer = open_writer(&output).map_err(|e| format!("failed to open {}: {}", output, e))?;
    let stats = run_mapping(&index, &read_input, &cfg, &mut writer)
        .map_err(|e| format!("mapping error: {}", e))?;
    writer.flush().map_err(|e| format!("flush error: {}", e))?;

    let t_map = t_map0.elapsed().as_secs_f64();
    let rate = if t_map > 0.0 {
        stats.total_reads as f64 / t_map
    } else {
        0.0
    };
    let mapped_pct = if stats.total_reads > 0 {
        100.0 * stats.mapped_reads as f64 / stats.total_reads as f64
    } else {
        0.0
    };
    eprintln!(
        "[strobe-rs] mode={} idx={:.2}s map={:.2}s ({:.0} reads/s) reads={} mapped={} ({:.2}%) proper_pairs={} rescued={} insert={:.1}+/-{:.1}",
        if cfg.aemb { "aemb" } else { "sam" },
        t_idx,
        t_map,
        rate,
        stats.total_reads,
        stats.mapped_reads,
        mapped_pct,
        stats.proper_pairs,
        stats.rescued_mates,
        stats.insert_dist.mu,
        stats.insert_dist.sigma
    );
    Ok(())
}

fn next_arg(args: &[String], idx: usize, flag: &str) -> Result<String, String> {
    args.get(idx)
        .cloned()
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn parse_usize(val: &str, flag: &str) -> Result<usize, String> {
    val.parse::<usize>()
        .map_err(|_| format!("invalid integer for {}: {}", flag, val))
}
