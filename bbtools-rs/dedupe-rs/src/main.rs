//! CLI entrypoint for `dedupe-rs`, supporting `dedupe`, `reformat`, and `stats` subcommands
//! with both BBTools `key=value` and GNU `--flag` option syntax.

mod dedupe;
mod fastx;
mod gzip;
mod reformat;
mod stats;

use std::env;
use std::path::Path;
use std::process;

use crate::dedupe::{run_dedupe, DedupeConfig, SortOrder};
use crate::fastx::{QualityOffset, SeqFormat};
use crate::reformat::{print_reformat_summary, run_reformat, ReformatConfig};
use crate::stats::{run_stats, StatsConfig, StatsFormat};

const VERSION: &str = "dedupe-rs 0.1.0 (BBTools version 39.80 compatible)";

fn main() {
    let args: Vec<String> = env::args().collect();
    let argv0 = args.first().map(String::as_str).unwrap_or("dedupe-rs");
    let prog = Path::new(argv0)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("dedupe-rs");

    if args.len() == 2 && (args[1] == "--version" || args[1] == "-V" || args[1] == "version") {
        println!("{}", VERSION);
        return;
    }

    // Dispatch by symlink name when invoked as `dedupe.sh`, `reformat.sh`, or `statswrapper.sh`.
    let (subcmd, rest) = if prog.starts_with("reformat") {
        ("reformat", &args[1..])
    } else if prog.starts_with("stats") {
        ("stats", &args[1..])
    } else if prog == "dedupe.sh" || prog == "dedupe" {
        ("dedupe", &args[1..])
    } else if args.len() >= 2 {
        match args[1].as_str() {
            "dedupe" => ("dedupe", &args[2..]),
            "reformat" => ("reformat", &args[2..]),
            "stats" | "statswrapper" => ("stats", &args[2..]),
            "-h" | "--help" | "help" => {
                print_top_help();
                return;
            }
            _ => {
                eprintln!("Error: unknown subcommand '{}'\n", args[1]);
                print_top_help();
                process::exit(2);
            }
        }
    } else {
        print_top_help();
        process::exit(2);
    };

    if rest.iter().any(|a| a == "-h" || a == "--help") {
        match subcmd {
            "dedupe" => print_dedupe_help(),
            "reformat" => print_reformat_help(),
            "stats" => print_stats_help(),
            _ => print_top_help(),
        }
        return;
    }

    if rest.iter().any(|a| a == "--version" || a == "-V") {
        println!("{}", VERSION);
        return;
    }

    let result = match subcmd {
        "dedupe" => handle_dedupe(rest),
        "reformat" => handle_reformat(rest),
        "stats" => handle_stats(rest),
        _ => unreachable!(),
    };

    if let Err(err) = result {
        eprintln!("Error: {}", err);
        process::exit(1);
    }
}

fn parse_bool(val: &str) -> Result<bool, String> {
    match val.to_ascii_lowercase().as_str() {
        "t" | "true" | "1" | "yes" | "y" => Ok(true),
        "f" | "false" | "0" | "no" | "n" => Ok(false),
        _ => Err(format!("invalid boolean value '{}'", val)),
    }
}

fn is_jvm_flag(arg: &str) -> bool {
    arg.starts_with("-Xmx")
        || arg.starts_with("-Xms")
        || arg.starts_with("-XX:")
        || arg == "-da"
        || arg == "-ea"
}

fn handle_dedupe(args: &[String]) -> Result<(), String> {
    let mut cfg = DedupeConfig::default();
    let mut i = 0usize;
    let mut positional: Vec<String> = Vec::new();

    while i < args.len() {
        let arg = &args[i];
        if is_jvm_flag(arg) {
            i += 1;
            continue;
        }
        if let Some((k, v)) = arg.split_once('=') {
            let key = k.trim_start_matches('-').to_ascii_lowercase();
            apply_dedupe_kv(&mut cfg, &key, v)?;
            i += 1;
        } else if arg.starts_with('-') && arg != "-" {
            let key = arg.trim_start_matches('-').to_ascii_lowercase();
            let val = args
                .get(i + 1)
                .ok_or_else(|| format!("missing value for flag '{}'", arg))?;
            apply_dedupe_kv(&mut cfg, &key, val)?;
            i += 2;
        } else {
            positional.push(arg.clone());
            i += 1;
        }
    }

    if cfg.inputs.is_empty() && !positional.is_empty() {
        cfg.inputs.push(positional[0].clone());
        if positional.len() >= 2 && cfg.out == "stdout.fa" {
            cfg.out = positional[1].clone();
        }
    }

    let summary = run_dedupe(&cfg).map_err(|e| e.to_string())?;
    let pct_kept_c = if summary.input_contigs > 0 {
        100.0 * (summary.kept_contigs as f64) / (summary.input_contigs as f64)
    } else {
        0.0
    };
    let pct_kept_b = if summary.input_bases > 0 {
        100.0 * (summary.kept_bases as f64) / (summary.input_bases as f64)
    } else {
        0.0
    };
    eprintln!(
        "Input:                  \t{} contigs ({} bases)",
        summary.input_contigs, summary.input_bases
    );
    eprintln!(
        "Duplicates:             \t{} exact, {} containment",
        summary.exact_removed, summary.containment_removed
    );
    eprintln!(
        "Result:                 \t{} contigs ({:.2}%), {} bases ({:.2}%)",
        summary.kept_contigs, pct_kept_c, summary.kept_bases, pct_kept_b
    );
    eprintln!("Time:                   \t{:.3} seconds.", summary.elapsed_secs);
    Ok(())
}

fn apply_dedupe_kv(cfg: &mut DedupeConfig, key: &str, val: &str) -> Result<(), String> {
    match key {
        "in" | "in1" | "input" => {
            for part in val.split(',') {
                if !part.is_empty() {
                    cfg.inputs.push(part.to_string());
                }
            }
        }
        "out" | "output" => cfg.out = val.to_string(),
        "outd" | "outdupes" => cfg.out_dupes = Some(val.to_string()),
        "clusters" | "outclusters" | "csf" => cfg.clusters_tsv = Some(val.to_string()),
        "minidentity" | "mid" | "min-identity" => {
            let mut v: f64 = val
                .parse()
                .map_err(|_| format!("invalid minidentity '{}'", val))?;
            if v > 0.0 && v <= 1.0 {
                v *= 100.0;
            }
            if !(0.0..=100.0).contains(&v) {
                return Err(format!("minidentity out of range [0..100]: {}", v));
            }
            cfg.min_identity = v;
        }
        "minoverlap" | "mo" | "min-overlap" => {
            cfg.min_overlap = val
                .parse()
                .map_err(|_| format!("invalid minoverlap '{}'", val))?;
        }
        "minscaf" | "ms" | "minlength" | "ml" | "min-length" => {
            cfg.min_length = val
                .parse()
                .map_err(|_| format!("invalid minscaf/minlength '{}'", val))?;
        }
        "maxedits" | "e" => {
            cfg.max_edits = Some(
                val.parse()
                    .map_err(|_| format!("invalid maxedits '{}'", val))?,
            );
        }
        "maxsubs" | "s" => {
            cfg.max_subs = val
                .parse()
                .map_err(|_| format!("invalid maxsubs '{}'", val))?;
        }
        "absorbexact" | "ae" | "absorbmatch" | "am" => cfg.absorb_exact = parse_bool(val)?,
        "absorbcontainment" | "ac" => cfg.absorb_containment = parse_bool(val)?,
        "absorbrc" | "arc" => cfg.absorb_rc = parse_bool(val)?,
        "uniquenames" | "un" => cfg.unique_names = parse_bool(val)?,
        "sort" => {
            cfg.sort = match val.to_ascii_lowercase().as_str() {
                "length" | "len" => SortOrder::Length,
                "name" => SortOrder::Name,
                "id" | "input" => SortOrder::Input,
                "f" | "false" | "no" | "none" => SortOrder::None,
                other => return Err(format!("unsupported sort mode '{}'", other)),
            };
        }
        "ascending" => cfg.ascending = parse_bool(val)?,
        "ordered" => {
            if parse_bool(val)? {
                cfg.sort = SortOrder::Input;
                cfg.ascending = true;
            }
        }
        "t" | "threads" => {
            cfg.threads = if val.eq_ignore_ascii_case("auto") {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(2)
            } else {
                val.parse::<usize>()
                    .map_err(|_| format!("invalid threads '{}'", val))?
                    .max(1)
            };
        }
        "ow" | "overwrite" => cfg.overwrite = parse_bool(val)?,
        "zl" | "ziplevel" => {
            cfg.ziplevel = val
                .parse()
                .map_err(|_| format!("invalid ziplevel '{}'", val))?;
        }
        "wrap" | "fastawrap" => {
            cfg.wrap = val
                .parse()
                .map_err(|_| format!("invalid wrap '{}'", val))?;
        }
        "maxocc" | "max-occ" => {
            cfg.max_occ = val
                .parse()
                .map_err(|_| format!("invalid maxocc '{}'", val))?;
        }
        "touppercase" | "tuc" | "exact" | "ex" | "showspeed" | "ss" | "storename" | "sn"
        | "storequality" | "sq" => {
            // Accepted for BBTools CLI compatibility.
        }
        _ => return Err(format!("unknown dedupe parameter '{}={}'", key, val)),
    }
    Ok(())
}

fn handle_reformat(args: &[String]) -> Result<(), String> {
    let mut cfg = ReformatConfig::default();
    let mut i = 0usize;

    while i < args.len() {
        let arg = &args[i];
        if is_jvm_flag(arg) {
            i += 1;
            continue;
        }
        if let Some((k, v)) = arg.split_once('=') {
            let key = k.trim_start_matches('-').to_ascii_lowercase();
            apply_reformat_kv(&mut cfg, &key, v)?;
            i += 1;
        } else if arg.starts_with('-') && arg != "-" {
            let key = arg.trim_start_matches('-').to_ascii_lowercase();
            let val = args
                .get(i + 1)
                .ok_or_else(|| format!("missing value for flag '{}'", arg))?;
            apply_reformat_kv(&mut cfg, &key, val)?;
            i += 2;
        } else if cfg.in1.is_none() {
            cfg.in1 = Some(arg.clone());
            i += 1;
        } else if cfg.out1.is_none() {
            cfg.out1 = Some(arg.clone());
            i += 1;
        } else {
            return Err(format!("unexpected positional argument '{}'", arg));
        }
    }

    let summary = run_reformat(&cfg).map_err(|e| e.to_string())?;
    print_reformat_summary(&summary);
    Ok(())
}

fn apply_reformat_kv(cfg: &mut ReformatConfig, key: &str, val: &str) -> Result<(), String> {
    match key {
        "in" | "in1" => cfg.in1 = Some(val.to_string()),
        "in2" => cfg.in2 = Some(val.to_string()),
        "out" | "out1" => cfg.out1 = Some(val.to_string()),
        "out2" => cfg.out2 = Some(val.to_string()),
        "interleaved" | "int" => {
            if val.eq_ignore_ascii_case("auto") {
                cfg.interleaved = None;
            } else {
                cfg.interleaved = Some(parse_bool(val)?);
            }
        }
        "verifypairing" | "vpair" => cfg.verify_pairing = parse_bool(val)?,
        "verifyinterleaved" | "vint" => {
            let v = parse_bool(val)?;
            cfg.verify_pairing = v;
            if v {
                cfg.interleaved = Some(true);
            }
        }
        "minlength" | "ml" | "minlen" | "min-length" => {
            cfg.min_length = val
                .parse()
                .map_err(|_| format!("invalid minlength '{}'", val))?;
        }
        "maxlength" | "maxlen" | "max-length" => {
            cfg.max_length = val
                .parse()
                .map_err(|_| format!("invalid maxlength '{}'", val))?;
        }
        "reads" => {
            let n: i64 = val
                .parse()
                .map_err(|_| format!("invalid reads '{}'", val))?;
            cfg.max_reads = if n >= 0 { Some(n as u64) } else { None };
        }
        "samplerate" => {
            cfg.sample_rate = Some(
                val.parse()
                    .map_err(|_| format!("invalid samplerate '{}'", val))?,
            );
        }
        "sampleseed" | "seed" => {
            cfg.sample_seed = val
                .parse()
                .map_err(|_| format!("invalid sampleseed '{}'", val))?;
        }
        "qin" => {
            cfg.qin = match val.to_ascii_lowercase().as_str() {
                "33" => QualityOffset::Phred33,
                "64" => QualityOffset::Phred64,
                "auto" => QualityOffset::Auto,
                other => return Err(format!("invalid qin '{}'", other)),
            };
        }
        "qfake" => {
            if val.len() == 1 {
                cfg.qfake = val.as_bytes()[0];
            } else {
                let q: u8 = val
                    .parse()
                    .map_err(|_| format!("invalid qfake '{}'", val))?;
                cfg.qfake = q.saturating_add(33).clamp(33, 126);
            }
        }
        "outformat" | "format" => {
            cfg.out_format = match val.to_ascii_lowercase().as_str() {
                "fa" | "fasta" => Some(SeqFormat::Fasta),
                "fq" | "fastq" => Some(SeqFormat::Fastq),
                other => return Err(format!("invalid outformat '{}'", other)),
            };
        }
        "ow" | "overwrite" => cfg.overwrite = parse_bool(val)?,
        "zl" | "ziplevel" => {
            cfg.ziplevel = val
                .parse()
                .map_err(|_| format!("invalid ziplevel '{}'", val))?;
        }
        "wrap" | "fastawrap" => {
            cfg.wrap = val
                .parse()
                .map_err(|_| format!("invalid wrap '{}'", val))?;
        }
        "t" | "threads" | "showspeed" | "ss" | "qout" => {
            // Accepted for BBTools CLI compatibility; reformat uses deterministic single-stream I/O.
        }
        _ => return Err(format!("unknown reformat parameter '{}={}'", key, val)),
    }
    Ok(())
}

fn handle_stats(args: &[String]) -> Result<(), String> {
    let mut cfg = StatsConfig::default();
    let mut i = 0usize;

    while i < args.len() {
        let arg = &args[i];
        if is_jvm_flag(arg) {
            i += 1;
            continue;
        }
        if let Some((k, v)) = arg.split_once('=') {
            let key = k.trim_start_matches('-').to_ascii_lowercase();
            apply_stats_kv(&mut cfg, &key, v)?;
            i += 1;
        } else if arg.starts_with('-') && arg != "-" {
            let key = arg.trim_start_matches('-').to_ascii_lowercase();
            let val = args
                .get(i + 1)
                .ok_or_else(|| format!("missing value for flag '{}'", arg))?;
            apply_stats_kv(&mut cfg, &key, val)?;
            i += 2;
        } else {
            for part in arg.split(',') {
                if !part.is_empty() {
                    cfg.inputs.push(part.to_string());
                }
            }
            i += 1;
        }
    }

    run_stats(&cfg).map_err(|e| e.to_string())?;
    Ok(())
}

fn apply_stats_kv(cfg: &mut StatsConfig, key: &str, val: &str) -> Result<(), String> {
    match key {
        "in" => {
            for part in val.split(',') {
                if !part.is_empty() {
                    cfg.inputs.push(part.to_string());
                }
            }
        }
        "out" => cfg.out = Some(val.to_string()),
        "format" | "fmt" => {
            cfg.format = match val.to_ascii_lowercase().as_str() {
                "tsv" | "table" => StatsFormat::Tsv,
                "json" => StatsFormat::Json,
                "3" | "bbtools3" | "bbtools" => StatsFormat::Bbtools3,
                other => return Err(format!("unsupported stats format '{}'", other)),
            };
        }
        "n" | "gaplen" | "gap" => {
            cfg.gap_len = val
                .parse()
                .map_err(|_| format!("invalid gap length '{}'", val))?;
        }
        "minscaf" | "minlength" | "ml" => {
            cfg.min_len = val
                .parse()
                .map_err(|_| format!("invalid minscaf '{}'", val))?;
        }
        "t" | "threads" => {
            cfg.threads = if val.eq_ignore_ascii_case("auto") {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(2)
            } else {
                val.parse::<usize>()
                    .map_err(|_| format!("invalid threads '{}'", val))?
                    .max(1)
            };
        }
        "ow" | "overwrite" => cfg.overwrite = parse_bool(val)?,
        _ => return Err(format!("unknown stats parameter '{}={}'", key, val)),
    }
    Ok(())
}

fn print_top_help() {
    println!(
        "{}

Usage:
  dedupe-rs dedupe   [in=<fa/fq>] [out=<fa/fq>] [minidentity=98] [minoverlap=200] [t=2] ...
  dedupe-rs reformat [in=<fa/fq> | in1= in2=] [out= | out1= out2=] [minlength=0] ...
  dedupe-rs stats    <file1> [file2 ...] [format=tsv|json|3] [out=<file>] [t=2]

Run `dedupe-rs <subcommand> --help` for subcommand options.",
        VERSION
    );
}

fn print_dedupe_help() {
    println!(
        "dedupe-rs dedupe — assembly contig deduplication and containment merging

Options (BBTools key=value or --key value):
  in=<f1,f2>             Input FASTA/FASTQ file(s), plain or .gz
  out=<file>             Retained deduplicated output (default: stdout.fa)
  outd=<file>            Optional output file for removed duplicates
  clusters=<file>        Optional cluster membership TSV (alias: csf=)
  minidentity=<0..100>   Minimum % identity for containment absorption (default: 100)
  minoverlap=<int>       Minimum length for near-identity containment (default: 200)
  minscaf=<int>          Ignore input contigs shorter than this (default: 0)
  absorbexact=<t|f>      Remove exact duplicates (aliases: ae, am, absorbmatch; default: t)
  absorbcontainment=<t|f> Absorb contained contigs (alias: ac; default: t)
  absorbrc=<t|f>         Match reverse complements (alias: arc; default: t)
  uniquenames=<t|f>      Ensure unique output contig names (default: t)
  sort=<length|name|id|f> Output ordering (default: length descending)
  t=<int>                Worker threads (alias: --threads; default: 2)
  ow=<t|f>               Overwrite existing outputs (default: t)
  ziplevel=<1..9>        Gzip compression level (default: 2)"
    );
}

fn print_reformat_help() {
    println!(
        "dedupe-rs reformat — streaming FASTA/FASTQ validator, converter, and subsampler

Options (BBTools key=value or --key value):
  in=<file> / in1=<file> Primary input (supports stdin, stdin.fq, .gz)
  in2=<file>             Second paired-end input
  out=<file> / out1=<f>  Primary output (supports null, stdout, .fa/.fq/.gz)
  out2=<file>            Second paired-end output
  interleaved=<t|f>      Treat single input as interleaved pairs (alias: int)
  verifypairing=<t|f>    Validate mate names and counts (alias: vpair)
  verifyinterleaved=<t|f> Set interleaved=t and verifypairing=t (alias: vint)
  minlength=<int>        Drop sequences shorter than this (alias: ml)
  maxlength=<int>        Drop sequences longer than this
  reads=<int>            Stop after N reads (or N pairs when paired)
  samplerate=<0..1>      Randomly keep fraction of reads/pairs
  sampleseed=<int>       RNG seed for samplerate (default: 42)
  qin=<33|64|auto>       Input FASTQ Phred offset validation
  qfake=<char|int>       Synthetic quality char for FASTA->FASTQ (default: I)
  ow=<t|f>               Overwrite existing outputs (default: t)"
    );
}

fn print_stats_help() {
    println!(
        "dedupe-rs stats — multi-file assembly statistics

Options (BBTools key=value or --key value):
  <files...> / in=<f1,f2> Input FASTA/FASTQ file(s), plain or .gz
  out=<file>              Output file (default: stdout)
  format=<tsv|json|3>     Output layout: tsv, json, or BBTools format=3 (default: tsv)
  n=<int>                 Minimum N-run length splitting scaffolds into contigs (default: 10)
  minscaf=<int>           Minimum scaffold length to include (default: 0)
  t=<int>                 Worker threads across files (alias: --threads; default: 2)
  ow=<t|f>                Overwrite existing outputs (default: t)"
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::io::{Read, Write};
    use std::path::PathBuf;

    use crate::fastx::{revcomp_upper, FastxReader, FastxRecord};
    use crate::gzip::{open_auto_reader, GzipWriter};
    use crate::stats::{compute_file_stats, compute_nx_lx};

    fn temp_dir(tag: &str) -> PathBuf {
        let mut p = env::temp_dir();
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        p.push(format!("dedupe_rs_test_{}_{}_{}", tag, process::id(), nanos));
        fs::create_dir_all(&p).unwrap();
        p
    }

    fn deterministic_dna(len: usize, seed: u64) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut x = seed;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x >> 12;
            x ^= x << 25;
            x ^= x >> 27;
            let v = x.wrapping_mul(0x2545f4914f6cdd1d);
            out.push(BASES[((v >> 60) & 3) as usize]);
        }
        out
    }

    fn mutate_seq(seq: &[u8], snp_positions: &[usize], indel_pos: Option<usize>) -> Vec<u8> {
        let mut out = seq.to_vec();
        for &pos in snp_positions {
            out[pos] = match out[pos] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        if let Some(p) = indel_pos {
            out.remove(p);
        }
        out
    }

    #[test]
    fn test_exact_and_rc_dedup() {
        let dir = temp_dir("exact_rc");
        let in_fa = dir.join("in.fa");
        let out_fa = dir.join("out.fa");
        let clusters = dir.join("clusters.tsv");

        let s1 = deterministic_dna(600, 101);
        let s1_rc = revcomp_upper(&s1);
        let s2 = deterministic_dna(500, 202);

        {
            let mut f = fs::File::create(&in_fa).unwrap();
            writeln!(f, ">c1\n{}", String::from_utf8_lossy(&s1)).unwrap();
            writeln!(f, ">c1_exact\n{}", String::from_utf8_lossy(&s1)).unwrap();
            writeln!(f, ">c1_rc\n{}", String::from_utf8_lossy(&s1_rc)).unwrap();
            writeln!(f, ">c2\n{}", String::from_utf8_lossy(&s2)).unwrap();
        }

        let cfg = DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            clusters_tsv: Some(clusters.to_string_lossy().into_owned()),
            min_identity: 100.0,
            threads: 2,
            ..Default::default()
        };
        let summary = run_dedupe(&cfg).unwrap();
        assert_eq!(summary.input_contigs, 4);
        assert_eq!(summary.kept_contigs, 2);
        assert_eq!(summary.exact_removed, 2);
        assert_eq!(summary.containment_removed, 0);

        let cluster_text = fs::read_to_string(&clusters).unwrap();
        assert!(cluster_text.contains("c1_exact\tc1\texact\t100.00\t+"));
        assert!(cluster_text.contains("c1_rc\tc1\texact\t100.00\t-"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_exact_and_99pct_containment_absorption() {
        let dir = temp_dir("containment");
        let in_fa = dir.join("in.fa.gz");
        let out_fa = dir.join("out.fa");
        let clusters = dir.join("clusters.tsv");

        let parent = deterministic_dna(3000, 777);
        let exact_sub = parent[400..1100].to_vec();
        let exact_rc_sub = revcomp_upper(&parent[1200..1900]);
        // 99% identity sub-contig (600 bp with 4 SNPs + 1 deletion = 5 edits => 99.17% id).
        let near_sub = mutate_seq(&parent[100..700], &[50, 150, 320, 480], Some(250));
        // Reverse-complement 99% identity sub-contig (500 bp with 4 SNPs => 99.2% id).
        let near_rc_sub = revcomp_upper(&mutate_seq(&parent[2000..2500], &[40, 120, 260, 410], None));
        // Divergent sub-contig (~92% identity, must be kept at minidentity=98).
        let div_positions: Vec<usize> = (10..500).step_by(12).collect();
        let divergent = mutate_seq(&parent[800..1300], &div_positions, None);
        let unrelated = deterministic_dna(800, 999);

        {
            let f = fs::File::create(&in_fa).unwrap();
            let mut gz = GzipWriter::new(f, 2).unwrap();
            writeln!(gz, ">parent\n{}", String::from_utf8_lossy(&parent)).unwrap();
            writeln!(gz, ">exact_sub\n{}", String::from_utf8_lossy(&exact_sub)).unwrap();
            writeln!(gz, ">exact_rc_sub\n{}", String::from_utf8_lossy(&exact_rc_sub)).unwrap();
            writeln!(gz, ">near_sub\n{}", String::from_utf8_lossy(&near_sub)).unwrap();
            writeln!(gz, ">near_rc_sub\n{}", String::from_utf8_lossy(&near_rc_sub)).unwrap();
            writeln!(gz, ">divergent\n{}", String::from_utf8_lossy(&divergent)).unwrap();
            writeln!(gz, ">unrelated\n{}", String::from_utf8_lossy(&unrelated)).unwrap();
            gz.finish().unwrap();
        }

        // Default maxedits=0: absorbs exact and SNP-only containments, keeps indel variant `near_sub`.
        let cfg_no_indels = DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            clusters_tsv: Some(clusters.to_string_lossy().into_owned()),
            min_identity: 98.0,
            min_overlap: 200,
            threads: 2,
            ..Default::default()
        };
        let summary_no_indels = run_dedupe(&cfg_no_indels).unwrap();
        assert_eq!(summary_no_indels.input_contigs, 7);
        assert_eq!(summary_no_indels.containment_removed, 3);
        assert_eq!(summary_no_indels.kept_contigs, 4);

        let cluster_no_indels = fs::read_to_string(&clusters).unwrap();
        assert!(cluster_no_indels.contains("exact_sub\tparent\tcontainment\t100.00\t+"));
        assert!(cluster_no_indels.contains("exact_rc_sub\tparent\tcontainment\t100.00\t-"));
        assert!(cluster_no_indels.contains("near_sub\tnear_sub\tkept\t"));
        assert!(cluster_no_indels.contains("near_rc_sub\tparent\tcontainment\t"));
        assert!(cluster_no_indels.contains("divergent\tdivergent\tkept\t"));
        assert!(cluster_no_indels.contains("unrelated\tunrelated\tkept\t"));

        // With maxedits=5: indel variant `near_sub` (4 SNPs + 1 deletion = 5 edits) is also absorbed.
        let cfg_with_indels = DedupeConfig {
            max_edits: Some(5),
            ..cfg_no_indels
        };
        let summary = run_dedupe(&cfg_with_indels).unwrap();
        assert_eq!(summary.input_contigs, 7);
        assert_eq!(summary.containment_removed, 4);
        assert_eq!(summary.kept_contigs, 3);

        let cluster_text = fs::read_to_string(&clusters).unwrap();
        assert!(cluster_text.contains("near_sub\tparent\tcontainment\t"));
        assert!(cluster_text.contains("divergent\tdivergent\tkept\t"));
        assert!(cluster_text.contains("unrelated\tunrelated\tkept\t"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_reformat_interleave_deinterleave_roundtrip() {
        let dir = temp_dir("reformat_roundtrip");
        let r1 = dir.join("r1.fq.gz");
        let r2 = dir.join("r2.fq.gz");
        let inter = dir.join("interleaved.fq.gz");
        let out1 = dir.join("out1.fq.gz");
        let out2 = dir.join("out2.fq.gz");
        let out_fa = dir.join("converted.fa");

        let mut expected_r1 = Vec::new();
        let mut expected_r2 = Vec::new();
        {
            let mut w1 = GzipWriter::new(fs::File::create(&r1).unwrap(), 2).unwrap();
            let mut w2 = GzipWriter::new(fs::File::create(&r2).unwrap(), 2).unwrap();
            for idx in 0..25 {
                let s1 = deterministic_dna(120 + idx, 1000 + idx as u64);
                let s2 = deterministic_dna(120 + idx, 2000 + idx as u64);
                let q1 = vec![b'I'; s1.len()];
                let q2 = vec![b'H'; s2.len()];
                writeln!(w1, "@read_{}/1\n{}\n+\n{}", idx, String::from_utf8_lossy(&s1), String::from_utf8_lossy(&q1)).unwrap();
                writeln!(w2, "@read_{}/2\n{}\n+\n{}", idx, String::from_utf8_lossy(&s2), String::from_utf8_lossy(&q2)).unwrap();
                expected_r1.push(s1);
                expected_r2.push(s2);
            }
            w1.finish().unwrap();
            w2.finish().unwrap();
        }

        // Interleave with pairing verification.
        let s_inter = run_reformat(&ReformatConfig {
            in1: Some(r1.to_string_lossy().into_owned()),
            in2: Some(r2.to_string_lossy().into_owned()),
            out1: Some(inter.to_string_lossy().into_owned()),
            verify_pairing: true,
            qin: QualityOffset::Phred33,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_inter.input_reads, 50);
        assert_eq!(s_inter.output_reads, 50);

        // Deinterleave back to out1/out2 with verification.
        let s_deinter = run_reformat(&ReformatConfig {
            in1: Some(inter.to_string_lossy().into_owned()),
            out1: Some(out1.to_string_lossy().into_owned()),
            out2: Some(out2.to_string_lossy().into_owned()),
            interleaved: Some(true),
            verify_pairing: true,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_deinter.input_reads, 50);
        assert_eq!(s_deinter.output_reads, 50);

        // Confirm byte-for-byte sequence equality.
        let mut fx1 = FastxReader::new(open_auto_reader(&out1.to_string_lossy()).unwrap(), None, QualityOffset::Phred33);
        let mut fx2 = FastxReader::new(open_auto_reader(&out2.to_string_lossy()).unwrap(), None, QualityOffset::Phred33);
        let mut rec = FastxRecord::default();
        for (i, exp) in expected_r1.iter().enumerate() {
            assert!(fx1.next_record(&mut rec).unwrap());
            assert_eq!(&rec.seq, exp, "R1 mismatch at {}", i);
        }
        assert!(!fx1.next_record(&mut rec).unwrap());
        for (i, exp) in expected_r2.iter().enumerate() {
            assert!(fx2.next_record(&mut rec).unwrap());
            assert_eq!(&rec.seq, exp, "R2 mismatch at {}", i);
        }
        assert!(!fx2.next_record(&mut rec).unwrap());

        // Test FASTQ -> FASTA conversion + minlength + reads limit.
        let s_sub = run_reformat(&ReformatConfig {
            in1: Some(r1.to_string_lossy().into_owned()),
            out1: Some(out_fa.to_string_lossy().into_owned()),
            min_length: 130,
            max_reads: Some(20),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_sub.input_reads, 20);
        assert_eq!(s_sub.output_reads, 10);
        let fa_txt = fs::read_to_string(&out_fa).unwrap();
        assert!(fa_txt.starts_with(">read_10/1\n"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_truncated_gzip_and_multimember_gzip_detection() {
        let dir = temp_dir("gzip_integrity");
        let good_gz = dir.join("good.fq.gz");
        let trunc_gz = dir.join("trunc.fq.gz");
        let multi_gz = dir.join("multi.fq.gz");
        let junk_gz = dir.join("junk.fq.gz");

        let payload = "@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n@r2\nTTTTTTTTGGGGGGGG\n+\n@@@@@@@@@@@@@@@@\n";
        let mut gz_bytes = Vec::new();
        {
            let mut gz = GzipWriter::new(&mut gz_bytes, 6).unwrap();
            gz.write_all(payload.as_bytes()).unwrap();
            gz.finish().unwrap();
        }
        fs::write(&good_gz, &gz_bytes).unwrap();

        // Multi-member gzip (two concatenated members, as produced by MinKNOW chunk concatenation).
        let mut multi_bytes = gz_bytes.clone();
        multi_bytes.extend_from_slice(&gz_bytes);
        fs::write(&multi_gz, &multi_bytes).unwrap();

        let s_multi = run_reformat(&ReformatConfig {
            in1: Some(multi_gz.to_string_lossy().into_owned()),
            out1: Some("null".to_string()),
            qin: QualityOffset::Phred33,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_multi.input_reads, 4);
        assert_eq!(s_multi.input_bases, 64);

        // Truncated gzip must immediately return an error without hanging.
        fs::write(&trunc_gz, &gz_bytes[..gz_bytes.len() - 6]).unwrap();
        let err_trunc = run_reformat(&ReformatConfig {
            in1: Some(trunc_gz.to_string_lossy().into_owned()),
            out1: Some("null".to_string()),
            qin: QualityOffset::Phred33,
            ..Default::default()
        });
        assert!(err_trunc.is_err(), "truncated gzip must fail");

        // Trailing non-gzip garbage after valid member must fail.
        let mut junk_bytes = gz_bytes.clone();
        junk_bytes.extend_from_slice(b"GARBAGE");
        fs::write(&junk_gz, &junk_bytes).unwrap();
        let mut rdr = open_auto_reader(&junk_gz.to_string_lossy()).unwrap();
        let mut sink = Vec::new();
        assert!(rdr.read_to_end(&mut sink).is_err(), "trailing garbage must fail");

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_stats_n50_l50_n90_l90_and_gc() {
        let mut lens = vec![100, 200, 300, 400, 1000];
        let total: u64 = lens.iter().map(|&x| x as u64).sum(); // 2000
        let (n50, l50, n90, l90, max_len) = compute_nx_lx(&mut lens, total);
        assert_eq!(max_len, 1000);
        assert_eq!(n50, 1000);
        assert_eq!(l50, 1);
        assert_eq!(n90, 200); // 1000 + 400 + 300 + 200 = 1900 >= 1800
        assert_eq!(l90, 4);

        let dir = temp_dir("stats_file");
        let fa = dir.join("asm.fa");
        {
            let mut f = fs::File::create(&fa).unwrap();
            // 60kb 50% GC
            let s1 = "ACGT".repeat(15_000);
            // 12kb 100% GC
            let s2 = "GC".repeat(6_000);
            // 3kb 0% GC
            let s3 = "AT".repeat(1_500);
            // 1.2kb 50% GC
            let s4 = "ACGT".repeat(300);
            // 500bp 50% GC
            let s5 = "ACGT".repeat(125);
            writeln!(f, ">c1\n{}\n>c2\n{}\n>c3\n{}\n>c4\n{}\n>c5\n{}", s1, s2, s3, s4, s5).unwrap();
        }
        let st = compute_file_stats(&fa.to_string_lossy(), 10, 0).unwrap();
        assert_eq!(st.n_scaffolds, 5);
        assert_eq!(st.scaf_bp, 76_700);
        assert_eq!(st.scaf_max, 60_000);
        assert_eq!(st.scaf_n50, 60_000);
        assert_eq!(st.scaf_l50, 1);
        assert_eq!(st.scaf_n90, 12_000);
        assert_eq!(st.scaf_l90, 2);
        assert_eq!(st.n_ge_1kb, 4);
        assert_eq!(st.bp_ge_1kb, 76_200);
        assert_eq!(st.n_ge_2_5kb, 3);
        assert_eq!(st.bp_ge_2_5kb, 75_000);
        assert_eq!(st.n_ge_10kb, 2);
        assert_eq!(st.bp_ge_10kb, 72_000);
        assert_eq!(st.n_ge_50kb, 1);
        assert_eq!(st.bp_ge_50kb, 60_000);
        // Total GC = 30000 + 12000 + 0 + 600 + 250 = 42850 / 76700 = 55.867%
        assert!((st.gc_pct - 55.867014).abs() < 1e-3);

        // Verify JSON and BBTools format=3 serialization succeed cleanly.
        let out_json = dir.join("stats.json");
        let out_bb3 = dir.join("stats.bb3.tsv");
        run_stats(&StatsConfig {
            inputs: vec![fa.to_string_lossy().into_owned()],
            out: Some(out_json.to_string_lossy().into_owned()),
            format: StatsFormat::Json,
            ..Default::default()
        })
        .unwrap();
        let jtxt = fs::read_to_string(&out_json).unwrap();
        assert!(jtxt.contains("\"n50\": 60000"));
        assert!(jtxt.contains("\"l50\": 1"));

        run_stats(&StatsConfig {
            inputs: vec![fa.to_string_lossy().into_owned()],
            out: Some(out_bb3.to_string_lossy().into_owned()),
            format: StatsFormat::Bbtools3,
            ..Default::default()
        })
        .unwrap();
        let btxt = fs::read_to_string(&out_bb3).unwrap();
        assert!(btxt.starts_with("n_scaffolds\tn_contigs\tscaf_bp\t"));
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_reformat_strict_validation_errors() {
        let dir = temp_dir("reformat_errors");

        // Mismatched sequence and quality length must error.
        let bad_fq = dir.join("bad_len.fq");
        fs::write(&bad_fq, "@r1\nACGTACGT\n+\nIIII\n").unwrap();
        assert!(run_reformat(&ReformatConfig {
            in1: Some(bad_fq.to_string_lossy().into_owned()),
            out1: Some("null".to_string()),
            qin: QualityOffset::Phred33,
            ..Default::default()
        })
        .is_err());

        // Mismatched mate names with verifypairing=t must error.
        let m1 = dir.join("m1.fq");
        let m2 = dir.join("m2.fq");
        fs::write(&m1, "@readA/1\nACGT\n+\nIIII\n").unwrap();
        fs::write(&m2, "@readB/2\nTGCA\n+\nIIII\n").unwrap();
        assert!(run_reformat(&ReformatConfig {
            in1: Some(m1.to_string_lossy().into_owned()),
            in2: Some(m2.to_string_lossy().into_owned()),
            out1: Some("null".to_string()),
            verify_pairing: true,
            ..Default::default()
        })
        .is_err());

        // Odd interleaved record count must error.
        let odd_inter = dir.join("odd.fq");
        fs::write(&odd_inter, "@r1/1\nACGT\n+\nIIII\n@r1/2\nTGCA\n+\nIIII\n@r2/1\nAAAA\n+\nIIII\n").unwrap();
        assert!(run_reformat(&ReformatConfig {
            in1: Some(odd_inter.to_string_lossy().into_owned()),
            out1: Some("null".to_string()),
            interleaved: Some(true),
            verify_pairing: true,
            ..Default::default()
        })
        .is_err());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_dedupe_uniquenames_and_outd() {
        let dir = temp_dir("dedupe_un_outd");
        let in_fa = dir.join("dup_names.fa");
        let out_fa = dir.join("kept.fa");
        let out_dupes = dir.join("dupes.fa");

        let s1 = deterministic_dna(500, 11);
        let s2 = deterministic_dna(400, 22);
        {
            let mut f = fs::File::create(&in_fa).unwrap();
            writeln!(f, ">NODE_1\n{}", String::from_utf8_lossy(&s1)).unwrap();
            writeln!(f, ">NODE_1\n{}", String::from_utf8_lossy(&s2)).unwrap();
            writeln!(f, ">NODE_1\n{}", String::from_utf8_lossy(&s1)).unwrap();
        }

        let summary = run_dedupe(&DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            out_dupes: Some(out_dupes.to_string_lossy().into_owned()),
            unique_names: true,
            min_identity: 100.0,
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(summary.kept_contigs, 2);
        assert_eq!(summary.exact_removed, 1);

        let kept_txt = fs::read_to_string(&out_fa).unwrap();
        assert!(kept_txt.contains(">NODE_1\n"));
        assert!(kept_txt.contains(">NODE_1_2\n"));
        let dup_txt = fs::read_to_string(&out_dupes).unwrap();
        assert!(dup_txt.contains(">NODE_1_3\n"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_dedupe_indel_gating_on_maxedits() {
        let dir = temp_dir("indel_gating");
        let in_fa = dir.join("contigs.fa");
        let out_fa = dir.join("out.fa");
        let clusters = dir.join("clusters.tsv");

        let base = deterministic_dna(1000, 31415);
        // 1-deletion variant (999 bp, 99.9% identity).
        let del1 = mutate_seq(&base, &[], Some(500));
        // 1-insertion variant inside a 950-bp slice (951 bp, 99.9% identity).
        let mut ins1 = base[20..970].to_vec();
        ins1.insert(450, b'G');
        // 5-SNP ungapped variant (1000 bp, 99.5% identity).
        let snp5 = mutate_seq(&base, &[100, 300, 500, 700, 900], None);

        {
            let mut f = fs::File::create(&in_fa).unwrap();
            writeln!(f, ">base\n{}", String::from_utf8_lossy(&base)).unwrap();
            writeln!(f, ">del1\n{}", String::from_utf8_lossy(&del1)).unwrap();
            writeln!(f, ">ins1\n{}", String::from_utf8_lossy(&ins1)).unwrap();
            writeln!(f, ">snp5\n{}", String::from_utf8_lossy(&snp5)).unwrap();
        }

        // 1) minidentity=99 without maxedits (default 0): snp5 absorbed, del1 & ins1 kept.
        let s_default = run_dedupe(&DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            clusters_tsv: Some(clusters.to_string_lossy().into_owned()),
            min_identity: 99.0,
            min_overlap: 200,
            max_edits: None,
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_default.kept_contigs, 3, "minidentity=99 without maxedits must keep indel variants");
        assert_eq!(s_default.containment_removed, 1);
        let ctxt = fs::read_to_string(&clusters).unwrap();
        assert!(ctxt.contains("snp5\tbase\tcontainment\t"));
        assert!(ctxt.contains("del1\tdel1\tkept\t"));
        assert!(ctxt.contains("ins1\tins1\tkept\t"));

        // 2) minidentity=99 with explicit maxedits=0: same behavior (indels kept).
        let s_zero = run_dedupe(&DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            min_identity: 99.0,
            min_overlap: 200,
            max_edits: Some(0),
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_zero.kept_contigs, 3);
        assert_eq!(s_zero.containment_removed, 1);

        // 3) minidentity=99 with maxedits=2: del1, ins1, and snp5 all absorbed.
        let s_ed2 = run_dedupe(&DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            min_identity: 99.0,
            min_overlap: 200,
            max_edits: Some(2),
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_ed2.kept_contigs, 1, "maxedits=2 must absorb 1-indel variants");
        assert_eq!(s_ed2.containment_removed, 3);

        // 4) minidentity=100 with maxedits=2: del1 & ins1 (1 edit <= 2) absorbed, snp5 (5 > 2) kept.
        let s_id100_ed2 = run_dedupe(&DedupeConfig {
            inputs: vec![in_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            min_identity: 100.0,
            min_overlap: 200,
            max_edits: Some(2),
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_id100_ed2.kept_contigs, 2);
        assert_eq!(s_id100_ed2.containment_removed, 2);

        // 5) Transitive chain check (root -> mid -> leaf) without maxedits uses ungapped verification.
        let chain_fa = dir.join("chain.fa");
        let root = deterministic_dna(1200, 27182);
        // mid: 1000-bp slice of root with 4 SNPs (99.6% vs root)
        let mid = mutate_seq(&root[100..1100], &[120, 320, 520, 720], None);
        // leaf_snp: 800-bp slice of mid with 2 more SNPs (total 6 SNPs vs root = 99.25% >= 99%)
        let leaf_snp = mutate_seq(&mid[100..900], &[200, 600], None);
        // leaf_excess: 800-bp slice of mid with 6 more SNPs (total 10 SNPs vs root = 98.75% < 99% -> fails transitive root check!)
        let leaf_excess = mutate_seq(&mid[100..900], &[50, 150, 250, 350, 450, 550], None);
        {
            let mut f = fs::File::create(&chain_fa).unwrap();
            writeln!(f, ">root\n{}", String::from_utf8_lossy(&root)).unwrap();
            writeln!(f, ">mid\n{}", String::from_utf8_lossy(&mid)).unwrap();
            writeln!(f, ">leaf_snp\n{}", String::from_utf8_lossy(&leaf_snp)).unwrap();
            writeln!(f, ">leaf_excess\n{}", String::from_utf8_lossy(&leaf_excess)).unwrap();
        }
        let s_chain = run_dedupe(&DedupeConfig {
            inputs: vec![chain_fa.to_string_lossy().into_owned()],
            out: out_fa.to_string_lossy().into_owned(),
            min_identity: 99.0,
            min_overlap: 200,
            max_edits: None,
            threads: 2,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(s_chain.kept_contigs, 2, "root + leaf_excess kept; mid + leaf_snp absorbed");
        assert_eq!(s_chain.containment_removed, 2);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_reformat_path_collision_preserves_inputs() {
        let dir = temp_dir("reformat_collision");
        let d1 = dir.join("d1.fq");
        let d2 = dir.join("d2.fq");
        let d1_bytes = b"@r1/1\nACGTACGT\n+\nIIIIIIII\n";
        let d2_bytes = b"@r1/2\nTGCATGCA\n+\nJJJJJJJJ\n";
        fs::write(&d1, d1_bytes).unwrap();
        fs::write(&d2, d2_bytes).unwrap();

        // 1. Single-file same-path collision.
        let err = run_reformat(&ReformatConfig {
            in1: Some(d1.to_string_lossy().into_owned()),
            out1: Some(d1.to_string_lossy().into_owned()),
            ..Default::default()
        })
        .expect_err("single-file same-path collision must fail");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&d1).unwrap(), d1_bytes);

        // 2. Paired same-path collision (in1=d1 in2=d2 out1=d1 out2=d2).
        let err = run_reformat(&ReformatConfig {
            in1: Some(d1.to_string_lossy().into_owned()),
            in2: Some(d2.to_string_lossy().into_owned()),
            out1: Some(d1.to_string_lossy().into_owned()),
            out2: Some(d2.to_string_lossy().into_owned()),
            ..Default::default()
        })
        .expect_err("paired same-path collision must fail");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&d1).unwrap(), d1_bytes);
        assert_eq!(fs::read(&d2).unwrap(), d2_bytes);

        // 3. Crossed-mate collision (in1=d1 in2=d2 out1=d2 out2=d1).
        let err = run_reformat(&ReformatConfig {
            in1: Some(d1.to_string_lossy().into_owned()),
            in2: Some(d2.to_string_lossy().into_owned()),
            out1: Some(d2.to_string_lossy().into_owned()),
            out2: Some(d1.to_string_lossy().into_owned()),
            ..Default::default()
        })
        .expect_err("crossed-mate collision must fail");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&d1).unwrap(), d1_bytes);
        assert_eq!(fs::read(&d2).unwrap(), d2_bytes);

        // 4. Duplicate output destination (out1=dup out2=dup).
        let dup = dir.join("dup.fq");
        let err = run_reformat(&ReformatConfig {
            in1: Some(d1.to_string_lossy().into_owned()),
            in2: Some(d2.to_string_lossy().into_owned()),
            out1: Some(dup.to_string_lossy().into_owned()),
            out2: Some(dup.to_string_lossy().into_owned()),
            ..Default::default()
        })
        .expect_err("duplicate output collision must fail");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert!(!dup.exists(), "duplicate output file must not be created");

        #[cfg(unix)]
        {
            // 5. Hard-link and symlink aliases to inputs.
            let hard = dir.join("hard_d1.fq");
            let sym = dir.join("sym_d2.fq");
            let fresh = dir.join("fresh.fq");
            fs::hard_link(&d1, &hard).unwrap();
            std::os::unix::fs::symlink(&d2, &sym).unwrap();

            let err = run_reformat(&ReformatConfig {
                in1: Some(d1.to_string_lossy().into_owned()),
                in2: Some(d2.to_string_lossy().into_owned()),
                out1: Some(fresh.to_string_lossy().into_owned()),
                out2: Some(hard.to_string_lossy().into_owned()),
                ..Default::default()
            })
            .expect_err("hard-link collision must fail");
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
            assert_eq!(fs::read(&d1).unwrap(), d1_bytes);
            assert!(!fresh.exists(), "out1 must not be created when out2 collides");

            let err = run_reformat(&ReformatConfig {
                in1: Some(d1.to_string_lossy().into_owned()),
                in2: Some(d2.to_string_lossy().into_owned()),
                out1: Some(sym.to_string_lossy().into_owned()),
                out2: Some(fresh.to_string_lossy().into_owned()),
                ..Default::default()
            })
            .expect_err("symlink collision must fail");
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
            assert_eq!(fs::read(&d2).unwrap(), d2_bytes);
            assert!(!fresh.exists());
        }

        let _ = fs::remove_dir_all(&dir);
    }
}
