//! CLI entrypoint for `bbkmer-rs`, providing `argv[0]` and subcommand multi-call dispatch
//! for `kmercountexact`, `bbcountunique`, `loglog`, `randomreads`, `mutate`, and `shred`
//! with BBTools `key=value` and GNU `--flag` option syntax.

mod bbcountunique;
mod fastx;
mod gzip;
mod kmer;
mod kmercountexact;
mod loglog;
mod mutate;
mod randomreads;
mod shred;
#[cfg(test)]
mod tests;

use std::env;
use std::path::Path;
use std::process;

use crate::bbcountunique::{run_bbcountunique, CountUniqueConfig};
use crate::kmercountexact::{run_kmercountexact, KmerCountExactConfig};
use crate::loglog::{run_loglog, LogLogConfig};
use crate::mutate::{run_mutate, MutateConfig};
use crate::randomreads::{run_randomreads, RandomReadsConfig};
use crate::shred::{run_shred, ShredConfig};

const VERSION: &str = "bbkmer-rs 0.1.0 (BBTools k-mer analytics & simulation suite)";

/// Resolves the active subcommand and remaining CLI arguments from `argv[0]` or `args[1]`.
pub(crate) fn resolve_subcommand<'a>(args: &'a [String]) -> Result<(&'static str, &'a [String]), String> {
    let argv0 = args.first().map(String::as_str).unwrap_or("bbkmer-rs");
    let prog = Path::new(argv0)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("bbkmer-rs")
        .to_ascii_lowercase();

    if prog.starts_with("kmercountexact") || prog.starts_with("khist") {
        return Ok(("kmercountexact", &args[1..]));
    }
    if prog.starts_with("bbcountunique") {
        return Ok(("bbcountunique", &args[1..]));
    }
    if prog.starts_with("loglog") {
        return Ok(("loglog", &args[1..]));
    }
    if prog.starts_with("randomreads") {
        return Ok(("randomreads", &args[1..]));
    }
    if prog.starts_with("mutate") {
        return Ok(("mutate", &args[1..]));
    }
    if prog.starts_with("shred") {
        return Ok(("shred", &args[1..]));
    }

    if args.len() < 2 {
        return Err("missing subcommand".to_string());
    }
    let sub = args[1].to_ascii_lowercase();
    match sub.as_str() {
        "kmercountexact" | "kmercountexact.sh" | "khist" | "khist.sh" => {
            Ok(("kmercountexact", &args[2..]))
        }
        "bbcountunique" | "bbcountunique.sh" => Ok(("bbcountunique", &args[2..])),
        "loglog" | "loglog.sh" => Ok(("loglog", &args[2..])),
        "randomreads" | "randomreads.sh" => Ok(("randomreads", &args[2..])),
        "mutate" | "mutate.sh" => Ok(("mutate", &args[2..])),
        "shred" | "shred.sh" => Ok(("shred", &args[2..])),
        "-h" | "--help" | "help" => Ok(("help", &args[2..])),
        "-v" | "--version" | "version" => Ok(("version", &args[2..])),
        other => Err(format!("unknown subcommand '{}'", other)),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 2 && (args[1] == "--version" || args[1] == "-V" || args[1] == "version") {
        println!("{}", VERSION);
        return;
    }

    let (subcmd, rest) = match resolve_subcommand(&args) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("Error: {}\n", e);
            print_top_help();
            process::exit(2);
        }
    };

    if subcmd == "help" {
        print_top_help();
        return;
    }
    if subcmd == "version" {
        println!("{}", VERSION);
        return;
    }

    if rest.iter().any(|a| a == "-h" || a == "--help") {
        print_subcmd_help(subcmd);
        return;
    }
    if rest.iter().any(|a| a == "--version" || a == "-V") {
        println!("{}", VERSION);
        return;
    }

    let res = match subcmd {
        "kmercountexact" => handle_kmercountexact(rest),
        "bbcountunique" => handle_bbcountunique(rest),
        "loglog" => handle_loglog(rest),
        "randomreads" => handle_randomreads(rest),
        "mutate" => handle_mutate(rest),
        "shred" => handle_shred(rest),
        _ => unreachable!(),
    };

    if let Err(err) = res {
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

fn parse_threads(val: &str) -> Result<usize, String> {
    if val.eq_ignore_ascii_case("auto") {
        Ok(std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(2))
    } else {
        let n: isize = val
            .parse()
            .map_err(|_| format!("invalid threads '{}'", val))?;
        if n <= 0 {
            Ok(std::thread::available_parallelism()
                .map(|t| t.get())
                .unwrap_or(2))
        } else {
            Ok(n as usize)
        }
    }
}

fn is_jvm_flag(arg: &str) -> bool {
    arg.starts_with("-Xmx")
        || arg.starts_with("-Xms")
        || arg.starts_with("-XX:")
        || arg == "-da"
        || arg == "-ea"
        || arg == "-eoom"
}

/// Parses BBTools `key=value` and GNU `--key value` arguments into `(key, value)` pairs
/// plus positional arguments.
fn parse_kv_args(args: &[String]) -> Result<(Vec<(String, String)>, Vec<String>), String> {
    let mut kvs = Vec::new();
    let mut pos = Vec::new();
    let mut i = 0usize;
    while i < args.len() {
        let arg = &args[i];
        if is_jvm_flag(arg) {
            i += 1;
            continue;
        }
        if let Some((k, v)) = arg.split_once('=') {
            let key = k.trim_start_matches('-').to_ascii_lowercase();
            kvs.push((key, v.to_string()));
            i += 1;
        } else if arg.starts_with('-') && arg != "-" {
            let key = arg.trim_start_matches('-').to_ascii_lowercase();
            let val = args
                .get(i + 1)
                .ok_or_else(|| format!("missing value for flag '{}'", arg))?;
            kvs.push((key, val.clone()));
            i += 2;
        } else {
            pos.push(arg.clone());
            i += 1;
        }
    }
    Ok((kvs, pos))
}

fn handle_kmercountexact(args: &[String]) -> Result<(), String> {
    let mut cfg = KmerCountExactConfig::default();
    let (kvs, pos) = parse_kv_args(args)?;
    for (k, v) in kvs {
        match k.as_str() {
            "in" | "in1" | "input" => {
                for p in v.split(',') {
                    if !p.is_empty() && !p.eq_ignore_ascii_case("null") {
                        cfg.inputs.push(p.to_string());
                    }
                }
            }
            "in2" => {
                if !v.is_empty() && !v.eq_ignore_ascii_case("null") {
                    cfg.inputs.push(v);
                }
            }
            "k" => cfg.k = v.parse().map_err(|_| format!("invalid k '{}'", v))?,
            "rcomp" | "canonical" => cfg.rcomp = parse_bool(&v)?,
            "khist" | "hist" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.khist = Some(v);
                }
            }
            "histcolumns" | "columns" => {
                cfg.hist_columns = v
                    .parse()
                    .map_err(|_| format!("invalid histcolumns '{}'", v))?;
            }
            "peaks" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.peaks = Some(v);
                }
            }
            "out" | "output" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.out = Some(v);
                }
            }
            "fastadump" => cfg.fasta_dump = parse_bool(&v)?,
            "mincount" | "min" => {
                cfg.min_count = v
                    .parse()
                    .map_err(|_| format!("invalid mincount '{}'", v))?;
            }
            "maxcount" | "max" => {
                cfg.max_count = v
                    .parse()
                    .map_err(|_| format!("invalid maxcount '{}'", v))?;
            }
            "minprob" => {
                cfg.min_prob = v.parse().map_err(|_| format!("invalid minprob '{}'", v))?;
            }
            "reads" | "maxreads" => {
                let n: i64 = v.parse().map_err(|_| format!("invalid reads '{}'", v))?;
                cfg.max_reads = if n >= 0 { Some(n as u64) } else { None };
            }
            "t" | "threads" => cfg.threads = parse_threads(&v)?,
            "ow" | "overwrite" => cfg.overwrite = parse_bool(&v)?,
            "zl" | "ziplevel" => {
                cfg.ziplevel = v.parse().map_err(|_| format!("invalid ziplevel '{}'", v))?;
            }
            "prealloc" | "prefilter" | "prehashes" | "prefiltersize" | "onepass" | "dumpthreads" => {
                // Accepted for BBTools CLI compatibility.
            }
            other => return Err(format!("unknown kmercountexact parameter '{}'", other)),
        }
    }
    if cfg.inputs.is_empty() {
        for p in pos {
            cfg.inputs.push(p);
        }
    }

    let summary = run_kmercountexact(&cfg).map_err(|e| e.to_string())?;
    eprintln!(
        "Input:                  \t{} reads \t{} bases.",
        summary.reads_in, summary.bases_in
    );
    eprintln!("For K={}", cfg.k);
    eprintln!("Unique Kmers:           \t{}", summary.unique_kmers);
    eprintln!("Total Kmers:            \t{}", summary.total_kmers);
    eprintln!("Average Kmer Count:     \t{:.3}", summary.avg_kmer_count);
    eprintln!(
        "Main Peak / Genome Est: \t{}x / {} bp",
        summary.estimate.main_peak, summary.estimate.genome_size
    );
    eprintln!("Time:                   \t{:.3} seconds.", summary.elapsed_secs);
    Ok(())
}

fn handle_bbcountunique(args: &[String]) -> Result<(), String> {
    let mut cfg = CountUniqueConfig::default();
    let (kvs, pos) = parse_kv_args(args)?;
    for (k, v) in kvs {
        match k.as_str() {
            "in" | "in1" | "input" => cfg.in1 = v,
            "in2" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.in2 = Some(v);
                }
            }
            "out" | "output" => cfg.out = v,
            "k" => cfg.k = v.parse().map_err(|_| format!("invalid k '{}'", v))?,
            "interval" => {
                cfg.interval = v.parse().map_err(|_| format!("invalid interval '{}'", v))?;
            }
            "percent" => cfg.percent = parse_bool(&v)?,
            "count" => {
                cfg.count = parse_bool(&v)?;
                if cfg.count {
                    cfg.percent = false;
                }
            }
            "cumulative" => cfg.cumulative = parse_bool(&v)?,
            "printlastbin" | "plb" => cfg.print_last_bin = parse_bool(&v)?,
            "maxreads" | "reads" => {
                let n: i64 = v.parse().map_err(|_| format!("invalid maxreads '{}'", v))?;
                cfg.max_reads = if n >= 0 { Some(n as u64) } else { None };
            }
            "minprob" => {
                cfg.min_prob = v.parse().map_err(|_| format!("invalid minprob '{}'", v))?;
            }
            "interleaved" | "int" => {
                cfg.interleaved = if v.eq_ignore_ascii_case("auto") {
                    None
                } else {
                    Some(parse_bool(&v)?)
                };
            }
            "rcomp" => cfg.rcomp = parse_bool(&v)?,
            "seed" => cfg.seed = v.parse().map_err(|_| format!("invalid seed '{}'", v))?,
            "t" | "threads" => {
                let _ = parse_threads(&v)?;
            }
            "ow" | "overwrite" => cfg.overwrite = parse_bool(&v)?,
            "zl" | "ziplevel" => {
                cfg.ziplevel = v.parse().map_err(|_| format!("invalid ziplevel '{}'", v))?;
            }
            other => return Err(format!("unknown bbcountunique parameter '{}'", other)),
        }
    }
    if cfg.in1.is_empty() && !pos.is_empty() {
        cfg.in1 = pos[0].clone();
        if pos.len() >= 2 && cfg.out == "stdout" {
            cfg.out = pos[1].clone();
        }
    }

    let summary = run_bbcountunique(&cfg).map_err(|e| e.to_string())?;
    eprintln!("Time:                   \t{:.3} seconds.", summary.elapsed_secs);
    eprintln!(
        "Reads Processed:        \t{} ({} pairs, {} bases)",
        summary.reads_processed, summary.pairs_processed, summary.bases_processed
    );
    Ok(())
}

fn handle_loglog(args: &[String]) -> Result<(), String> {
    let mut cfg = LogLogConfig::default();
    let (kvs, pos) = parse_kv_args(args)?;
    for (k, v) in kvs {
        match k.as_str() {
            "in" | "in1" | "input" => {
                for p in v.split(',') {
                    if !p.is_empty() && !p.eq_ignore_ascii_case("null") {
                        cfg.inputs.push(p.to_string());
                    }
                }
            }
            "in2" => {
                if !v.is_empty() && !v.eq_ignore_ascii_case("null") {
                    cfg.inputs.push(v);
                }
            }
            "k" => cfg.k = v.parse().map_err(|_| format!("invalid k '{}'", v))?,
            "buckets" => {
                cfg.buckets = v.parse().map_err(|_| format!("invalid buckets '{}'", v))?;
            }
            "seed" => {
                let s: i64 = v.parse().map_err(|_| format!("invalid seed '{}'", v))?;
                cfg.seed = if s < 0 { 0 } else { s as u64 };
            }
            "minprob" => {
                cfg.min_prob = v.parse().map_err(|_| format!("invalid minprob '{}'", v))?;
            }
            "rcomp" => cfg.rcomp = parse_bool(&v)?,
            "out" | "output" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.out = Some(v);
                }
            }
            "t" | "threads" => cfg.threads = parse_threads(&v)?,
            "ow" | "overwrite" => cfg.overwrite = parse_bool(&v)?,
            "zl" | "ziplevel" => {
                cfg.ziplevel = v.parse().map_err(|_| format!("invalid ziplevel '{}'", v))?;
            }
            other => return Err(format!("unknown loglog parameter '{}'", other)),
        }
    }
    if cfg.inputs.is_empty() {
        for p in pos {
            cfg.inputs.push(p);
        }
    }

    let summary = run_loglog(&cfg).map_err(|e| e.to_string())?;
    eprintln!("Cardinality:   {}", summary.cardinality);
    eprintln!(
        "Input:         {} reads ({} bases)",
        summary.reads_processed, summary.bases_processed
    );
    eprintln!(
        "Buckets:       {} (p={}, sketch={} bytes)",
        summary.buckets, summary.precision, summary.buckets
    );
    eprintln!("Time:          \t{:.3} seconds.", summary.elapsed_secs);
    Ok(())
}

fn handle_randomreads(args: &[String]) -> Result<(), String> {
    let mut cfg = RandomReadsConfig::default();
    let (kvs, pos) = parse_kv_args(args)?;
    for (k, v) in kvs {
        match k.as_str() {
            "ref" | "in" | "in1" => cfg.reference = v,
            "out" | "out1" => cfg.out1 = v,
            "out2" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.out2 = Some(v);
                }
            }
            "reads" => {
                cfg.reads = Some(v.parse().map_err(|_| format!("invalid reads '{}'", v))?);
            }
            "coverage" | "cov" => {
                cfg.coverage = Some(v.parse().map_err(|_| format!("invalid coverage '{}'", v))?);
            }
            "paired" => {
                cfg.paired = parse_bool(&v)?;
                cfg.paired_explicit = true;
            }
            "length" | "len" => {
                cfg.length = v.parse().map_err(|_| format!("invalid length '{}'", v))?;
                cfg.length_explicit = true;
            }
            "minlength" | "minlen" => {
                cfg.min_length = Some(v.parse().map_err(|_| format!("invalid minlength '{}'", v))?);
            }
            "maxlength" | "maxlen" => {
                cfg.max_length = Some(v.parse().map_err(|_| format!("invalid maxlength '{}'", v))?);
            }
            "mininsert" => {
                cfg.min_insert = v
                    .parse()
                    .map_err(|_| format!("invalid mininsert '{}'", v))?;
            }
            "maxinsert" => {
                cfg.max_insert = v
                    .parse()
                    .map_err(|_| format!("invalid maxinsert '{}'", v))?;
            }
            "snprate" | "subrate" => {
                cfg.snp_rate = v.parse().map_err(|_| format!("invalid snprate '{}'", v))?;
            }
            "insrate" => {
                cfg.ins_rate = v.parse().map_err(|_| format!("invalid insrate '{}'", v))?;
            }
            "delrate" => {
                cfg.del_rate = v.parse().map_err(|_| format!("invalid delrate '{}'", v))?;
            }
            "adderrors" => cfg.add_errors = parse_bool(&v)?,
            "q" | "qavg" | "quality" => {
                cfg.quality = v.parse().map_err(|_| format!("invalid q '{}'", v))?;
                cfg.quality_explicit = true;
            }
            "pacbio" => cfg.pacbio = parse_bool(&v)?,
            "ont" | "nanopore" => cfg.ont = parse_bool(&v)?,
            "metagenome" => cfg.metagenome = parse_bool(&v)?,
            "covfile" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.cov_file = Some(v);
                }
            }
            "seed" => cfg.seed = v.parse().map_err(|_| format!("invalid seed '{}'", v))?,
            "prefix" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.prefix = Some(v);
                }
            }
            "t" | "threads" => cfg.threads = parse_threads(&v)?,
            "ow" | "overwrite" => cfg.overwrite = parse_bool(&v)?,
            "zl" | "ziplevel" => {
                cfg.ziplevel = v.parse().map_err(|_| format!("invalid ziplevel '{}'", v))?;
            }
            "build" | "simplenames" | "illuminanames" | "addslash" | "addpairnum" => {
                // Accepted for BBTools CLI compatibility.
            }
            other => return Err(format!("unknown randomreads parameter '{}'", other)),
        }
    }
    if cfg.reference.is_empty() && !pos.is_empty() {
        cfg.reference = pos[0].clone();
    }

    let summary = run_randomreads(&cfg).map_err(|e| e.to_string())?;
    eprintln!(
        "Reference:              \t{} contigs ({} bases)",
        summary.ref_contigs, summary.ref_bases
    );
    eprintln!(
        "Generated:              \t{} templates ({} reads, {} bases, paired={})",
        summary.templates_generated, summary.reads_generated, summary.bases_generated, summary.paired
    );
    eprintln!("Time:                   \t{:.3} seconds.", summary.elapsed_secs);
    Ok(())
}

fn handle_mutate(args: &[String]) -> Result<(), String> {
    let mut cfg = MutateConfig::default();
    let (kvs, pos) = parse_kv_args(args)?;
    for (k, v) in kvs {
        match k.as_str() {
            "in" | "in1" | "input" => cfg.in1 = v,
            "out" | "output" => cfg.out = v,
            "vcf" => {
                if !v.eq_ignore_ascii_case("null") {
                    cfg.vcf = Some(v);
                }
            }
            "subrate" | "snprate" => {
                cfg.sub_rate = v.parse().map_err(|_| format!("invalid subrate '{}'", v))?;
            }
            "indelrate" => {
                cfg.indel_rate = v
                    .parse()
                    .map_err(|_| format!("invalid indelrate '{}'", v))?;
            }
            "maxindel" => {
                cfg.max_indel = v.parse().map_err(|_| format!("invalid maxindel '{}'", v))?;
            }
            "indelspacing" => {
                cfg.indel_spacing = v
                    .parse()
                    .map_err(|_| format!("invalid indelspacing '{}'", v))?;
            }
            "id" | "ani" => {
                cfg.target_id = Some(v.parse().map_err(|_| format!("invalid id '{}'", v))?);
            }
            "seed" => cfg.seed = v.parse().map_err(|_| format!("invalid seed '{}'", v))?,
            "prefix" => {
                if !v.is_empty() && !v.eq_ignore_ascii_case("null") {
                    cfg.prefix = Some(v);
                }
            }
            "wrap" | "fastawrap" => {
                cfg.wrap = v.parse().map_err(|_| format!("invalid wrap '{}'", v))?;
            }
            "t" | "threads" => {
                let _ = parse_threads(&v)?;
            }
            "ow" | "overwrite" => cfg.overwrite = parse_bool(&v)?,
            "zl" | "ziplevel" => {
                cfg.ziplevel = v.parse().map_err(|_| format!("invalid ziplevel '{}'", v))?;
            }
            other => return Err(format!("unknown mutate parameter '{}'", other)),
        }
    }
    if cfg.in1.is_empty() && !pos.is_empty() {
        cfg.in1 = pos[0].clone();
        if pos.len() >= 2 && cfg.out == "stdout.fa" {
            cfg.out = pos[1].clone();
        }
    }

    let summary = run_mutate(&cfg).map_err(|e| e.to_string())?;
    let total_muts = summary.subs_added + summary.ins_events + summary.del_events;
    eprintln!("Time:                   \t{:.3} seconds.", summary.elapsed_secs);
    eprintln!("Reads Processed:        \t{}", summary.contigs_processed);
    eprintln!(
        "Bases Processed:        \t{} (out: {})",
        summary.bases_in, summary.bases_out
    );
    eprintln!(
        "Mutations Added:        \t{} ({:.2}% Identity)",
        total_muts,
        summary.empirical_identity * 100.0
    );
    eprintln!("Subs Added:             \t{}", summary.subs_added);
    eprintln!(
        "Insertions Added:       \t{} ({} bp)",
        summary.ins_events, summary.ins_bases
    );
    eprintln!(
        "Deletions Added:        \t{} ({} bp)",
        summary.del_events, summary.del_bases
    );
    Ok(())
}

fn handle_shred(args: &[String]) -> Result<(), String> {
    let mut cfg = ShredConfig::default();
    let (kvs, pos) = parse_kv_args(args)?;
    for (k, v) in kvs {
        match k.as_str() {
            "in" | "in1" | "input" => cfg.in1 = v,
            "out" | "output" => cfg.out = v,
            "length" | "len" => {
                cfg.length = v.parse().map_err(|_| format!("invalid length '{}'", v))?;
            }
            "minlength" | "minlen" => {
                let n: i64 = v
                    .parse()
                    .map_err(|_| format!("invalid minlength '{}'", v))?;
                cfg.min_length = if n <= 0 { 1 } else { n as usize };
            }
            "maxlength" | "maxlen" => {
                let n: i64 = v
                    .parse()
                    .map_err(|_| format!("invalid maxlength '{}'", v))?;
                cfg.max_length = if n > 0 { Some(n as usize) } else { None };
            }
            "overlap" => {
                cfg.overlap = v.parse().map_err(|_| format!("invalid overlap '{}'", v))?;
            }
            "variance" => {
                cfg.variance = v.parse().map_err(|_| format!("invalid variance '{}'", v))?;
            }
            "median" => {
                cfg.median = Some(v.parse().map_err(|_| format!("invalid median '{}'", v))?);
            }
            "equal" => cfg.equal = parse_bool(&v)?,
            "reads" | "maxreads" => {
                let n: i64 = v.parse().map_err(|_| format!("invalid reads '{}'", v))?;
                cfg.max_reads = if n >= 0 { Some(n as u64) } else { None };
            }
            "seed" => cfg.seed = v.parse().map_err(|_| format!("invalid seed '{}'", v))?,
            "qfake" => cfg.qfake = v.parse().map_err(|_| format!("invalid qfake '{}'", v))?,
            "wrap" | "fastawrap" => {
                cfg.wrap = v.parse().map_err(|_| format!("invalid wrap '{}'", v))?;
            }
            "t" | "threads" => {
                let _ = parse_threads(&v)?;
            }
            "ow" | "overwrite" => cfg.overwrite = parse_bool(&v)?,
            "zl" | "ziplevel" => {
                cfg.ziplevel = v.parse().map_err(|_| format!("invalid ziplevel '{}'", v))?;
            }
            other => return Err(format!("unknown shred parameter '{}'", other)),
        }
    }
    if cfg.in1.is_empty() && !pos.is_empty() {
        cfg.in1 = pos[0].clone();
        if pos.len() >= 2 && cfg.out == "stdout.fa" {
            cfg.out = pos[1].clone();
        }
    }

    let summary = run_shred(&cfg).map_err(|e| e.to_string())?;
    eprintln!("Time:                   \t{:.3} seconds.", summary.elapsed_secs);
    eprintln!(
        "Reads Processed:        \t{} ({} bases)",
        summary.contigs_in, summary.bases_in
    );
    eprintln!(
        "Reads Out:              \t{} ({} bases)",
        summary.shreds_out, summary.bases_out
    );
    Ok(())
}

fn print_top_help() {
    eprintln!(
        "{}\n\n\
Usage:\n\
  bbkmer-rs <subcommand> [key=value ...]\n\
  or invoke via symlink: kmercountexact.sh, khist.sh, bbcountunique.sh, loglog.sh,\n\
                         randomreads.sh, mutate.sh, shred.sh\n\n\
Subcommands:\n\
  kmercountexact  Exact multi-threaded canonical k-mer counter, khist & genome size estimator\n\
  bbcountunique   Library complexity and sequencing saturation curve analyzer\n\
  loglog          Streaming HyperLogLog++ cardinality estimator\n\
  randomreads     Deterministic synthetic Illumina / PacBio / ONT / metagenome read simulator\n\
  mutate          Mutate a reference genome to exact target ANI with optional truth VCF\n\
  shred           Shred contigs into fixed or variable-length coordinate-labeled windows\n",
        VERSION
    );
}

fn print_subcmd_help(subcmd: &str) {
    match subcmd {
        "kmercountexact" => eprintln!(
            "Usage: kmercountexact in=<file> [in2=<file>] [k=31] [khist=<file>] [peaks=<file>] [out=<file>] [mincount=1] [maxcount=MAX] [threads=N]"
        ),
        "bbcountunique" => eprintln!(
            "Usage: bbcountunique in=<file> [in2=<file>] [out=<file>] [k=31] [interval=25000] [percent=t] [maxreads=-1]"
        ),
        "loglog" => eprintln!(
            "Usage: loglog in=<file1,file2> [in2=<file>] [k=31] [buckets=2048] [seed=0] [minprob=0.0] [out=<file>] [threads=N]"
        ),
        "randomreads" => eprintln!(
            "Usage: randomreads ref=<file> out=<file> [out2=<file>] [reads=N|coverage=X] [paired=t|f] [length=150] [mininsert=200] [maxinsert=500] [snprate=0] [insrate=0] [delrate=0] [adderrors=t] [q=35] [pacbio=f] [ont=f] [metagenome=f] [seed=42]"
        ),
        "mutate" => eprintln!(
            "Usage: mutate in=<file> out=<file> [vcf=<file>] [id=0.95 | subrate=0 indelrate=0] [maxindel=5] [seed=42]"
        ),
        "shred" => eprintln!(
            "Usage: shred in=<file> out=<file> [length=5000] [minlength=500] [overlap=0] [variance=0] [median=N]"
        ),
        _ => print_top_help(),
    }
}
