//! `rrna-sort-rs`: Zero-dependency pure-Rust rRNA subtraction, taxonomy classification,
//! and MIMAG rRNA gene scanner for danaSeq.

mod fastx;
mod filter;
mod gzip;
mod index;
mod kmer;
mod motifs;
mod scan;
mod taxonomy;

#[cfg(test)]
mod tests;

use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use fastx::{collect_fasta_paths, validate_no_io_collisions};
use filter::{run_filter, FilterConfig};
use index::{IndexBuildConfig, RrnaIndex};
use scan::{run_scan, ScanConfig, ScanKingdom};

fn print_usage() {
    eprintln!(
        "\
rrna-sort-rs 0.1.0 — pure-Rust rRNA subtraction, LCA taxonomy, and MIMAG rRNA scanner

USAGE:
  rrna-sort-rs index  --ref <FASTA|DIR>... --out <INDEX.rrnaidx> [OPTIONS]
  rrna-sort-rs filter --index <INDEX.rrnaidx> (-1 <R1> -2 <R2> | --interleaved <FQ> | -i <FQ>) [OPTIONS]
  rrna-sort-rs scan   <FASTA|DIR>... [--index <INDEX.rrnaidx>] [OPTIONS]
  rrna-sort-rs info   --index <INDEX.rrnaidx>

INDEX OPTIONS:
  --ref <PATH>            Reference FASTA file or directory (repeatable, .gz supported)
  -o, --out <PATH>        Output binary index path (.rrnaidx)
  -k, --kmer <INT>        Canonical k-mer length [15..21, default: 18]
  -w, --window <INT>      Minimizer window size [1..16, default: 4]
  --spaced / --no-spaced  Enable/disable palindromic spaced seeds [default: enabled]
  --max-occ <INT>         Max stored postings per seed [1..510, default: 16]
  --store-seqs <MODE>     Store 2-bit ref seqs: auto | true | false [default: auto]
  --max-seqs <INT>        Optional limit on reference sequences indexed

FILTER OPTIONS:
  --index <PATH>          Binary .rrnaidx index path
  -1 <PATH> -2 <PATH>     Paired-end FASTQ/FASTA mates (.gz supported)
  --interleaved <PATH>    Interleaved paired-end FASTQ/FASTA (.gz supported)
  -i, --in <PATH>         Single-end FASTQ/FASTA (.gz supported)
  --out-rrna <PATH>       Output rRNA reads (interleaved for paired, or single-end)
  --out-rrna-1 <PATH>     Output rRNA R1 mate
  --out-rrna-2 <PATH>     Output rRNA R2 mate
  --out-other <PATH>      Output non-rRNA reads (interleaved for paired, or single-end)
  --out-other-1 <PATH>    Output non-rRNA R1 mate
  --out-other-2 <PATH>    Output non-rRNA R2 mate
  --paired-in             Send pair to rRNA if EITHER mate matches [default]
  --paired-out            Send pair to rRNA only if BOTH mates match
  --min-hits <INT>        Minimum collinear seed hits [default: 2]
  --min-id <FLOAT>        Minimum sequence identity [0.0..1.0, default: 0.80]
  --stats <PATH>          Write filter summary JSON
  --counts-tsv <PATH>     Write danaSeq norrna counts TSV
  --tax-out <PATH>        Write danaSeq RRNA_TAXONOMY rank-aggregated LCA TSV
  --hits-out <PATH>       Write per-read LCA hit TSV
  --sample <STR>          Sample name for taxonomy/counts headers [default: sample]
  --max-reads <INT>       Stop after N reads (useful for quick benchmarks)
  --gzip-level <1..9>     Output gzip compression level [default: 1]
  -t, --threads <INT>     Worker threads [default: 2]

SCAN OPTIONS:
  <FASTA|DIR>...          Contig/MAG FASTA files or bin directory (or -i <PATH>)
  --index <PATH>          Optional .rrnaidx index (omitting uses built-in universal 16S/23S/5S profiles)
  --kingdom <all|bac|arc|euk> Built-in kingdom profiles [default: all]
  --no-builtin-5s         Disable built-in 5S PWM detection
  --min-completeness <F>  Minimum gene completeness fraction [default: 0.15]
  --evalue <FLOAT>        Maximum e-value threshold for built-in scan [default: 1e-6]
  --gff <PATH>            Write GFF3 coordinates (stdout if omitted and no other outputs)
  --summary <PATH>        Write per-MAG MIMAG rRNA completeness summary (TSV or .json)
  --summary-json <PATH>   Write per-MAG MIMAG summary + calls JSON
  --outseq <PATH>         Extract detected rRNA gene sequences as FASTA
  --genes-tsv <PATH>      Write danaSeq RNA_CLASSIFY rrna_genes.tsv
  --contigs-tsv <PATH>    Write danaSeq RNA_CLASSIFY rrna_contigs.tsv
  -t, --threads <INT>     Worker threads [default: 2]"
    );
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    if *i >= args.len() {
        return Err(format!("missing value for {flag}"));
    }
    Ok(args[*i].clone())
}

fn cmd_index(args: &[String]) -> Result<(), String> {
    let mut refs: Vec<String> = Vec::new();
    let mut out: Option<PathBuf> = None;
    let mut cfg = IndexBuildConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--ref" | "-r" => refs.push(next_arg(args, &mut i, "--ref")?),
            "--out" | "-o" => out = Some(PathBuf::from(next_arg(args, &mut i, "--out")?)),
            "-k" | "--kmer" => {
                cfg.k = next_arg(args, &mut i, "--kmer")?
                    .parse()
                    .map_err(|_| "invalid --kmer value".to_string())?;
            }
            "-w" | "--window" => {
                cfg.window = next_arg(args, &mut i, "--window")?
                    .parse()
                    .map_err(|_| "invalid --window value".to_string())?;
            }
            "--spaced" => cfg.spaced = true,
            "--no-spaced" => cfg.spaced = false,
            "--max-occ" => {
                cfg.max_occ = next_arg(args, &mut i, "--max-occ")?
                    .parse()
                    .map_err(|_| "invalid --max-occ value".to_string())?;
            }
            "--store-seqs" => {
                let v = next_arg(args, &mut i, "--store-seqs")?;
                cfg.store_seqs = match v.as_str() {
                    "auto" => None,
                    "true" | "yes" | "1" => Some(true),
                    "false" | "no" | "0" => Some(false),
                    _ => return Err(format!("invalid --store-seqs value: {v}")),
                };
            }
            "--max-seqs" => {
                cfg.max_seqs = Some(
                    next_arg(args, &mut i, "--max-seqs")?
                        .parse()
                        .map_err(|_| "invalid --max-seqs value".to_string())?,
                );
            }
            "-t" | "--threads" => {
                let _ = next_arg(args, &mut i, "--threads")?;
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other if !other.starts_with('-') => refs.push(other.to_string()),
            other => return Err(format!("unknown index option: {other}")),
        }
        i += 1;
    }

    if refs.is_empty() {
        return Err("index requires at least one --ref FASTA file or directory".to_string());
    }
    let out_path = out.ok_or_else(|| "index requires --out <INDEX.rrnaidx>".to_string())?;
    let paths = collect_fasta_paths(&refs).map_err(|e| e.to_string())?;
    if paths.is_empty() {
        return Err("no FASTA files found in --ref path(s)".to_string());
    }
    let ref_slices: Vec<&std::path::Path> = paths.iter().map(|p| p.as_path()).collect();
    validate_no_io_collisions(&ref_slices, &[("--out", out_path.as_path())])
        .map_err(|e| e.to_string())?;

    let t0 = Instant::now();
    let idx = RrnaIndex::build(&paths, &cfg).map_err(|e| e.to_string())?;
    let build_s = t0.elapsed().as_secs_f64();
    idx.save(&out_path).map_err(|e| e.to_string())?;
    let total_s = t0.elapsed().as_secs_f64();

    let file_size = std::fs::metadata(&out_path).map(|m| m.len()).unwrap_or(0);
    eprintln!(
        "[rrna-sort-rs index] seqs={} keys={} postings={} tax_nodes={} k={} w={} spaced={} store_seqs={} size={:.2} MB build={:.2}s total={:.2}s",
        idx.seqs.len(),
        idx.n_keys,
        idx.postings.len(),
        idx.taxonomy.nodes.len(),
        idx.k,
        idx.window,
        idx.spaced,
        idx.store_seqs,
        (file_size as f64) / (1024.0 * 1024.0),
        build_s,
        total_s
    );
    Ok(())
}

fn cmd_filter(args: &[String]) -> Result<(), String> {
    let mut index_path: Option<PathBuf> = None;
    let mut cfg = FilterConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--index" | "-x" => {
                index_path = Some(PathBuf::from(next_arg(args, &mut i, "--index")?));
            }
            "-1" | "--r1" => cfg.r1 = Some(PathBuf::from(next_arg(args, &mut i, "-1")?)),
            "-2" | "--r2" => cfg.r2 = Some(PathBuf::from(next_arg(args, &mut i, "-2")?)),
            "--interleaved" => {
                cfg.interleaved = Some(PathBuf::from(next_arg(args, &mut i, "--interleaved")?));
            }
            "-i" | "--in" => cfg.single = Some(PathBuf::from(next_arg(args, &mut i, "-i")?)),
            "--out-rrna" => {
                cfg.out_rrna = Some(PathBuf::from(next_arg(args, &mut i, "--out-rrna")?));
            }
            "--out-rrna-1" => {
                cfg.out_rrna_1 = Some(PathBuf::from(next_arg(args, &mut i, "--out-rrna-1")?));
            }
            "--out-rrna-2" => {
                cfg.out_rrna_2 = Some(PathBuf::from(next_arg(args, &mut i, "--out-rrna-2")?));
            }
            "--out-other" => {
                cfg.out_other = Some(PathBuf::from(next_arg(args, &mut i, "--out-other")?));
            }
            "--out-other-1" => {
                cfg.out_other_1 = Some(PathBuf::from(next_arg(args, &mut i, "--out-other-1")?));
            }
            "--out-other-2" => {
                cfg.out_other_2 = Some(PathBuf::from(next_arg(args, &mut i, "--out-other-2")?));
            }
            "--paired-in" | "--paired_in" => cfg.paired_in = true,
            "--paired-out" | "--paired_out" => cfg.paired_in = false,
            "--min-hits" => {
                cfg.min_hits = next_arg(args, &mut i, "--min-hits")?
                    .parse()
                    .map_err(|_| "invalid --min-hits value".to_string())?;
            }
            "--min-id" => {
                cfg.min_id = next_arg(args, &mut i, "--min-id")?
                    .parse()
                    .map_err(|_| "invalid --min-id value".to_string())?;
            }
            "--stats" => {
                cfg.stats_json = Some(PathBuf::from(next_arg(args, &mut i, "--stats")?));
            }
            "--counts-tsv" => {
                cfg.counts_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--counts-tsv")?));
            }
            "--tax-out" => {
                cfg.tax_out = Some(PathBuf::from(next_arg(args, &mut i, "--tax-out")?));
            }
            "--hits-out" => {
                cfg.hits_out = Some(PathBuf::from(next_arg(args, &mut i, "--hits-out")?));
            }
            "--sample" => cfg.sample = next_arg(args, &mut i, "--sample")?,
            "--max-reads" => {
                cfg.max_reads = Some(
                    next_arg(args, &mut i, "--max-reads")?
                        .parse()
                        .map_err(|_| "invalid --max-reads value".to_string())?,
                );
            }
            "--gzip-level" => {
                cfg.gzip_level = next_arg(args, &mut i, "--gzip-level")?
                    .parse()
                    .map_err(|_| "invalid --gzip-level value".to_string())?;
            }
            "-t" | "--threads" => {
                cfg.threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads value".to_string())?;
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("unknown filter option: {other}")),
        }
        i += 1;
    }

    let idx_path = index_path.ok_or_else(|| "filter requires --index <INDEX.rrnaidx>".to_string())?;
    let mut filter_outputs: Vec<(&str, &std::path::Path)> = Vec::new();
    if let Some(ref p) = cfg.out_rrna {
        filter_outputs.push(("--out-rrna", p.as_path()));
    }
    if let Some(ref p) = cfg.out_rrna_1 {
        filter_outputs.push(("--out-rrna-1", p.as_path()));
    }
    if let Some(ref p) = cfg.out_rrna_2 {
        filter_outputs.push(("--out-rrna-2", p.as_path()));
    }
    if let Some(ref p) = cfg.out_other {
        filter_outputs.push(("--out-other", p.as_path()));
    }
    if let Some(ref p) = cfg.out_other_1 {
        filter_outputs.push(("--out-other-1", p.as_path()));
    }
    if let Some(ref p) = cfg.out_other_2 {
        filter_outputs.push(("--out-other-2", p.as_path()));
    }
    if let Some(ref p) = cfg.hits_out {
        filter_outputs.push(("--hits-out", p.as_path()));
    }
    if let Some(ref p) = cfg.stats_json {
        filter_outputs.push(("--stats", p.as_path()));
    }
    if let Some(ref p) = cfg.counts_tsv {
        filter_outputs.push(("--counts-tsv", p.as_path()));
    }
    if let Some(ref p) = cfg.tax_out {
        filter_outputs.push(("--tax-out", p.as_path()));
    }
    validate_no_io_collisions(&[idx_path.as_path()], &filter_outputs)
        .map_err(|e| e.to_string())?;
    let t_load = Instant::now();
    let idx = RrnaIndex::load(&idx_path).map_err(|e| e.to_string())?;
    let load_s = t_load.elapsed().as_secs_f64();
    let stats = run_filter(&idx, &cfg).map_err(|e| e.to_string())?;
    eprintln!(
        "[rrna-sort-rs filter] reads={} rrna={} ({:.2}%) other={} load={:.2}s filter={:.2}s ({:.1} kReads/s)",
        stats.input_reads,
        stats.rrna_reads,
        stats.rrna_pct(),
        stats.other_reads,
        load_s,
        stats.wall_seconds,
        if stats.wall_seconds > 0.0 {
            (stats.input_reads as f64) / 1000.0 / stats.wall_seconds
        } else {
            0.0
        }
    );
    Ok(())
}

fn cmd_scan(args: &[String]) -> Result<(), String> {
    let mut cfg = ScanConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" | "--in" | "--bin-dir" => {
                cfg.inputs.push(next_arg(args, &mut i, "--in")?);
            }
            "--index" | "-x" => {
                cfg.index_path = Some(PathBuf::from(next_arg(args, &mut i, "--index")?));
            }
            "--kingdom" => {
                let v = next_arg(args, &mut i, "--kingdom")?;
                cfg.kingdom = match v.to_ascii_lowercase().as_str() {
                    "all" => ScanKingdom::All,
                    "bac" | "bacteria" => ScanKingdom::Bac,
                    "arc" | "archaea" => ScanKingdom::Arc,
                    "euk" | "eukaryota" | "eukaryote" => ScanKingdom::Euk,
                    _ => return Err(format!("invalid --kingdom value: {v}")),
                };
            }
            "--no-builtin-5s" => cfg.builtin_5s = false,
            "--builtin-5s" => cfg.builtin_5s = true,
            "--min-completeness" => {
                cfg.min_completeness = next_arg(args, &mut i, "--min-completeness")?
                    .parse()
                    .map_err(|_| "invalid --min-completeness value".to_string())?;
            }
            "--evalue" | "-E" => {
                cfg.max_evalue = next_arg(args, &mut i, "--evalue")?
                    .parse()
                    .map_err(|_| "invalid --evalue value".to_string())?;
            }
            "--gff" | "-o" => {
                cfg.gff_out = Some(PathBuf::from(next_arg(args, &mut i, "--gff")?));
            }
            "--summary" => {
                cfg.summary_out = Some(PathBuf::from(next_arg(args, &mut i, "--summary")?));
            }
            "--summary-json" => {
                cfg.summary_json_out =
                    Some(PathBuf::from(next_arg(args, &mut i, "--summary-json")?));
            }
            "--outseq" => {
                cfg.outseq = Some(PathBuf::from(next_arg(args, &mut i, "--outseq")?));
            }
            "--genes-tsv" => {
                cfg.genes_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--genes-tsv")?));
            }
            "--contigs-tsv" => {
                cfg.contigs_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--contigs-tsv")?));
            }
            "-t" | "--threads" => {
                cfg.threads = next_arg(args, &mut i, "--threads")?
                    .parse()
                    .map_err(|_| "invalid --threads value".to_string())?;
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other if !other.starts_with('-') => cfg.inputs.push(other.to_string()),
            other => return Err(format!("unknown scan option: {other}")),
        }
        i += 1;
    }

    if cfg.inputs.is_empty() {
        return Err("scan requires at least one FASTA file or directory".to_string());
    }

    let report = run_scan(&cfg).map_err(|e| e.to_string())?;
    eprintln!(
        "[rrna-sort-rs scan] mags={} calls={} wall={:.3}s",
        report.summaries.len(),
        report.calls.len(),
        report.wall_seconds
    );
    Ok(())
}

fn cmd_info(args: &[String]) -> Result<(), String> {
    let mut index_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--index" | "-x" => {
                index_path = Some(PathBuf::from(next_arg(args, &mut i, "--index")?));
            }
            other if !other.starts_with('-') => index_path = Some(PathBuf::from(other)),
            other => return Err(format!("unknown info option: {other}")),
        }
        i += 1;
    }
    let p = index_path.ok_or_else(|| "info requires --index <INDEX.rrnaidx>".to_string())?;
    let idx = RrnaIndex::load(&p).map_err(|e| e.to_string())?;
    println!("index: {}", p.display());
    println!("k: {}  window: {}  spaced: {}  max_occ: {}  store_seqs: {}", idx.k, idx.window, idx.spaced, idx.max_occ, idx.store_seqs);
    println!("sequences: {}  unique_seeds: {}  slots: {}  postings: {}  tax_nodes: {}", idx.seqs.len(), idx.n_keys, idx.slots.len(), idx.postings.len(), idx.taxonomy.nodes.len());
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }
    let res = match args[1].as_str() {
        "index" => cmd_index(&args[2..]),
        "filter" => cmd_filter(&args[2..]),
        "scan" => cmd_scan(&args[2..]),
        "info" => cmd_info(&args[2..]),
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("rrna-sort-rs 0.1.0");
            Ok(())
        }
        other => Err(format!("unknown subcommand: {other}")),
    };
    if let Err(e) = res {
        eprintln!("[ERROR] {e}");
        process::exit(1);
    }
}
