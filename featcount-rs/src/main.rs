use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use featcount_rs::annotation::{load_annotation, AnnotationConfig};
use featcount_rs::count::{
    compute_normalizations, count_bams, write_count_outputs, CountConfig, StrandMode,
};
use featcount_rs::depths::{compute_gene_depths, write_gene_depths, GeneDepthConfig};

fn print_usage() {
    eprintln!(
        "\
featcount-rs {} — Zero-dependency pure-Rust BAM/SAM feature quantification & per-gene depth tool

USAGE:
  featcount-rs count [OPTIONS] -a <GFF3|GTF|SAF[.gz]> -o <OUT.tsv> [--bams] <BAM/SAM>...
  featcount-rs gene-depths [OPTIONS] -a <GFF3|GTF|SAF[.gz]> -o <OUT.tsv> [--bams] <BAM/SAM>...

SUBCOMMANDS:
  count        Quantify reads/fragments per gene (featureCounts matrix + .summary + TPM/RPKM/CPM)
  gene-depths  Compute exact per-gene mean depth, covered breadth, and read counts across BAMs

COMMON OPTIONS:
  -a, --annotation <FILE>     GFF3, GTF, or SAF annotation file (plain or .gz)
  -o, --output <FILE>         Output TSV path
      --bams <FILE>...        One or more BAM/SAM input files (also accepted positionally)
      --samples <CSV>         Comma-separated sample names matching input BAM order
  -t, --feature-type <CSV>    Feature type(s) to extract (count default: CDS,rRNA,tRNA,tmRNA,ncRNA;
                              gene-depths default: CDS; use '*' or 'all' for all types)
  -g, --attr-id <KEY>         Attribute ID key (default: locus_tag; falls back to ID/gene_id)
  -Q, --min-mapq <INT>        Minimum MAPQ threshold [default: 0]
  -T, --threads <INT>         Worker thread count [default: 2]
  -h, --help                  Show help message
  -V, --version               Show version

COUNT OPTIONS:
  -p, --paired                Count paired-end fragments instead of individual reads
      --count-read-pairs      Alias for --paired
  -s, --strand <0|1|2>        0=unstranded, 1=forward-stranded, 2=reverse-stranded [default: 0]
      --min-overlap <INT>     Minimum overlapping bases to assign a read/fragment [default: 1]
  -M, --multi-mapping         Count multi-mapping alignments (NH > 1 or secondary)
  -O, --multi-overlap         Allow reads overlapping multiple features to be assigned to all
      --largest-overlap       Assign multi-overlapping reads to the feature with largest overlap
      --fraction              Assign fractional counts (1/NH and/or 1/K for multi-hit reads)
      --primary               Ignore secondary alignments (0x100)
  -B, --require-both-ends     Require both ends mapped (and >= min-mapq) in paired-end mode
  -C, --ignore-chimeric       Do not count chimeric pairs mapped to different contigs
      --min-aligned-frac <F>  Drop reads with soft-clipped fraction > (1 - F) [default: 0.0]
      --tpm-norm-type <TYPE>  Compute TPM denominator only over features of this type (e.g. CDS)
      --contig-counts <FILE>  Also emit contig-level read/fragment counts in the same pass

GENE-DEPTHS OPTIONS:
  -j, --skip-del              Exclude deletions (D) and ref skips (N) from depth (samtools bedcov -j)
      --exclude-flags <HEX>   SAM flag mask to exclude [default: 0x704]
      --min-depth <INT>       Minimum depth to count a base as covered for breadth [default: 1]
      --compat-danaseq        Emit exact 5-column danaSeq format (locus_tag..mean_depth)",
        env!("CARGO_PKG_VERSION")
    );
}

fn next_val(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn parse_u16_radix(s: &str) -> Result<u16, String> {
    if let Some(hex) = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        u16::from_str_radix(hex, 16).map_err(|_| format!("invalid hex flag: {}", s))
    } else {
        s.parse::<u16>()
            .map_err(|_| format!("invalid integer flag: {}", s))
    }
}

fn run_count(args: &[String]) -> Result<(), String> {
    let mut annot_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut contig_counts_path: Option<PathBuf> = None;
    let mut bam_paths: Vec<PathBuf> = Vec::new();
    let mut sample_names: Option<Vec<String>> = None;
    let mut feature_types = "CDS,rRNA,tRNA,tmRNA,ncRNA".to_string();
    let mut attr_id = "locus_tag".to_string();
    let mut cfg = CountConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-a" | "--annotation" => {
                annot_path = Some(PathBuf::from(next_val(args, &mut i, a)?));
            }
            "-o" | "--output" => {
                out_path = Some(PathBuf::from(next_val(args, &mut i, a)?));
            }
            "--bams" => {
                i += 1;
                while i < args.len() && !args[i].starts_with('-') {
                    bam_paths.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                continue;
            }
            "--samples" => {
                let csv = next_val(args, &mut i, a)?;
                sample_names = Some(csv.split(',').map(|s| s.trim().to_string()).collect());
            }
            "-t" | "--feature-type" => {
                feature_types = next_val(args, &mut i, a)?;
            }
            "-g" | "--attr-id" => {
                attr_id = next_val(args, &mut i, a)?;
            }
            "-p" | "--paired" | "--count-read-pairs" => {
                cfg.paired = true;
            }
            "-s" | "--strand" => {
                let v: u8 = next_val(args, &mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --strand value (expected 0, 1, or 2)".to_string())?;
                cfg.strand_mode = StrandMode::from_u8(v)
                    .ok_or_else(|| format!("invalid --strand {}: expected 0, 1, or 2", v))?;
            }
            "--min-overlap" => {
                cfg.min_overlap = next_val(args, &mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-overlap value".to_string())?;
            }
            "-Q" | "--min-mapq" => {
                cfg.min_mapq = next_val(args, &mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-mapq value".to_string())?;
            }
            "-M" | "--multi-mapping" => {
                cfg.count_multi_mapping = true;
            }
            "-O" | "--multi-overlap" => {
                cfg.allow_multi_overlap = true;
            }
            "--largest-overlap" => {
                cfg.largest_overlap = true;
            }
            "--fraction" => {
                cfg.fraction = true;
            }
            "--primary" => {
                cfg.primary_only = true;
            }
            "-B" | "--require-both-ends" => {
                cfg.require_both_ends = true;
            }
            "-C" | "--ignore-chimeric" => {
                cfg.ignore_chimeric = true;
            }
            "--min-aligned-frac" => {
                cfg.min_aligned_frac = next_val(args, &mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-aligned-frac value".to_string())?;
            }
            "--tpm-norm-type" => {
                cfg.tpm_norm_type = Some(next_val(args, &mut i, a)?);
            }
            "--contig-counts" => {
                contig_counts_path = Some(PathBuf::from(next_val(args, &mut i, a)?));
            }
            "-T" | "--threads" => {
                cfg.threads = next_val(args, &mut i, a)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads value".to_string())?
                    .max(1);
            }
            _ if !a.starts_with('-') => {
                bam_paths.push(PathBuf::from(a));
            }
            _ => return Err(format!("unknown option for count: {}", a)),
        }
        i += 1;
    }

    let annot_path = annot_path.ok_or_else(|| "missing required -a/--annotation".to_string())?;
    let out_path = out_path.ok_or_else(|| "missing required -o/--output".to_string())?;
    if bam_paths.is_empty() {
        return Err("at least one BAM/SAM input is required".to_string());
    }

    let t0 = Instant::now();
    let ann_cfg = AnnotationConfig::for_count(&feature_types, &attr_id);
    let ann = load_annotation(&annot_path, &ann_cfg)
        .map_err(|e| format!("failed to load annotation {:?}: {}", annot_path, e))?;
    let t_ann = t0.elapsed().as_secs_f64();

    let emit_contigs = contig_counts_path.is_some();
    let results = count_bams(
        &ann,
        &bam_paths,
        sample_names.as_deref(),
        &cfg,
        emit_contigs,
    )
    .map_err(|e| format!("quantification failed: {}", e))?;

    let norms = compute_normalizations(&ann, &results, cfg.tpm_norm_type.as_deref());
    let fractional = cfg.fraction && (cfg.count_multi_mapping || cfg.allow_multi_overlap);
    write_count_outputs(
        &out_path,
        &ann,
        &results,
        &norms,
        fractional,
        contig_counts_path.as_deref(),
    )
    .map_err(|e| format!("failed to write outputs: {}", e))?;

    let total_assigned: u64 = results.iter().map(|r| r.summary.assigned).sum();
    eprintln!(
        "[featcount-rs] count: {} genes across {} contigs (ann {:.2}s), {} BAM(s), {} assigned ({:.2}s total)",
        ann.genes.len(),
        ann.contig_names.len(),
        t_ann,
        results.len(),
        total_assigned,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn run_gene_depths(args: &[String]) -> Result<(), String> {
    let mut annot_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut bam_paths: Vec<PathBuf> = Vec::new();
    let mut sample_names: Option<Vec<String>> = None;
    let mut feature_types = "CDS".to_string();
    let mut attr_id = "locus_tag".to_string();
    let mut cfg = GeneDepthConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-a" | "--annotation" => {
                annot_path = Some(PathBuf::from(next_val(args, &mut i, a)?));
            }
            "-o" | "--output" => {
                out_path = Some(PathBuf::from(next_val(args, &mut i, a)?));
            }
            "--bams" => {
                i += 1;
                while i < args.len() && !args[i].starts_with('-') {
                    bam_paths.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                continue;
            }
            "--samples" => {
                let csv = next_val(args, &mut i, a)?;
                sample_names = Some(csv.split(',').map(|s| s.trim().to_string()).collect());
            }
            "-t" | "--feature-type" => {
                feature_types = next_val(args, &mut i, a)?;
            }
            "-g" | "--attr-id" => {
                attr_id = next_val(args, &mut i, a)?;
            }
            "-Q" | "--min-mapq" => {
                cfg.min_mapq = next_val(args, &mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-mapq value".to_string())?;
            }
            "-j" | "--skip-del" => {
                cfg.skip_del = true;
            }
            "--exclude-flags" => {
                cfg.exclude_flags = parse_u16_radix(&next_val(args, &mut i, a)?)?;
            }
            "--min-depth" => {
                cfg.min_depth = next_val(args, &mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-depth value".to_string())?;
            }
            "--compat-danaseq" => {
                cfg.compat_danaseq = true;
            }
            "-T" | "--threads" => {
                cfg.threads = next_val(args, &mut i, a)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads value".to_string())?
                    .max(1);
            }
            _ if !a.starts_with('-') => {
                bam_paths.push(PathBuf::from(a));
            }
            _ => return Err(format!("unknown option for gene-depths: {}", a)),
        }
        i += 1;
    }

    let annot_path = annot_path.ok_or_else(|| "missing required -a/--annotation".to_string())?;
    let out_path = out_path.ok_or_else(|| "missing required -o/--output".to_string())?;
    if bam_paths.is_empty() {
        return Err("at least one BAM/SAM input is required".to_string());
    }

    let t0 = Instant::now();
    let ann_cfg = AnnotationConfig::for_gene_depths(&feature_types, &attr_id);
    let ann = load_annotation(&annot_path, &ann_cfg)
        .map_err(|e| format!("failed to load annotation {:?}: {}", annot_path, e))?;
    let t_ann = t0.elapsed().as_secs_f64();

    let results = compute_gene_depths(&ann, &bam_paths, sample_names.as_deref(), &cfg)
        .map_err(|e| format!("gene depth calculation failed: {}", e))?;
    write_gene_depths(&out_path, &ann, &results, cfg.compat_danaseq)
        .map_err(|e| format!("failed to write gene depths: {}", e))?;

    eprintln!(
        "[featcount-rs] gene-depths: {} genes across {} contigs (ann {:.2}s), {} BAM(s) ({:.2}s total)",
        ann.genes.len(),
        ann.contig_names.len(),
        t_ann,
        results.len(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    let res = match args[1].as_str() {
        "count" => run_count(&args[2..]),
        "gene-depths" => run_gene_depths(&args[2..]),
        "-h" | "--help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("featcount-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        other => Err(format!(
            "unknown subcommand '{}'; expected 'count' or 'gene-depths'",
            other
        )),
    };

    if let Err(msg) = res {
        eprintln!("[featcount-rs] ERROR: {}", msg);
        process::exit(1);
    }
}
