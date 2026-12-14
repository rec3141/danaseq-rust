//! CLI entry point for `diffexpr-rs`: differential gene expression (`de`) and
//! exact Fisher's exact pathway enrichment (`enrich`).

use diffexpr_rs::de::{run_de, DeConfig, DeMethod};
use diffexpr_rs::enrich::{run_enrich, EnrichConfig, UniverseMode};
use std::env;
use std::process;

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_root_help() {
    eprintln!(
        "diffexpr-rs {VERSION} — Zero-dependency pure-Rust differential expression & pathway enrichment engine

USAGE:
    diffexpr-rs <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    de        Differential gene expression (DESeq2 median-of-ratios + NB QL Empirical Bayes / limma-voom)
    enrich    Exact Fisher's exact / hypergeometric over-representation enrichment (UP & DOWN)

Run `diffexpr-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

fn print_de_help() {
    eprintln!(
        "diffexpr-rs de — Differential gene expression with DESeq2 normalization & Empirical Bayes moderation

USAGE:
    diffexpr-rs de --counts <counts.tsv[.gz]> --metadata <samples.tsv> --contrast <treat:control> -o <de_results.tsv> [OPTIONS]

REQUIRED:
    --counts <PATH>         Count matrix (featcount-rs / featureCounts or generic gene_id\\ts1\\ts2...)
    --metadata <PATH>       Sample metadata TSV (sample\\tcondition[\\tbatch])
    --contrast <T:C>        Contrast specification as treat:control
    -o, --output <PATH>     Output DE results TSV (auto-gzipped if ending in .gz)

OPTIONS:
    --min-count <FLOAT>     Minimum total raw count across samples to test [default: 10]
    --alpha <FLOAT>         Adjusted p-value (BH-FDR) threshold for UP/DOWN [default: 0.05]
    --lfc-thresh <FLOAT>    Absolute log2FoldChange threshold for UP/DOWN [default: 1.0]
    --method <STR>          Statistical model: nb-ql | voom [default: nb-ql]
    --summary <PATH>        Optional JSON run summary output
    --bins <PATH>           Optional contig2bin TSV (contig\\tbin) for per-MAG activity rollup
    --gff <PATH>            Optional GFF3 annotation mapping gene IDs to contigs for MAG rollup
    --mag-output <PATH>     Output path for per-MAG rollup TSV [default: <output>.mag_rollup.tsv]
    -t, --threads <INT>     Worker threads [default: 2]
    -h, --help              Show this help message"
    );
}

fn print_enrich_help() {
    eprintln!(
        "diffexpr-rs enrich — Exact Fisher's exact over-representation enrichment (UP & DOWN)

USAGE:
    diffexpr-rs enrich --de <de_results.tsv> --terms <terms.tsv> -o <enrichment.tsv> [OPTIONS]

REQUIRED:
    --de <PATH>             DE results TSV from `diffexpr-rs de`
    --terms <PATH>          Gene-to-term table (2/3-col TSV or keggpath-rs merge Unified/Danaseq TSV)
    -o, --output <PATH>     Output enrichment TSV (auto-gzipped if ending in .gz)

OPTIONS:
    --term-names <PATH>     Optional term_id\\tterm_name lookup TSV
    --gene-col <NAME|IDX>   Column name or 0-based index for gene IDs in --terms [default: auto]
    --term-col <NAME|IDX>   Column name or 0-based index for term IDs in --terms [default: auto]
    --name-col <NAME|IDX>   Column name or 0-based index for term names in --terms [default: auto]
    --alpha <FLOAT>         Reclassify DE genes using padj <= alpha (instead of status column)
    --lfc-thresh <FLOAT>    Reclassify DE genes using |log2FoldChange| >= thresh
    --enrich-alpha <FLOAT>  Enrichment BH-FDR threshold for summary counts [default: 0.05]
    --min-term-size <INT>   Minimum universe genes annotated to a term [default: 2]
    --max-term-size <INT>   Maximum universe genes annotated to a term [default: 50000]
    --min-overlap <INT>     Minimum DE overlap genes to emit a row [default: 1]
    --universe <STR>        Background universe: annotated | tested [default: annotated]
    --summary <PATH>        Optional JSON run summary output
    -t, --threads <INT>     Worker threads [default: 2]
    -h, --help              Show this help message"
    );
}

fn next_val(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    if *i + 1 >= args.len() {
        return Err(format!("Missing value for {flag}"));
    }
    *i += 1;
    Ok(args[*i].clone())
}

fn parse_f64_arg(val: &str, flag: &str) -> Result<f64, String> {
    val.parse::<f64>()
        .map_err(|_| format!("Invalid float '{val}' for {flag}"))
}

fn parse_usize_arg(val: &str, flag: &str) -> Result<usize, String> {
    val.parse::<usize>()
        .map_err(|_| format!("Invalid integer '{val}' for {flag}"))
}

fn parse_de_cli(args: &[String]) -> Result<(), String> {
    let mut counts_path: Option<String> = None;
    let mut metadata_path: Option<String> = None;
    let mut contrast: Option<String> = None;
    let mut output_path: Option<String> = None;
    let mut summary_path: Option<String> = None;
    let mut bins_path: Option<String> = None;
    let mut gff_path: Option<String> = None;
    let mut mag_output_path: Option<String> = None;
    let mut min_count = 10.0_f64;
    let mut alpha = 0.05_f64;
    let mut lfc_thresh = 1.0_f64;
    let mut threads = 2usize;
    let mut method = DeMethod::NbQl;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_de_help();
                return Ok(());
            }
            "--counts" | "-c" => counts_path = Some(next_val(args, &mut i, a)?),
            "--metadata" | "-m" => metadata_path = Some(next_val(args, &mut i, a)?),
            "--contrast" => contrast = Some(next_val(args, &mut i, a)?),
            "-o" | "--output" => output_path = Some(next_val(args, &mut i, a)?),
            "--summary" => summary_path = Some(next_val(args, &mut i, a)?),
            "--bins" => bins_path = Some(next_val(args, &mut i, a)?),
            "--gff" => gff_path = Some(next_val(args, &mut i, a)?),
            "--mag-output" => mag_output_path = Some(next_val(args, &mut i, a)?),
            "--min-count" => min_count = parse_f64_arg(&next_val(args, &mut i, a)?, a)?,
            "--alpha" => alpha = parse_f64_arg(&next_val(args, &mut i, a)?, a)?,
            "--lfc-thresh" => lfc_thresh = parse_f64_arg(&next_val(args, &mut i, a)?, a)?,
            "-t" | "--threads" => threads = parse_usize_arg(&next_val(args, &mut i, a)?, a)?.max(1),
            "--method" => {
                let m = next_val(args, &mut i, a)?;
                method = match m.to_ascii_lowercase().as_str() {
                    "nb-ql" | "nb" | "nb-wald" | "deseq2" => DeMethod::NbQl,
                    "voom" | "limma-voom" | "limma" => DeMethod::Voom,
                    _ => return Err(format!("Unknown --method '{m}'; expected nb-ql or voom")),
                };
            }
            _ => return Err(format!("Unknown argument for `de`: {a}")),
        }
        i += 1;
    }

    let cfg = DeConfig {
        counts_path: counts_path.ok_or("Missing required argument --counts")?,
        metadata_path: metadata_path.ok_or("Missing required argument --metadata")?,
        contrast: contrast.ok_or("Missing required argument --contrast <treat:control>")?,
        output_path: output_path.ok_or("Missing required argument -o / --output")?,
        summary_path,
        bins_path,
        gff_path,
        mag_output_path,
        min_count,
        alpha,
        lfc_thresh,
        threads,
        method,
    };

    run_de(&cfg).map(|_| ())
}

fn parse_enrich_cli(args: &[String]) -> Result<(), String> {
    let mut de_path: Option<String> = None;
    let mut terms_path: Option<String> = None;
    let mut term_names_path: Option<String> = None;
    let mut output_path: Option<String> = None;
    let mut summary_path: Option<String> = None;
    let mut gene_col: Option<String> = None;
    let mut term_col: Option<String> = None;
    let mut name_col: Option<String> = None;
    let mut alpha_override: Option<f64> = None;
    let mut lfc_override: Option<f64> = None;
    let mut enrich_alpha = 0.05_f64;
    let mut min_term_size = 2usize;
    let mut max_term_size = 50000usize;
    let mut min_overlap = 1usize;
    let mut universe_mode = UniverseMode::Annotated;
    let mut threads = 2usize;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_enrich_help();
                return Ok(());
            }
            "--de" | "-d" => de_path = Some(next_val(args, &mut i, a)?),
            "--terms" => terms_path = Some(next_val(args, &mut i, a)?),
            "--term-names" => term_names_path = Some(next_val(args, &mut i, a)?),
            "-o" | "--output" => output_path = Some(next_val(args, &mut i, a)?),
            "--summary" => summary_path = Some(next_val(args, &mut i, a)?),
            "--gene-col" => gene_col = Some(next_val(args, &mut i, a)?),
            "--term-col" => term_col = Some(next_val(args, &mut i, a)?),
            "--name-col" => name_col = Some(next_val(args, &mut i, a)?),
            "--alpha" => alpha_override = Some(parse_f64_arg(&next_val(args, &mut i, a)?, a)?),
            "--lfc-thresh" => lfc_override = Some(parse_f64_arg(&next_val(args, &mut i, a)?, a)?),
            "--enrich-alpha" => enrich_alpha = parse_f64_arg(&next_val(args, &mut i, a)?, a)?,
            "--min-term-size" => min_term_size = parse_usize_arg(&next_val(args, &mut i, a)?, a)?,
            "--max-term-size" => max_term_size = parse_usize_arg(&next_val(args, &mut i, a)?, a)?,
            "--min-overlap" => min_overlap = parse_usize_arg(&next_val(args, &mut i, a)?, a)?,
            "--universe" => {
                let u = next_val(args, &mut i, a)?;
                universe_mode = match u.to_ascii_lowercase().as_str() {
                    "annotated" => UniverseMode::Annotated,
                    "tested" => UniverseMode::Tested,
                    _ => return Err(format!("Unknown --universe '{u}'; expected annotated or tested")),
                };
            }
            "-t" | "--threads" => threads = parse_usize_arg(&next_val(args, &mut i, a)?, a)?.max(1),
            _ => return Err(format!("Unknown argument for `enrich`: {a}")),
        }
        i += 1;
    }

    let cfg = EnrichConfig {
        de_path: de_path.ok_or("Missing required argument --de")?,
        terms_path: terms_path.ok_or("Missing required argument --terms")?,
        term_names_path,
        output_path: output_path.ok_or("Missing required argument -o / --output")?,
        summary_path,
        gene_col,
        term_col,
        name_col,
        alpha_override,
        lfc_override,
        enrich_alpha,
        min_term_size,
        max_term_size,
        min_overlap,
        universe_mode,
        threads,
    };

    run_enrich(&cfg).map(|_| ())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_root_help();
        process::exit(1);
    }

    let res = match args[0].as_str() {
        "-h" | "--help" => {
            print_root_help();
            Ok(())
        }
        "-V" | "--version" => {
            println!("diffexpr-rs {VERSION}");
            Ok(())
        }
        "de" => parse_de_cli(&args[1..]),
        "enrich" => parse_enrich_cli(&args[1..]),
        other => Err(format!(
            "Unknown subcommand '{other}'; expected 'de' or 'enrich'"
        )),
    };

    if let Err(err) = res {
        eprintln!("[ERROR] {err}");
        process::exit(1);
    }
}
