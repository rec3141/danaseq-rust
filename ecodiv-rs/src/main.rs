//! `ecodiv-rs` CLI: zero-dependency pure-Rust metagenomic community ecology & diversity engine.

use std::env;
use std::io;
use std::path::PathBuf;
use std::process;

use ecodiv_rs::alpha::{compute_alpha_table, write_alpha_json, write_alpha_tsv};
use ecodiv_rs::beta::{
    compute_beta_matrix, summarize_beta, write_beta_json, BetaConfig, BetaMetric, ZeroMethod,
};
use ecodiv_rs::indicator::{run_indicator, write_indicator_json, write_indicator_tsv};
use ecodiv_rs::io::{
    CountTable, DistanceMatrix, KrakenCountMode, MetadataTable, TableLoadOptions,
};
use ecodiv_rs::pcoa::{
    compute_biplot_loadings, run_pcoa, write_pcoa_biplot_tsv, write_pcoa_coords_tsv,
    write_pcoa_json, PcoaCorrection,
};
use ecodiv_rs::permanova::{
    run_permanova, write_permanova_json, write_permanova_tsv, BetadisperCenter,
};
use ecodiv_rs::rarefy::{
    run_rarefy, write_rarefaction_curves_tsv, write_rarefy_json, DepthSpec, SubsampleMethod,
};
use ecodiv_rs::svg::{write_pcoa_svg, write_rarefaction_svg};

const VERSION: &str = "0.1.0";

fn print_main_help() {
    eprintln!(
        "ecodiv-rs {VERSION} — Pure-Rust metagenomic community ecology & diversity engine

USAGE:
  ecodiv-rs <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
  alpha       Sample alpha-diversity suite (S, N, Shannon, Simpson, Pielou, Chao1+CI, ACE, Fisher, Berger-Parker, Good's)
  rarefy      Exact Hurlbert (1971) rarefaction curves, seeded subsampling, and inline SVG plot
  beta        Pairwise beta-diversity matrices (Bray-Curtis, Jaccard, Ruzicka, Aitchison, JSD, Hellinger, Cosine, Morisita-Horn)
  pcoa        Principal Coordinates Analysis (Lingoes/Cailliez aware) + biplot loadings + inline SVG scatter plot
  permanova   Exact Anderson (2001) PERMANOVA (with --strata) + Anderson (2006) betadisper homogeneity test
  indicator   Dufrene-Legendre IndVal + CLR Kruskal-Wallis/Mann-Whitney U differential abundance with BH-FDR

GLOBAL INPUT OPTIONS (supported across subcommands):
  -i, --input <FILE>            Taxon x sample TSV/CSV (plain or .gz; supports CoverM & generic tables)
  --kraken-dir <DIR>            Directory of Kraken2/taxkmer-rs .report files (flat or nested barcode subdirs)
  --rank <S|G|F|P|C|O|D|K|ALL>  Taxonomic rank for --kraken-dir [default: S]
  --kraken-count <clade|direct> Kraken2 count column [default: clade]
  --transpose                   Input table has samples as rows and taxa as columns
  --coverm-metric <SUFFIX>      Filter CoverM multi-metric columns by suffix (e.g. 'Mean')
  --drop-unmapped               Drop 'unmapped' row when loading abundance tables
  --export-matrix <TSV>         Write parsed taxon x sample matrix to TSV
  -t, --threads <N>             Worker thread count [default: 1]

Run `ecodiv-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

#[derive(Default)]
struct InputArgs {
    input: Option<PathBuf>,
    kraken_dir: Option<PathBuf>,
    rank: String,
    kraken_count: Option<KrakenCountMode>,
    opts: TableLoadOptions,
    export_matrix: Option<PathBuf>,
    threads: usize,
}

impl InputArgs {
    fn new() -> Self {
        Self {
            input: None,
            kraken_dir: None,
            rank: "S".to_string(),
            kraken_count: Some(KrakenCountMode::Clade),
            opts: TableLoadOptions::default(),
            export_matrix: None,
            threads: 1,
        }
    }

    fn try_consume(&mut self, args: &[String], i: &mut usize) -> Result<bool, String> {
        let arg = args[*i].as_str();
        match arg {
            "-i" | "--input" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --input")?;
                self.input = Some(PathBuf::from(v));
                Ok(true)
            }
            "--kraken-dir" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --kraken-dir")?;
                self.kraken_dir = Some(PathBuf::from(v));
                Ok(true)
            }
            "--rank" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --rank")?;
                self.rank = v.clone();
                Ok(true)
            }
            "--kraken-count" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --kraken-count")?;
                self.kraken_count = Some(match v.to_ascii_lowercase().as_str() {
                    "clade" => KrakenCountMode::Clade,
                    "direct" => KrakenCountMode::Direct,
                    _ => return Err(format!("invalid --kraken-count '{v}' (expected clade|direct)")),
                });
                Ok(true)
            }
            "--transpose" => {
                self.opts.transpose = true;
                Ok(true)
            }
            "--sep" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --sep")?;
                self.opts.separator = Some(match v.as_str() {
                    "tab" | "\\t" => '\t',
                    "comma" | "," => ',',
                    s if s.chars().count() == 1 => s.chars().next().unwrap(),
                    _ => return Err(format!("invalid --sep '{v}'")),
                });
                Ok(true)
            }
            "--coverm-metric" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --coverm-metric")?;
                self.opts.coverm_metric = Some(v.clone());
                Ok(true)
            }
            "--drop-unmapped" => {
                self.opts.drop_unmapped = true;
                Ok(true)
            }
            "--export-matrix" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --export-matrix")?;
                self.export_matrix = Some(PathBuf::from(v));
                Ok(true)
            }
            "-t" | "--threads" => {
                *i += 1;
                let v = args.get(*i).ok_or("missing value for --threads")?;
                self.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{v}'"))?
                    .max(1);
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    fn has_table_source(&self) -> bool {
        self.input.is_some() || self.kraken_dir.is_some()
    }

    fn load_table(&self) -> io::Result<CountTable> {
        let table = if let Some(ref kdir) = self.kraken_dir {
            CountTable::from_kraken_dir_parallel(
                kdir,
                &self.rank,
                self.kraken_count.unwrap_or(KrakenCountMode::Clade),
                self.threads,
            )?
        } else if let Some(ref inp) = self.input {
            CountTable::from_delimited(inp, &self.opts)?
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "provide either --input <file> or --kraken-dir <dir>",
            ));
        };
        if let Some(ref exp) = self.export_matrix {
            table.write_tsv(exp, false)?;
        }
        Ok(table)
    }
}

fn cmd_alpha(args: &[String]) -> Result<(), String> {
    let mut inp = InputArgs::new();
    let mut out: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "-h" || a == "--help" {
            eprintln!(
                "ecodiv-rs alpha — Sample alpha-diversity suite

USAGE:
  ecodiv-rs alpha (-i <TABLE> | --kraken-dir <DIR> [--rank S]) -o <ALPHA.TSV> [--json <SUMMARY.JSON>] [-t <N>]"
            );
            return Ok(());
        }
        if inp.try_consume(args, &mut i)? {
            i += 1;
            continue;
        }
        match a {
            "-o" | "--out" => {
                i += 1;
                out = Some(PathBuf::from(args.get(i).ok_or("missing value for --out")?));
            }
            "--json" => {
                i += 1;
                json_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --json")?,
                ));
            }
            other => return Err(format!("unknown option for alpha: {other}")),
        }
        i += 1;
    }

    let table = inp.load_table().map_err(|e| e.to_string())?;
    let results = compute_alpha_table(&table, inp.threads);
    let non_int_samples = results.iter().filter(|r| !r.is_integer_counts).count();
    if non_int_samples > 0 {
        eprintln!(
            "[ecodiv-rs] warning: {non_int_samples}/{} sample(s) contain non-integer abundances; count-only estimators (chao1, ace, fisher_alpha, goods_coverage) reported as NA",
            results.len()
        );
    }

    if let Some(ref p) = out {
        write_alpha_tsv(p, &results).map_err(|e| e.to_string())?;
    } else {
        println!("sample\tobserved_richness\ttotal_counts\tshannon_ln\tshannon_log2\teffective_species\tsimpson_1_minus_d\tinv_simpson\tpielou_evenness\tchao1\tchao1_var\tchao1_ci_low\tchao1_ci_high\tace\tfisher_alpha\tberger_parker\tgoods_coverage\tf1\tf2");
        for r in &results {
            println!(
                "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}",
                r.sample,
                r.observed_richness,
                r.total_counts,
                r.shannon_ln,
                r.shannon_log2,
                r.effective_species,
                r.simpson_1_minus_d,
                r.inv_simpson,
                ecodiv_rs::io::tsv_opt_f64(r.pielou_evenness),
                ecodiv_rs::io::tsv_opt_f64(r.chao1),
                ecodiv_rs::io::tsv_opt_f64(r.chao1_var),
                ecodiv_rs::io::tsv_opt_f64(r.chao1_ci_low),
                ecodiv_rs::io::tsv_opt_f64(r.chao1_ci_high),
                ecodiv_rs::io::tsv_opt_f64(r.ace),
                ecodiv_rs::io::tsv_opt_f64(r.fisher_alpha),
                r.berger_parker,
                ecodiv_rs::io::tsv_opt_f64(r.goods_coverage),
                r.singletons_f1,
                r.doubletons_f2
            );
        }
    }
    if let Some(ref jp) = json_out {
        write_alpha_json(jp, &results, table.n_taxa()).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn cmd_rarefy(args: &[String]) -> Result<(), String> {
    let mut inp = InputArgs::new();
    let mut out: Option<PathBuf> = None;
    let mut rarefied_out: Option<PathBuf> = None;
    let mut svg_out: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;
    let mut depth_spec: Option<DepthSpec> = None;
    let mut steps: usize = 25;
    let mut method = SubsampleMethod::Hypergeometric;
    let mut seed: u64 = 42;
    let mut count_scale: f64 = 1.0;
    let mut keep_below_depth = false;
    let mut title = "Hurlbert Rarefaction Curves".to_string();

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "-h" || a == "--help" {
            eprintln!(
                "ecodiv-rs rarefy — Exact analytical Hurlbert (1971) rarefaction curves & seeded subsampling

USAGE:
  ecodiv-rs rarefy (-i <TABLE> | --kraken-dir <DIR>) [OPTIONS]

OPTIONS:
  -o, --out <CURVES.TSV>             Write Hurlbert E[S_n] rarefaction curves TSV
  --rarefied-out <RAREFIED.TSV>      Write deterministically subsampled count table TSV
  --depth <N|min>                    Target rarefaction depth ('min' = minimum positive sample total)
  --steps <INT>                      Number of depth grid points per sample [default: 25]
  --method <hypergeom|multinomial>   Subsampling model [default: hypergeom]
  --seed <INT>                       Deterministic PRNG seed [default: 42]
  --count-scale <FLOAT>              Scale factor before integer rounding [default: 1.0]
  --keep-below-depth                 Retain samples with total < depth unchanged
  --svg <CURVES.SVG>                 Write standalone inline SVG rarefaction curves
  --title <STR>                      Plot title for --svg
  --json <SUMMARY.JSON>              Write summary JSON"
            );
            return Ok(());
        }
        if inp.try_consume(args, &mut i)? {
            i += 1;
            continue;
        }
        match a {
            "-o" | "--out" => {
                i += 1;
                out = Some(PathBuf::from(args.get(i).ok_or("missing value for --out")?));
            }
            "--rarefied-out" => {
                i += 1;
                rarefied_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --rarefied-out")?,
                ));
            }
            "--depth" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --depth")?;
                depth_spec = Some(if v.eq_ignore_ascii_case("min") {
                    DepthSpec::Min
                } else {
                    let n = v
                        .parse::<u64>()
                        .map_err(|_| format!("invalid --depth '{v}' (expected integer or 'min')"))?;
                    DepthSpec::Fixed(n)
                });
            }
            "--steps" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --steps")?;
                steps = v.parse::<usize>().map_err(|_| format!("invalid --steps '{v}'"))?;
            }
            "--method" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --method")?;
                method = match v.to_ascii_lowercase().as_str() {
                    "hypergeom" | "hypergeometric" => SubsampleMethod::Hypergeometric,
                    "multinomial" => SubsampleMethod::Multinomial,
                    _ => return Err(format!("invalid --method '{v}' (expected hypergeom|multinomial)")),
                };
            }
            "--seed" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --seed")?;
                seed = v.parse::<u64>().map_err(|_| format!("invalid --seed '{v}'"))?;
            }
            "--count-scale" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --count-scale")?;
                count_scale = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --count-scale '{v}'"))?;
            }
            "--keep-below-depth" => {
                keep_below_depth = true;
            }
            "--svg" => {
                i += 1;
                svg_out = Some(PathBuf::from(args.get(i).ok_or("missing value for --svg")?));
            }
            "--title" => {
                i += 1;
                title = args.get(i).ok_or("missing value for --title")?.clone();
            }
            "--json" => {
                i += 1;
                json_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --json")?,
                ));
            }
            other => return Err(format!("unknown option for rarefy: {other}")),
        }
        i += 1;
    }

    let table = inp.load_table().map_err(|e| e.to_string())?;
    let res = run_rarefy(
        &table,
        steps,
        depth_spec,
        method,
        seed,
        count_scale,
        keep_below_depth,
        inp.threads,
    );

    if let Some(ref p) = out {
        write_rarefaction_curves_tsv(p, &res.curves).map_err(|e| e.to_string())?;
    }
    if let Some(ref rp) = rarefied_out {
        if let Some(ref rtab) = res.rarefied_table {
            rtab.write_tsv(rp, true).map_err(|e| e.to_string())?;
        } else {
            return Err("--rarefied-out requires --depth <N|min>".to_string());
        }
    }
    if let Some(ref sp) = svg_out {
        write_rarefaction_svg(sp, &res.curves, res.resolved_depth, &title)
            .map_err(|e| e.to_string())?;
    }
    if let Some(ref jp) = json_out {
        write_rarefy_json(jp, &res).map_err(|e| e.to_string())?;
    }
    if out.is_none() && rarefied_out.is_none() && svg_out.is_none() && json_out.is_none() {
        println!("sample\tdepth\texpected_richness");
        for c in &res.curves {
            for &(d, e) in &c.points {
                println!("{}\t{}\t{:.6}", c.sample, d, e);
            }
        }
    }
    Ok(())
}

fn cmd_beta(args: &[String]) -> Result<(), String> {
    let mut inp = InputArgs::new();
    let mut metric = BetaMetric::BrayCurtis;
    let mut pseudocount = 0.0_f64;
    let mut zero_method = ZeroMethod::Pseudocount;
    let mut out: Option<PathBuf> = None;
    let mut long_out: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "-h" || a == "--help" {
            eprintln!(
                "ecodiv-rs beta — Pairwise sample beta-diversity distance matrices

USAGE:
  ecodiv-rs beta (-i <TABLE> | --kraken-dir <DIR>) -m <METRIC> -o <DIST.TSV> [OPTIONS]

OPTIONS:
  -m, --metric <NAME>              bray|jaccard|ruzicka|aitchison|jsd|js-div|hellinger|cosine|morisita-horn|euclidean [default: bray]
  --pseudocount <FLOAT>            Pseudocount / replacement delta for Aitchison CLR [default: 0.5 or 1/D^2]
  --zero-method <MODE>             pseudocount|multiplicative [default: pseudocount]
  -o, --out <MATRIX.TSV>           Write square symmetric distance matrix TSV
  --long <PAIRS.TSV>               Write long upper-triangle pairwise TSV
  --json <SUMMARY.JSON>            Write distance summary JSON"
            );
            return Ok(());
        }
        if inp.try_consume(args, &mut i)? {
            i += 1;
            continue;
        }
        match a {
            "-m" | "--metric" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --metric")?;
                metric = BetaMetric::from_str(v)
                    .ok_or_else(|| format!("unknown beta metric '{v}'"))?;
            }
            "--pseudocount" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --pseudocount")?;
                pseudocount = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --pseudocount '{v}'"))?;
            }
            "--zero-method" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --zero-method")?;
                zero_method = ZeroMethod::from_str(v)
                    .ok_or_else(|| format!("invalid --zero-method '{v}'"))?;
            }
            "-o" | "--out" => {
                i += 1;
                out = Some(PathBuf::from(args.get(i).ok_or("missing value for --out")?));
            }
            "--long" => {
                i += 1;
                long_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --long")?,
                ));
            }
            "--json" => {
                i += 1;
                json_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --json")?,
                ));
            }
            other => return Err(format!("unknown option for beta: {other}")),
        }
        i += 1;
    }

    let table = inp.load_table().map_err(|e| e.to_string())?;
    let cfg = BetaConfig {
        metric,
        pseudocount,
        zero_method,
        threads: inp.threads,
    };
    let dist = compute_beta_matrix(&table, &cfg);
    let summary = summarize_beta(&dist, metric, table.n_taxa());

    if let Some(ref p) = out {
        dist.write_square_tsv(p).map_err(|e| e.to_string())?;
    }
    if let Some(ref lp) = long_out {
        dist.write_long_tsv(lp).map_err(|e| e.to_string())?;
    }
    if let Some(ref jp) = json_out {
        write_beta_json(jp, &summary).map_err(|e| e.to_string())?;
    }
    if out.is_none() && long_out.is_none() && json_out.is_none() {
        print!("sample");
        for s in &dist.samples {
            print!("\t{s}");
        }
        println!();
        let n = dist.n();
        for r in 0..n {
            print!("{}", dist.samples[r]);
            for c in 0..n {
                print!("\t{:.8}", dist.get(r, c));
            }
            println!();
        }
    }
    Ok(())
}

fn cmd_pcoa(args: &[String]) -> Result<(), String> {
    let mut inp = InputArgs::new();
    let mut dist_path: Option<PathBuf> = None;
    let mut abund_path: Option<PathBuf> = None;
    let mut metric = BetaMetric::BrayCurtis;
    let mut pseudocount = 0.0_f64;
    let mut zero_method = ZeroMethod::Pseudocount;
    let mut axes: usize = 10;
    let mut correction = PcoaCorrection::None;
    let mut metadata_path: Option<PathBuf> = None;
    let mut sample_col: Option<String> = None;
    let mut group_col: Option<String> = None;
    let mut biplot_top: usize = 0;
    let mut biplot_out: Option<PathBuf> = None;
    let mut out: Option<PathBuf> = None;
    let mut svg_out: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;
    let mut title = "PCoA Ordination".to_string();

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "-h" || a == "--help" {
            eprintln!(
                "ecodiv-rs pcoa — Principal Coordinates Analysis (Classical MDS) & standalone inline SVG

USAGE:
  ecodiv-rs pcoa (--dist <DIST.TSV> | -i <TABLE> | --kraken-dir <DIR>) [OPTIONS]

OPTIONS:
  --dist <DIST.TSV>                Precomputed square distance matrix TSV
  -m, --metric <NAME>              Beta metric when computing from abundance table [default: bray]
  --pseudocount <FLOAT>            Pseudocount for Aitchison CLR [default: 0.5 or 1/D^2]
  --zero-method <MODE>             pseudocount|multiplicative [default: pseudocount]
  --axes <INT>                     Number of PCoA axes to emit [default: 10]
  --correction <none|lingoes|cailliez>  Negative-eigenvalue correction [default: none]
  --metadata <META.TSV>            Sample metadata TSV/CSV for group coloring & 95% ellipses
  --sample-col <COL>               Sample ID column in metadata [default: first column]
  --group-col <COL>                Grouping column in metadata
  --abund <TABLE.TSV>              Abundance table for biplot taxon loadings (when using --dist)
  --biplot-top <INT>               Number of top-loading taxa to compute/plot [default: 0]
  --biplot-out <TSV>               Write biplot taxon loadings TSV
  -o, --out <COORDS.TSV>           Write sample PCoA coordinates TSV
  --svg <PCOA.SVG>                 Write standalone inline SVG PCoA plot
  --title <STR>                    Plot title for --svg
  --json <SUMMARY.JSON>            Write eigenvalues, stress & summary JSON"
            );
            return Ok(());
        }
        if inp.try_consume(args, &mut i)? {
            i += 1;
            continue;
        }
        match a {
            "--dist" => {
                i += 1;
                dist_path = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --dist")?,
                ));
            }
            "--abund" => {
                i += 1;
                abund_path = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --abund")?,
                ));
            }
            "-m" | "--metric" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --metric")?;
                metric = BetaMetric::from_str(v)
                    .ok_or_else(|| format!("unknown beta metric '{v}'"))?;
            }
            "--pseudocount" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --pseudocount")?;
                pseudocount = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --pseudocount '{v}'"))?;
            }
            "--zero-method" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --zero-method")?;
                zero_method = ZeroMethod::from_str(v)
                    .ok_or_else(|| format!("invalid --zero-method '{v}'"))?;
            }
            "--axes" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --axes")?;
                axes = v.parse::<usize>().map_err(|_| format!("invalid --axes '{v}'"))?;
            }
            "--correction" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --correction")?;
                correction = PcoaCorrection::from_str(v)
                    .ok_or_else(|| format!("invalid --correction '{v}' (none|lingoes|cailliez)"))?;
            }
            "--metadata" => {
                i += 1;
                metadata_path = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --metadata")?,
                ));
            }
            "--sample-col" => {
                i += 1;
                sample_col = Some(args.get(i).ok_or("missing value for --sample-col")?.clone());
            }
            "--group-col" => {
                i += 1;
                group_col = Some(args.get(i).ok_or("missing value for --group-col")?.clone());
            }
            "--biplot-top" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --biplot-top")?;
                biplot_top = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --biplot-top '{v}'"))?;
            }
            "--biplot-out" => {
                i += 1;
                biplot_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --biplot-out")?,
                ));
            }
            "-o" | "--out" => {
                i += 1;
                out = Some(PathBuf::from(args.get(i).ok_or("missing value for --out")?));
            }
            "--svg" => {
                i += 1;
                svg_out = Some(PathBuf::from(args.get(i).ok_or("missing value for --svg")?));
            }
            "--title" => {
                i += 1;
                title = args.get(i).ok_or("missing value for --title")?.clone();
            }
            "--json" => {
                i += 1;
                json_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --json")?,
                ));
            }
            other => return Err(format!("unknown option for pcoa: {other}")),
        }
        i += 1;
    }

    let (dist, maybe_table) = if let Some(ref dp) = dist_path {
        let d = DistanceMatrix::from_tsv(dp).map_err(|e| e.to_string())?;
        let t = if let Some(ref ap) = abund_path {
            Some(CountTable::from_delimited(ap, &inp.opts).map_err(|e| e.to_string())?)
        } else if inp.has_table_source() {
            Some(inp.load_table().map_err(|e| e.to_string())?)
        } else {
            None
        };
        (d, t)
    } else if inp.has_table_source() {
        let t = inp.load_table().map_err(|e| e.to_string())?;
        let cfg = BetaConfig {
            metric,
            pseudocount,
            zero_method,
            threads: inp.threads,
        };
        let d = compute_beta_matrix(&t, &cfg);
        (d, Some(t))
    } else {
        return Err("provide --dist <matrix.tsv>, --input <table.tsv>, or --kraken-dir <dir>".to_string());
    };

    let mut res = run_pcoa(&dist, axes, correction);
    if biplot_top > 0 {
        if let Some(ref t) = maybe_table {
            res.biplot_loadings = compute_biplot_loadings(&res, t, biplot_top);
        }
    }

    let groups: Option<Vec<String>> = match (metadata_path, group_col) {
        (Some(ref mp), Some(ref gc)) => {
            let meta = MetadataTable::from_file(mp, sample_col.as_deref())
                .map_err(|e| e.to_string())?;
            Some(
                meta.column_for_samples(gc, &res.samples)
                    .map_err(|e| e.to_string())?,
            )
        }
        (Some(_), None) => return Err("--metadata requires --group-col".to_string()),
        _ => None,
    };

    if let Some(ref p) = out {
        write_pcoa_coords_tsv(p, &res).map_err(|e| e.to_string())?;
    }
    if let Some(ref bp) = biplot_out {
        write_pcoa_biplot_tsv(bp, &res.biplot_loadings).map_err(|e| e.to_string())?;
    }
    if let Some(ref sp) = svg_out {
        write_pcoa_svg(sp, &res, groups.as_deref(), &title).map_err(|e| e.to_string())?;
    }
    if let Some(ref jp) = json_out {
        write_pcoa_json(jp, &res).map_err(|e| e.to_string())?;
    }
    if out.is_none() && svg_out.is_none() && json_out.is_none() {
        print!("sample");
        for a in 0..res.n_axes {
            print!("\tPC{}", a + 1);
        }
        println!();
        for (idx, s) in res.samples.iter().enumerate() {
            print!("{s}");
            for a in 0..res.n_axes {
                print!("\t{:.8}", res.coords[idx * res.n_axes + a]);
            }
            println!();
        }
    }
    Ok(())
}

fn cmd_permanova(args: &[String]) -> Result<(), String> {
    let mut inp = InputArgs::new();
    let mut dist_path: Option<PathBuf> = None;
    let mut metric = BetaMetric::BrayCurtis;
    let mut pseudocount = 0.0_f64;
    let mut zero_method = ZeroMethod::Pseudocount;
    let mut metadata_path: Option<PathBuf> = None;
    let mut sample_col: Option<String> = None;
    let mut group_col: Option<String> = None;
    let mut strata_col: Option<String> = None;
    let mut perms: usize = 9999;
    let mut seed: u64 = 42;
    let mut bd_center = BetadisperCenter::SpatialMedian;
    let mut out: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "-h" || a == "--help" {
            eprintln!(
                "ecodiv-rs permanova — Exact Anderson (2001) PERMANOVA + Anderson (2006) betadisper

USAGE:
  ecodiv-rs permanova (--dist <DIST.TSV> | -i <TABLE> | --kraken-dir <DIR>) --metadata <META.TSV> --group-col <COL> [OPTIONS]

OPTIONS:
  --dist <DIST.TSV>                Precomputed square distance matrix TSV
  -m, --metric <NAME>              Beta metric when computing from abundance table [default: bray]
  --metadata <META.TSV>            Sample metadata TSV/CSV (required)
  --sample-col <COL>               Sample ID column in metadata [default: first column]
  --group-col <COL>                Grouping column in metadata (required)
  --strata <COL>                   Optional blocking/strata column restricting permutations within blocks
  --perms <INT>                    Number of permutations [default: 9999]
  --seed <INT>                     Deterministic PRNG seed [default: 42]
  --betadisper-center <MODE>       median|centroid [default: median]
  -o, --out <PERMANOVA.TSV>        Write PERMANOVA + betadisper summary TSV
  --json <SUMMARY.JSON>            Write structured JSON report"
            );
            return Ok(());
        }
        if inp.try_consume(args, &mut i)? {
            i += 1;
            continue;
        }
        match a {
            "--dist" => {
                i += 1;
                dist_path = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --dist")?,
                ));
            }
            "-m" | "--metric" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --metric")?;
                metric = BetaMetric::from_str(v)
                    .ok_or_else(|| format!("unknown beta metric '{v}'"))?;
            }
            "--pseudocount" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --pseudocount")?;
                pseudocount = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --pseudocount '{v}'"))?;
            }
            "--zero-method" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --zero-method")?;
                zero_method = ZeroMethod::from_str(v)
                    .ok_or_else(|| format!("invalid --zero-method '{v}'"))?;
            }
            "--metadata" => {
                i += 1;
                metadata_path = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --metadata")?,
                ));
            }
            "--sample-col" => {
                i += 1;
                sample_col = Some(args.get(i).ok_or("missing value for --sample-col")?.clone());
            }
            "--group-col" => {
                i += 1;
                group_col = Some(args.get(i).ok_or("missing value for --group-col")?.clone());
            }
            "--strata" => {
                i += 1;
                strata_col = Some(args.get(i).ok_or("missing value for --strata")?.clone());
            }
            "--perms" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --perms")?;
                perms = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --perms '{v}'"))?;
            }
            "--seed" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --seed")?;
                seed = v
                    .parse::<u64>()
                    .map_err(|_| format!("invalid --seed '{v}'"))?;
            }
            "--betadisper-center" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --betadisper-center")?;
                bd_center = BetadisperCenter::from_str(v)
                    .ok_or_else(|| format!("invalid --betadisper-center '{v}' (median|centroid)"))?;
            }
            "-o" | "--out" => {
                i += 1;
                out = Some(PathBuf::from(args.get(i).ok_or("missing value for --out")?));
            }
            "--json" => {
                i += 1;
                json_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --json")?,
                ));
            }
            other => return Err(format!("unknown option for permanova: {other}")),
        }
        i += 1;
    }

    let mp = metadata_path.ok_or("permanova requires --metadata <file>")?;
    let gc = group_col.ok_or("permanova requires --group-col <col>")?;

    let dist = if let Some(ref dp) = dist_path {
        DistanceMatrix::from_tsv(dp).map_err(|e| e.to_string())?
    } else if inp.has_table_source() {
        let t = inp.load_table().map_err(|e| e.to_string())?;
        let cfg = BetaConfig {
            metric,
            pseudocount,
            zero_method,
            threads: inp.threads,
        };
        compute_beta_matrix(&t, &cfg)
    } else {
        return Err("provide --dist <matrix.tsv>, --input <table.tsv>, or --kraken-dir <dir>".to_string());
    };

    let meta = MetadataTable::from_file(&mp, sample_col.as_deref()).map_err(|e| e.to_string())?;
    let group_labels = meta
        .column_for_samples(&gc, &dist.samples)
        .map_err(|e| e.to_string())?;
    let strata_labels = if let Some(ref sc) = strata_col {
        Some(
            meta.column_for_samples(sc, &dist.samples)
                .map_err(|e| e.to_string())?,
        )
    } else {
        None
    };

    let res = run_permanova(
        &dist,
        &group_labels,
        strata_labels.as_deref(),
        perms,
        seed,
        bd_center,
        inp.threads,
    )
    .map_err(|e| e.to_string())?;

    if let Some(ref p) = out {
        write_permanova_tsv(p, &res).map_err(|e| e.to_string())?;
    }
    if let Some(ref jp) = json_out {
        write_permanova_json(jp, &res).map_err(|e| e.to_string())?;
    }
    if out.is_none() && json_out.is_none() {
        println!(
            "PERMANOVA: F={:.6}, R2={:.6}, p={:.6} (perms={}) | betadisper: F={:.6}, p_perm={:.6}, p_anova={:.6} | diagnostic={}",
            res.pseudo_f,
            res.r_squared,
            res.p_value,
            res.n_perms,
            res.betadisper_f,
            res.betadisper_p_perm,
            res.betadisper_p_anova,
            res.diagnostic
        );
    }
    Ok(())
}

fn cmd_indicator(args: &[String]) -> Result<(), String> {
    let mut inp = InputArgs::new();
    let mut metadata_path: Option<PathBuf> = None;
    let mut sample_col: Option<String> = None;
    let mut group_col: Option<String> = None;
    let mut perms: usize = 999;
    let mut seed: u64 = 42;
    let mut pseudocount: f64 = 0.0;
    let mut zero_method = ZeroMethod::Pseudocount;
    let mut out: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "-h" || a == "--help" {
            eprintln!(
                "ecodiv-rs indicator — Dufrene-Legendre IndVal + CLR Kruskal-Wallis / Mann-Whitney U with BH-FDR

USAGE:
  ecodiv-rs indicator (-i <TABLE> | --kraken-dir <DIR> [--rank S]) --metadata <META.TSV> --group-col <COL> [OPTIONS]

OPTIONS:
  --metadata <META.TSV>            Sample metadata TSV/CSV (required)
  --sample-col <COL>               Sample ID column in metadata [default: first column]
  --group-col <COL>                Grouping column in metadata (required)
  --perms <INT>                    Number of permutations for IndVal p-values [default: 999]
  --seed <INT>                     Deterministic PRNG seed [default: 42]
  --pseudocount <FLOAT>            Pseudocount for CLR differential abundance [default: 0.5 or 1/D^2]
  --zero-method <MODE>             pseudocount|multiplicative [default: pseudocount]
  -o, --out <INDICATOR.TSV>        Write full indicator + CLR test TSV
  --json <SUMMARY.JSON>            Write summary JSON"
            );
            return Ok(());
        }
        if inp.try_consume(args, &mut i)? {
            i += 1;
            continue;
        }
        match a {
            "--metadata" => {
                i += 1;
                metadata_path = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --metadata")?,
                ));
            }
            "--sample-col" => {
                i += 1;
                sample_col = Some(args.get(i).ok_or("missing value for --sample-col")?.clone());
            }
            "--group-col" => {
                i += 1;
                group_col = Some(args.get(i).ok_or("missing value for --group-col")?.clone());
            }
            "--perms" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --perms")?;
                perms = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --perms '{v}'"))?;
            }
            "--seed" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --seed")?;
                seed = v
                    .parse::<u64>()
                    .map_err(|_| format!("invalid --seed '{v}'"))?;
            }
            "--pseudocount" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --pseudocount")?;
                pseudocount = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --pseudocount '{v}'"))?;
            }
            "--zero-method" => {
                i += 1;
                let v = args.get(i).ok_or("missing value for --zero-method")?;
                zero_method = ZeroMethod::from_str(v)
                    .ok_or_else(|| format!("invalid --zero-method '{v}'"))?;
            }
            "-o" | "--out" => {
                i += 1;
                out = Some(PathBuf::from(args.get(i).ok_or("missing value for --out")?));
            }
            "--json" => {
                i += 1;
                json_out = Some(PathBuf::from(
                    args.get(i).ok_or("missing value for --json")?,
                ));
            }
            other => return Err(format!("unknown option for indicator: {other}")),
        }
        i += 1;
    }

    let mp = metadata_path.ok_or("indicator requires --metadata <file>")?;
    let gc = group_col.ok_or("indicator requires --group-col <col>")?;
    let table = inp.load_table().map_err(|e| e.to_string())?;
    let meta = MetadataTable::from_file(&mp, sample_col.as_deref()).map_err(|e| e.to_string())?;
    let group_labels = meta
        .column_for_samples(&gc, &table.samples)
        .map_err(|e| e.to_string())?;

    let res = run_indicator(
        &table,
        &group_labels,
        perms,
        seed,
        pseudocount,
        zero_method,
        inp.threads,
    )
    .map_err(|e| e.to_string())?;

    if let Some(ref p) = out {
        write_indicator_tsv(p, &res).map_err(|e| e.to_string())?;
    }
    if let Some(ref jp) = json_out {
        write_indicator_json(jp, &res).map_err(|e| e.to_string())?;
    }
    if out.is_none() && json_out.is_none() {
        println!("taxon\tbest_group\tindval\tspecificity_A\tfidelity_B\tindval_p\tindval_padj\tclr_p\tclr_padj");
        for t in &res.taxa {
            println!(
                "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6e}\t{:.6e}",
                t.taxon,
                t.best_group,
                t.indval,
                t.specificity_a,
                t.fidelity_b,
                t.indval_p,
                t.indval_padj,
                t.clr_p,
                t.clr_padj
            );
        }
    }
    Ok(())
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
        "-V" | "--version" => {
            println!("ecodiv-rs {VERSION}");
            Ok(())
        }
        "alpha" => cmd_alpha(rest),
        "rarefy" => cmd_rarefy(rest),
        "beta" => cmd_beta(rest),
        "pcoa" => cmd_pcoa(rest),
        "permanova" => cmd_permanova(rest),
        "indicator" => cmd_indicator(rest),
        other => Err(format!("unknown subcommand '{other}' (run `ecodiv-rs --help`)")),
    };

    if let Err(err) = res {
        eprintln!("error: {err}");
        process::exit(1);
    }
}
