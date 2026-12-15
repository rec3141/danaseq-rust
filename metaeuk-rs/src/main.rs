//! Command-line entry point for `metaeuk-rs`, a zero-dependency pure-Rust
//! eukaryotic intron-aware gene predictor implementing MetaEuk semantics.

use std::collections::HashSet;
use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::Instant;

use metaeuk_rs::abinitio::{predict_contig_abinitio, CodingModel};
use metaeuk_rs::fasta::{read_fasta, FastaRecord};
use metaeuk_rs::homology::{predict_contig_homology, resolve_overlaps, ProteinIndex};
use metaeuk_rs::output::{validate_io_paths, write_metaeuk_outputs, OutputPaths};
use metaeuk_rs::splice::{PredictConfig, PredictedGene};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RunMode {
    Auto,
    Homology,
    AbInitio,
    Hybrid,
}

struct CliArgs {
    input: PathBuf,
    output: PathBuf,
    output_is_dir: bool,
    db: Option<PathBuf>,
    mode: RunMode,
    eukscreen_tsv: Option<PathBuf>,
    tiara_tsv: Option<PathBuf>,
    whokaryote_tsv: Option<PathBuf>,
    min_contig_len: usize,
    cfg: PredictConfig,
}

fn print_usage() {
    eprintln!(
        "metaeuk-rs {} — Zero-dependency pure-Rust eukaryotic intron-aware gene predictor\n\
         \n\
         USAGE:\n\
         \tmetaeuk-rs predict [OPTIONS] <contigs.fa[.gz]> -o <prefix_or_dir>\n\
         \n\
         OPTIONS:\n\
         \t-i, --input <FILE>          Input assembly FASTA (.fa/.fasta/.gz)\n\
         \t-o, --out <PREFIX>          Output prefix (<prefix>_proteins.fas, _codon.fas, .gff, _headers.tsv)\n\
         \t    --outdir <DIR>          Write metaeuk_proteins.fas, metaeuk_codon.fas, metaeuk.gff, metaeuk_headers.tsv\n\
         \t    --db <FILE>             Reference eukaryotic protein FASTA (.faa[.gz]) for homology-guided mode\n\
         \t    --mode <MODE>           auto (default) | homology | abinitio | hybrid\n\
         \t    --eukscreen <TSV>       Filter to eukarya contigs from eukscreen-rs TSV\n\
         \t    --tiara <TSV>           Filter non-prokaryotic contigs from Tiara TSV (union with --whokaryote)\n\
         \t    --whokaryote <TSV>      Filter eukaryotic contigs from Whokaryote TSV\n\
         \t    --min-contig-len <INT>  Minimum contig length in bp (default: 0)\n\
         \t    --min-length <INT>      Minimum predicted protein length in aa (default: 20)\n\
         \t    --min-intron <INT>      Minimum intron length in bp (default: 30)\n\
         \t    --max-intron <INT>      Maximum intron length in bp (default: 10000)\n\
         \t    --metaeuk-tcov <FLOAT>  Minimum target coverage in homology mode (default: 0.6)\n\
         \t    --metaeuk-eval <FLOAT>  Maximum E-value in homology mode (default: 1e-4)\n\
         \t    --no-gc-ag              Disallow non-canonical GC-AG introns (GT-AG only)\n\
         \t-t, --threads <INT>         Number of worker threads (default: 1)\n\
         \t-h, --help                  Show this help message\n\
         \t-V, --version               Print version",
        env!("CARGO_PKG_VERSION")
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let raw: Vec<String> = env::args().skip(1).collect();
    if raw.is_empty() || raw.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        std::process::exit(0);
    }
    if raw.iter().any(|a| a == "-V" || a == "--version") {
        println!("metaeuk-rs {}", env!("CARGO_PKG_VERSION"));
        std::process::exit(0);
    }
    parse_args_from(&raw)
}

fn parse_args_from(raw: &[String]) -> Result<CliArgs, String> {
    let mut idx = 0;
    if raw
        .first()
        .is_some_and(|s| matches!(s.as_str(), "predict" | "easy-predict"))
    {
        idx = 1;
    }

    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut output_is_dir = false;
    let mut db: Option<PathBuf> = None;
    let mut mode = RunMode::Auto;
    let mut eukscreen_tsv: Option<PathBuf> = None;
    let mut tiara_tsv: Option<PathBuf> = None;
    let mut whokaryote_tsv: Option<PathBuf> = None;
    let mut min_contig_len = 0usize;
    let mut cfg = PredictConfig::default();

    while idx < raw.len() {
        let arg = raw[idx].as_str();
        let next_val = |i: usize, flag: &str| -> Result<String, String> {
            raw.get(i + 1)
                .cloned()
                .ok_or_else(|| format!("missing value for {}", flag))
        };
        match arg {
            "-i" | "--input" => {
                input = Some(PathBuf::from(next_val(idx, arg)?));
                idx += 2;
            }
            "-o" | "--out" | "--out-prefix" => {
                output = Some(PathBuf::from(next_val(idx, arg)?));
                output_is_dir = false;
                idx += 2;
            }
            "--outdir" => {
                output = Some(PathBuf::from(next_val(idx, arg)?));
                output_is_dir = true;
                idx += 2;
            }
            "--db" | "-d" => {
                db = Some(PathBuf::from(next_val(idx, arg)?));
                idx += 2;
            }
            "--mode" => {
                let v = next_val(idx, arg)?;
                mode = match v.to_lowercase().as_str() {
                    "auto" => RunMode::Auto,
                    "homology" => RunMode::Homology,
                    "abinitio" | "ab-initio" => RunMode::AbInitio,
                    "hybrid" => RunMode::Hybrid,
                    other => return Err(format!("invalid --mode '{}'", other)),
                };
                idx += 2;
            }
            "--eukscreen" => {
                eukscreen_tsv = Some(PathBuf::from(next_val(idx, arg)?));
                idx += 2;
            }
            "--tiara" => {
                tiara_tsv = Some(PathBuf::from(next_val(idx, arg)?));
                idx += 2;
            }
            "--whokaryote" => {
                whokaryote_tsv = Some(PathBuf::from(next_val(idx, arg)?));
                idx += 2;
            }
            "--min-contig-len" => {
                min_contig_len = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --min-contig-len".to_string())?;
                idx += 2;
            }
            "--min-length" => {
                cfg.min_length_aa = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --min-length".to_string())?;
                idx += 2;
            }
            "--min-intron" => {
                cfg.min_intron = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --min-intron".to_string())?;
                idx += 2;
            }
            "--max-intron" => {
                cfg.max_intron = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --max-intron".to_string())?;
                idx += 2;
            }
            "--metaeuk-tcov" | "--tcov" => {
                let v: f64 = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --metaeuk-tcov".to_string())?;
                if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                    return Err("--metaeuk-tcov must be a finite number in [0.0, 1.0]".to_string());
                }
                cfg.metaeuk_tcov = v;
                idx += 2;
            }
            "--metaeuk-eval" | "--eval" | "-e" => {
                let v: f64 = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --metaeuk-eval".to_string())?;
                if !v.is_finite() || v < 0.0 {
                    return Err("--metaeuk-eval must be a finite number >= 0.0".to_string());
                }
                cfg.metaeuk_eval = v;
                idx += 2;
            }
            "--no-gc-ag" => {
                cfg.allow_gc_ag = false;
                idx += 1;
            }
            "-t" | "--threads" => {
                let t: usize = next_val(idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --threads".to_string())?;
                cfg.threads = t.max(1);
                idx += 2;
            }
            other if !other.starts_with('-') => {
                if input.is_none() {
                    input = Some(PathBuf::from(other));
                } else if output.is_none() {
                    output = Some(PathBuf::from(other));
                } else {
                    return Err(format!("unexpected positional argument '{}'", other));
                }
                idx += 1;
            }
            other => return Err(format!("unknown option '{}'", other)),
        }
    }

    let input = input.ok_or_else(|| "missing input contigs FASTA".to_string())?;
    let output = output.unwrap_or_else(|| PathBuf::from("metaeuk"));

    Ok(CliArgs {
        input,
        output,
        output_is_dir,
        db,
        mode,
        eukscreen_tsv,
        tiara_tsv,
        whokaryote_tsv,
        min_contig_len,
        cfg,
    })
}

/// Parses optional eukscreen-rs / Tiara / Whokaryote TSV filters into a set of contig IDs to keep.
fn load_contig_filter(args: &CliArgs) -> io::Result<Option<HashSet<String>>> {
    if args.eukscreen_tsv.is_none() && args.tiara_tsv.is_none() && args.whokaryote_tsv.is_none() {
        return Ok(None);
    }
    let mut keep = HashSet::new();

    if let Some(ref p) = args.eukscreen_tsv {
        let f = BufReader::new(File::open(p)?);
        for (i, line) in f.lines().enumerate() {
            let line = line?;
            if i == 0 || line.is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() >= 2 && cols[1].eq_ignore_ascii_case("eukarya") {
                keep.insert(cols[0].to_string());
            }
        }
    }

    if let Some(ref p) = args.tiara_tsv {
        let f = BufReader::new(File::open(p)?);
        for (i, line) in f.lines().enumerate() {
            let line = line?;
            if i == 0 || line.is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() >= 2 {
                let cls = cols[1];
                if cls != "bacteria" && cls != "archaea" && cls != "prokarya" {
                    keep.insert(cols[0].to_string());
                }
            }
        }
    }

    if let Some(ref p) = args.whokaryote_tsv {
        let f = BufReader::new(File::open(p)?);
        for (i, line) in f.lines().enumerate() {
            let line = line?;
            if i == 0 || line.is_empty() {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if let (Some(&id), Some(&pred)) = (cols.first(), cols.last()) {
                if pred == "eukaryote" {
                    keep.insert(id.to_string());
                }
            }
        }
    }

    Ok(Some(keep))
}

fn run_parallel(
    contigs: &[FastaRecord],
    index: Option<&ProteinIndex>,
    model: Option<&CodingModel>,
    mode: RunMode,
    cfg: &PredictConfig,
) -> Vec<PredictedGene> {
    let n = contigs.len();
    if n == 0 {
        return Vec::new();
    }
    let threads = cfg.threads.min(n).max(1);
    let next_idx = Arc::new(AtomicUsize::new(0));

    let per_contig: Vec<Vec<PredictedGene>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let next_idx = Arc::clone(&next_idx);
            handles.push(s.spawn(move || {
                let mut local: Vec<(usize, Vec<PredictedGene>)> = Vec::new();
                loop {
                    let i = next_idx.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let rec = &contigs[i];
                    let genes = match mode {
                        RunMode::Homology => {
                            predict_contig_homology(&rec.id, i, &rec.seq, index.unwrap(), cfg)
                        }
                        RunMode::AbInitio => {
                            predict_contig_abinitio(&rec.id, i, &rec.seq, model.unwrap(), cfg)
                        }
                        RunMode::Hybrid => {
                            let mut g =
                                predict_contig_homology(&rec.id, i, &rec.seq, index.unwrap(), cfg);
                            let ab =
                                predict_contig_abinitio(&rec.id, i, &rec.seq, model.unwrap(), cfg);
                            // Boost homology scores slightly over ab initio when resolving overlaps
                            for h in &mut g {
                                h.raw_score += 500.0;
                            }
                            g.extend(ab);
                            let mut merged = resolve_overlaps(g);
                            for h in &mut merged {
                                if !h.target_id.starts_with("abinitio_") {
                                    h.raw_score -= 500.0;
                                }
                            }
                            merged
                        }
                        RunMode::Auto => unreachable!(),
                    };
                    local.push((i, genes));
                }
                local
            }));
        }

        let mut ordered: Vec<Vec<PredictedGene>> = (0..n).map(|_| Vec::new()).collect();
        for h in handles {
            for (i, genes) in h.join().expect("worker thread panicked") {
                ordered[i] = genes;
            }
        }
        ordered
    });

    let mut all_genes = Vec::new();
    for g in per_contig {
        all_genes.extend(g);
    }

    // Re-number ab initio IDs sequentially in deterministic contig order
    let mut ab_seq = 0usize;
    for g in &mut all_genes {
        if g.target_id.starts_with("abinitio_") {
            ab_seq += 1;
            g.target_id = format!("abinitio_{:06}", ab_seq);
            g.target_idx = ab_seq;
        }
    }

    all_genes
}

fn main() {
    let t0 = Instant::now();
    let args = match parse_args() {
        Ok(a) => a,
        Err(e) => {
            eprintln!("[ERROR] {}", e);
            print_usage();
            std::process::exit(2);
        }
    };

    let effective_mode = match args.mode {
        RunMode::Auto => {
            if args.db.is_some() {
                RunMode::Homology
            } else {
                RunMode::AbInitio
            }
        }
        other => other,
    };

    if matches!(effective_mode, RunMode::Homology | RunMode::Hybrid) && args.db.is_none() {
        eprintln!("[ERROR] --db <ref_proteins.faa[.gz]> is required for homology/hybrid mode");
        std::process::exit(2);
    }

    let planned_outputs = OutputPaths::resolve(Path::new(&args.output), args.output_is_dir);
    let mut planned_inputs: Vec<&Path> = vec![args.input.as_path()];
    if let Some(p) = args.db.as_deref() {
        planned_inputs.push(p);
    }
    if let Some(p) = args.eukscreen_tsv.as_deref() {
        planned_inputs.push(p);
    }
    if let Some(p) = args.tiara_tsv.as_deref() {
        planned_inputs.push(p);
    }
    if let Some(p) = args.whokaryote_tsv.as_deref() {
        planned_inputs.push(p);
    }
    if let Err(e) = validate_io_paths(&planned_inputs, &planned_outputs.as_paths()) {
        eprintln!("[ERROR] {}", e);
        std::process::exit(1);
    }

    let keep_ids = match load_contig_filter(&args) {
        Ok(k) => k,
        Err(e) => {
            eprintln!("[ERROR] Failed to read contig filter TSV: {}", e);
            std::process::exit(1);
        }
    };

    let contigs = match read_fasta(&args.input, keep_ids.as_ref(), args.min_contig_len) {
        Ok(c) => c,
        Err(e) => {
            eprintln!(
                "[ERROR] Failed to read contigs FASTA '{}': {}",
                args.input.display(),
                e
            );
            std::process::exit(1);
        }
    };
    let total_bp: usize = contigs.iter().map(|c| c.seq.len()).sum();

    let paths = match OutputPaths::from_prefix_or_dir(Path::new(&args.output), args.output_is_dir) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("[ERROR] Failed to prepare output paths: {}", e);
            std::process::exit(1);
        }
    };

    if contigs.is_empty() {
        eprintln!("[WARNING] No contigs to predict; writing empty MetaEuk outputs");
        if let Err(e) = write_metaeuk_outputs(&[], &paths) {
            eprintln!("[ERROR] Failed to write outputs: {}", e);
            std::process::exit(1);
        }
        return;
    }

    let index = if let Some(ref db_path) = args.db {
        let t_idx = Instant::now();
        match ProteinIndex::from_fasta(db_path) {
            Ok(idx) => {
                eprintln!(
                    "[INFO] Indexed {} reference proteins ({} aa) in {:.2}s",
                    idx.ids.len(),
                    idx.total_aa,
                    t_idx.elapsed().as_secs_f64()
                );
                Some(idx)
            }
            Err(e) => {
                eprintln!(
                    "[ERROR] Failed to read protein DB '{}': {}",
                    db_path.display(),
                    e
                );
                std::process::exit(1);
            }
        }
    } else {
        None
    };

    let model = if matches!(effective_mode, RunMode::AbInitio | RunMode::Hybrid) {
        let t_tr = Instant::now();
        let m = CodingModel::train(&contigs);
        eprintln!(
            "[INFO] Coding model ready (self_trained={}) in {:.2}s",
            m.self_trained,
            t_tr.elapsed().as_secs_f64()
        );
        Some(m)
    } else {
        None
    };

    let genes = run_parallel(
        &contigs,
        index.as_ref(),
        model.as_ref(),
        effective_mode,
        &args.cfg,
    );

    if let Err(e) = write_metaeuk_outputs(&genes, &paths) {
        eprintln!("[ERROR] Failed to write MetaEuk outputs: {}", e);
        std::process::exit(1);
    }

    let n_genes = genes.len();
    let n_multi = genes.iter().filter(|g| g.exons.len() > 1).count();
    let total_exons: usize = genes.iter().map(|g| g.exons.len()).sum();
    let total_gt_ag: usize = genes.iter().map(|g| g.n_gt_ag).sum();
    let total_gc_ag: usize = genes.iter().map(|g| g.n_gc_ag).sum();
    let total_introns = total_gt_ag + total_gc_ag;
    let mean_exons = if n_genes > 0 {
        (total_exons as f64) / (n_genes as f64)
    } else {
        0.0
    };
    let gt_ag_pct = if total_introns > 0 {
        100.0 * (total_gt_ag as f64) / (total_introns as f64)
    } else {
        100.0
    };

    eprintln!(
        "[INFO] metaeuk-rs ({:?}): {} contigs ({:.2} Mb) -> {} genes ({} multi-exon, {:.2} exons/gene, {} introns: {:.1}% GT-AG) in {:.2}s",
        effective_mode,
        contigs.len(),
        (total_bp as f64) / 1e6,
        n_genes,
        n_multi,
        mean_exons,
        total_introns,
        gt_ag_pct,
        t0.elapsed().as_secs_f64()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cli_rejects_nonfinite_numeric_options() {
        for flag in ["--metaeuk-tcov", "--metaeuk-eval"] {
            for bad in ["NaN", "inf", "-inf", "-0.1"] {
                let raw = vec![
                    "-i".to_string(),
                    "in.fa".to_string(),
                    flag.to_string(),
                    bad.to_string(),
                ];
                assert!(
                    parse_args_from(&raw).is_err(),
                    "expected error for {} {}",
                    flag,
                    bad
                );
            }
        }
        let high_tcov = vec![
            "-i".to_string(),
            "in.fa".to_string(),
            "--metaeuk-tcov".to_string(),
            "1.5".to_string(),
        ];
        assert!(parse_args_from(&high_tcov).is_err());
    }
}
