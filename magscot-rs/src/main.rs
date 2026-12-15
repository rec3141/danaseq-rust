mod consensus;
mod derep;
mod io;
mod json;
mod markers;

use std::env;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

use consensus::{run_consensus, ConsensusConfig};
use derep::{
    dereplicate_genomes, discover_bin_fastas, load_quality_tsvs, sketch_genomes_parallel,
    write_derep_outputs, ClusterMode, DerepConfig,
};
use io::{
    load_binner_tsv, load_contig_markers, load_contigs_meta, load_marker_sets, write_bins_fasta,
    write_contig2bin_tsv, write_summary_tsv, DEFAULT_MAX_EVALUE,
};

fn print_root_usage() {
    eprintln!(
        "\
magscot-rs 0.1.0 — Pure-Rust MAGScoT-inspired consensus bin refinement & FracMinHash ANI dereplication

USAGE:
    magscot-rs <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    consensus    Marker-scored iterative cross-binner bin merging, greedy selection & refinement
    derep        Canonical 31-mer FracMinHash containment-ANI bin dereplication (galah-style)

Run `magscot-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

fn print_consensus_usage() {
    eprintln!(
        "\
USAGE:
    magscot-rs consensus --bins b1=path1.tsv,b2=path2.tsv --markers <markers> --fasta <contigs.fa> -o <out.tsv> [OPTIONS]

REQUIRED:
    --bins <SPEC>              Comma-separated or repeated `[label=]path.tsv` binner files
    --markers <PATHS>          Comma-separated marker JSON, TSV, or HMMER tblout file(s)
    --fasta <PATH>             Contig FASTA (or `contig_id\\tlength` TSV; alias: --contigs-meta)
    -o, --output <PATH>        Output `contig_id\\tbin_id` TSV

OPTIONS:
    --marker-sets <PATH>       CheckM1 `marker_sets.json` or MAGScoT profile TSV (auto-discovered sibling
                               `marker_sets.json` or embedded CheckM1 Bacteria/Archaea sets if omitted)
    --max-evalue <FLOAT>       Maximum E-value for HMMER tblout / 3-col TSV hits [default: 1e-5]
    --bins-dir <DIR>           Extract per-bin FASTA files into DIR (requires FASTA input)
    --summary <PATH>           Write per-bin quality summary TSV (default: <output_stem>_summary.tsv)
    --score-weight-c <FLOAT>   Completeness weight w_c in linear `w_c * C - w_x * X` [default: 1.0]
    --score-weight-x <FLOAT>   Contamination weight w_x in linear `w_c * C - w_x * X` [default: 0.5]
    --q5                       Shorthand for Q5 scoring (`C - 5*X`, sets --score-weight-x 5.0)
    --min-score <FLOAT>        Minimum bin score threshold on [0,1] scale (or >1 as %) [default: 0.5]
                               (Note: unlike upstream MAGScoT.R, `-t` sets `--threads`, not score threshold)
    --max-contamination <F>    Maximum contamination on [0,1] scale (or >1 as %) [default: 1.0]
    --min-size-bp <INT>        Minimum output bin size in bp [default: 200000]
    --min-input-bp <INT>       Minimum input bin size in bp [default: 50000]
    --min-markers <INT>        Minimum shared unique markers for merge candidates [default: 25]
    --min-sharing <FLOAT>      Minimum shared marker fraction for merging [default: 0.8]
    --max-iterations <INT>     Maximum iterative merging rounds [default: 2]
    --refine                   Greedily drop single contigs whose removal strictly increases bin score
    --prefix <STR>             Output bin ID prefix [default: magscot_rs]
    -t, --threads <INT>        Worker threads [default: 4]

SCORING NOTES:
    Uses linear scoring `score = w_c * C - w_x * X` (C, X in [0, 1]; default `1.0*C - 0.5*X`)
    filtered by `score >= --min-score` (with 1e-9 IEEE-754 boundary tolerance) and
    `X <= --max-contamination`, rather than upstream MAGScoT.R's `-c` extra contamination term."
    );
}

fn print_derep_usage() {
    eprintln!(
        "\
USAGE:
    magscot-rs derep --bins-dir <dir1,dir2> --quality <quality.tsv> -o <derep_clusters.tsv> [OPTIONS]

REQUIRED:
    --bins-dir <DIRS>          Comma-separated or repeated directories of bin FASTA files (.fa/.fna/.fasta)
    --quality <PATHS>          Comma-separated or repeated CheckM2 or marker QC TSV file(s)
    -o, --output <PATH>        Output cluster table TSV

OPTIONS:
    --reps-dir <DIR>           Copy representative FASTA files into DIR
    --ani <FLOAT>              Species-level ANI clustering threshold (%) [default: 95.0]
    --min-af <FLOAT>           Minimum aligned fraction (% or fraction <= 1.0) [default: 15.0]
    --min-completeness <FLOAT> Minimum completeness (%) to cluster [default: 50.0]
    --max-contamination <F>    Maximum contamination (%) to cluster [default: 10.0]
    --min-size-bp <INT>        Minimum genome size in bp [default: 200000]
    --kmer <INT>               Canonical k-mer length (7..=31) [default: 31]
    --scale <INT>              FracMinHash scale factor [default: 1000]
    --cluster-mode <MODE>      `greedy` (default, galah-style) or `single-linkage`
    -t, --threads <INT>        Worker threads [default: 4]"
    );
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("Missing value for {}", flag))
}

fn parse_f64(val: &str, flag: &str) -> Result<f64, String> {
    let parsed = val
        .parse::<f64>()
        .map_err(|_| format!("Invalid float for {}: '{}'", flag, val))?;
    if !parsed.is_finite() {
        return Err(format!("{} must be finite, got '{}'", flag, val));
    }
    Ok(parsed)
}

fn parse_usize(val: &str, flag: &str) -> Result<usize, String> {
    val.parse::<usize>()
        .map_err(|_| format!("Invalid integer for {}: '{}'", flag, val))
}

fn parse_u64(val: &str, flag: &str) -> Result<u64, String> {
    val.parse::<u64>()
        .map_err(|_| format!("Invalid integer for {}: '{}'", flag, val))
}

fn normalize_unit_fraction(v: f64) -> f64 {
    if v > 1.0 {
        v / 100.0
    } else {
        v
    }
}

fn parse_binner_specs(spec: &str, out: &mut Vec<(String, PathBuf)>) {
    for part in spec.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        if let Some((label, path_str)) = part.split_once('=') {
            let clean_label = label.trim();
            let p = PathBuf::from(path_str.trim());
            let lbl = if clean_label.is_empty() {
                p.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("binner")
                    .to_owned()
            } else {
                clean_label.to_owned()
            };
            out.push((lbl, p));
        } else {
            let p = PathBuf::from(part);
            let lbl = p
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("binner")
                .to_owned();
            out.push((lbl, p));
        }
    }
}

fn default_summary_path(out_tsv: &Path) -> PathBuf {
    let stem = out_tsv
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("magscot_rs");
    let fname = format!("{}_summary.tsv", stem);
    match out_tsv.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.join(fname),
        _ => PathBuf::from(fname),
    }
}

fn run_consensus_cli(args: &[String]) -> Result<(), String> {
    let mut binner_specs: Vec<(String, PathBuf)> = Vec::new();
    let mut marker_paths: Vec<PathBuf> = Vec::new();
    let mut marker_sets_path: Option<PathBuf> = None;
    let mut fasta_path: Option<PathBuf> = None;
    let mut out_tsv: Option<PathBuf> = None;
    let mut summary_tsv: Option<PathBuf> = None;
    let mut bins_dir: Option<PathBuf> = None;

    let mut max_evalue: f64 = DEFAULT_MAX_EVALUE;
    let mut weight_c: f64 = 1.0;
    let mut weight_x: f64 = 0.5;
    let mut min_score: f64 = 0.5;
    let mut max_contamination: f64 = 1.0;
    let mut min_size_bp: u64 = 200_000;
    let mut min_input_bp: u64 = 50_000;
    let mut min_markers: usize = 25;
    let mut min_sharing: f64 = 0.8;
    let mut max_iterations: usize = 2;
    let mut refine = false;
    let mut prefix = "magscot_rs".to_string();
    let mut threads: usize = 4;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_consensus_usage();
                return Ok(());
            }
            "--bins" | "--bin" => {
                let v = next_arg(args, &mut i, "--bins")?;
                parse_binner_specs(&v, &mut binner_specs);
            }
            "--markers" => {
                let v = next_arg(args, &mut i, "--markers")?;
                for p in v.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                    marker_paths.push(PathBuf::from(p));
                }
            }
            "--marker-sets" => {
                marker_sets_path = Some(PathBuf::from(next_arg(args, &mut i, "--marker-sets")?));
            }
            "--max-evalue" | "--tblout-evalue" => {
                let v = parse_f64(&next_arg(args, &mut i, "--max-evalue")?, "--max-evalue")?;
                if !v.is_finite() || v < 0.0 {
                    return Err(format!("--max-evalue must be finite and >= 0.0, got {}", v));
                }
                max_evalue = v;
            }
            "--fasta" | "--contigs-meta" => {
                fasta_path = Some(PathBuf::from(next_arg(args, &mut i, "--fasta")?));
            }
            "-o" | "--output" => {
                out_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--output")?));
            }
            "--summary" => {
                summary_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--summary")?));
            }
            "--bins-dir" => {
                bins_dir = Some(PathBuf::from(next_arg(args, &mut i, "--bins-dir")?));
            }
            "--score-weight-c" => {
                weight_c = parse_f64(&next_arg(args, &mut i, "--score-weight-c")?, "--score-weight-c")?;
            }
            "--score-weight-x" => {
                weight_x = parse_f64(&next_arg(args, &mut i, "--score-weight-x")?, "--score-weight-x")?;
            }
            "--q5" => {
                weight_c = 1.0;
                weight_x = 5.0;
            }
            "--min-score" => {
                min_score = normalize_unit_fraction(parse_f64(
                    &next_arg(args, &mut i, "--min-score")?,
                    "--min-score",
                )?);
            }
            "--max-contamination" => {
                max_contamination = normalize_unit_fraction(parse_f64(
                    &next_arg(args, &mut i, "--max-contamination")?,
                    "--max-contamination",
                )?);
            }
            "--min-size-bp" => {
                min_size_bp = parse_u64(&next_arg(args, &mut i, "--min-size-bp")?, "--min-size-bp")?;
            }
            "--min-input-bp" => {
                min_input_bp = parse_u64(&next_arg(args, &mut i, "--min-input-bp")?, "--min-input-bp")?;
            }
            "--min-markers" => {
                min_markers = parse_usize(&next_arg(args, &mut i, "--min-markers")?, "--min-markers")?;
            }
            "--min-sharing" => {
                min_sharing = normalize_unit_fraction(parse_f64(
                    &next_arg(args, &mut i, "--min-sharing")?,
                    "--min-sharing",
                )?);
            }
            "--max-iterations" => {
                max_iterations =
                    parse_usize(&next_arg(args, &mut i, "--max-iterations")?, "--max-iterations")?;
            }
            "--refine" => {
                refine = true;
            }
            "--prefix" => {
                prefix = next_arg(args, &mut i, "--prefix")?;
            }
            "--threads" | "-t" => {
                threads = parse_usize(&next_arg(args, &mut i, "--threads")?, "--threads")?.max(1);
            }
            other => {
                return Err(format!("Unknown consensus argument: '{}'", other));
            }
        }
        i += 1;
    }

    if binner_specs.is_empty() {
        return Err("Missing required --bins argument".to_string());
    }
    if marker_paths.is_empty() {
        return Err("Missing required --markers argument".to_string());
    }
    let fasta_path = fasta_path.ok_or_else(|| "Missing required --fasta argument".to_string())?;
    let out_tsv = out_tsv.ok_or_else(|| "Missing required -o / --output argument".to_string())?;
    let summary_tsv = summary_tsv.unwrap_or_else(|| default_summary_path(&out_tsv));

    let t0 = Instant::now();
    let contigs = load_contigs_meta(&fasta_path)?;
    let t_contigs = t0.elapsed().as_secs_f64();

    // Auto-discover sibling `marker_sets.json` when --marker-sets is omitted.
    let resolved_ms = match marker_sets_path {
        Some(p) => Some(p),
        None => marker_paths
            .first()
            .and_then(|p| p.parent())
            .map(|dir| dir.join("marker_sets.json"))
            .filter(|p| p.is_file()),
    };

    let t1 = Instant::now();
    let explicit_model = match resolved_ms {
        Some(ref p) => Some(load_marker_sets(p)?),
        None => None,
    };
    let marker_refs: Vec<&Path> = marker_paths.iter().map(PathBuf::as_path).collect();
    let (model, contig_markers) =
        load_contig_markers(&marker_refs, &contigs, explicit_model, max_evalue)?;
    let t_markers = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let mut all_bins = Vec::new();
    let mut raw_bins_total = 0usize;
    for (b_idx, (label, path)) in binner_specs.iter().enumerate() {
        let (bins, raw_n) =
            load_binner_tsv(path, b_idx as u16, label, &contigs, min_input_bp)?;
        raw_bins_total += raw_n;
        all_bins.extend(bins);
    }
    let t_binners = t2.elapsed().as_secs_f64();

    let cfg = ConsensusConfig {
        weight_c,
        weight_x,
        min_score,
        max_contamination,
        min_size_bp,
        min_markers,
        min_sharing,
        max_iterations,
        refine,
        prefix,
        threads,
    };

    let t3 = Instant::now();
    let output = run_consensus(
        all_bins,
        binner_specs.len(),
        &contigs,
        &model,
        &contig_markers,
        &cfg,
    );
    let t_engine = t3.elapsed().as_secs_f64();

    let t4 = Instant::now();
    write_contig2bin_tsv(&out_tsv, &output.assignments, &contigs)?;
    write_summary_tsv(&summary_tsv, &output.summary)?;
    if let Some(ref bdir) = bins_dir {
        if contigs.is_fasta {
            write_bins_fasta(
                &fasta_path,
                bdir,
                &output.bin_names,
                &output.contig_slots,
                &contigs,
            )?;
        } else {
            eprintln!(
                "[magscot-rs consensus] warning: --bins-dir requested but --fasta {} is TSV metadata, skipping FASTA extraction",
                fasta_path.display()
            );
        }
    }
    let t_write = t4.elapsed().as_secs_f64();
    let t_total = t0.elapsed().as_secs_f64();

    eprintln!(
        "[magscot-rs consensus] contigs={} markers={} domains={} binners={} raw_bins={} loaded_bins={} dedup_bins={}",
        contigs.names.len(),
        model.num_markers,
        model.domain_names.len(),
        binner_specs.len(),
        raw_bins_total,
        output.stats.input_bins,
        output.stats.dedup_input_bins
    );
    eprintln!(
        "[magscot-rs consensus] score={:.2}*C-{:.2}*X min_score={:.2} refine={} | merge_iters={} merged_added={} total_cands={} | selected={} (input={}, merged={}, sub={}, refined_dropped={}, rescored={})",
        cfg.weight_c,
        cfg.weight_x,
        cfg.min_score,
        cfg.refine,
        output.stats.merge_iterations_run,
        output.stats.merged_candidates_added,
        output.stats.total_candidates,
        output.stats.selected_bins,
        output.stats.selected_input,
        output.stats.selected_merged,
        output.stats.selected_subtracted,
        output.stats.total_refined_dropped,
        output.stats.rescored_events
    );
    eprintln!(
        "[magscot-rs consensus] timing_s: total={:.3} (contigs={:.3}, markers={:.3}, binners={:.3}, engine={:.3}, write={:.3})",
        t_total, t_contigs, t_markers, t_binners, t_engine, t_write
    );

    Ok(())
}

fn run_derep_cli(args: &[String]) -> Result<(), String> {
    let mut bins_dirs: Vec<PathBuf> = Vec::new();
    let mut quality_paths: Vec<PathBuf> = Vec::new();
    let mut out_tsv: Option<PathBuf> = None;
    let mut reps_dir: Option<PathBuf> = None;

    let mut ani_threshold: f64 = 95.0;
    let mut min_af_pct: f64 = 15.0;
    let mut min_completeness: f64 = 50.0;
    let mut max_contamination: f64 = 10.0;
    let mut min_size_bp: u64 = 200_000;
    let mut kmer_size: usize = 31;
    let mut scale: u64 = 1000;
    let mut mode = ClusterMode::Greedy;
    let mut threads: usize = 4;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_derep_usage();
                return Ok(());
            }
            "--bins-dir" => {
                let v = next_arg(args, &mut i, "--bins-dir")?;
                for d in v.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                    bins_dirs.push(PathBuf::from(d));
                }
            }
            "--quality" => {
                let v = next_arg(args, &mut i, "--quality")?;
                for q in v.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                    quality_paths.push(PathBuf::from(q));
                }
            }
            "-o" | "--output" => {
                out_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--output")?));
            }
            "--reps-dir" => {
                reps_dir = Some(PathBuf::from(next_arg(args, &mut i, "--reps-dir")?));
            }
            "--ani" => {
                ani_threshold = parse_f64(&next_arg(args, &mut i, "--ani")?, "--ani")?;
            }
            "--min-af" => {
                let v = parse_f64(&next_arg(args, &mut i, "--min-af")?, "--min-af")?;
                min_af_pct = if v <= 1.0 { v * 100.0 } else { v };
            }
            "--min-completeness" => {
                min_completeness =
                    parse_f64(&next_arg(args, &mut i, "--min-completeness")?, "--min-completeness")?;
            }
            "--max-contamination" => {
                max_contamination = parse_f64(
                    &next_arg(args, &mut i, "--max-contamination")?,
                    "--max-contamination",
                )?;
            }
            "--min-size-bp" => {
                min_size_bp = parse_u64(&next_arg(args, &mut i, "--min-size-bp")?, "--min-size-bp")?;
            }
            "--kmer" => {
                kmer_size = parse_usize(&next_arg(args, &mut i, "--kmer")?, "--kmer")?;
            }
            "--scale" => {
                scale = parse_u64(&next_arg(args, &mut i, "--scale")?, "--scale")?.max(1);
            }
            "--cluster-mode" => {
                let v = next_arg(args, &mut i, "--cluster-mode")?;
                mode = match v.to_ascii_lowercase().as_str() {
                    "greedy" => ClusterMode::Greedy,
                    "single-linkage" | "single_linkage" => ClusterMode::SingleLinkage,
                    _ => return Err(format!("Unknown --cluster-mode '{}'", v)),
                };
            }
            "--threads" | "-t" => {
                threads = parse_usize(&next_arg(args, &mut i, "--threads")?, "--threads")?.max(1);
            }
            other => {
                return Err(format!("Unknown derep argument: '{}'", other));
            }
        }
        i += 1;
    }

    if bins_dirs.is_empty() {
        return Err("Missing required --bins-dir argument".to_string());
    }
    if quality_paths.is_empty() {
        return Err("Missing required --quality argument".to_string());
    }
    let out_tsv = out_tsv.ok_or_else(|| "Missing required -o / --output argument".to_string())?;

    if let Some(ref rdir) = reps_dir {
        for bdir in &bins_dirs {
            if derep::paths_refer_to_same_entry(bdir, rdir) {
                return Err(format!(
                    "--reps-dir '{}' refers to the same directory as --bins-dir '{}'; refusing to overwrite input directory",
                    rdir.display(),
                    bdir.display()
                ));
            }
        }
    }

    let t0 = Instant::now();
    let files = discover_bin_fastas(&bins_dirs)?;
    let quality_map = load_quality_tsvs(&quality_paths)?;
    let t_load = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let sketches = sketch_genomes_parallel(&files, kmer_size, scale, threads)?;
    let t_sketch = t1.elapsed().as_secs_f64();

    let cfg = DerepConfig {
        ani_threshold,
        min_af_pct,
        min_completeness,
        max_contamination,
        min_size_bp,
        kmer_size,
        mode,
    };

    let t2 = Instant::now();
    let output = dereplicate_genomes(sketches, &quality_map, &cfg);
    let t_cluster = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    write_derep_outputs(&out_tsv, reps_dir.as_deref(), &output)?;
    let t_write = t3.elapsed().as_secs_f64();
    let t_total = t0.elapsed().as_secs_f64();

    eprintln!(
        "[magscot-rs derep] genomes={} representatives={} members={} failed_quality={} too_small={} no_checkm2={} pairs_eval={}",
        output.stats.total_genomes,
        output.stats.representatives,
        output.stats.members,
        output.stats.failed_quality,
        output.stats.too_small,
        output.stats.no_quality,
        output.stats.candidate_pairs_evaluated
    );
    eprintln!(
        "[magscot-rs derep] timing_s: total={:.3} (load={:.3}, sketch={:.3}, cluster={:.3}, write={:.3})",
        t_total, t_load, t_sketch, t_cluster, t_write
    );

    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_root_usage();
        process::exit(1);
    }

    let res = match args[1].as_str() {
        "-h" | "--help" | "help" => {
            print_root_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("magscot-rs 0.1.0");
            Ok(())
        }
        "consensus" => run_consensus_cli(&args[2..]),
        "derep" => run_derep_cli(&args[2..]),
        other => Err(format!(
            "Unknown subcommand '{}'. Expected 'consensus' or 'derep'.",
            other
        )),
    };

    if let Err(err) = res {
        eprintln!("[magscot-rs] error: {}", err);
        process::exit(1);
    }
}
