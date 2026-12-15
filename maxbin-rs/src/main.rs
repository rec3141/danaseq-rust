mod em;
mod io;
mod markers;
mod math;
mod tnf;
mod zlib;

use em::{run_em, EmConfig};
use io::{
    collect_abund_paths, load_fasta_and_abunds, load_features_tsv, read_markers,
    run_external_hmm_markers, write_bin_fastas, write_tsv_and_summary,
};
use markers::MarkerIndex;
use tnf::TnfMetric;

use std::env;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

struct Config {
    fasta: Option<PathBuf>,
    abund_files: Vec<PathBuf>,
    abund_list: Option<PathBuf>,
    features: Option<PathBuf>,
    markers_path: Option<PathBuf>,
    hmm_bin: Option<PathBuf>,
    hmm_db: Option<PathBuf>,
    orf_bin: Option<PathBuf>,
    out_prefix: PathBuf,
    out_bins_dir: Option<PathBuf>,
    bin_prefix: String,
    write_fasta: bool,
    min_contig_length: usize,
    max_iteration: usize,
    prob_threshold: f64,
    threads: usize,
    markerset: usize,
    min_bin_bp: usize,
    min_depth: f32,
    tnf_metric: TnfMetric,
    seed: u64,
}

fn print_usage() {
    eprintln!(
        "maxbin-rs 0.1.0 — Zero-dependency pure-Rust MaxBin2-inspired metagenomic binner\n\n\
         ALGORITHM NOTES:\n\
         \tModels TNF with analytic length-adjusted one-sided Gaussian curves (Euclidean or CLR)\n\
         \tand abundance with Negative Binomial (1-sample) or diagonal log1p-Gaussian (multi-sample)\n\
         \tEM plus a background outlier class (0.05/K). Initializes from single-copy markers\n\
         \t(107 bacterial or 40 universal canonical PFAM/TIGR/COG genes) or an unseeded density-peak\n\
         \tfallback when --markers is omitted.\n\n\
         USAGE:\n\
         \tmaxbin-rs -contig assembly.fa[.gz] -abund depths.txt -out out/bin [OPTIONS]\n\
         \tmaxbin-rs --features features.tsv -out out/bin [OPTIONS]\n\n\
         OPTIONS:\n\
         \t-contig, -i, --fasta <PATH>     Input assembly FASTA (plain or .gz)\n\
         \t-abund, -a, --depths <PATH>     Abundance table (MaxBin2 2-col or JGI depth.txt; repeatable)\n\
         \t-abund_list <PATH>              File listing abundance table paths (one per line)\n\
         \t--features <PATH>               Precomputed TNF+depth features TSV (alternative to -contig/-abund)\n\
         \t-out, -o, --out <PREFIX>        Output prefix (writes <prefix>.tsv, <prefix>.summary, optional FASTAs)\n\
         \t--write-fasta                   Write per-bin FASTAs (<prefix>.001.fasta, ...)\n\
         \t--out-bins-dir <DIR>            Optional directory for danaseq-rs per-bin FASTA files\n\
         \t--bin-prefix <STR>              Bin ID prefix for .tsv output (default: maxbin_rs)\n\
         \t-min_contig_length, -m <INT>    Minimum contig length in bp (default: 1000)\n\
         \t-max_iteration <INT>            Maximum EM iterations (default: 50)\n\
         \t-prob_threshold <FLOAT>         Posterior probability threshold for assignment (default: 0.9)\n\
         \t-thread, -t, --threads <INT>    Worker threads (default: 4)\n\
         \t-markerset <107|40>             Single-copy marker set size (default: 107)\n\
         \t--markers <PATH>                Precomputed marker hits (JSON, contig\\tmarker TSV, or HMMER tblout)\n\
         \t--hmm-bin <PATH>                Optional external hmmscan-rs/hmmsearch executable\n\
         \t--hmm-db <PATH>                 Optional HMM database path (used with --hmm-bin)\n\
         \t--orf-bin <PATH>                Optional external orfcall-rs executable (used with --hmm-bin)\n\
         \t--min-bin-bp <INT>              Minimum total bin size in bp (default: 0)\n\
         \t--min-depth <FLOAT>             Minimum total depth across samples when abundance is supplied (default: 1e-6)\n\
         \t--tnf-metric <euclidean|clr>    TNF distance metric (default: euclidean)\n\
         \t--seed <INT>                    Deterministic RNG seed (default: 42)\n\
         \t-h, --help                      Print this help\n\
         \t-v, --version                   Print version"
    );
}

fn parse_args() -> Result<Config, String> {
    let args: Vec<String> = env::args().collect();
    if args.len() <= 1 {
        print_usage();
        process::exit(1);
    }
    if args.iter().skip(1).any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }
    if args.iter().skip(1).any(|a| a == "-v" || a == "--version" || a == "-version") {
        println!("maxbin-rs 0.1.0");
        process::exit(0);
    }
    parse_args_from(&args)
}

fn parse_args_from(args: &[String]) -> Result<Config, String> {

    let mut cfg = Config {
        fasta: None,
        abund_files: Vec::new(),
        abund_list: None,
        features: None,
        markers_path: None,
        hmm_bin: None,
        hmm_db: None,
        orf_bin: None,
        out_prefix: PathBuf::new(),
        out_bins_dir: None,
        bin_prefix: "maxbin_rs".to_string(),
        write_fasta: false,
        min_contig_length: 1000,
        max_iteration: 50,
        prob_threshold: 0.9,
        threads: 4,
        markerset: 107,
        min_bin_bp: 0,
        min_depth: 1e-6,
        tnf_metric: TnfMetric::Euclidean,
        seed: 42,
    };

    let mut i = 1usize;
    // Allow optional `bin` subcommand for danaseq-rs parity.
    if args.get(1).map(|s| s.as_str()) == Some("bin") {
        i = 2;
    }

    while i < args.len() {
        let flag = args[i].as_str();
        let next_val = |idx: &mut usize| -> Result<String, String> {
            *idx += 1;
            args.get(*idx)
                .cloned()
                .ok_or_else(|| format!("Missing value for {}", flag))
        };
        match flag {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-v" | "--version" | "-version" => {
                println!("maxbin-rs 0.1.0");
                process::exit(0);
            }
            "-contig" | "--contig" | "-i" | "--fasta" => {
                cfg.fasta = Some(PathBuf::from(next_val(&mut i)?));
            }
            "-abund" | "--abund" | "-a" | "--depths" | "-d" => {
                cfg.abund_files.push(PathBuf::from(next_val(&mut i)?));
            }
            "-abund_list" | "--abund_list" | "--abund-list" => {
                cfg.abund_list = Some(PathBuf::from(next_val(&mut i)?));
            }
            "--features" => {
                cfg.features = Some(PathBuf::from(next_val(&mut i)?));
            }
            "--markers" => {
                cfg.markers_path = Some(PathBuf::from(next_val(&mut i)?));
            }
            "--hmm-bin" => {
                cfg.hmm_bin = Some(PathBuf::from(next_val(&mut i)?));
            }
            "--hmm-db" => {
                cfg.hmm_db = Some(PathBuf::from(next_val(&mut i)?));
            }
            "--orf-bin" => {
                cfg.orf_bin = Some(PathBuf::from(next_val(&mut i)?));
            }
            "-out" | "--out" | "-o" => {
                cfg.out_prefix = PathBuf::from(next_val(&mut i)?);
            }
            "--out-bins-dir" | "--bins-dir" => {
                cfg.out_bins_dir = Some(PathBuf::from(next_val(&mut i)?));
            }
            "--bin-prefix" => {
                cfg.bin_prefix = next_val(&mut i)?;
            }
            "--write-fasta" | "--write_fasta" => {
                cfg.write_fasta = true;
            }
            "-min_contig_length" | "--min_contig_length" | "--min-contig-length" | "--min-len"
            | "-m" => {
                cfg.min_contig_length = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for -min_contig_length".to_string())?;
            }
            "-max_iteration" | "--max_iteration" | "--max-iteration" => {
                cfg.max_iteration = next_val(&mut i)?
                    .parse::<usize>()
                    .map_err(|_| "Invalid integer for -max_iteration".to_string())?
                    .max(1);
            }
            "-prob_threshold" | "--prob_threshold" | "--prob-threshold" => {
                let raw = next_val(&mut i)?;
                cfg.prob_threshold = raw
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid float for -prob_threshold: '{}'", raw))?;
                if !cfg.prob_threshold.is_finite() || !(0.0..=1.0).contains(&cfg.prob_threshold) {
                    return Err(format!(
                        "-prob_threshold must be a finite number in [0.0, 1.0], got '{}'",
                        raw
                    ));
                }
            }
            "-thread" | "--thread" | "--threads" | "-t" => {
                cfg.threads = next_val(&mut i)?
                    .parse::<usize>()
                    .map_err(|_| "Invalid integer for -thread".to_string())?
                    .max(1);
            }
            "-markerset" | "--markerset" => {
                cfg.markerset = next_val(&mut i)?
                    .parse::<usize>()
                    .map_err(|_| "Invalid integer for -markerset".to_string())?;
                if cfg.markerset != 107 && cfg.markerset != 40 {
                    return Err("-markerset must be 107 or 40".to_string());
                }
            }
            "--min-bin-bp" => {
                cfg.min_bin_bp = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --min-bin-bp".to_string())?;
            }
            "--min-depth" => {
                cfg.min_depth = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid float for --min-depth".to_string())?;
                if !cfg.min_depth.is_finite() || cfg.min_depth < 0.0 {
                    return Err("--min-depth must be a non-negative finite number".to_string());
                }
            }
            "--tnf-metric" => {
                cfg.tnf_metric = TnfMetric::from_str(&next_val(&mut i)?)?;
            }
            "--seed" => {
                cfg.seed = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --seed".to_string())?;
            }
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if cfg.out_prefix.as_os_str().is_empty() {
        return Err("Missing required argument: -out <prefix>".to_string());
    }
    if cfg.fasta.is_none() && cfg.features.is_none() {
        return Err("Either -contig <fasta> or --features <features.tsv> is required".to_string());
    }
    if (cfg.write_fasta || cfg.out_bins_dir.is_some()) && cfg.fasta.is_none() {
        return Err("--write-fasta and --out-bins-dir require -contig <fasta>".to_string());
    }
    Ok(cfg)
}

fn derive_output_paths(out_arg: &Path) -> (PathBuf, PathBuf, PathBuf, String) {
    let s = out_arg.to_string_lossy();
    if let Some(stripped) = s.strip_suffix(".tsv") {
        let prefix = PathBuf::from(stripped);
        let summary = PathBuf::from(format!("{}.summary", stripped));
        let stem = prefix
            .file_name()
            .map(|x| x.to_string_lossy().into_owned())
            .unwrap_or_else(|| "bin".to_string());
        (out_arg.to_path_buf(), summary, prefix, stem)
    } else {
        let tsv = PathBuf::from(format!("{}.tsv", s));
        let summary = PathBuf::from(format!("{}.summary", s));
        let stem = out_arg
            .file_name()
            .map(|x| x.to_string_lossy().into_owned())
            .unwrap_or_else(|| "bin".to_string());
        (tsv, summary, out_arg.to_path_buf(), stem)
    }
}

fn run(cfg: Config) -> Result<(), String> {
    let t_total = Instant::now();
    let (out_tsv, summary_path, fasta_prefix, fasta_stem) = derive_output_paths(&cfg.out_prefix);

    // Stage 1: Load assembly/depths or precomputed features TSV.
    let t_io = Instant::now();
    let dataset = if let Some(ref feat_path) = cfg.features {
        load_features_tsv(feat_path, cfg.min_contig_length, cfg.tnf_metric)?
    } else {
        let fasta_path = cfg.fasta.as_ref().unwrap();
        let abund_paths = collect_abund_paths(&cfg.abund_files, cfg.abund_list.as_deref())?;
        load_fasta_and_abunds(fasta_path, &abund_paths, cfg.min_contig_length, cfg.tnf_metric)?
    };
    let (dataset, dropped_low_depth) = dataset.filter_min_depth(cfg.min_depth);
    if dropped_low_depth > 0 {
        eprintln!(
            "[maxbin-rs] Excluded {} zero/low-depth contigs (total depth < {:.2e})",
            dropped_low_depth, cfg.min_depth
        );
    }
    eprintln!(
        "[maxbin-rs] Loaded {} contigs (>={}bp), {} depth sample(s), metric={:?} ({:.2}s)",
        dataset.len(),
        cfg.min_contig_length,
        dataset.n_samples,
        cfg.tnf_metric,
        t_io.elapsed().as_secs_f64()
    );

    if dataset.is_empty() {
        write_tsv_and_summary(
            &dataset,
            &[],
            0,
            &out_tsv,
            &summary_path,
            &cfg.bin_prefix,
            &fasta_stem,
            None,
        )?;
        eprintln!("[maxbin-rs] No contigs met length threshold; emitted empty outputs.");
        return Ok(());
    }

    // Stage 2: Load optional markers (or invoke external hmmscan-rs when configured).
    let marker_index = if let Some(ref mk_path) = cfg.markers_path {
        let t_mk = Instant::now();
        let raw_mk = read_markers(mk_path, &dataset.name_to_idx)?;
        let idx = MarkerIndex::build(&dataset, &raw_mk, cfg.markerset);
        let n_ctg_mk = idx
            .contig_markers
            .iter()
            .filter(|v| !v.is_empty())
            .count();
        eprintln!(
            "[maxbin-rs] Loaded markers: {} contigs with hits, {} distinct markers (markerset={}) ({:.2}s)",
            n_ctg_mk,
            idx.n_markers,
            cfg.markerset,
            t_mk.elapsed().as_secs_f64()
        );
        Some(idx)
    } else if let (Some(ref hmm_bin), Some(ref hmm_db), Some(ref fasta_path)) =
        (&cfg.hmm_bin, &cfg.hmm_db, &cfg.fasta)
    {
        let t_mk = Instant::now();
        let raw_mk = run_external_hmm_markers(
            fasta_path,
            hmm_bin,
            hmm_db,
            cfg.orf_bin.as_deref(),
            cfg.threads,
            &fasta_prefix,
            &dataset.name_to_idx,
        )?;
        let idx = MarkerIndex::build(&dataset, &raw_mk, cfg.markerset);
        eprintln!(
            "[maxbin-rs] External HMM scan produced {} distinct markers ({:.2}s)",
            idx.n_markers,
            t_mk.elapsed().as_secs_f64()
        );
        Some(idx)
    } else {
        None
    };

    // Stage 3: Run MaxBin2 EM (seeding, parallel E-step, deterministic M-step, merge, chimera split).
    let t_em = Instant::now();
    let em_cfg = EmConfig {
        max_iterations: cfg.max_iteration,
        prob_threshold: cfg.prob_threshold,
        min_bin_bp: cfg.min_bin_bp,
        min_depth: cfg.min_depth,
        threads: cfg.threads,
        seed: cfg.seed,
        split_dup_threshold: 0.25,
    };
    let res = run_em(&dataset, marker_index.as_ref(), &em_cfg);
    eprintln!(
        "[maxbin-rs] EM finished: initial_K={} (marker_K={:?}), iters={} (converged={}), merges={}, chimera_splits={}, final_bins={} ({:.2}s)",
        res.initial_k,
        res.marker_k_est,
        res.iterations_run,
        res.converged,
        res.n_merges,
        res.n_chimera_splits,
        res.n_bins,
        t_em.elapsed().as_secs_f64()
    );

    // Stage 4: Validate/stage per-bin FASTAs before publishing .tsv and .summary so failures
    // preserve existing outputs.
    if cfg.write_fasta {
        let fasta_path = cfg.fasta.as_ref().unwrap();
        let fasta_prefix_str = fasta_prefix.to_string_lossy();
        let out_paths: Vec<PathBuf> = (0..res.n_bins)
            .map(|b| PathBuf::from(format!("{}.{:03}.fasta", fasta_prefix_str, b + 1)))
            .collect();
        write_bin_fastas(fasta_path, &dataset, &res.assignments, res.n_bins, &out_paths)?;
    }

    if let Some(ref dir) = cfg.out_bins_dir {
        let fasta_path = cfg.fasta.as_ref().unwrap();
        let out_paths: Vec<PathBuf> = (0..res.n_bins)
            .map(|b| dir.join(format!("{}_{:03}.fa", cfg.bin_prefix, b + 1)))
            .collect();
        write_bin_fastas(fasta_path, &dataset, &res.assignments, res.n_bins, &out_paths)?;
    }

    let comp_vec = marker_index
        .as_ref()
        .map(|mk| mk.completeness_per_bin(&res.assignments, res.n_bins));
    let summaries = write_tsv_and_summary(
        &dataset,
        &res.assignments,
        res.n_bins,
        &out_tsv,
        &summary_path,
        &cfg.bin_prefix,
        &fasta_stem,
        comp_vec.as_deref(),
    )?;

    let binned_ctgs: usize = summaries.iter().map(|s| s.n_contigs).sum();
    let binned_bp: usize = summaries.iter().map(|s| s.genome_size).sum();
    eprintln!(
        "[maxbin-rs] Done: {} bins, {}/{} contigs binned ({:.2} Mb), total {:.2}s",
        summaries.len(),
        binned_ctgs,
        dataset.len(),
        (binned_bp as f64) / 1e6,
        t_total.elapsed().as_secs_f64()
    );

    Ok(())
}

fn main() {
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(msg) => {
            eprintln!("[maxbin-rs] Error: {}", msg);
            process::exit(1);
        }
    };
    if let Err(msg) = run(cfg) {
        eprintln!("[maxbin-rs] Error: {}", msg);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::Dataset;
    use crate::markers::{select_marker_seeds, split_chimeric_bins};
    use crate::math::{log1p_depth, Rng64};
    use crate::tnf::{freqs_to_feature, CanonicalTnfMap, TnfLengthModel};
    use std::collections::{HashMap, HashSet};
    use std::fs;
    use std::io::Write;
    use std::mem::MaybeUninit;
    use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};

    /// Generates a synthetic DNA contig with genome-specific Markov dinucleotide/GC signature.
    fn synth_contig(rng: &mut Rng64, len: usize, probs: [f64; 4], motif: &[u8]) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut seq = Vec::with_capacity(len);
        let mut i = 0usize;
        while i < len {
            if !motif.is_empty() && rng.next_f64() < 0.14 && i + motif.len() <= len {
                seq.extend_from_slice(motif);
                i += motif.len();
            } else {
                let r = rng.next_f64();
                let mut acc = 0.0;
                let mut chosen = b'T';
                for k in 0..4 {
                    acc += probs[k];
                    if r <= acc {
                        chosen = bases[k];
                        break;
                    }
                }
                seq.push(chosen);
                i += 1;
            }
        }
        seq
    }

    fn build_synthetic_dataset(
        genomes: &[([f64; 4], &[u8], Vec<f32>, usize)],
        seed: u64,
        metric: TnfMetric,
    ) -> (Dataset, Vec<usize>) {
        let mut rng = Rng64::new(seed);
        let map = CanonicalTnfMap::new();
        let n_samples = genomes[0].2.len();

        let mut names = Vec::new();
        let mut name_to_idx = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut tnf_models = Vec::new();
        let mut depths = Vec::new();
        let mut log_depths = Vec::new();
        let mut mean_depth = Vec::new();
        let mut truth = Vec::new();

        for (g_idx, (probs, motif, g_depths, n_ctgs)) in genomes.iter().enumerate() {
            for c in 0..*n_ctgs {
                let len = 5000 + ((rng.next_u64() % 7000) as usize);
                let seq = synth_contig(&mut rng, len, *probs, motif);
                let (freqs, gc_val) = map.compute_freqs_and_gc(&seq);
                let idx = names.len();
                let cname = format!("g{}_c{:02}", g_idx, c);
                names.push(cname.clone());
                name_to_idx.insert(cname, idx);
                lengths.push(len);
                gc.push(gc_val);
                tnf.push(freqs_to_feature(&freqs, metric));
                tnf_models.push(TnfLengthModel::for_length(len, metric));

                let mut sum_d = 0.0f64;
                for &base_d in g_depths {
                    let jitter = 0.90 + 0.20 * (rng.next_f64() as f32);
                    let d = if base_d > 0.0 { base_d * jitter } else { 0.0 };
                    depths.push(d);
                    log_depths.push(log1p_depth(d));
                    sum_d += d as f64;
                }
                mean_depth.push((sum_d / n_samples.max(1) as f64) as f32);
                truth.push(g_idx);
            }
        }

        (
            Dataset {
                names,
                name_to_idx,
                lengths,
                gc,
                tnf,
                tnf_models,
                n_samples,
                depths,
                log_depths,
                mean_depth,
                metric,
            },
            truth,
        )
    }

    fn assert_perfect_partition(assignments: &[Option<usize>], truth: &[usize], expected_k: usize) {
        let mut bin_to_genomes: HashMap<usize, HashSet<usize>> = HashMap::new();
        let mut genome_to_bins: HashMap<usize, HashSet<usize>> = HashMap::new();
        let mut assigned = 0usize;
        for (i, &opt_b) in assignments.iter().enumerate() {
            if let Some(b) = opt_b {
                assigned += 1;
                bin_to_genomes.entry(b).or_default().insert(truth[i]);
                genome_to_bins.entry(truth[i]).or_default().insert(b);
            }
        }
        assert_eq!(assigned, truth.len(), "expected all contigs to be binned");
        assert_eq!(bin_to_genomes.len(), expected_k, "unexpected bin count");
        for (b, gs) in &bin_to_genomes {
            assert_eq!(gs.len(), 1, "bin {} mixed multiple genomes: {:?}", b, gs);
        }
        for (g, bs) in &genome_to_bins {
            assert_eq!(bs.len(), 1, "genome {} split across bins: {:?}", g, bs);
        }
    }

    #[test]
    fn test_single_sample_em_convergence() {
        let genomes = [
            ([0.36, 0.14, 0.14, 0.36], b"ATAT".as_slice(), vec![12.0], 10),
            ([0.25, 0.25, 0.25, 0.25], b"ACGT".as_slice(), vec![45.0], 10),
            ([0.14, 0.36, 0.36, 0.14], b"GCGC".as_slice(), vec![120.0], 10),
        ];
        let (ds, truth) = build_synthetic_dataset(&genomes, 101, TnfMetric::Euclidean);
        let cfg = EmConfig {
            max_iterations: 50,
            prob_threshold: 0.9,
            min_bin_bp: 0,
            min_depth: 1e-6,
            threads: 2,
            seed: 42,
            split_dup_threshold: 0.25,
        };
        let res = run_em(&ds, None, &cfg);
        assert!(res.converged);
        assert_eq!(res.n_bins, 3);
        assert_perfect_partition(&res.assignments, &truth, 3);
    }

    #[test]
    fn test_multi_sample_em_convergence_with_zero_samples() {
        // Genomes 0 and 1 share identical 50% GC/TNF background and total depth (~40),
        // separable only via differential multi-sample profiles containing zeros.
        let genomes = [
            ([0.25, 0.25, 0.25, 0.25], b"ACGT".as_slice(), vec![40.0, 0.0, 0.0, 10.0, 0.0], 10),
            ([0.25, 0.25, 0.25, 0.25], b"ACGT".as_slice(), vec![0.0, 40.0, 10.0, 0.0, 0.0], 10),
            ([0.35, 0.15, 0.15, 0.35], b"AATT".as_slice(), vec![0.0, 0.0, 35.0, 35.0, 0.0], 10),
            ([0.15, 0.35, 0.35, 0.15], b"GGCC".as_slice(), vec![15.0, 15.0, 0.0, 0.0, 60.0], 10),
        ];
        let (ds, truth) = build_synthetic_dataset(&genomes, 202, TnfMetric::Euclidean);
        let cfg = EmConfig {
            max_iterations: 50,
            prob_threshold: 0.9,
            min_bin_bp: 0,
            min_depth: 1e-6,
            threads: 2,
            seed: 42,
            split_dup_threshold: 0.25,
        };
        let res = run_em(&ds, None, &cfg);
        assert!(res.converged);
        assert_eq!(res.n_bins, 4);
        assert_perfect_partition(&res.assignments, &truth, 4);
    }

    #[test]
    fn test_marker_guided_k_initialization() {
        let genomes = [
            ([0.36, 0.14, 0.14, 0.36], b"ATAT".as_slice(), vec![10.0, 2.0], 8),
            ([0.25, 0.25, 0.25, 0.25], b"ACGT".as_slice(), vec![2.0, 30.0], 8),
            ([0.14, 0.36, 0.36, 0.14], b"GCGC".as_slice(), vec![50.0, 50.0], 8),
        ];
        let (ds, truth) = build_synthetic_dataset(&genomes, 303, TnfMetric::Euclidean);

        // Assign 8 distinct single-copy markers per genome (one per contig).
        let mut raw_mk: HashMap<String, Vec<String>> = HashMap::new();
        for g in 0..3 {
            for c in 0..8 {
                raw_mk.insert(format!("g{}_c{:02}", g, c), vec![format!("M{:02}", c + 1)]);
            }
        }
        let mk_idx = MarkerIndex::build(&ds, &raw_mk, 107);
        let (k_med, seeds) = select_marker_seeds(&ds, &mk_idx);
        assert_eq!(k_med, 3);
        assert_eq!(seeds.len(), 3);

        let seed_genomes: HashSet<usize> = seeds.iter().map(|&s| truth[s]).collect();
        assert_eq!(seed_genomes.len(), 3, "each genome should receive a marker seed");

        let cfg = EmConfig {
            max_iterations: 50,
            prob_threshold: 0.9,
            min_bin_bp: 0,
            min_depth: 1e-6,
            threads: 2,
            seed: 42,
            split_dup_threshold: 0.25,
        };
        let res = run_em(&ds, Some(&mk_idx), &cfg);
        assert_eq!(res.marker_k_est, Some(3));
        assert_perfect_partition(&res.assignments, &truth, 3);
    }

    #[test]
    fn test_post_em_marker_chimera_splitting() {
        let genomes = [
            ([0.35, 0.15, 0.15, 0.35], b"AATT".as_slice(), vec![15.0, 2.0], 10),
            ([0.15, 0.35, 0.35, 0.15], b"GGCC".as_slice(), vec![2.0, 40.0], 10),
        ];
        let (ds, truth) = build_synthetic_dataset(&genomes, 404, TnfMetric::Euclidean);

        let mut raw_mk: HashMap<String, Vec<String>> = HashMap::new();
        for g in 0..2 {
            for c in 0..10 {
                raw_mk.insert(format!("g{}_c{:02}", g, c), vec![format!("M{:02}", c + 1)]);
            }
        }
        let mk_idx = MarkerIndex::build(&ds, &raw_mk, 107);

        // Start with all 20 contigs artificially merged into 1 chimeric bin (100% duplicate rate).
        let mut assignments = vec![Some(0usize); ds.len()];
        let (new_n, n_splits) = split_chimeric_bins(&ds, &mk_idx, &mut assignments, 1, 0.25);
        assert_eq!(n_splits, 1);
        assert_eq!(new_n, 2);
        assert_perfect_partition(&assignments, &truth, 2);
    }

    #[test]
    fn test_deterministic_thread_parity() {
        let genomes = [
            ([0.34, 0.16, 0.16, 0.34], b"ATAT".as_slice(), vec![25.0, 5.0, 0.0], 12),
            ([0.25, 0.25, 0.25, 0.25], b"ACGT".as_slice(), vec![5.0, 40.0, 10.0], 12),
            ([0.16, 0.34, 0.34, 0.16], b"GCGC".as_slice(), vec![0.0, 8.0, 60.0], 12),
        ];
        let (ds, _) = build_synthetic_dataset(&genomes, 505, TnfMetric::Clr);
        let cfg1 = EmConfig {
            max_iterations: 50,
            prob_threshold: 0.9,
            min_bin_bp: 0,
            min_depth: 1e-6,
            threads: 1,
            seed: 42,
            split_dup_threshold: 0.25,
        };
        let mut cfg2 = cfg1.clone();
        cfg2.threads = 2;

        let r1 = run_em(&ds, None, &cfg1);
        let r2 = run_em(&ds, None, &cfg2);
        assert_eq!(r1.n_bins, r2.n_bins);
        assert_eq!(r1.iterations_run, r2.iterations_run);
        assert_eq!(r1.assignments, r2.assignments);
    }

    /// Minimal zlib gzip compressor used only inside unit tests to verify `.gz` input without external commands.
    fn gzip_compress(input: &[u8]) -> Vec<u8> {
        #[repr(C)]
        struct ZStream {
            next_in: *const u8,
            avail_in: c_uint,
            total_in: c_ulong,
            next_out: *mut u8,
            avail_out: c_uint,
            total_out: c_ulong,
            msg: *const c_char,
            state: *mut c_void,
            zalloc: *mut c_void,
            zfree: *mut c_void,
            opaque: *mut c_void,
            data_type: c_int,
            adler: c_ulong,
            reserved: c_ulong,
        }
        #[link(name = "z")]
        extern "C" {
            fn zlibVersion() -> *const c_char;
            fn deflateInit2_(
                strm: *mut ZStream,
                level: c_int,
                method: c_int,
                window_bits: c_int,
                mem_level: c_int,
                strategy: c_int,
                version: *const c_char,
                stream_size: c_int,
            ) -> c_int;
            fn deflate(strm: *mut ZStream, flush: c_int) -> c_int;
            fn deflateEnd(strm: *mut ZStream) -> c_int;
        }
        let mut strm: Box<ZStream> =
            Box::new(unsafe { MaybeUninit::<ZStream>::zeroed().assume_init() });
        let ret = unsafe {
            deflateInit2_(
                &mut *strm,
                6,
                8,
                31, // 15 + 16 for gzip header
                8,
                0,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        assert_eq!(ret, 0);
        let mut out = vec![0u8; input.len() + 1024];
        strm.next_in = input.as_ptr();
        strm.avail_in = input.len() as c_uint;
        strm.next_out = out.as_mut_ptr();
        strm.avail_out = out.len() as c_uint;
        let ret2 = unsafe { deflate(&mut *strm, 4 /* Z_FINISH */) };
        assert_eq!(ret2, 1 /* Z_STREAM_END */);
        let produced = strm.total_out as usize;
        unsafe {
            deflateEnd(&mut *strm);
        }
        out.truncate(produced);
        out
    }

    #[test]
    fn test_gzip_fasta_and_abund_list_and_summary_schema() {
        let tmp = env::temp_dir().join(format!("maxbin_rs_test_{}", process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();

        let mut rng = Rng64::new(707);
        let mut fasta_bytes = Vec::new();
        let mut s1_text = String::new();
        let mut s2_text = String::from("contigName\tcontigLen\ttotalAvgDepth\ts2.bam\ts2.bam-var\n");
        let mut mk_text = String::from("contig\tmarker\n");

        let specs = [
            ([0.36, 0.14, 0.14, 0.36], b"ATAT".as_slice(), 30.0f32, 2.0f32),
            ([0.14, 0.36, 0.36, 0.14], b"GCGC".as_slice(), 2.0f32, 45.0f32),
        ];
        for (g, (probs, motif, d1, d2)) in specs.iter().enumerate() {
            for c in 0..6 {
                let seq = synth_contig(&mut rng, 4000, *probs, motif);
                let name = format!("ctg_{}_{}", g, c);
                writeln!(fasta_bytes, ">{}\n{}", name, std::str::from_utf8(&seq).unwrap()).unwrap();
                s1_text.push_str(&format!("{}\t{:.2}\n", name, d1));
                s2_text.push_str(&format!("{}\t4000\t{:.2}\t{:.2}\t1.0\n", name, d2, d2));
                mk_text.push_str(&format!("{}\tM{:02}\n", name, c + 1));
            }
        }

        let fa_gz = tmp.join("asm.fa.gz");
        fs::write(&fa_gz, gzip_compress(&fasta_bytes)).unwrap();
        let ab1 = tmp.join("s1.abund");
        let ab2 = tmp.join("s2.jgi.txt");
        let ab_list = tmp.join("abund.list");
        let mk_tsv = tmp.join("markers.tsv");
        fs::write(&ab1, &s1_text).unwrap();
        fs::write(&ab2, &s2_text).unwrap();
        fs::write(&ab_list, format!("{}\n{}\n", ab1.display(), ab2.display())).unwrap();
        fs::write(&mk_tsv, &mk_text).unwrap();

        let out_prefix = tmp.join("out_bin");
        let cfg = Config {
            fasta: Some(fa_gz),
            abund_files: Vec::new(),
            abund_list: Some(ab_list),
            features: None,
            markers_path: Some(mk_tsv),
            hmm_bin: None,
            hmm_db: None,
            orf_bin: None,
            out_prefix: out_prefix.clone(),
            out_bins_dir: None,
            bin_prefix: "maxbin".to_string(),
            write_fasta: true,
            min_contig_length: 1000,
            max_iteration: 50,
            prob_threshold: 0.9,
            threads: 2,
            markerset: 107,
            min_bin_bp: 0,
            min_depth: 1e-6,
            tnf_metric: TnfMetric::Euclidean,
            seed: 42,
        };
        run(cfg).expect("end-to-end gzip pipeline failed");

        let summary_path = tmp.join("out_bin.summary");
        let tsv_path = tmp.join("out_bin.tsv");
        let fa1 = tmp.join("out_bin.001.fasta");
        let fa2 = tmp.join("out_bin.002.fasta");
        assert!(summary_path.exists());
        assert!(tsv_path.exists());
        assert!(fa1.exists());
        assert!(fa2.exists());

        let summary_txt = fs::read_to_string(&summary_path).unwrap();
        let lines: Vec<&str> = summary_txt.lines().collect();
        assert_eq!(
            lines[0],
            "Bin name\tAbundance\tCompleteness\tGenome size\tGC content"
        );
        assert_eq!(lines.len(), 3, "expected header + 2 bins in .summary");
        for row in &lines[1..] {
            let cols: Vec<&str> = row.split('\t').collect();
            assert_eq!(cols.len(), 5);
            assert!(cols[0].ends_with(".fasta"));
            assert!(cols[1].parse::<f64>().is_ok());
            assert!(cols[2].ends_with('%'));
            assert_eq!(cols[3].parse::<usize>().unwrap(), 24_000);
            let gc_v: f64 = cols[4].parse().unwrap();
            assert!(gc_v > 10.0 && gc_v < 90.0);
        }

        let tsv_txt = fs::read_to_string(&tsv_path).unwrap();
        let tsv_lines: Vec<&str> = tsv_txt.lines().collect();
        assert_eq!(tsv_lines.len(), 12);
        for line in tsv_lines {
            let parts: Vec<&str> = line.split('\t').collect();
            assert_eq!(parts.len(), 2);
            assert!(parts[1].starts_with("maxbin_"));
        }

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_missing_and_zero_depth_contigs_excluded_and_zero_match_errors() {
        let tmp = env::temp_dir().join(format!("maxbin_rs_missing_depth_{}", process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();

        let mut rng = Rng64::new(909);
        let mut fasta_txt = String::new();
        let mut partial_abund = String::from("contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\n");
        let mut mismatch_abund = String::from("contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\n");

        let specs = [
            ([0.36, 0.14, 0.14, 0.36], b"ATAT".as_slice(), 30.0f32, 2.0f32),
            ([0.14, 0.36, 0.36, 0.14], b"GCGC".as_slice(), 2.0f32, 45.0f32),
        ];
        for (g, (probs, motif, d1, d2)) in specs.iter().enumerate() {
            for c in 0..8 {
                let seq = synth_contig(&mut rng, 4000, *probs, motif);
                let name = format!("ctg_{}_{}", g, c);
                fasta_txt.push_str(&format!(">{}\n{}\n", name, std::str::from_utf8(&seq).unwrap()));
                if c < 6 {
                    // Covered contigs.
                    partial_abund.push_str(&format!(
                        "{}\t4000\t{:.2}\t{:.2}\t1.0\t{:.2}\t1.0\n",
                        name,
                        d1 + d2,
                        d1,
                        d2
                    ));
                } else if c == 6 {
                    // Explicitly zero-coverage contig.
                    partial_abund.push_str(&format!("{}\t4000\t0.0\t0.0\t0.0\t0.0\t0.0\n", name));
                }
                // c == 7 is intentionally omitted from partial_abund.
                mismatch_abund.push_str(&format!("wrong_id_{}_{}\t4000\t10.0\t10.0\t1.0\n", g, c));
            }
        }

        let fa_path = tmp.join("asm.fa");
        let partial_path = tmp.join("partial.jgi.txt");
        let mismatch_path = tmp.join("mismatch.jgi.txt");
        fs::write(&fa_path, &fasta_txt).unwrap();
        fs::write(&partial_path, &partial_abund).unwrap();
        fs::write(&mismatch_path, &mismatch_abund).unwrap();

        // 0% contig-ID overlap must return an error.
        let err = load_fasta_and_abunds(&fa_path, &[mismatch_path], 1000, TnfMetric::Euclidean)
            .err()
            .expect("expected error on 0% contig-ID match");
        assert!(err.contains("matched 0"), "unexpected error: {}", err);

        // Partial missing rows + explicit zero-depth rows must not spawn duplicate zero-only bins.
        let out_prefix = tmp.join("out_partial");
        let cfg = Config {
            fasta: Some(fa_path),
            abund_files: vec![partial_path],
            abund_list: None,
            features: None,
            markers_path: None,
            hmm_bin: None,
            hmm_db: None,
            orf_bin: None,
            out_prefix: out_prefix.clone(),
            out_bins_dir: None,
            bin_prefix: "maxbin".to_string(),
            write_fasta: false,
            min_contig_length: 1000,
            max_iteration: 50,
            prob_threshold: 0.9,
            threads: 2,
            markerset: 107,
            min_bin_bp: 0,
            min_depth: 1e-6,
            tnf_metric: TnfMetric::Euclidean,
            seed: 42,
        };
        run(cfg).expect("partial missing depth run failed");

        let tsv_txt = fs::read_to_string(tmp.join("out_partial.tsv")).unwrap();
        let mut bins = HashSet::new();
        let mut binned_names = HashSet::new();
        for line in tsv_txt.lines() {
            let parts: Vec<&str> = line.split('\t').collect();
            assert_eq!(parts.len(), 2);
            binned_names.insert(parts[0].to_string());
            bins.insert(parts[1].to_string());
        }
        assert_eq!(bins.len(), 2, "expected exactly 2 bins, got {:?}", bins);
        for g in 0..2 {
            assert!(!binned_names.contains(&format!("ctg_{}_6", g)));
            assert!(!binned_names.contains(&format!("ctg_{}_7", g)));
        }

        // Direct run_em call with zero-coverage contigs must also leave them unbinned.
        let genomes = [
            ([0.36, 0.14, 0.14, 0.36], b"ATAT".as_slice(), vec![25.0, 2.0], 8),
            ([0.14, 0.36, 0.36, 0.14], b"GCGC".as_slice(), vec![2.0, 35.0], 8),
            ([0.36, 0.14, 0.14, 0.36], b"ATAT".as_slice(), vec![0.0, 0.0], 8),
        ];
        let (ds, _) = build_synthetic_dataset(&genomes, 910, TnfMetric::Euclidean);
        let em_cfg = EmConfig {
            max_iterations: 50,
            prob_threshold: 0.9,
            min_bin_bp: 0,
            min_depth: 1e-6,
            threads: 2,
            seed: 42,
            split_dup_threshold: 0.25,
        };
        let res = run_em(&ds, None, &em_cfg);
        assert_eq!(res.n_bins, 2);
        for i in 16..24 {
            assert!(
                res.assignments[i].is_none(),
                "zero-depth contig {} was binned into {:?}",
                ds.names[i],
                res.assignments[i]
            );
        }

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_universal_40_canonical_alias_deduplication() {
        use crate::markers::UNIVERSAL_40_GROUPS;

        // Verify all 40 canonical groups have strictly disjoint alias accessions.
        assert_eq!(UNIVERSAL_40_GROUPS.len(), 40);
        let mut all_aliases = HashSet::new();
        for grp in &UNIVERSAL_40_GROUPS {
            assert!(!grp.is_empty());
            for &acc in *grp {
                assert!(
                    all_aliases.insert(acc),
                    "Duplicate accession {} in UNIVERSAL_40_GROUPS",
                    acc
                );
            }
        }

        // Build a synthetic dataset with 20 contigs from 1 genome carrying mixed-namespace
        // PFAM + TIGR + COG aliases of 20 universal genes (including same-contig cross-namespace
        // aliases and a cross-contig duplicate alias pair).
        let genomes = [([0.35, 0.15, 0.15, 0.35], b"ATAT".as_slice(), vec![20.0, 5.0], 20)];
        let (ds, _) = build_synthetic_dataset(&genomes, 4040, TnfMetric::Euclidean);

        let mut raw_markers: HashMap<String, Vec<String>> = HashMap::new();
        // Contigs 0..19 each carry all aliases (COG + PFAM + TIGR) of UNIVERSAL_40_GROUPS[i].
        for i in 0..20 {
            let aliases: Vec<String> = UNIVERSAL_40_GROUPS[i]
                .iter()
                .map(|s| s.to_string())
                .collect();
            raw_markers.insert(ds.names[i].clone(), aliases);
        }
        // Also add a non-universal marker that must be filtered out under markerset=40.
        raw_markers
            .get_mut(&ds.names[0])
            .unwrap()
            .push("PF99999".to_string());

        let idx = MarkerIndex::build(&ds, &raw_markers, 40);
        // Mixed PFAM+TIGR+COG aliases must collapse to exactly 20 canonical genes (not 50+).
        assert_eq!(idx.n_markers, 20);
        assert_eq!(idx.expected_set_size, 20);
        // Same-contig cross-namespace aliases must not be misclassified as paralogs.
        assert!(idx.is_single_copy.iter().all(|&sc| sc));

        let all_ctgs: Vec<usize> = (0..20).collect();
        let (uniq, dup) = idx.bin_marker_stats(&all_ctgs);
        assert_eq!(uniq, 20);
        assert_eq!(dup, 0);

        // Now add TIGR00981 (alias of COG0048/PF00164, group 3) onto contig 19 as well:
        // cross-contig aliases of the same universal gene must register as 1 duplicate (not 21 unique).
        raw_markers
            .get_mut(&ds.names[19])
            .unwrap()
            .push("TIGR00981".to_string());
        let idx_dup = MarkerIndex::build(&ds, &raw_markers, 40);
        assert_eq!(idx_dup.n_markers, 20);
        let (uniq_d, dup_d) = idx_dup.bin_marker_stats(&all_ctgs);
        assert_eq!(uniq_d, 20);
        assert_eq!(dup_d, 1);
    }

    fn tmp_dir(tag: &str) -> PathBuf {
        let dir = env::temp_dir().join(format!(
            "maxbin_rs_test_{}_{}_{}",
            tag,
            process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn write_feat1(path: &Path) {
        let mut s = String::from("contig\tlength\td_0\tv_0");
        for k in 0..136 {
            s.push_str(&format!("\ttnf_{}", k));
        }
        s.push('\n');
        for i in 0..8 {
            s.push_str(&format!("r{}\t2300\t{}\t3", i, i + 1));
            for k in 0..136 {
                s.push_str(if k == i { "\t1" } else { "\t0" });
            }
            s.push('\n');
        }
        std::fs::write(path, s).unwrap();
    }

    #[test]
    fn test_depth_header_schema_and_nonfinite_rejection() {
        let dir = tmp_dir("depth_schema");

        // 3-column JGI summary: read totalAvgDepth only, never contigLen.
        let jgi3 = dir.join("jgi3.tsv");
        std::fs::write(&jgi3, "contigName\tcontigLen\ttotalAvgDepth\nr0\t3\t0\n").unwrap();
        let dt3 = io::read_single_depth_file(&jgi3).unwrap();
        assert_eq!(dt3.n_samples, 1);
        assert_eq!(dt3.rows["r0"], vec![0.0]);

        // Plain TSV starting with contigName: preserve all 3 columns A, B, C.
        let plain = dir.join("plain.tsv");
        std::fs::write(&plain, "contigName\tA\tB\tC\nr0\t5\t0\t0\n").unwrap();
        let dtp = io::read_single_depth_file(&plain).unwrap();
        assert_eq!(dtp.n_samples, 3);
        assert_eq!(dtp.rows["r0"], vec![5.0, 0.0, 0.0]);

        // Standard paired JGI table with -var columns.
        let paired = dir.join("paired.tsv");
        std::fs::write(
            &paired,
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\n\
             r0\t2300\t15.0\t10.0\t2.5\t20.0\t4.0\n",
        )
        .unwrap();
        let dtv = io::read_single_depth_file(&paired).unwrap();
        assert_eq!(dtv.n_samples, 2);
        assert_eq!(dtv.rows["r0"], vec![10.0, 20.0]);

        // Non-finite depth cell and CLI prob_threshold must fail explicitly.
        let bad = dir.join("bad.tsv");
        std::fs::write(&bad, "contigName\tA\nr0\tNaN\n").unwrap();
        assert!(io::read_single_depth_file(&bad).is_err());

        let args = vec![
            "maxbin-rs".to_string(),
            "--features".to_string(),
            "f.tsv".to_string(),
            "-out".to_string(),
            dir.join("o.tsv").to_string_lossy().into_owned(),
            "-prob_threshold".to_string(),
            "NaN".to_string(),
        ];
        assert!(parse_args_from(&args).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_companion_fasta_export_validation_and_sentinel_preservation() {
        let dir = tmp_dir("fasta_join");
        let feat = dir.join("feat1.tsv");
        write_feat1(&feat);
        let out_tsv = dir.join("out.tsv");
        let bins_dir = dir.join("bins");

        let run_case = |fa_body: &str| -> Result<(), String> {
            let fa = dir.join("asm.fa");
            std::fs::write(&fa, fa_body).unwrap();
            std::fs::write(&out_tsv, "SENTINEL\tKEEP\n").unwrap();
            let _ = std::fs::remove_dir_all(&bins_dir);
            let args = vec![
                "maxbin-rs".to_string(),
                "--features".to_string(),
                feat.to_string_lossy().into_owned(),
                "-contig".to_string(),
                fa.to_string_lossy().into_owned(),
                "-out".to_string(),
                out_tsv.to_string_lossy().into_owned(),
                "--out-bins-dir".to_string(),
                bins_dir.to_string_lossy().into_owned(),
                "--min-bin-bp".to_string(),
                "1".to_string(),
                "-prob_threshold".to_string(),
                "0".to_string(),
                "-thread".to_string(),
                "1".to_string(),
            ];
            let cfg = parse_args_from(&args)?;
            run(cfg)
        };

        // 1. No overlap: must fail, preserve sentinel TSV, create zero bin files.
        let err = run_case(">unrelated\nACGT\n").expect_err("no-overlap FASTA must fail");
        assert!(err.contains("missing"), "unexpected error: {}", err);
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");
        assert!(!bins_dir.exists());

        // 2. One missing ID (r0..r6): must fail, preserve sentinel TSV.
        let mut one_missing = String::new();
        for i in 0..7 {
            one_missing.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        let err = run_case(&one_missing).expect_err("one-missing FASTA must fail");
        assert!(err.contains("missing"), "unexpected error: {}", err);
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        // 3. Duplicate ID: must fail, preserve sentinel TSV.
        let mut dup = String::from(">r0\nACGTACGT\n");
        for i in 0..8 {
            dup.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        let err = run_case(&dup).expect_err("duplicate-ID FASTA must fail");
        assert!(err.contains("Duplicate"), "unexpected error: {}", err);
        assert_eq!(std::fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        // 4. Matching control: succeeds with non-empty bin FASTAs covering all 8 records.
        let mut matching = String::new();
        for i in 0..8 {
            matching.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        run_case(&matching).expect("matching FASTA control must succeed");
        let tsv_content = std::fs::read_to_string(&out_tsv).unwrap();
        assert_eq!(tsv_content.lines().count(), 8);
        let mut total_fa_records = 0usize;
        for entry in std::fs::read_dir(&bins_dir).unwrap() {
            let txt = std::fs::read_to_string(entry.unwrap().path()).unwrap();
            assert!(!txt.is_empty(), "bin FASTA must not be zero bytes");
            total_fa_records += txt.lines().filter(|l| l.starts_with('>')).count();
        }
        assert_eq!(total_fa_records, 8);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
