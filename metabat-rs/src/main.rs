mod graph;
mod io;
mod lpa;
mod math;
mod tnf;

use graph::{build_core_graph, GraphParams};
use io::{load_fasta_and_depths, load_features_tsv, write_bin_fastas, write_contig2bin};
use lpa::{polish_and_recruit, run_weighted_lpa};

use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

struct Config {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    features: Option<PathBuf>,
    out_tsv: PathBuf,
    bins_dir: Option<PathBuf>,
    bin_prefix: String,
    min_contig_len: usize,
    core_min_len: usize,
    min_cls_size: usize,
    min_s: f64,
    min_cv: f32,
    min_cv_sum: f32,
    max_edges: usize,
    threads: usize,
    seed: u64,
    enable_recruitment: bool,
}

fn print_usage() {
    eprintln!(
        "metabat-rs 0.1.0 — Zero-dependency pure-Rust MetaBAT2-inspired metagenomic binner\n\n\
         ALGORITHM NOTES:\n\
         \tUses unit-L2 Hellinger 4-mer TNF with analytic finite-length variance logistic,\n\
         \tNormal/Poisson abundance overlap, and gated geometric-mean edge weights\n\
         \tw = s_tnf^(1-alpha(M)) * s_abd^alpha(M). Core graph clusters contigs >= --core-min-len\n\
         \t(2500 bp); contigs in [-m, --core-min-len) (default [1500, 2500)) enter recruitment only.\n\n\
         USAGE:\n\
         \tmetabat-rs -i assembly.fa -a jgi_depths.txt -o out_bins.tsv [OPTIONS]\n\
         \tmetabat-rs --features features.tsv -o out_bins.tsv [OPTIONS]\n\n\
         OPTIONS:\n\
         \t-i, --fasta <PATH>          Input assembly FASTA\n\
         \t-a, --depths <PATH>         JGI depths table (mean + -var) or plain contig\\tdepth TSV\n\
         \t--features <PATH>           Precomputed TNF+depth features TSV (alternative to -i/-a)\n\
         \t-o, --out <PATH>            Output contig2bin TSV (required)\n\
         \t--bins-dir <DIR>            Optional directory for per-bin FASTA output (requires -i)\n\
         \t--bin-prefix <STR>          Bin ID prefix (default: metabat_rs)\n\
         \t-m, --min-contig-len <INT>  Minimum contig length in bp, recruitment floor (default: 1500)\n\
         \t--core-min-len <INT>        Core graph minimum contig length in bp (default: 2500)\n\
         \t-s, --min-cls-size <INT>    Minimum total bin size in bp (default: 200000)\n\
         \t--min-s <FLOAT>             Minimum edge score in 1..99 (default: 60)\n\
         \t-x, --minCV <FLOAT>         Minimum per-sample mean coverage (default: 1.0)\n\
         \t--minCVSum <FLOAT>          Minimum sum of coverages >= minCV across samples (default: 1.0)\n\
         \t--max-edges <INT>           Maximum edges per node in core graph (default: 200)\n\
         \t-t, --threads <INT>         Worker threads (default: 4)\n\
         \t--seed <INT>                Deterministic RNG seed (default: 42)\n\
         \t--no-add                    Disable iterative recruitment of smaller contigs\n\
         \t-h, --help                  Print this help"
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
    parse_args_from(&args)
}

fn parse_args_from(args: &[String]) -> Result<Config, String> {

    let mut cfg = Config {
        fasta: None,
        depths: None,
        features: None,
        out_tsv: PathBuf::new(),
        bins_dir: None,
        bin_prefix: "metabat_rs".to_string(),
        min_contig_len: 1500,
        core_min_len: 2500,
        min_cls_size: 200_000,
        min_s: 60.0,
        min_cv: 1.0,
        min_cv_sum: 1.0,
        max_edges: 200,
        threads: 4,
        seed: 42,
        enable_recruitment: true,
    };

    let mut i = 1usize;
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
            "-i" | "--inFile" | "--fasta" => cfg.fasta = Some(PathBuf::from(next_val(&mut i)?)),
            "-a" | "--abdFile" | "--depths" => cfg.depths = Some(PathBuf::from(next_val(&mut i)?)),
            "--features" => cfg.features = Some(PathBuf::from(next_val(&mut i)?)),
            "-o" | "--outFile" | "--out" => cfg.out_tsv = PathBuf::from(next_val(&mut i)?),
            "--bins-dir" | "--out-bins-dir" => cfg.bins_dir = Some(PathBuf::from(next_val(&mut i)?)),
            "--bin-prefix" => cfg.bin_prefix = next_val(&mut i)?,
            "-m" | "--min-contig-len" | "--minContig" => {
                cfg.min_contig_len = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for -m / --min-contig-len".to_string())?;
            }
            "--core-min-len" => {
                cfg.core_min_len = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --core-min-len".to_string())?;
            }
            "-s" | "--min-cls-size" | "--minClsSize" => {
                cfg.min_cls_size = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --min-cls-size".to_string())?;
            }
            "--min-s" | "--minS" => {
                cfg.min_s = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid float for --min-s".to_string())?;
                if !cfg.min_s.is_finite() || !(1.0..=99.0).contains(&cfg.min_s) {
                    return Err("--min-s must be a finite number in [1, 99]".to_string());
                }
            }
            "-x" | "--minCV" | "--min-cv" => {
                cfg.min_cv = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid float for -x / --minCV".to_string())?;
                if !cfg.min_cv.is_finite() || cfg.min_cv < 0.0 {
                    return Err("-x / --minCV must be a non-negative finite number".to_string());
                }
            }
            "--minCVSum" | "--min-cv-sum" => {
                cfg.min_cv_sum = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid float for --minCVSum".to_string())?;
                if !cfg.min_cv_sum.is_finite() || cfg.min_cv_sum < 0.0 {
                    return Err("--minCVSum must be a non-negative finite number".to_string());
                }
            }
            "--max-edges" | "--maxEdges" => {
                cfg.max_edges = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --max-edges".to_string())?;
            }
            "-t" | "--threads" | "--numThreads" => {
                cfg.threads = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --threads".to_string())?;
            }
            "--seed" => {
                cfg.seed = next_val(&mut i)?
                    .parse()
                    .map_err(|_| "Invalid integer for --seed".to_string())?;
            }
            "--no-add" | "--noAdd" => cfg.enable_recruitment = false,
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if cfg.out_tsv.as_os_str().is_empty() {
        return Err("Missing required argument: -o / --out <out_tsv>".to_string());
    }
    if cfg.fasta.is_none() && cfg.features.is_none() {
        return Err("Either -i <assembly.fa> or --features <features.tsv> is required".to_string());
    }
    if cfg.bins_dir.is_some() && cfg.fasta.is_none() {
        return Err("--bins-dir requires -i <assembly.fa>".to_string());
    }
    cfg.threads = cfg.threads.max(1);
    cfg.core_min_len = cfg.core_min_len.max(cfg.min_contig_len);
    Ok(cfg)
}

fn run(cfg: Config) -> Result<(), String> {
    let t_total = Instant::now();

    // Stage 1: Load assembly/depths or precomputed features.
    let t1 = Instant::now();
    let ds = if let Some(ref feat_path) = cfg.features {
        load_features_tsv(feat_path, cfg.min_contig_len)?
    } else {
        load_fasta_and_depths(
            cfg.fasta.as_ref().unwrap(),
            cfg.depths.as_deref(),
            cfg.min_contig_len,
        )?
    };
    let (ds, n_dropped_cv) = ds.filter_min_cv(cfg.min_cv, cfg.min_cv_sum);
    if n_dropped_cv > 0 {
        eprintln!(
            "[metabat-rs] Filtered {} contigs below minCV={:.2} / minCVSum={:.2}",
            n_dropped_cv, cfg.min_cv, cfg.min_cv_sum
        );
    }
    let n_total = ds.len();
    let total_bp: usize = ds.lengths.iter().sum();

    let core_ids: Vec<usize> = (0..n_total)
        .filter(|&i| ds.lengths[i] >= cfg.core_min_len)
        .collect();
    let core_lengths: Vec<usize> = core_ids.iter().map(|&i| ds.lengths[i]).collect();

    eprintln!(
        "[metabat-rs] Stage 1 load: {} contigs (>={} bp, {:.2} Mb), {} core (>={} bp), {} samples (has_var={}) ({:.2}s)",
        n_total,
        cfg.min_contig_len,
        total_bp as f64 / 1e6,
        core_ids.len(),
        cfg.core_min_len,
        ds.n_samples,
        ds.has_var,
        t1.elapsed().as_secs_f64()
    );

    if n_total == 0 {
        write_contig2bin(&cfg.out_tsv, &ds.names, &[], &cfg.bin_prefix)?;
        if n_dropped_cv > 0 {
            eprintln!(
                "[metabat-rs] Done: 0 bins (all {} contigs were filtered by minCV/minCVSum).",
                n_dropped_cv
            );
        } else {
            eprintln!("[metabat-rs] Done: 0 bins (no contigs passed length filter).");
        }
        return Ok(());
    }

    // Stage 2: Sparse adaptive k-NN graph over core contigs.
    let t2 = Instant::now();
    let params = GraphParams::from_cli(
        cfg.min_s,
        cfg.max_edges,
        ds.n_samples,
        cfg.threads,
        cfg.seed,
    )
    .with_min_cv(cfg.min_cv);
    let graph = build_core_graph(&ds, &core_ids, &params);
    eprintln!(
        "[metabat-rs] Stage 2 k-NN graph: {} nodes, {} undirected edges (min_s={:.0}, max_edges={}) ({:.2}s)",
        graph.n_nodes,
        graph.n_undirected_edges,
        cfg.min_s,
        cfg.max_edges,
        t2.elapsed().as_secs_f64()
    );

    // Stage 3: Weighted asynchronous Label Propagation + connected-component enforcement.
    let t3 = Instant::now();
    let (core_comp, lpa_iters) = run_weighted_lpa(&graph, &core_lengths, cfg.seed, 100);
    eprintln!(
        "[metabat-rs] Stage 3 weighted LPA: converged in {} iters ({:.2}s)",
        lpa_iters,
        t3.elapsed().as_secs_f64()
    );

    // Stage 4: Core polishing, iterative recruitment of smaller contigs, and min-cls-size filtering.
    let t4 = Instant::now();
    let (assignments, stats) = polish_and_recruit(
        &ds,
        &core_ids,
        &core_comp,
        &params,
        cfg.min_cls_size,
        cfg.enable_recruitment,
    );
    eprintln!(
        "[metabat-rs] Stage 4 polish+recruit: {} core seeds, ejected={}, recruited={}+{} ({:.2}s)",
        stats.n_core_bins_pre_filter,
        stats.n_outliers_ejected,
        stats.n_recruited_pass1,
        stats.n_recruited_pass2,
        t4.elapsed().as_secs_f64()
    );

    // Stage 5: Validate/stage per-bin FASTAs before publishing TSV so failures preserve existing outputs.
    if let Some(ref bdir) = cfg.bins_dir {
        let fasta_path = cfg.fasta.as_ref().unwrap();
        let n_fa = write_bin_fastas(fasta_path, bdir, &ds.names, &assignments, &cfg.bin_prefix)?;
        eprintln!(
            "[metabat-rs] Wrote {} bin FASTA contigs into {}",
            n_fa,
            bdir.display()
        );
    }
    let (n_bins, n_written) = write_contig2bin(&cfg.out_tsv, &ds.names, &assignments, &cfg.bin_prefix)?;

    eprintln!(
        "[metabat-rs] Done: {} bins (>={} bp), {} contigs binned ({:.2} Mb), total {:.2}s",
        n_bins,
        cfg.min_cls_size,
        n_written,
        stats.total_binned_bp as f64 / 1e6,
        t_total.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() {
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("Error: {}", e);
            process::exit(1);
        }
    };
    if let Err(e) = run(cfg) {
        eprintln!("Error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::Path;

    fn tmp_dir(tag: &str) -> PathBuf {
        let dir = env::temp_dir().join(format!(
            "metabat_rs_test_{}_{}_{}",
            tag,
            process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&dir).unwrap();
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
        fs::write(path, s).unwrap();
    }

    #[test]
    fn test_depth_header_schema_three_field_plain_and_paired() {
        let dir = tmp_dir("depth_schema");

        // 3-column JGI summary: contigLen must NOT be treated as a depth sample.
        let jgi3 = dir.join("jgi3.tsv");
        fs::write(&jgi3, "contigName\tcontigLen\ttotalAvgDepth\nr0\t3\t0\n").unwrap();
        let dt3 = io::read_jgi_depths(&jgi3).unwrap();
        assert_eq!(dt3.n_samples, 1);
        assert!(!dt3.has_var);
        assert_eq!(dt3.rows["r0"].0, vec![0.0]);

        // Plain TSV starting with contigName: A, B, C must all be preserved (not skipped).
        let plain = dir.join("plain.tsv");
        fs::write(&plain, "contigName\tA\tB\tC\nr0\t5\t0\t0\n").unwrap();
        let dtp = io::read_jgi_depths(&plain).unwrap();
        assert_eq!(dtp.n_samples, 3);
        assert!(!dtp.has_var);
        assert_eq!(dtp.rows["r0"].0, vec![5.0, 0.0, 0.0]);

        // Standard paired JGI table with -var columns.
        let paired = dir.join("paired.tsv");
        fs::write(
            &paired,
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\n\
             r0\t2300\t15.0\t10.0\t2.5\t20.0\t4.0\n",
        )
        .unwrap();
        let dtv = io::read_jgi_depths(&paired).unwrap();
        assert_eq!(dtv.n_samples, 2);
        assert!(dtv.has_var);
        assert_eq!(dtv.rows["r0"].0, vec![10.0, 20.0]);
        assert_eq!(dtv.rows["r0"].1, vec![2.5, 4.0]);

        // Non-finite depth cell must fail explicitly.
        let bad = dir.join("bad_nan.tsv");
        fs::write(&bad, "contigName\tA\nr0\tinf\n").unwrap();
        assert!(io::read_jgi_depths(&bad).is_err());

        let _ = fs::remove_dir_all(&dir);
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
            fs::write(&fa, fa_body).unwrap();
            fs::write(&out_tsv, "SENTINEL\tKEEP\n").unwrap();
            let _ = fs::remove_dir_all(&bins_dir);
            let args = vec![
                "metabat-rs".to_string(),
                "--features".to_string(),
                feat.to_string_lossy().into_owned(),
                "-i".to_string(),
                fa.to_string_lossy().into_owned(),
                "-o".to_string(),
                out_tsv.to_string_lossy().into_owned(),
                "--bins-dir".to_string(),
                bins_dir.to_string_lossy().into_owned(),
                "-s".to_string(),
                "1".to_string(),
                "--core-min-len".to_string(),
                "2000".to_string(),
                "-t".to_string(),
                "1".to_string(),
            ];
            let cfg = parse_args_from(&args)?;
            run(cfg)
        };

        // 1. No overlap: must error and preserve sentinel TSV without creating bin files.
        let err = run_case(">unrelated\nACGT\n").expect_err("no-overlap FASTA must fail");
        assert!(err.contains("missing"), "unexpected error: {}", err);
        assert_eq!(fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");
        assert!(!bins_dir.exists());

        // 2. One missing ID (r0..r6 only, missing r7): must error and preserve sentinel TSV.
        let mut one_missing = String::new();
        for i in 0..7 {
            one_missing.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        let err = run_case(&one_missing).expect_err("one-missing FASTA must fail");
        assert!(err.contains("missing"), "unexpected error: {}", err);
        assert_eq!(fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        // 3. Duplicate ID (r0 appears twice): must error and preserve sentinel TSV.
        let mut dup = String::from(">r0\nACGTACGT\n");
        for i in 0..8 {
            dup.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        let err = run_case(&dup).expect_err("duplicate-ID FASTA must fail");
        assert!(err.contains("Duplicate"), "unexpected error: {}", err);
        assert_eq!(fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\tKEEP\n");

        // 4. Matching control: succeeds, emits all 8 records, TSV updated.
        let mut matching = String::new();
        for i in 0..8 {
            matching.push_str(&format!(">r{}\nACGTACGT\n", i));
        }
        run_case(&matching).expect("matching FASTA control must succeed");
        let tsv_content = fs::read_to_string(&out_tsv).unwrap();
        assert_eq!(tsv_content.lines().count(), 8);
        let fa_files: Vec<_> = fs::read_dir(&bins_dir)
            .unwrap()
            .filter_map(|e| e.ok())
            .collect();
        assert!(!fa_files.is_empty());
        let mut total_fa_records = 0usize;
        for f in fa_files {
            let txt = fs::read_to_string(f.path()).unwrap();
            assert!(!txt.is_empty());
            total_fa_records += txt.lines().filter(|l| l.starts_with('>')).count();
        }
        assert_eq!(total_fa_records, 8);

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_complete_id_mismatch_fails_distinct_from_length_filter() {
        let dir = tmp_dir("id_mismatch");
        let fa = dir.join("a.fa");
        fs::write(&fa, ">r0\nACGTACGTACGT\n").unwrap();
        let depth_mismatch = dir.join("d_mismatch.tsv");
        fs::write(&depth_mismatch, "contigName\tA\nr9\t10.0\n").unwrap();

        // Complete ID mismatch with nonempty FASTA passing min_len must return an error.
        let err = load_fasta_and_depths(&fa, Some(&depth_mismatch), 1)
            .err()
            .expect("complete ID mismatch must fail");
        assert!(err.contains("matched 0"), "unexpected error: {}", err);

        // Genuine length filter (no contigs >= 100 bp) succeeds with 0 contigs.
        let ds_empty = load_fasta_and_depths(&fa, Some(&depth_mismatch), 100).unwrap();
        assert_eq!(ds_empty.len(), 0);

        // Non-finite --min-s must fail CLI validation.
        let args = vec![
            "metabat-rs".to_string(),
            "-i".to_string(),
            fa.to_string_lossy().into_owned(),
            "-o".to_string(),
            dir.join("o.tsv").to_string_lossy().into_owned(),
            "--min-s".to_string(),
            "NaN".to_string(),
        ];
        assert!(parse_args_from(&args).is_err());

        let _ = fs::remove_dir_all(&dir);
    }
}
