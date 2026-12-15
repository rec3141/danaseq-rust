//! CLI entrypoint for `fastsne-rs`: pure-Rust 2D t-SNE, UMAP, and windowed k-mer embedding.

use std::env;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use fastsne_rs::features::{
    append_depths_with_stats, load_fasta_features, load_matrix_tsv, write_embedding_tsv,
    FastaConfig, Transform,
};
use fastsne_rs::knn::{build_knn, Metric};
use fastsne_rs::pca::{init_pca_2d, randomized_pca};
use fastsne_rs::svg::{load_labels_tsv, write_scatter_svg};
use fastsne_rs::tsne::{build_symmetric_p, calibrate_perplexity, run_tsne, TsneConfig};
use fastsne_rs::umap::{run_umap, UmapConfig};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Method {
    Tsne,
    Umap,
}

struct CliArgs {
    fasta: Option<PathBuf>,
    matrix: Option<PathBuf>,
    depths: Option<PathBuf>,
    depth_weight: f64,
    kmer: usize,
    min_len: usize,
    window: Option<usize>,
    step: Option<usize>,
    transform: Option<Transform>,
    pca_dims: usize,
    method: Method,
    metric: Metric,
    perplexity: f64,
    theta: f64,
    max_iter: Option<usize>,
    early_exag: f64,
    early_exag_iter: usize,
    learning_rate: Option<f64>,
    n_neighbors: usize,
    min_dist: f64,
    neg_sample_rate: usize,
    exact_knn: bool,
    knn_threshold: usize,
    threads: usize,
    seed: u64,
    output: Option<PathBuf>,
    svg: Option<PathBuf>,
    labels: Option<PathBuf>,
    title: Option<String>,
}

fn print_usage() {
    eprintln!(
        "fastsne-rs 0.1.0 — pure-Rust multi-threaded 2D t-SNE, UMAP & windowed k-mer embedding

USAGE:
    fastsne-rs embed [OPTIONS] --output <out.tsv>

INPUT (one required):
    --fasta <path>           Plain or .gz FASTA contigs
    --matrix <tsv>           Generic feature matrix TSV (id + numeric columns; plain or .gz)
    --depths <depths.txt>    Optional JGI depths.txt or 2-col contig depth join
    --depth-weight <f64>     Relative scale of appended depth columns [default: 1.0]

FASTA / FEATURE OPTIONS:
    --kmer <4|5>             Canonical RC-merged k-mer size (136-d or 512-d) [default: 5]
    --min-len <bp>           Minimum contig length [default: 2500]
    --window <bp>            Tile contigs into fixed-length windows (id:start-end)
    --step <bp>              Sliding window step [default: --window (non-overlapping)]
    --transform <mode>       l1 | clr | fourth-root | none [default: l1 for FASTA, none for matrix]
    --pca-dims <N>           Randomized SVD PCA dimensions (0 disables) [default: 50]

EMBEDDING OPTIONS:
    --method <tsne|umap>     Embedding algorithm [default: tsne]
    --metric <euclidean|cosine> Distance metric for k-NN [default: euclidean]
    --perplexity <f64>       t-SNE perplexity [default: 30.0]
    --theta <f64>            Barnes-Hut opening angle (0.0 = exact O(N^2)) [default: 0.5]
    --max-iter <N>           Iterations (t-SNE default: 750) or epochs (UMAP default: 200)
    --epochs <N>             Alias for --max-iter
    --early-exag <f64>       t-SNE early exaggeration factor [default: 12.0]
    --early-exag-iter <N>    t-SNE early exaggeration iterations [default: 250]
    --learning-rate <f64>    Step size (default: auto for t-SNE, 1.0 for UMAP)
    --n-neighbors <N>        UMAP neighborhood size [default: 15]
    --min-dist <f64>         UMAP min_dist parameter [default: 0.1]
    --neg-sample-rate <N>    UMAP negative samples per positive edge [default: 5]
    --exact-knn              Force exact parallel k-NN even when N > 5000
    --knn-threshold <N>      Switch from exact k-NN to RP-Tree + NN-Descent above N [default: 5000]

RUNTIME & OUTPUT:
    -o, --output <out.tsv>   Output TSV (id, contig_id, start, end, length_bp, gc, x, y)
    --svg <out.svg>          Optional standalone SVG scatter plot
    --labels <tsv>           Optional label TSV for SVG coloring (defaults to GC gradient)
    --title <text>           Optional SVG title
    --threads <N>            Worker threads [default: 2]
    --seed <u64>             Deterministic PRNG seed [default: 42]
    -h, --help               Print this help
    -V, --version            Print version"
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let raw: Vec<String> = env::args().skip(1).collect();
    if raw.is_empty() {
        print_usage();
        process::exit(0);
    }

    let mut idx = 0usize;
    match raw[0].as_str() {
        "-h" | "--help" | "help" => {
            print_usage();
            process::exit(0);
        }
        "-V" | "--version" | "version" => {
            println!("fastsne-rs 0.1.0");
            process::exit(0);
        }
        "embed" => {
            idx = 1;
        }
        _ => {}
    }

    let mut cli = CliArgs {
        fasta: None,
        matrix: None,
        depths: None,
        depth_weight: 1.0,
        kmer: 5,
        min_len: 2500,
        window: None,
        step: None,
        transform: None,
        pca_dims: 50,
        method: Method::Tsne,
        metric: Metric::Euclidean,
        perplexity: 30.0,
        theta: 0.5,
        max_iter: None,
        early_exag: 12.0,
        early_exag_iter: 250,
        learning_rate: None,
        n_neighbors: 15,
        min_dist: 0.1,
        neg_sample_rate: 5,
        exact_knn: false,
        knn_threshold: 5000,
        threads: 2,
        seed: 42,
        output: None,
        svg: None,
        labels: None,
        title: None,
    };

    let next_val = |args: &[String], i: &mut usize, flag: &str| -> Result<String, String> {
        *i += 1;
        if *i >= args.len() {
            Err(format!("missing value for {flag}"))
        } else {
            Ok(args[*i].clone())
        }
    };

    while idx < raw.len() {
        let arg = raw[idx].as_str();
        match arg {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("fastsne-rs 0.1.0");
                process::exit(0);
            }
            "--fasta" => cli.fasta = Some(PathBuf::from(next_val(&raw, &mut idx, arg)?)),
            "--matrix" => cli.matrix = Some(PathBuf::from(next_val(&raw, &mut idx, arg)?)),
            "--depths" => cli.depths = Some(PathBuf::from(next_val(&raw, &mut idx, arg)?)),
            "--depth-weight" => {
                cli.depth_weight = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --depth-weight".to_string())?;
            }
            "--kmer" => {
                cli.kmer = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --kmer".to_string())?;
            }
            "--min-len" => {
                cli.min_len = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --min-len".to_string())?;
            }
            "--window" => {
                let w: usize = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --window".to_string())?;
                cli.window = if w > 0 { Some(w) } else { None };
            }
            "--step" => {
                let s: usize = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --step".to_string())?;
                cli.step = if s > 0 { Some(s) } else { None };
            }
            "--transform" => {
                cli.transform = Some(Transform::parse(&next_val(&raw, &mut idx, arg)?)?);
            }
            "--pca-dims" => {
                cli.pca_dims = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --pca-dims".to_string())?;
            }
            "--method" => {
                let m = next_val(&raw, &mut idx, arg)?;
                cli.method = match m.to_ascii_lowercase().as_str() {
                    "tsne" | "t-sne" => Method::Tsne,
                    "umap" => Method::Umap,
                    _ => return Err(format!("unsupported --method '{m}' (expected tsne or umap)")),
                };
            }
            "--metric" => {
                cli.metric = Metric::parse(&next_val(&raw, &mut idx, arg)?)?;
            }
            "--perplexity" => {
                cli.perplexity = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --perplexity".to_string())?;
            }
            "--theta" => {
                cli.theta = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --theta".to_string())?;
            }
            "--max-iter" | "--epochs" => {
                cli.max_iter = Some(
                    next_val(&raw, &mut idx, arg)?
                        .parse()
                        .map_err(|_| format!("invalid {arg}"))?,
                );
            }
            "--early-exag" => {
                cli.early_exag = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --early-exag".to_string())?;
            }
            "--early-exag-iter" => {
                cli.early_exag_iter = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --early-exag-iter".to_string())?;
            }
            "--learning-rate" => {
                cli.learning_rate = Some(
                    next_val(&raw, &mut idx, arg)?
                        .parse()
                        .map_err(|_| "invalid --learning-rate".to_string())?,
                );
            }
            "--n-neighbors" => {
                cli.n_neighbors = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --n-neighbors".to_string())?;
            }
            "--min-dist" => {
                cli.min_dist = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --min-dist".to_string())?;
            }
            "--neg-sample-rate" => {
                cli.neg_sample_rate = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --neg-sample-rate".to_string())?;
            }
            "--exact-knn" => cli.exact_knn = true,
            "--knn-threshold" => {
                cli.knn_threshold = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --knn-threshold".to_string())?;
            }
            "--threads" | "-t" => {
                cli.threads = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --threads".to_string())?;
            }
            "--seed" => {
                cli.seed = next_val(&raw, &mut idx, arg)?
                    .parse()
                    .map_err(|_| "invalid --seed".to_string())?;
            }
            "-o" | "--output" => {
                cli.output = Some(PathBuf::from(next_val(&raw, &mut idx, arg)?));
            }
            "--svg" => cli.svg = Some(PathBuf::from(next_val(&raw, &mut idx, arg)?)),
            "--labels" => cli.labels = Some(PathBuf::from(next_val(&raw, &mut idx, arg)?)),
            "--title" => cli.title = Some(next_val(&raw, &mut idx, arg)?),
            other => return Err(format!("unknown argument '{other}'")),
        }
        idx += 1;
    }

    if cli.fasta.is_none() && cli.matrix.is_none() {
        return Err("one of --fasta or --matrix is required".into());
    }
    if cli.fasta.is_some() && cli.matrix.is_some() {
        return Err("specify only one of --fasta or --matrix".into());
    }
    if cli.output.is_none() {
        return Err("--output <out.tsv> is required".into());
    }
    Ok(cli)
}

fn run(cli: CliArgs) -> Result<(), String> {
    let t0 = Instant::now();
    let threads = cli.threads.max(1);

    // 1. Ingest features from FASTA or generic TSV matrix.
    let mut dataset = if let Some(ref fasta_path) = cli.fasta {
        let transform = cli.transform.unwrap_or(Transform::L1);
        let cfg = FastaConfig {
            kmer: cli.kmer,
            min_len: cli.min_len,
            window: cli.window,
            step: cli.step,
            transform,
            threads,
        };
        load_fasta_features(fasta_path, &cfg)?
    } else {
        let matrix_path = cli.matrix.as_ref().unwrap();
        let transform = cli.transform.unwrap_or(Transform::None);
        load_matrix_tsv(matrix_path, transform)?
    };

    if dataset.n_rows < 2 {
        return Err(format!(
            "need at least 2 items to embed (found {})",
            dataset.n_rows
        ));
    }

    if let Some(ref depth_path) = cli.depths {
        let stats = append_depths_with_stats(&mut dataset, depth_path, cli.depth_weight)?;
        eprintln!(
            "[fastsne-rs] joined {} depth column(s) ({}/{} items matched) from {}",
            stats.columns_added,
            stats.matched_rows,
            stats.total_rows,
            depth_path.display()
        );
    }
    let t_feat = t0.elapsed().as_secs_f64();

    // 2. Optional randomized PCA dimensionality reduction.
    let t_pca0 = Instant::now();
    let (work_data, work_dims, used_pca) =
        if cli.pca_dims > 0 && cli.pca_dims < dataset.n_dims && dataset.n_rows > 2 {
            let pca = randomized_pca(
                &dataset.data,
                dataset.n_rows,
                dataset.n_dims,
                cli.pca_dims,
                cli.seed,
                threads,
            );
            (pca.scores, pca.n_components, true)
        } else {
            (dataset.data, dataset.n_dims, false)
        };
    let t_pca = t_pca0.elapsed().as_secs_f64();

    // 3. Build sparse k-NN graph.
    let t_knn0 = Instant::now();
    let k = match cli.method {
        Method::Tsne => {
            let max_k = dataset.n_rows.saturating_sub(1);
            let want = (3.0 * cli.perplexity).round() as usize;
            want.max(15).min(max_k)
        }
        Method::Umap => cli.n_neighbors.min(dataset.n_rows.saturating_sub(1)).max(1),
    };
    let knn_mode = if cli.exact_knn || dataset.n_rows <= cli.knn_threshold {
        "exact"
    } else {
        "rp-nndescent"
    };
    let knn = build_knn(
        &work_data,
        dataset.n_rows,
        work_dims,
        k,
        cli.metric,
        cli.knn_threshold,
        cli.exact_knn,
        cli.seed,
        threads,
    );
    let t_knn = t_knn0.elapsed().as_secs_f64();

    // 4. Compute 2D embedding (t-SNE or UMAP) from PCA-2D initialization.
    let t_emb0 = Instant::now();
    let coords = match cli.method {
        Method::Tsne => {
            let max_iter = cli.max_iter.unwrap_or(750);
            let eff_perp = cli
                .perplexity
                .min(((dataset.n_rows as f64) - 1.0) / 3.0)
                .max(1.0);
            let (cond_p, _ent) = calibrate_perplexity(&knn, eff_perp, threads);
            let sym_p = build_symmetric_p(&knn, &cond_p);
            let init = init_pca_2d(
                &work_data,
                dataset.n_rows,
                work_dims,
                used_pca,
                Some(1e-4),
                None,
                cli.seed,
                threads,
            );
            let cfg = TsneConfig {
                perplexity: eff_perp,
                theta: cli.theta,
                max_iter,
                early_exag: cli.early_exag,
                early_exag_iter: cli.early_exag_iter.min(max_iter),
                learning_rate: cli.learning_rate,
                threads,
            };
            run_tsne(&sym_p, init, &cfg)
        }
        Method::Umap => {
            let epochs = cli.max_iter.unwrap_or(200);
            let init = init_pca_2d(
                &work_data,
                dataset.n_rows,
                work_dims,
                used_pca,
                None,
                Some(10.0),
                cli.seed,
                threads,
            );
            let cfg = UmapConfig {
                n_neighbors: k,
                min_dist: cli.min_dist,
                spread: 1.0,
                epochs,
                neg_sample_rate: cli.neg_sample_rate,
                learning_rate: cli.learning_rate.unwrap_or(1.0),
                seed: cli.seed,
                threads,
            };
            run_umap(&knn, init, &cfg)
        }
    };
    let t_emb = t_emb0.elapsed().as_secs_f64();

    // 5. Write TSV output and optional SVG scatter plot.
    let out_path = cli.output.as_ref().unwrap();
    write_embedding_tsv(out_path, &dataset.items, &coords)
        .map_err(|e| format!("failed to write '{}': {e}", out_path.display()))?;

    if let Some(ref svg_path) = cli.svg {
        let labels_map = if let Some(ref lpath) = cli.labels {
            Some(load_labels_tsv(lpath)?)
        } else {
            None
        };
        let default_title = format!(
            "fastsne-rs ({}, n={})",
            match cli.method {
                Method::Tsne => "t-SNE",
                Method::Umap => "UMAP",
            },
            dataset.n_rows
        );
        let title = cli.title.as_deref().unwrap_or(&default_title);
        write_scatter_svg(svg_path, &dataset.items, &coords, labels_map.as_ref(), title)
            .map_err(|e| format!("failed to write SVG '{}': {e}", svg_path.display()))?;
    }

    let total_s = t0.elapsed().as_secs_f64();
    eprintln!(
        "[fastsne-rs] method={} n={} dims={}->{} knn={}({}) threads={} | feat={:.3}s pca={:.3}s knn={:.3}s emb={:.3}s total={:.3}s",
        match cli.method {
            Method::Tsne => "tsne",
            Method::Umap => "umap",
        },
        dataset.n_rows,
        dataset.n_dims,
        work_dims,
        knn_mode,
        k,
        threads,
        t_feat,
        t_pca,
        t_knn,
        t_emb,
        total_s
    );

    Ok(())
}

fn main() {
    match parse_args().and_then(run) {
        Ok(()) => {}
        Err(e) => {
            eprintln!("[fastsne-rs] error: {e}");
            process::exit(1);
        }
    }
}
