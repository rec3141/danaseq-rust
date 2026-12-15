//! CLI entry point for `bandage-rs`.

use std::env;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process;

use bandage_rs::gfa::GfaGraph;
use bandage_rs::image::{render_svg, ColorMode, ImageConfig};
use bandage_rs::info::{analyze_graph, format_info_json, format_info_text, write_components_tsv};
use bandage_rs::querypaths::{
    format_hits_json, load_fasta, search_queries, write_hits_tsv, QueryConfig,
};
use bandage_rs::reduce::{
    paths_overlap, select_subgraph_checked, write_reduced_gfa, ReduceConfig,
};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_usage() {
    eprintln!(
        "bandage-rs {VERSION} — Zero-dependency pure-Rust headless replacement for Bandage/BandageNG

USAGE:
  bandage-rs <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
  info        Compute exact Bandage info metrics + metagenome topology audit (JSON & components TSV)
  reduce      Extract an induced N-hop / MAG-bin / component-filtered GFA v1.0 subgraph (+ optional FASTA)
  querypaths  Path-aware query/marker search across GFA nodes and oriented multi-node junctions
  image       Render a standalone Bandage-style inline SVG assembly graph (zero Qt/X11)

Run `bandage-rs <SUBCOMMAND> --help` for subcommand options."
    );
}

fn die(msg: &str) -> ! {
    eprintln!("error: {msg}");
    process::exit(1);
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> String {
    *i += 1;
    if *i >= args.len() {
        die(&format!("missing value for {flag}"));
    }
    args[*i].clone()
}

fn run_info(args: &[String]) {
    let mut gfa_path: Option<PathBuf> = None;
    let mut json_stdout = false;
    let mut json_out: Option<PathBuf> = None;
    let mut components_tsv: Option<PathBuf> = None;
    let mut threads = 1usize;

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: bandage-rs info <graph.gfa[.gz]> [--json [out.json]] [--components-tsv <components.tsv>] [--threads <N>]"
                );
                process::exit(0);
            }
            "--json" => {
                if i + 1 < args.len() && !args[i + 1].starts_with('-') && gfa_path.is_some() {
                    i += 1;
                    json_out = Some(PathBuf::from(&args[i]));
                } else {
                    json_stdout = true;
                }
            }
            "--json-out" | "--out-json" => {
                json_out = Some(PathBuf::from(next_arg(args, &mut i, "--json-out")));
            }
            "--components-tsv" | "--components" => {
                components_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--components-tsv")));
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = v.parse().unwrap_or_else(|_| die("invalid --threads"));
            }
            arg if !arg.starts_with('-') && gfa_path.is_none() => {
                gfa_path = Some(PathBuf::from(arg));
            }
            other => die(&format!("unknown option for info: {other}")),
        }
        i += 1;
    }

    let gfa_path = gfa_path.unwrap_or_else(|| die("missing <graph.gfa[.gz]>"));
    if let (Some(ref tsv), Some(ref jp)) = (&components_tsv, &json_out) {
        if paths_overlap(tsv, jp) {
            die(&format!(
                "--components-tsv '{}' and --json '{}' refer to the same file",
                tsv.display(),
                jp.display()
            ));
        }
    }
    let graph = GfaGraph::from_file_opts(&gfa_path, false)
        .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", gfa_path.display())));
    let info = analyze_graph(&graph, threads);

    if let Some(tsv_path) = components_tsv {
        write_components_tsv(&info, &tsv_path)
            .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", tsv_path.display())));
    }

    if let Some(jp) = json_out {
        let mut f = File::create(&jp)
            .unwrap_or_else(|e| die(&format!("failed to create {}: {e}", jp.display())));
        f.write_all(format_info_json(&info).as_bytes())
            .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", jp.display())));
    }

    if json_stdout {
        print!("{}", format_info_json(&info));
    } else {
        print!("{}", format_info_text(&info));
    }
}

fn run_reduce(args: &[String]) {
    let mut gfa_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut scope = String::new();
    let mut seed_names: Vec<String> = Vec::new();
    let mut nodes_flag_passed = false;
    let mut bins_path: Option<PathBuf> = None;
    let mut bin_id: Option<String> = None;
    let mut distance = 2usize;
    let mut min_component_bp = 0usize;
    let mut fasta_out: Option<PathBuf> = None;

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: bandage-rs reduce <graph.gfa[.gz]> <out.gfa> [OPTIONS]
OPTIONS:
  -o, --out <out.gfa>          Output reduced GFA v1.0 file
  --scope <aroundnodes|all>    Subgraph extraction mode
  --nodes <id1,id2,...>        Seed segment IDs or GFA P/W path names
  --bins <bins.tsv>            Contig/segment-to-bin TSV
  --bin-id <bin_id>            Extract neighborhood around all contigs in this bin
  --distance <N>               BFS hop distance around seeds [default: 2]
  --min-component-bp <N>       Minimum connected component length in bp [default: 0]
  --fasta <out.fa>             Optional FASTA output of extracted segments"
                );
                process::exit(0);
            }
            "-o" | "--out" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")));
            }
            "--scope" => {
                scope = next_arg(args, &mut i, "--scope");
            }
            "--nodes" => {
                nodes_flag_passed = true;
                let raw = next_arg(args, &mut i, "--nodes");
                for tok in raw.split(',') {
                    let t = tok.trim();
                    if !t.is_empty() {
                        seed_names.push(t.to_string());
                    }
                }
            }
            "--bins" => {
                bins_path = Some(PathBuf::from(next_arg(args, &mut i, "--bins")));
            }
            "--bin-id" => {
                bin_id = Some(next_arg(args, &mut i, "--bin-id"));
            }
            "-d" | "--distance" => {
                let v = next_arg(args, &mut i, "--distance");
                distance = v.parse().unwrap_or_else(|_| die("invalid --distance"));
            }
            "--min-component-bp" => {
                let v = next_arg(args, &mut i, "--min-component-bp");
                min_component_bp = v
                    .parse()
                    .unwrap_or_else(|_| die("invalid --min-component-bp"));
            }
            "--fasta" => {
                fasta_out = Some(PathBuf::from(next_arg(args, &mut i, "--fasta")));
            }
            "-t" | "--threads" => {
                let _ = next_arg(args, &mut i, "--threads");
            }
            arg if !arg.starts_with('-') => {
                if gfa_path.is_none() {
                    gfa_path = Some(PathBuf::from(arg));
                } else if out_path.is_none() {
                    out_path = Some(PathBuf::from(arg));
                } else {
                    die(&format!("unexpected positional argument: {arg}"));
                }
            }
            other => die(&format!("unknown option for reduce: {other}")),
        }
        i += 1;
    }

    let gfa_path = gfa_path.unwrap_or_else(|| die("missing <graph.gfa[.gz]>"));
    let out_path = out_path.unwrap_or_else(|| die("missing <out.gfa> (or --out <out.gfa>)"));
    if let Some(ref fa_path) = fasta_out {
        if paths_overlap(&out_path, fa_path) {
            die(&format!(
                "output GFA '{}' and --fasta '{}' refer to the same file",
                out_path.display(),
                fa_path.display()
            ));
        }
    }
    let graph = GfaGraph::from_file(&gfa_path)
        .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", gfa_path.display())));

    let bins = bins_path.as_ref().map(|p| {
        graph
            .load_bins_tsv(p)
            .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", p.display())))
    });

    if bin_id.is_some() && bins.is_none() {
        die("--bin-id requires --bins <bins.tsv>");
    }

    if nodes_flag_passed && seed_names.is_empty() {
        die("--nodes requires at least one non-empty segment or path name");
    }

    let cfg = ReduceConfig {
        scope,
        seed_names,
        bin_id,
        distance,
        min_component_bp,
    };
    let (kept, seed_count) =
        select_subgraph_checked(&graph, &cfg, bins.as_ref()).unwrap_or_else(|e| die(&e));
    let stats = write_reduced_gfa(&graph, &kept, seed_count, &out_path, fasta_out.as_deref())
        .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", out_path.display())));

    eprintln!(
        "bandage-rs reduce: seeds={} kept_nodes={} kept_links={} kept_paths={} kept_bp={} -> {}",
        stats.seed_nodes,
        stats.kept_nodes,
        stats.kept_links,
        stats.kept_paths,
        stats.kept_bp,
        out_path.display()
    );
}

fn run_querypaths(args: &[String]) {
    let mut gfa_path: Option<PathBuf> = None;
    let mut query_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut json_path: Option<PathBuf> = None;
    let mut cfg = QueryConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: bandage-rs querypaths <graph.gfa[.gz]> -q <queries.fa[.gz]> [OPTIONS]
OPTIONS:
  -q, --query <queries.fa[.gz]> Query FASTA (plain or .gz)
  -o, --out <out.tsv>           Output TSV path (default: stdout)
  --json <out.json>             Optional JSON report path
  -k, --kmer <K>                Minimizer k-mer size [default: 15]
  -w, --window <W>              Minimizer window size [default: 5]
  --min-identity <pct>          Minimum alignment identity % [default: 85.0]
  --min-coverage <pct>          Minimum query coverage % [default: 70.0]
  --max-nodes <N>               Maximum oriented nodes per path [default: 8]
  --max-paths <N>               Maximum hits per query [default: 20]
  -t, --threads <N>             Worker threads [default: 1]"
                );
                process::exit(0);
            }
            "-q" | "--query" | "--queries" => {
                query_path = Some(PathBuf::from(next_arg(args, &mut i, "--query")));
            }
            "-o" | "--out" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")));
            }
            "--json" | "--json-out" => {
                json_path = Some(PathBuf::from(next_arg(args, &mut i, "--json")));
            }
            "-k" | "--kmer" => {
                cfg.k = next_arg(args, &mut i, "--kmer")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --kmer"));
            }
            "-w" | "--window" => {
                cfg.window = next_arg(args, &mut i, "--window")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --window"));
            }
            "--min-id" | "--min-identity" => {
                cfg.min_identity = next_arg(args, &mut i, "--min-identity")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --min-identity"));
            }
            "--min-cov" | "--min-coverage" => {
                cfg.min_coverage = next_arg(args, &mut i, "--min-coverage")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --min-coverage"));
            }
            "--max-nodes" => {
                cfg.max_nodes = next_arg(args, &mut i, "--max-nodes")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --max-nodes"));
            }
            "--max-paths" => {
                cfg.max_paths = next_arg(args, &mut i, "--max-paths")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --max-paths"));
            }
            "-t" | "--threads" => {
                cfg.threads = next_arg(args, &mut i, "--threads")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --threads"));
            }
            arg if !arg.starts_with('-') => {
                if gfa_path.is_none() {
                    gfa_path = Some(PathBuf::from(arg));
                } else if query_path.is_none() {
                    query_path = Some(PathBuf::from(arg));
                } else {
                    die(&format!("unexpected positional argument: {arg}"));
                }
            }
            other => die(&format!("unknown option for querypaths: {other}")),
        }
        i += 1;
    }

    let gfa_path = gfa_path.unwrap_or_else(|| die("missing <graph.gfa[.gz]>"));
    let query_path = query_path.unwrap_or_else(|| die("missing -q <queries.fa[.gz]>"));
    if let (Some(ref outp), Some(ref jp)) = (&out_path, &json_path) {
        if paths_overlap(outp, jp) {
            die(&format!(
                "--out '{}' and --json '{}' refer to the same file",
                outp.display(),
                jp.display()
            ));
        }
    }

    let graph = GfaGraph::from_file(&gfa_path)
        .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", gfa_path.display())));
    let queries = load_fasta(&query_path)
        .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", query_path.display())));

    let hits = search_queries(&graph, &queries, &cfg);
    write_hits_tsv(&hits, out_path.as_deref())
        .unwrap_or_else(|e| die(&format!("failed to write querypaths output: {e}")));

    if let Some(jp) = json_path {
        let mut f = File::create(&jp)
            .unwrap_or_else(|e| die(&format!("failed to create {}: {e}", jp.display())));
        f.write_all(format_hits_json(&hits).as_bytes())
            .unwrap_or_else(|e| die(&format!("failed to write {}: {e}", jp.display())));
    }
}

fn run_image(args: &[String]) {
    let mut gfa_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut bins_path: Option<PathBuf> = None;
    let mut cfg = ImageConfig::default();
    let mut title_override: Option<String> = None;

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: bandage-rs image <graph.gfa[.gz]> --out <graph.svg> [OPTIONS]
OPTIONS:
  -o, --out <graph.svg>        Output standalone inline SVG file
  --width <px>                 SVG viewport width [default: 1400]
  --height <px>                SVG viewport height [default: 1000]
  --color <mode>               depth | gc | bin | component | circular [default: depth]
  --bins <bins.tsv>            Optional contig/segment-to-bin TSV
  --labels                     Draw node ID labels
  --max-nodes <N>              Maximum nodes to render [default: 500]
  --min-component-bp <N>       Minimum component length to render [default: 0]
  --title <text>               Optional custom SVG title
  -t, --threads <N>            Worker threads [default: 1]"
                );
                process::exit(0);
            }
            "-o" | "--out" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")));
            }
            "--width" => {
                cfg.width = next_arg(args, &mut i, "--width")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --width"));
            }
            "--height" => {
                cfg.height = next_arg(args, &mut i, "--height")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --height"));
            }
            "--color" | "--colour" => {
                let s = next_arg(args, &mut i, "--color");
                cfg.color = ColorMode::from_str(&s)
                    .unwrap_or_else(|| die(&format!("invalid --color mode: {s}")));
            }
            "--bins" => {
                bins_path = Some(PathBuf::from(next_arg(args, &mut i, "--bins")));
            }
            "--labels" => {
                cfg.labels = true;
            }
            "--max-nodes" => {
                cfg.max_nodes = next_arg(args, &mut i, "--max-nodes")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --max-nodes"));
            }
            "--min-component-bp" => {
                cfg.min_component_bp = next_arg(args, &mut i, "--min-component-bp")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --min-component-bp"));
            }
            "--title" => {
                title_override = Some(next_arg(args, &mut i, "--title"));
            }
            "-t" | "--threads" => {
                cfg.threads = next_arg(args, &mut i, "--threads")
                    .parse()
                    .unwrap_or_else(|_| die("invalid --threads"));
            }
            arg if !arg.starts_with('-') => {
                if gfa_path.is_none() {
                    gfa_path = Some(PathBuf::from(arg));
                } else if out_path.is_none() {
                    out_path = Some(PathBuf::from(arg));
                } else {
                    die(&format!("unexpected positional argument: {arg}"));
                }
            }
            other => die(&format!("unknown option for image: {other}")),
        }
        i += 1;
    }

    let gfa_path = gfa_path.unwrap_or_else(|| die("missing <graph.gfa[.gz]>"));
    let out_path = out_path.unwrap_or_else(|| die("missing --out <graph.svg>"));
    let graph = GfaGraph::from_file_opts(&gfa_path, false)
        .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", gfa_path.display())));
    let bins = bins_path.as_ref().map(|p| {
        graph
            .load_bins_tsv(p)
            .unwrap_or_else(|e| die(&format!("failed to read {}: {e}", p.display())))
    });

    cfg.title = title_override.unwrap_or_else(|| {
        let fname = Path::new(&gfa_path)
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("assembly_graph.gfa");
        format!("bandage-rs — {fname}")
    });

    let stats = render_svg(&graph, bins.as_ref(), &cfg, &out_path)
        .unwrap_or_else(|e| die(&format!("failed to render {}: {e}", out_path.display())));

    eprintln!(
        "bandage-rs image: rendered_nodes={} rendered_edges={} components={} circular_rings={} svg_bytes={} -> {}",
        stats.rendered_nodes,
        stats.rendered_edges,
        stats.rendered_components,
        stats.circular_rings,
        stats.svg_bytes,
        out_path.display()
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }
    match args[1].as_str() {
        "-h" | "--help" | "help" => {
            print_usage();
        }
        "-V" | "--version" => {
            println!("bandage-rs {VERSION}");
        }
        "info" => run_info(&args[2..]),
        "reduce" => run_reduce(&args[2..]),
        "querypaths" => run_querypaths(&args[2..]),
        "image" => run_image(&args[2..]),
        other => {
            eprintln!("error: unknown subcommand '{other}'\n");
            print_usage();
            process::exit(1);
        }
    }
}
