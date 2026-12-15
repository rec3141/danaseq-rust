//! CLI entry point for `graph-close-rs`: circular replicon closer (`close`),
//! H14 mixed-bin graph detangler (`detangle`), and graph topology summary (`stats`).

use std::collections::HashMap;
use std::env;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Component, Path, PathBuf};
use std::process;
use std::time::Instant;

use graph_close_rs::align::{
    collect_bam_evidence, collect_paf_evidence, collect_sam_evidence, AlignmentEvidence,
    VerifyConfig,
};
use graph_close_rs::close::{close_graph, write_close_outputs, CloseConfig};
use graph_close_rs::detangle::{detangle_bins, load_bins_tsv, write_detangle_outputs, DetangleConfig};
use graph_close_rs::gfa::{load_depths_tsv, GfaGraph};

fn print_usage() {
    eprintln!(
        "graph-close-rs v0.1.0 — zero-dependency assembly-graph circular closer & mixed-bin detangler

USAGE:
  graph-close-rs close    --gfa <graph.gfa> --out-dir <dir> [OPTIONS]
  graph-close-rs detangle --gfa <graph.gfa> --bins <bins.tsv> --out-dir <dir> [OPTIONS]
  graph-close-rs stats    --gfa <graph.gfa>

CLOSE OPTIONS:
  --gfa <path>              Input GFA v1.0/v1.1 file (plain or .gz)
  --bam <path>              Aligned long/paired-end reads in BAM format
  --sam <path>              Aligned reads in SAM format (plain or .gz)
  --paf <path>              Aligned reads in PAF format (plain or .gz)
  --depths <path>           Optional contig/segment depth table (MetaBAT2 or 2-col TSV)
  --out-dir <dir>           Output directory for closed_replicons.fa & closure_report.tsv
  --min-flank <bp>          Minimum aligned flank per side of seam (default: 500)
  --min-spanning <n>        Minimum spanning reads / GFA RC for closed_verified (default: 2)
  --max-depth-ratio <f>     Maximum allowed seam/arm depth ratio (default: 3.0)
  --min-length <bp>         Minimum circular replicon length in bp (default: 1000)
  --verified-only           Write only closed_verified replicons to closed_replicons.fa
  --threads <n>             Threads for BGZF BAM decompression (default: 2)
  --json <path>             Write machine-readable JSON summary

DETANGLE OPTIONS:
  --gfa <path>              Input GFA v1.0/v1.1 file (plain or .gz)
  --bins <path>             Bin membership TSV (contig\\tbin or bin\\tcontig)
  --depths <path>           Optional depth table (MetaBAT2 or 2-col TSV)
  --out-dir <dir>           Output directory for detangled_bins.tsv & detangle_report.tsv
  --hops <n>                External neighborhood radius in hops (default: 1)
  --min-link-rc <n>         Minimum GFA link RC:i: to traverse (default: 1)
  --depth-split-ratio <f>   Depth ratio to split components across repeat bridges (default: 2.5)
  --min-component-bp <bp>   Minimum component size for depth-ratio classification (default: 1000)
  --write-subgraphs         Emit per-bin neighborhood GFAs under <out-dir>/subgraphs/
  --threads <n>             Thread budget (default: 2)
  --json <path>             Write machine-readable JSON summary"
    );
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn resolve_output_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir()
            .map(|cwd| cwd.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let target = if let Ok(meta) = fs::symlink_metadata(&abs) {
        if meta.file_type().is_symlink() {
            if let Ok(link_target) = fs::read_link(&abs) {
                if link_target.is_absolute() {
                    link_target
                } else {
                    abs.parent()
                        .map(|p| p.join(&link_target))
                        .unwrap_or(link_target)
                }
            } else {
                abs
            }
        } else {
            abs
        }
    } else {
        abs
    };
    if let Ok(canon) = fs::canonicalize(&target) {
        return canon;
    }
    if let (Some(parent), Some(name)) = (target.parent(), target.file_name()) {
        if let Ok(canon_parent) = fs::canonicalize(parent) {
            return canon_parent.join(name);
        }
    }
    let normalized = normalize_lexical(&target);
    let mut suffix = Vec::new();
    let mut cur = normalized.as_path();
    loop {
        if let Ok(canon) = fs::canonicalize(cur) {
            let mut resolved = canon;
            for part in suffix.into_iter().rev() {
                resolved.push(part);
            }
            return resolved;
        }
        match (cur.parent(), cur.file_name()) {
            (Some(parent), Some(name)) => {
                suffix.push(name.to_os_string());
                cur = parent;
            }
            _ => return normalized,
        }
    }
}

fn paths_overlap(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(ma), Ok(mb)) = (fs::metadata(a), fs::metadata(b)) {
            if ma.dev() == mb.dev() && ma.ino() == mb.ino() {
                return true;
            }
        }
    }
    resolve_output_path(a) == resolve_output_path(b)
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("missing value for {flag}"))
}

fn run_close(args: &[String]) -> Result<(), String> {
    let mut gfa_path: Option<PathBuf> = None;
    let mut bam_path: Option<PathBuf> = None;
    let mut sam_path: Option<PathBuf> = None;
    let mut paf_path: Option<PathBuf> = None;
    let mut depths_path: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut json_path: Option<PathBuf> = None;
    let mut close_cfg = CloseConfig::default();
    let mut verify_cfg = VerifyConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--gfa" => gfa_path = Some(PathBuf::from(next_arg(args, &mut i, "--gfa")?)),
            "--bam" => bam_path = Some(PathBuf::from(next_arg(args, &mut i, "--bam")?)),
            "--sam" => sam_path = Some(PathBuf::from(next_arg(args, &mut i, "--sam")?)),
            "--paf" => paf_path = Some(PathBuf::from(next_arg(args, &mut i, "--paf")?)),
            "--depths" => depths_path = Some(PathBuf::from(next_arg(args, &mut i, "--depths")?)),
            "--out-dir" | "-o" => {
                out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir")?))
            }
            "--min-flank" => {
                verify_cfg.min_flank = next_arg(args, &mut i, "--min-flank")?
                    .parse()
                    .map_err(|_| "invalid --min-flank".to_string())?;
            }
            "--min-spanning" => {
                close_cfg.min_spanning = next_arg(args, &mut i, "--min-spanning")?
                    .parse()
                    .map_err(|_| "invalid --min-spanning".to_string())?;
            }
            "--max-depth-ratio" => {
                close_cfg.max_depth_ratio = next_arg(args, &mut i, "--max-depth-ratio")?
                    .parse()
                    .map_err(|_| "invalid --max-depth-ratio".to_string())?;
            }
            "--min-length" => {
                close_cfg.min_length = next_arg(args, &mut i, "--min-length")?
                    .parse()
                    .map_err(|_| "invalid --min-length".to_string())?;
            }
            "--verified-only" => close_cfg.emit_candidates_fasta = false,
            "--threads" | "-t" => {
                verify_cfg.threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            "--json" => json_path = Some(PathBuf::from(next_arg(args, &mut i, "--json")?)),
            "--help" | "-h" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("unknown argument for close: {other}")),
        }
        i += 1;
    }

    let gfa_path = gfa_path.ok_or("close requires --gfa <path>")?;
    let out_dir = out_dir.ok_or("close requires --out-dir <dir>")?;
    if let Some(ref jp) = json_path {
        for primary in [
            out_dir.join("closed_replicons.fa"),
            out_dir.join("closure_report.tsv"),
        ] {
            if paths_overlap(jp, &primary) {
                return Err(format!(
                    "--json '{}' overlaps primary output '{}'",
                    jp.display(),
                    primary.display()
                ));
            }
        }
    }

    let t0 = Instant::now();
    let graph = GfaGraph::from_file(&gfa_path).map_err(|e| format!("failed to parse GFA: {e}"))?;
    let t_gfa = t0.elapsed().as_secs_f64();

    let ext_depths = if let Some(dp) = &depths_path {
        load_depths_tsv(dp, &graph)
            .map_err(|e| format!("failed to load depths: {e}"))?
            .0
    } else {
        vec![None; graph.segments.len()]
    };

    let t1 = Instant::now();
    let evidence = if let Some(bam) = &bam_path {
        collect_bam_evidence(bam, &graph, &verify_cfg)
            .map_err(|e| format!("failed to parse BAM: {e}"))?
    } else if let Some(sam) = &sam_path {
        collect_sam_evidence(sam, &graph, &verify_cfg)
            .map_err(|e| format!("failed to parse SAM: {e}"))?
    } else if let Some(paf) = &paf_path {
        collect_paf_evidence(paf, &graph, &verify_cfg)
            .map_err(|e| format!("failed to parse PAF: {e}"))?
    } else {
        AlignmentEvidence::empty(graph.segments.len())
    };
    let t_aln = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let (replicons, summary) = close_graph(&graph, &evidence, &ext_depths, &close_cfg);
    write_close_outputs(&out_dir, &replicons, &close_cfg)
        .map_err(|e| format!("failed to write close outputs: {e}"))?;
    let t_close = t2.elapsed().as_secs_f64();
    let elapsed = t0.elapsed().as_secs_f64();

    eprintln!(
        "[graph-close-rs close] segs={} links={} verified={} ({} bp) candidates={} ({} bp) [self={} simple={} repeat={}] elapsed={:.3}s",
        summary.total_segments,
        summary.total_canonical_links,
        summary.n_closed_verified,
        summary.total_verified_bp,
        summary.n_candidate_only,
        summary.total_candidate_bp,
        summary.n_self_loops,
        summary.n_simple_cycles,
        summary.n_repeat_bridged,
        elapsed
    );

    if let Some(jp) = json_path {
        write_close_json(&jp, &summary, &replicons, t_gfa, t_aln, t_close, elapsed)
            .map_err(|e| format!("failed to write JSON: {e}"))?;
    }
    Ok(())
}

fn write_close_json(
    path: &PathBuf,
    summary: &graph_close_rs::close::CloseSummary,
    replicons: &[graph_close_rs::close::ClosedReplicon],
    t_gfa: f64,
    t_aln: f64,
    t_close: f64,
    elapsed: f64,
) -> io::Result<()> {
    let mut f = File::create(path)?;
    writeln!(f, "{{")?;
    writeln!(f, "  \"total_segments\": {},", summary.total_segments)?;
    writeln!(
        f,
        "  \"total_canonical_links\": {},",
        summary.total_canonical_links
    )?;
    writeln!(f, "  \"n_closed_verified\": {},", summary.n_closed_verified)?;
    writeln!(f, "  \"n_candidate_only\": {},", summary.n_candidate_only)?;
    writeln!(f, "  \"n_self_loops\": {},", summary.n_self_loops)?;
    writeln!(f, "  \"n_simple_cycles\": {},", summary.n_simple_cycles)?;
    writeln!(f, "  \"n_repeat_bridged\": {},", summary.n_repeat_bridged)?;
    writeln!(f, "  \"total_verified_bp\": {},", summary.total_verified_bp)?;
    writeln!(
        f,
        "  \"total_candidate_bp\": {},",
        summary.total_candidate_bp
    )?;
    writeln!(f, "  \"timing_s\": {{ \"gfa\": {:.4}, \"align\": {:.4}, \"close\": {:.4}, \"total\": {:.4} }},", t_gfa, t_aln, t_close, elapsed)?;
    writeln!(f, "  \"replicons\": [")?;
    for (idx, r) in replicons.iter().enumerate() {
        let comma = if idx + 1 < replicons.len() { "," } else { "" };
        let ratio = if r.seam_depth_ratio.is_finite() {
            format!("{:.3}", r.seam_depth_ratio)
        } else {
            "null".to_string()
        };
        let bridge = match r.min_bridge_spanning {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        writeln!(
            f,
            "    {{\"id\": {}, \"status\": {}, \"kind\": {}, \"length_bp\": {}, \"mean_depth\": {:.2}, \"min_link_spanning\": {}, \"min_bridge_spanning\": {}, \"seam_depth_ratio\": {}, \"overlap_trimmed_bp\": {}, \"evidence\": {}, \"path\": {}}}{}",
            json_escape(&r.id),
            json_escape(r.status.as_str()),
            json_escape(r.kind.as_str()),
            r.length_bp,
            r.mean_depth,
            r.min_link_spanning,
            bridge,
            ratio,
            r.overlap_trimmed_bp,
            json_escape(&r.evidence),
            json_escape(&r.path_str),
            comma
        )?;
    }
    writeln!(f, "  ]")?;
    writeln!(f, "}}")?;
    Ok(())
}

fn run_detangle(args: &[String]) -> Result<(), String> {
    let mut gfa_path: Option<PathBuf> = None;
    let mut bins_path: Option<PathBuf> = None;
    let mut depths_path: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut json_path: Option<PathBuf> = None;
    let mut cfg = DetangleConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--gfa" => gfa_path = Some(PathBuf::from(next_arg(args, &mut i, "--gfa")?)),
            "--bins" => bins_path = Some(PathBuf::from(next_arg(args, &mut i, "--bins")?)),
            "--depths" => depths_path = Some(PathBuf::from(next_arg(args, &mut i, "--depths")?)),
            "--out-dir" | "-o" => {
                out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir")?))
            }
            "--hops" => {
                cfg.hops = next_arg(args, &mut i, "--hops")?
                    .parse()
                    .map_err(|_| "invalid --hops".to_string())?;
            }
            "--min-link-rc" => {
                cfg.min_link_rc = next_arg(args, &mut i, "--min-link-rc")?
                    .parse()
                    .map_err(|_| "invalid --min-link-rc".to_string())?;
            }
            "--depth-split-ratio" => {
                cfg.depth_split_ratio = next_arg(args, &mut i, "--depth-split-ratio")?
                    .parse()
                    .map_err(|_| "invalid --depth-split-ratio".to_string())?;
            }
            "--min-component-bp" => {
                cfg.min_component_bp = next_arg(args, &mut i, "--min-component-bp")?
                    .parse()
                    .map_err(|_| "invalid --min-component-bp".to_string())?;
            }
            "--write-subgraphs" => cfg.write_subgraphs = true,
            "--threads" | "-t" => {
                let _ = next_arg(args, &mut i, "--threads")?;
            }
            "--json" => json_path = Some(PathBuf::from(next_arg(args, &mut i, "--json")?)),
            "--help" | "-h" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("unknown argument for detangle: {other}")),
        }
        i += 1;
    }

    let gfa_path = gfa_path.ok_or("detangle requires --gfa <path>")?;
    let bins_path = bins_path.ok_or("detangle requires --bins <path>")?;
    let out_dir = out_dir.ok_or("detangle requires --out-dir <dir>")?;
    if let Some(ref jp) = json_path {
        for primary in [
            out_dir.join("detangled_bins.tsv"),
            out_dir.join("detangle_report.tsv"),
        ] {
            if paths_overlap(jp, &primary) {
                return Err(format!(
                    "--json '{}' overlaps primary output '{}'",
                    jp.display(),
                    primary.display()
                ));
            }
        }
    }

    let t0 = Instant::now();
    let graph = GfaGraph::from_file(&gfa_path).map_err(|e| format!("failed to parse GFA: {e}"))?;
    let bins = load_bins_tsv(&bins_path, &graph).map_err(|e| format!("failed to load bins: {e}"))?;
    let (seg_depths, raw_depths) = if let Some(dp) = &depths_path {
        load_depths_tsv(dp, &graph).map_err(|e| format!("failed to load depths: {e}"))?
    } else {
        (vec![None; graph.segments.len()], HashMap::new())
    };

    let result = detangle_bins(&graph, &bins, &seg_depths, &raw_depths, &cfg);
    write_detangle_outputs(&out_dir, &graph, &result, &cfg)
        .map_err(|e| format!("failed to write detangle outputs: {e}"))?;
    let elapsed = t0.elapsed().as_secs_f64();

    let n_split = result.reports.iter().filter(|r| r.n_sub_bins > 1).count();
    let total_sub_bins: usize = result.reports.iter().map(|r| r.n_sub_bins).sum();
    eprintln!(
        "[graph-close-rs detangle] bins={} split_bins={} total_sub_bins={} elapsed={:.3}s",
        result.reports.len(),
        n_split,
        total_sub_bins,
        elapsed
    );

    if let Some(jp) = json_path {
        write_detangle_json(&jp, &result, elapsed)
            .map_err(|e| format!("failed to write detangle JSON: {e}"))?;
    }
    Ok(())
}

fn write_detangle_json(
    path: &PathBuf,
    result: &graph_close_rs::detangle::DetangleResult,
    elapsed: f64,
) -> io::Result<()> {
    let mut f = File::create(path)?;
    writeln!(f, "{{")?;
    writeln!(f, "  \"n_input_bins\": {},", result.reports.len())?;
    writeln!(
        f,
        "  \"n_split_bins\": {},",
        result.reports.iter().filter(|r| r.n_sub_bins > 1).count()
    )?;
    writeln!(
        f,
        "  \"total_sub_bins\": {},",
        result.reports.iter().map(|r| r.n_sub_bins).sum::<usize>()
    )?;
    writeln!(f, "  \"elapsed_s\": {:.4},", elapsed)?;
    writeln!(f, "  \"bins\": [")?;
    for (idx, r) in result.reports.iter().enumerate() {
        let comma = if idx + 1 < result.reports.len() {
            ","
        } else {
            ""
        };
        let ext_json: Vec<String> = r.external_bins.iter().map(|b| json_escape(b)).collect();
        writeln!(
            f,
            "    {{\"bin\": {}, \"n_contigs\": {}, \"n_segments\": {}, \"total_bp\": {}, \"n_components\": {}, \"n_sub_bins\": {}, \"n_bubbles\": {}, \"n_dead_ends\": {}, \"n_internal_links\": {}, \"n_external_links\": {}, \"n_external_neighbors\": {}, \"depth_median\": {:.2}, \"depth_cv\": {:.3}, \"comp_depth_ratio\": {:.3}, \"topology_class\": {}, \"external_bins\": [{}]}}{}",
            json_escape(&r.bin),
            r.n_contigs,
            r.n_segments,
            r.total_bp,
            r.n_components,
            r.n_sub_bins,
            r.n_bubbles,
            r.n_dead_ends,
            r.n_internal_links,
            r.n_external_links,
            r.n_external_neighbors,
            r.depth_median,
            r.depth_cv,
            r.comp_depth_ratio,
            json_escape(&r.topology_class),
            ext_json.join(", "),
            comma
        )?;
    }
    writeln!(f, "  ]")?;
    writeln!(f, "}}")?;
    Ok(())
}

fn run_stats(args: &[String]) -> Result<(), String> {
    let mut gfa_path: Option<PathBuf> = None;
    let mut i = 0usize;
    while i < args.len() {
        match args[i].as_str() {
            "--gfa" => gfa_path = Some(PathBuf::from(next_arg(args, &mut i, "--gfa")?)),
            other if gfa_path.is_none() && !other.starts_with('-') => {
                gfa_path = Some(PathBuf::from(other));
            }
            other => return Err(format!("unknown argument for stats: {other}")),
        }
        i += 1;
    }
    let gfa_path = gfa_path.ok_or("stats requires --gfa <path>")?;
    let graph = GfaGraph::from_file(&gfa_path).map_err(|e| format!("failed to parse GFA: {e}"))?;
    let total_bp: usize = graph.segments.iter().map(|s| s.len).sum();
    let self_loops = (0..graph.segments.len())
        .filter(|&sid| {
            let u = graph_close_rs::gfa::OrientedSeg::new(sid, graph_close_rs::gfa::Orient::Plus);
            graph.find_link(u, u).is_some()
        })
        .count();
    println!(
        "segments={}\ttotal_bp={}\tcanonical_links={}\tself_loops={}\tpaths={}",
        graph.segments.len(),
        total_bp,
        graph.canonical_link_count(),
        self_loops,
        graph.paths.len()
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
        "close" => run_close(&args[2..]),
        "detangle" => run_detangle(&args[2..]),
        "stats" => run_stats(&args[2..]),
        "--help" | "-h" | "help" => {
            print_usage();
            Ok(())
        }
        "--version" | "-V" => {
            println!("graph-close-rs 0.1.0");
            Ok(())
        }
        other => Err(format!("unknown subcommand: {other}")),
    };
    if let Err(e) = res {
        eprintln!("error: {e}");
        process::exit(1);
    }
}
