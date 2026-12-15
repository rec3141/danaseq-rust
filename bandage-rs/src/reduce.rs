//! Exact Bandage `reduce` neighborhood subgraph extractor and induced GFA v1.0 / FASTA emitter.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::gfa::GfaGraph;

/// Configuration for subgraph extraction.
#[derive(Debug, Clone)]
pub struct ReduceConfig {
    pub scope: String,
    pub seed_names: Vec<String>,
    pub bin_id: Option<String>,
    pub distance: usize,
    pub min_component_bp: usize,
}

/// Statistics for a completed `reduce` extraction.
#[derive(Debug, Clone)]
pub struct ReduceStats {
    pub seed_nodes: usize,
    pub kept_nodes: usize,
    pub kept_links: usize,
    pub kept_paths: usize,
    pub kept_walks: usize,
    pub kept_bp: usize,
}

/// Selects the boolean mask of kept segment indices for `reduce`, returning an error when
/// seed-based extraction is requested (`--nodes`, `--bin-id`, or `--scope aroundnodes`) and
/// zero seed nodes resolve in the graph.
pub fn select_subgraph_checked(
    graph: &GfaGraph,
    cfg: &ReduceConfig,
    bins: Option<&std::collections::HashMap<usize, String>>,
) -> Result<(Vec<bool>, usize), String> {
    if !cfg.scope.is_empty() && cfg.scope != "all" && cfg.scope != "aroundnodes" {
        return Err(format!(
            "invalid --scope '{}' (expected 'aroundnodes' or 'all')",
            cfg.scope
        ));
    }

    let mut missing_names = Vec::new();
    for name in &cfg.seed_names {
        if graph.resolve_name(name).is_empty() {
            missing_names.push(name.as_str());
        }
    }

    let (kept, seed_count) = select_subgraph(graph, cfg, bins);
    let requested_seeds =
        cfg.scope == "aroundnodes" || !cfg.seed_names.is_empty() || cfg.bin_id.is_some();

    if requested_seeds && seed_count == 0 {
        let mut details = Vec::new();
        if !cfg.seed_names.is_empty() {
            details.push(format!("unresolved --nodes: {}", cfg.seed_names.join(",")));
        }
        if let Some(ref bid) = cfg.bin_id {
            details.push(format!("no segments matched --bin-id '{}'", bid));
        }
        if details.is_empty() {
            details.push("--scope aroundnodes requires at least one matching seed".to_string());
        }
        return Err(format!("reduce matched 0 seed nodes ({})", details.join("; ")));
    }

    if !missing_names.is_empty() {
        eprintln!(
            "bandage-rs reduce: warning: {} requested seed name(s) not found in graph: {}",
            missing_names.len(),
            missing_names.join(",")
        );
    }

    Ok((kept, seed_count))
}

/// Selects the boolean mask of kept segment indices for `reduce`.
pub fn select_subgraph(
    graph: &GfaGraph,
    cfg: &ReduceConfig,
    bins: Option<&std::collections::HashMap<usize, String>>,
) -> (Vec<bool>, usize) {
    let n = graph.segments.len();
    let mut seeds = Vec::new();
    let mut is_seed = vec![false; n];

    for name in &cfg.seed_names {
        for idx in graph.resolve_name(name) {
            if !is_seed[idx] {
                is_seed[idx] = true;
                seeds.push(idx);
            }
        }
    }

    if let (Some(target_bin), Some(bin_map)) = (&cfg.bin_id, bins) {
        for (&seg_idx, bid) in bin_map {
            if bid == target_bin && !is_seed[seg_idx] {
                is_seed[seg_idx] = true;
                seeds.push(seg_idx);
            }
        }
    }
    seeds.sort_unstable();

    let requested_seeds = !cfg.seed_names.is_empty() || cfg.bin_id.is_some();
    let use_around = cfg.scope == "aroundnodes" || requested_seeds;
    let mut kept = vec![false; n];

    if use_around {
        // Multi-source BFS up to `cfg.distance` undirected hops.
        let mut dist = vec![usize::MAX; n];
        let mut queue = VecDeque::new();
        for &s in &seeds {
            dist[s] = 0;
            kept[s] = true;
            queue.push_back(s);
        }
        while let Some(u) = queue.pop_front() {
            let d = dist[u];
            if d >= cfg.distance {
                continue;
            }
            for &v in &graph.undir_adj[u] {
                if dist[v] == usize::MAX {
                    dist[v] = d + 1;
                    kept[v] = true;
                    queue.push_back(v);
                }
            }
        }
    } else {
        for k in &mut kept {
            *k = true;
        }
    }

    // Apply optional `--min-component-bp` filter over connected components of the selected set.
    if cfg.min_component_bp > 0 {
        let mut visited = vec![false; n];
        let mut comp = Vec::new();
        let mut queue = VecDeque::new();
        for start in 0..n {
            if !kept[start] || visited[start] {
                continue;
            }
            visited[start] = true;
            comp.clear();
            queue.clear();
            queue.push_back(start);
            while let Some(u) = queue.pop_front() {
                comp.push(u);
                for &v in &graph.undir_adj[u] {
                    if kept[v] && !visited[v] {
                        visited[v] = true;
                        queue.push_back(v);
                    }
                }
            }
            let comp_bp: usize = comp.iter().map(|&u| graph.segments[u].len).sum();
            if comp_bp < cfg.min_component_bp {
                for &u in &comp {
                    kept[u] = false;
                }
            }
        }
    }

    (kept, seeds.len())
}

/// Emits a self-contained reduced GFA v1.0 file (preserving `H`, `S`, `L`, `P`, `W`)
/// and optionally writes extracted segment sequences to FASTA.
pub fn write_reduced_gfa(
    graph: &GfaGraph,
    kept: &[bool],
    seed_nodes: usize,
    out_gfa: &Path,
    out_fasta: Option<&Path>,
) -> io::Result<ReduceStats> {
    let mut w = BufWriter::with_capacity(256 * 1024, File::create(out_gfa)?);
    if graph.headers.is_empty() {
        writeln!(w, "H\tVN:Z:1.0")?;
    } else {
        for h in &graph.headers {
            writeln!(w, "{h}")?;
        }
    }

    let mut kept_nodes = 0usize;
    let mut kept_bp = 0usize;
    for (u, seg) in graph.segments.iter().enumerate() {
        if !kept[u] {
            continue;
        }
        kept_nodes += 1;
        kept_bp += seg.len;
        write!(w, "S\t{}\t", seg.id)?;
        if seg.seq.is_empty() {
            w.write_all(b"*")?;
        } else {
            w.write_all(&seg.seq)?;
        }
        for tag in &seg.raw_tags {
            write!(w, "\t{tag}")?;
        }
        writeln!(w)?;
    }

    let mut kept_links = 0usize;
    for link in &graph.raw_links {
        if kept[link.from] && kept[link.to] {
            kept_links += 1;
            let o1 = if link.from_orient { '+' } else { '-' };
            let o2 = if link.to_orient { '+' } else { '-' };
            write!(
                w,
                "L\t{}\t{}\t{}\t{}\t{}",
                graph.segments[link.from].id, o1, graph.segments[link.to].id, o2, link.cigar
            )?;
            for tag in &link.raw_tags {
                write!(w, "\t{tag}")?;
            }
            writeln!(w)?;
        }
    }

    let mut kept_paths = 0usize;
    for p in &graph.paths {
        if p.steps.iter().all(|&(u, _)| kept[u]) {
            kept_paths += 1;
            writeln!(w, "{}", p.raw_line)?;
        }
    }

    let mut kept_walks = 0usize;
    for wk in &graph.walks {
        if wk.steps.iter().all(|&(u, _)| kept[u]) {
            kept_walks += 1;
            writeln!(w, "{}", wk.raw_line)?;
        }
    }
    w.flush()?;

    if let Some(fa_path) = out_fasta {
        let mut fw = BufWriter::with_capacity(256 * 1024, File::create(fa_path)?);
        for (u, seg) in graph.segments.iter().enumerate() {
            if !kept[u] || seg.seq.is_empty() {
                continue;
            }
            writeln!(
                fw,
                ">{} len={} depth={:.2} gc={:.4}",
                seg.id,
                seg.len,
                seg.effective_depth(),
                seg.gc
            )?;
            for chunk in seg.seq.chunks(80) {
                fw.write_all(chunk)?;
                fw.write_all(b"\n")?;
            }
        }
        fw.flush()?;
    }

    Ok(ReduceStats {
        seed_nodes,
        kept_nodes,
        kept_links,
        kept_paths,
        kept_walks,
        kept_bp,
    })
}
