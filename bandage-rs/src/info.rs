//! Exact Bandage `info` metrics plus metagenomic assembly-graph topology audit.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::gfa::{json_escape, orient_idx, GfaGraph};

/// Per-component topological and assembly summary.
#[derive(Debug, Clone)]
pub struct ComponentSummary {
    pub component_id: usize,
    pub topology: &'static str,
    pub nodes: usize,
    pub edges: usize,
    pub total_bp: usize,
    pub total_bp_no_overlaps: usize,
    pub n50_bp: usize,
    pub median_depth: f64,
    pub mean_gc: f64,
    pub dead_ends: usize,
    pub simple_bubbles: usize,
    pub repeat_hubs: usize,
    pub is_circular: bool,
    pub representative_node: String,
    pub node_indices: Vec<usize>,
}

/// Complete `bandage-rs info` report matching Bandage metrics + metagenome topology counts.
#[derive(Debug, Clone)]
pub struct GraphInfo {
    pub node_count: usize,
    pub edge_count: usize,
    pub smallest_edge_overlap_bp: usize,
    pub largest_edge_overlap_bp: usize,
    pub total_length_bp: usize,
    pub total_length_no_overlaps_bp: usize,
    pub dead_ends: usize,
    pub percentage_dead_ends: f64,
    pub connected_components: usize,
    pub largest_component_bp: usize,
    pub n50_bp: usize,
    pub median_depth: f64,
    pub estimated_sequence_length_bp: u64,
    pub single_node_circular: usize,
    pub multi_node_circular: usize,
    pub simple_bubbles: usize,
    pub repeat_hubs: usize,
    pub components: Vec<ComponentSummary>,
    /// Set of node indices that belong to a simple bubble branch.
    pub bubble_nodes: HashSet<usize>,
    /// Set of node indices that are repeat hubs (`total_degree >= 4`).
    pub repeat_hub_nodes: HashSet<usize>,
}

/// Computes length-weighted N50 over a slice of lengths.
pub fn compute_n50(lengths: &[usize]) -> usize {
    if lengths.is_empty() {
        return 0;
    }
    let mut sorted = lengths.to_vec();
    sorted.sort_unstable_by(|a, b| b.cmp(a));
    let total: u128 = sorted.iter().map(|&l| l as u128).sum();
    if total == 0 {
        return 0;
    }
    let half = (total + 1) / 2;
    let mut acc = 0u128;
    for l in sorted {
        acc += l as u128;
        if acc >= half {
            return l;
        }
    }
    0
}

/// Computes Bandage's length-weighted median depth (`getMedianDepthByBase`).
pub fn compute_length_weighted_median_depth(items: &[(usize, f64)]) -> f64 {
    if items.is_empty() {
        return 0.0;
    }
    let mut sorted: Vec<(usize, f64)> = items.to_vec();
    sorted.sort_by(|a, b| a.1.total_cmp(&b.1));
    let total_len: u128 = sorted.iter().map(|&(l, _)| l as u128).sum();
    if total_len == 0 {
        return sorted[sorted.len() / 2].1;
    }
    let half = (total_len + 1) / 2;
    let mut acc = 0u128;
    for (len, depth) in sorted {
        acc += len as u128;
        if acc >= half {
            return depth;
        }
    }
    0.0
}

/// Counts canonical simple bubbles (2-branch alternative alleles) inside `node_set`.
/// Returns `(bubble_count, branch_node_indices)`.
pub fn detect_simple_bubbles(graph: &GfaGraph, nodes: &[usize]) -> (usize, Vec<usize>) {
    let mut seen_pairs: HashSet<(usize, usize)> = HashSet::new();
    let mut branch_nodes = Vec::new();

    for &s in nodes {
        for os in [true, false] {
            let outs = &graph.out_adj[orient_idx(s, os)];
            if outs.len() != 2 {
                continue;
            }
            let b1 = outs[0];
            let b2 = outs[1];
            let a = b1.to;
            let oa = b1.to_orient;
            let b = b2.to;
            let ob = b2.to_orient;
            if a == b || a == s || b == s {
                continue;
            }
            // Both branch nodes must have in-degree 1 (only from (s, os)) and out-degree 1.
            let in_a = &graph.out_adj[orient_idx(a, !oa)];
            let in_b = &graph.out_adj[orient_idx(b, !ob)];
            if in_a.len() != 1 || in_b.len() != 1 {
                continue;
            }
            let out_a = &graph.out_adj[orient_idx(a, oa)];
            let out_b = &graph.out_adj[orient_idx(b, ob)];
            if out_a.len() != 1 || out_b.len() != 1 {
                continue;
            }
            let sink_a = out_a[0];
            let sink_b = out_b[0];
            if sink_a.to != sink_b.to || sink_a.to_orient != sink_b.to_orient {
                continue;
            }
            let t = sink_a.to;
            let ot = sink_a.to_orient;
            if t == a || t == b {
                continue;
            }
            // Sink incoming end must have degree 2 (only from the two bubble branches).
            let in_t = &graph.out_adj[orient_idx(t, !ot)];
            if in_t.len() != 2 {
                continue;
            }
            let key = if a < b { (a, b) } else { (b, a) };
            if seen_pairs.insert(key) {
                branch_nodes.push(a);
                branch_nodes.push(b);
            }
        }
    }

    (seen_pairs.len(), branch_nodes)
}

/// Checks whether a multi-node component is a simple oriented cycle (every node has
/// `deg_5p == 1 && deg_3p == 1` and walking edges visits all nodes in one closed loop).
fn is_simple_multi_node_cycle(graph: &GfaGraph, comp: &[usize]) -> bool {
    if comp.len() < 2 {
        return false;
    }
    for &u in comp {
        if graph.deg_5p(u) != 1 || graph.deg_3p(u) != 1 {
            return false;
        }
    }
    let start = comp[0];
    let mut cur = start;
    let mut cur_o = true;
    let mut visited = 0usize;
    loop {
        visited += 1;
        let outs = &graph.out_adj[orient_idx(cur, cur_o)];
        if outs.len() != 1 {
            return false;
        }
        let next = outs[0];
        cur = next.to;
        cur_o = next.to_orient;
        if cur == start {
            return cur_o && visited == comp.len();
        }
        if visited > comp.len() {
            return false;
        }
    }
}

/// Computes full Bandage info + metagenome topology audit on a parsed GFA graph.
pub fn analyze_graph(graph: &GfaGraph, threads: usize) -> GraphInfo {
    let n_nodes = graph.segments.len();
    let n_edges = graph.canonical_edges.len();

    let (min_ovl, max_ovl, sum_ovl) = if n_edges == 0 {
        (0usize, 0usize, 0usize)
    } else {
        let mut mn = usize::MAX;
        let mut mx = 0usize;
        let mut sm = 0usize;
        for e in &graph.canonical_edges {
            mn = mn.min(e.overlap_bp);
            mx = mx.max(e.overlap_bp);
            sm = sm.saturating_add(e.overlap_bp);
        }
        (mn, mx, sm)
    };

    let total_length_bp: usize = graph.segments.iter().map(|s| s.len).sum();
    let total_length_no_overlaps_bp = total_length_bp.saturating_sub(sum_ovl);

    let mut dead_ends = 0usize;
    let mut repeat_hub_nodes = HashSet::new();
    for u in 0..n_nodes {
        let d5 = graph.deg_5p(u);
        let d3 = graph.deg_3p(u);
        if d5 == 0 {
            dead_ends += 1;
        }
        if d3 == 0 {
            dead_ends += 1;
        }
        if d5 + d3 >= 4 {
            repeat_hub_nodes.insert(u);
        }
    }

    let percentage_dead_ends = if n_nodes == 0 {
        0.0
    } else {
        100.0 * (dead_ends as f64) / ((2 * n_nodes) as f64)
    };

    let all_lens: Vec<usize> = graph.segments.iter().map(|s| s.len).collect();
    let n50_bp = compute_n50(&all_lens);

    let depth_items: Vec<(usize, f64)> = graph
        .segments
        .iter()
        .map(|s| (s.len, s.effective_depth()))
        .collect();
    let median_depth = compute_length_weighted_median_depth(&depth_items);

    let estimated_sequence_length_bp = if median_depth > 0.0 {
        let est: f64 = graph
            .segments
            .iter()
            .map(|s| (s.len as f64) * s.effective_depth() / median_depth)
            .sum();
        est.round().max(0.0) as u64
    } else {
        total_length_bp as u64
    };

    let raw_comps = graph.connected_components();
    let mut node_to_comp = vec![0usize; n_nodes];
    for (ci, comp) in raw_comps.iter().enumerate() {
        for &u in comp {
            node_to_comp[u] = ci;
        }
    }

    let mut comp_edge_counts = vec![0usize; raw_comps.len()];
    let mut comp_ovl_sums = vec![0usize; raw_comps.len()];
    let mut comp_has_circ_self_loop = vec![false; raw_comps.len()];
    for e in &graph.canonical_edges {
        let ci = node_to_comp[e.from];
        comp_edge_counts[ci] += 1;
        comp_ovl_sums[ci] = comp_ovl_sums[ci].saturating_add(e.overlap_bp);
        if e.is_circular_self_loop {
            comp_has_circ_self_loop[ci] = true;
        }
    }

    // Parallel component summarization when requested; deterministic index order preserved.
    let n_threads = threads.max(1).min(raw_comps.len().max(1));
    let summaries_with_bubbles: Vec<(ComponentSummary, Vec<usize>)> = if n_threads <= 1
        || raw_comps.len() < 32
    {
        raw_comps
            .iter()
            .enumerate()
            .map(|(ci, comp)| {
                summarize_component(
                    graph,
                    ci,
                    comp,
                    comp_edge_counts[ci],
                    comp_ovl_sums[ci],
                    comp_has_circ_self_loop[ci],
                )
            })
            .collect()
    } else {
        let chunk_size = (raw_comps.len() + n_threads - 1) / n_threads;
        let mut results: Vec<Vec<(ComponentSummary, Vec<usize>)>> = Vec::with_capacity(n_threads);
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(n_threads);
            for t in 0..n_threads {
                let start = t * chunk_size;
                let end = (start + chunk_size).min(raw_comps.len());
                if start >= end {
                    continue;
                }
                let slice = &raw_comps[start..end];
                let ec = &comp_edge_counts[start..end];
                let os = &comp_ovl_sums[start..end];
                let cs = &comp_has_circ_self_loop[start..end];
                handles.push(scope.spawn(move || {
                    slice
                        .iter()
                        .enumerate()
                        .map(|(k, comp)| {
                            summarize_component(graph, start + k, comp, ec[k], os[k], cs[k])
                        })
                        .collect::<Vec<_>>()
                }));
            }
            for h in handles {
                results.push(h.join().expect("component summary thread panicked"));
            }
        });
        results.into_iter().flatten().collect()
    };

    let mut single_node_circular = 0usize;
    let mut multi_node_circular = 0usize;
    let mut simple_bubbles = 0usize;
    let mut bubble_nodes = HashSet::new();
    let mut components = Vec::with_capacity(summaries_with_bubbles.len());

    for (summary, bnodes) in summaries_with_bubbles {
        if summary.topology == "single_circular" {
            single_node_circular += 1;
        } else if summary.topology == "multi_circular" {
            multi_node_circular += 1;
        }
        simple_bubbles += summary.simple_bubbles;
        for u in bnodes {
            bubble_nodes.insert(u);
        }
        components.push(summary);
    }

    let largest_component_bp = components.first().map(|c| c.total_bp).unwrap_or(0);
    let repeat_hubs = repeat_hub_nodes.len();

    GraphInfo {
        node_count: n_nodes,
        edge_count: n_edges,
        smallest_edge_overlap_bp: min_ovl,
        largest_edge_overlap_bp: max_ovl,
        total_length_bp,
        total_length_no_overlaps_bp,
        dead_ends,
        percentage_dead_ends,
        connected_components: components.len(),
        largest_component_bp,
        n50_bp,
        median_depth,
        estimated_sequence_length_bp,
        single_node_circular,
        multi_node_circular,
        simple_bubbles,
        repeat_hubs,
        components,
        bubble_nodes,
        repeat_hub_nodes,
    }
}

fn summarize_component(
    graph: &GfaGraph,
    ci: usize,
    comp: &[usize],
    edges: usize,
    ovl_sum: usize,
    has_circ_self_loop: bool,
) -> (ComponentSummary, Vec<usize>) {
    let mut total_bp = 0usize;
    let mut weighted_gc = 0.0f64;
    let mut dead_ends = 0usize;
    let mut hubs = 0usize;
    let mut lens = Vec::with_capacity(comp.len());
    let mut depth_items = Vec::with_capacity(comp.len());
    let mut rep_node = comp[0];
    let mut rep_len = 0usize;

    for &u in comp {
        let seg = &graph.segments[u];
        total_bp += seg.len;
        weighted_gc += seg.gc * (seg.len as f64);
        lens.push(seg.len);
        depth_items.push((seg.len, seg.effective_depth()));
        let d5 = graph.deg_5p(u);
        let d3 = graph.deg_3p(u);
        if d5 == 0 {
            dead_ends += 1;
        }
        if d3 == 0 {
            dead_ends += 1;
        }
        if d5 + d3 >= 4 {
            hubs += 1;
        }
        if seg.len > rep_len {
            rep_len = seg.len;
            rep_node = u;
        }
    }

    let (bubbles, bnodes) = detect_simple_bubbles(graph, comp);
    let single_circ = comp.len() == 1 && dead_ends == 0 && has_circ_self_loop;
    let multi_circ = comp.len() >= 2 && dead_ends == 0 && is_simple_multi_node_cycle(graph, comp);
    let is_circular = single_circ || multi_circ;

    let topology = if single_circ {
        "single_circular"
    } else if multi_circ {
        "multi_circular"
    } else if comp.len() == 1 {
        "linear_singleton"
    } else if hubs == 0 && bubbles == 0 && dead_ends == 2 {
        "linear_chain"
    } else if hubs == 0 && bubbles > 0 {
        "bubble_chain"
    } else {
        "tangled_repeat"
    };

    let mean_gc = if total_bp > 0 {
        weighted_gc / (total_bp as f64)
    } else {
        0.0
    };

    (
        ComponentSummary {
            component_id: ci + 1,
            topology,
            nodes: comp.len(),
            edges,
            total_bp,
            total_bp_no_overlaps: total_bp.saturating_sub(ovl_sum),
            n50_bp: compute_n50(&lens),
            median_depth: compute_length_weighted_median_depth(&depth_items),
            mean_gc,
            dead_ends,
            simple_bubbles: bubbles,
            repeat_hubs: hubs,
            is_circular,
            representative_node: graph.segments[rep_node].id.clone(),
            node_indices: comp.to_vec(),
        },
        bnodes,
    )
}

/// Formats human-readable `Bandage info` + metagenome topology summary.
pub fn format_info_text(info: &GraphInfo) -> String {
    let mut out = String::new();
    out.push_str(&format!("{:<32}{}\n", "Node count:", info.node_count));
    out.push_str(&format!("{:<32}{}\n", "Edge count:", info.edge_count));
    out.push_str(&format!(
        "{:<32}{} bp\n",
        "Smallest edge overlap:", info.smallest_edge_overlap_bp
    ));
    out.push_str(&format!(
        "{:<32}{} bp\n",
        "Largest edge overlap:", info.largest_edge_overlap_bp
    ));
    out.push_str(&format!(
        "{:<32}{} bp\n",
        "Total length:", info.total_length_bp
    ));
    out.push_str(&format!(
        "{:<32}{} bp\n",
        "Total length no overlaps:", info.total_length_no_overlaps_bp
    ));
    out.push_str(&format!("{:<32}{}\n", "Dead ends:", info.dead_ends));
    out.push_str(&format!(
        "{:<32}{:.2}%\n",
        "Percentage dead ends:", info.percentage_dead_ends
    ));
    out.push_str(&format!(
        "{:<32}{}\n",
        "Connected components:", info.connected_components
    ));
    out.push_str(&format!(
        "{:<32}{} bp\n",
        "Largest component:", info.largest_component_bp
    ));
    out.push_str(&format!("{:<32}{} bp\n", "N50:", info.n50_bp));
    out.push_str(&format!(
        "{:<32}{:.2}x\n",
        "Median depth:", info.median_depth
    ));
    out.push_str(&format!(
        "{:<32}{} bp\n",
        "Estimated sequence length:", info.estimated_sequence_length_bp
    ));
    out.push_str(&format!(
        "{:<32}{}\n",
        "Single-node circular:", info.single_node_circular
    ));
    out.push_str(&format!(
        "{:<32}{}\n",
        "Multi-node circular:", info.multi_node_circular
    ));
    out.push_str(&format!(
        "{:<32}{}\n",
        "Simple bubbles:", info.simple_bubbles
    ));
    out.push_str(&format!(
        "{:<32}{}\n",
        "Repeat hubs (deg >= 4):", info.repeat_hubs
    ));
    out
}

/// Formats structured JSON report for `bandage-rs info --json`.
pub fn format_info_json(info: &GraphInfo) -> String {
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str(&format!("  \"node_count\": {},\n", info.node_count));
    s.push_str(&format!("  \"edge_count\": {},\n", info.edge_count));
    s.push_str(&format!(
        "  \"smallest_edge_overlap_bp\": {},\n",
        info.smallest_edge_overlap_bp
    ));
    s.push_str(&format!(
        "  \"largest_edge_overlap_bp\": {},\n",
        info.largest_edge_overlap_bp
    ));
    s.push_str(&format!(
        "  \"total_length_bp\": {},\n",
        info.total_length_bp
    ));
    s.push_str(&format!(
        "  \"total_length_no_overlaps_bp\": {},\n",
        info.total_length_no_overlaps_bp
    ));
    s.push_str(&format!("  \"dead_ends\": {},\n", info.dead_ends));
    s.push_str(&format!(
        "  \"percentage_dead_ends\": {:.4},\n",
        info.percentage_dead_ends
    ));
    s.push_str(&format!(
        "  \"connected_components\": {},\n",
        info.connected_components
    ));
    s.push_str(&format!(
        "  \"largest_component_bp\": {},\n",
        info.largest_component_bp
    ));
    s.push_str(&format!("  \"n50_bp\": {},\n", info.n50_bp));
    s.push_str(&format!("  \"median_depth\": {:.4},\n", info.median_depth));
    s.push_str(&format!(
        "  \"estimated_sequence_length_bp\": {},\n",
        info.estimated_sequence_length_bp
    ));
    s.push_str(&format!(
        "  \"single_node_circular\": {},\n",
        info.single_node_circular
    ));
    s.push_str(&format!(
        "  \"multi_node_circular\": {},\n",
        info.multi_node_circular
    ));
    s.push_str(&format!("  \"simple_bubbles\": {},\n", info.simple_bubbles));
    s.push_str(&format!("  \"repeat_hubs\": {},\n", info.repeat_hubs));
    s.push_str("  \"components\": [\n");
    for (i, c) in info.components.iter().enumerate() {
        let comma = if i + 1 < info.components.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"component_id\": {}, \"topology\": {}, \"nodes\": {}, \"edges\": {}, \"total_bp\": {}, \"total_bp_no_overlaps\": {}, \"n50_bp\": {}, \"median_depth\": {:.4}, \"mean_gc\": {:.4}, \"dead_ends\": {}, \"simple_bubbles\": {}, \"repeat_hubs\": {}, \"circular\": {}, \"representative_node\": {}}}{}\n",
            c.component_id,
            json_escape(c.topology),
            c.nodes,
            c.edges,
            c.total_bp,
            c.total_bp_no_overlaps,
            c.n50_bp,
            c.median_depth,
            c.mean_gc,
            c.dead_ends,
            c.simple_bubbles,
            c.repeat_hubs,
            c.is_circular,
            json_escape(&c.representative_node),
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

/// Writes per-component summary TSV (`components.tsv`).
pub fn write_components_tsv(info: &GraphInfo, path: &Path) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "component_id\ttopology\tnodes\tedges\ttotal_bp\ttotal_bp_no_overlaps\tn50_bp\tmedian_depth\tmean_gc\tdead_ends\tsimple_bubbles\trepeat_hubs\tcircular\trepresentative_node"
    )?;
    for c in &info.components {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}\t{}\t{}\t{}\t{}",
            c.component_id,
            c.topology,
            c.nodes,
            c.edges,
            c.total_bp,
            c.total_bp_no_overlaps,
            c.n50_bp,
            c.median_depth,
            c.mean_gc,
            c.dead_ends,
            c.simple_bubbles,
            c.repeat_hubs,
            c.is_circular,
            c.representative_node
        )?;
    }
    w.flush()
}
