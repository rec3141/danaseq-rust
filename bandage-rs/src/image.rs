//! Headless Bandage-style standalone inline SVG assembly-graph renderer (zero Qt/X11).

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::f64::consts::PI;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::gfa::{CanonicalEdge, GfaGraph};
use crate::info::{analyze_graph, GraphInfo};

/// Color mode for SVG node rendering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColorMode {
    Depth,
    Gc,
    Bin,
    Component,
    Circular,
}

impl ColorMode {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "depth" => Some(Self::Depth),
            "gc" => Some(Self::Gc),
            "bin" | "bins" => Some(Self::Bin),
            "component" | "comp" => Some(Self::Component),
            "circular" | "topology" => Some(Self::Circular),
            _ => None,
        }
    }

    pub fn label(&self) -> &'static str {
        match self {
            Self::Depth => "Coverage Depth (log scale)",
            Self::Gc => "GC Content (%)",
            Self::Bin => "MAG Bin Assignment",
            Self::Component => "Connected Component",
            Self::Circular => "Metagenome Topology",
        }
    }
}

/// Configuration for `bandage-rs image`.
#[derive(Debug, Clone)]
pub struct ImageConfig {
    pub width: usize,
    pub height: usize,
    pub color: ColorMode,
    pub labels: bool,
    pub max_nodes: usize,
    pub min_component_bp: usize,
    pub title: String,
    pub threads: usize,
}

impl Default for ImageConfig {
    fn default() -> Self {
        Self {
            width: 1400,
            height: 1000,
            color: ColorMode::Depth,
            labels: false,
            max_nodes: 500,
            min_component_bp: 0,
            title: String::from("Assembly Graph"),
            threads: 1,
        }
    }
}

/// Summary statistics returned after rendering an SVG.
#[derive(Debug, Clone)]
pub struct ImageStats {
    pub rendered_nodes: usize,
    pub rendered_edges: usize,
    pub rendered_components: usize,
    pub circular_rings: usize,
    pub svg_bytes: usize,
}

/// Geometry computed for a single rendered node inside its component's local frame.
#[derive(Debug, Clone)]
enum NodeGeom {
    Ring {
        cx: f64,
        cy: f64,
        radius: f64,
        stroke_w: f64,
    },
    Ribbon {
        pts: Vec<(f64, f64)>,
        stroke_w: f64,
    },
}

struct ComponentLayout {
    comp_rank: usize,
    nodes: Vec<(usize, NodeGeom)>,
    edges: Vec<usize>,
    min_x: f64,
    min_y: f64,
    width: f64,
    height: f64,
}

/// Deterministic SplitMix64 PRNG for reproducible layout seeding.
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

/// Computes Bandage-style drawn ribbon length scaling smoothly with `sqrt` + `ln` of bp.
fn node_draw_len(len_bp: usize) -> f64 {
    let bp = (len_bp.max(1)) as f64;
    (18.0 + 0.42 * bp.sqrt().min(200.0) + 5.5 * bp.ln()).clamp(20.0, 240.0)
}

/// Computes Bandage-style ribbon thickness scaling with log coverage depth.
fn node_stroke_width(depth: f64) -> f64 {
    (2.8 + 1.85 * (depth.max(0.0) + 1.0).ln()).clamp(2.6, 15.0)
}

/// Renders a standalone Bandage-style inline SVG and returns rendering statistics.
pub fn render_svg(
    graph: &GfaGraph,
    bins: Option<&HashMap<usize, String>>,
    cfg: &ImageConfig,
    out_path: &Path,
) -> io::Result<ImageStats> {
    let info = analyze_graph(graph, cfg.threads);
    let (svg, stats) = build_svg_string(graph, &info, bins, cfg);
    let mut w = BufWriter::new(File::create(out_path)?);
    w.write_all(svg.as_bytes())?;
    w.flush()?;
    Ok(stats)
}

/// Builds the complete standalone inline SVG document in memory.
pub fn build_svg_string(
    graph: &GfaGraph,
    info: &GraphInfo,
    bins: Option<&HashMap<usize, String>>,
    cfg: &ImageConfig,
) -> (String, ImageStats) {
    let width = cfg.width.max(400) as f64;
    let height = cfg.height.max(300) as f64;

    // Select components passing `--min-component-bp`, capped cleanly at `--max-nodes`.
    let mut selected_comps: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut kept_mask = vec![false; graph.segments.len()];
    let mut kept_count = 0usize;

    for (rank, comp) in info.components.iter().enumerate() {
        if comp.total_bp < cfg.min_component_bp {
            continue;
        }
        if kept_count >= cfg.max_nodes {
            break;
        }
        let remaining = cfg.max_nodes - kept_count;
        if comp.node_indices.len() <= remaining {
            for &u in &comp.node_indices {
                kept_mask[u] = true;
            }
            kept_count += comp.node_indices.len();
            selected_comps.push((rank, comp.node_indices.clone()));
        } else if selected_comps.is_empty() {
            // Single giant component exceeds `max_nodes`: keep its longest `max_nodes` segments.
            let mut nodes_by_len = comp.node_indices.clone();
            nodes_by_len.sort_by(|&a, &b| {
                graph.segments[b]
                    .len
                    .cmp(&graph.segments[a].len)
                    .then_with(|| a.cmp(&b))
            });
            nodes_by_len.truncate(remaining);
            nodes_by_len.sort_unstable();
            for &u in &nodes_by_len {
                kept_mask[u] = true;
            }
            kept_count += nodes_by_len.len();
            selected_comps.push((rank, nodes_by_len));
            break;
        }
    }

    // Group canonical edges per selected component.
    let mut node_to_sel_comp: HashMap<usize, usize> = HashMap::new();
    for (sci, (_, nodes)) in selected_comps.iter().enumerate() {
        for &u in nodes {
            node_to_sel_comp.insert(u, sci);
        }
    }
    let mut comp_edges: Vec<Vec<usize>> = vec![Vec::new(); selected_comps.len()];
    let mut rendered_edges = 0usize;
    for (ei, edge) in graph.canonical_edges.iter().enumerate() {
        if kept_mask[edge.from] && kept_mask[edge.to] {
            if let Some(&sci) = node_to_sel_comp.get(&edge.from) {
                if node_to_sel_comp.get(&edge.to) == Some(&sci) {
                    comp_edges[sci].push(ei);
                    rendered_edges += 1;
                }
            }
        }
    }

    // Compute per-component deterministic Bandage layouts (parallelizable when many components).
    let n_threads = cfg.threads.max(1).min(selected_comps.len().max(1));
    let layouts: Vec<ComponentLayout> = if n_threads <= 1 || selected_comps.len() < 8 {
        selected_comps
            .iter()
            .enumerate()
            .map(|(sci, (rank, nodes))| {
                layout_component(graph, info, *rank, nodes, &comp_edges[sci])
            })
            .collect()
    } else {
        let chunk = (selected_comps.len() + n_threads - 1) / n_threads;
        let mut all_parts: Vec<Vec<ComponentLayout>> = Vec::with_capacity(n_threads);
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(n_threads);
            for t in 0..n_threads {
                let start = t * chunk;
                let end = (start + chunk).min(selected_comps.len());
                if start >= end {
                    continue;
                }
                let sc_slice = &selected_comps[start..end];
                let ce_slice = &comp_edges[start..end];
                handles.push(scope.spawn(move || {
                    sc_slice
                        .iter()
                        .enumerate()
                        .map(|(k, (rank, nodes))| {
                            layout_component(graph, info, *rank, nodes, &ce_slice[k])
                        })
                        .collect::<Vec<_>>()
                }));
            }
            for h in handles {
                all_parts.push(h.join().expect("layout thread panicked"));
            }
        });
        all_parts.into_iter().flatten().collect()
    };

    // Pack component bounding boxes into the drawing region with deterministic 2D shelf packing.
    let header_h = 56.0;
    let footer_h = 64.0;
    let pad_outer = 28.0;
    let canvas_x = pad_outer;
    let canvas_y = header_h + 12.0;
    let canvas_w = (width - 2.0 * pad_outer).max(100.0);
    let canvas_h = (height - header_h - footer_h - 24.0).max(100.0);

    let placements = pack_components(&layouts, canvas_w / canvas_h);

    // Compute global packed bounds and uniform scale-to-fit transform.
    let mut pack_max_x = 1.0f64;
    let mut pack_max_y = 1.0f64;
    for (lay, &(px, py)) in layouts.iter().zip(placements.iter()) {
        pack_max_x = pack_max_x.max(px + lay.width);
        pack_max_y = pack_max_y.max(py + lay.height);
    }
    let scale = (canvas_w / pack_max_x).min(canvas_h / pack_max_y).min(2.2);
    let used_w = pack_max_x * scale;
    let used_h = pack_max_y * scale;
    let offset_x = canvas_x + (canvas_w - used_w) * 0.5;
    let offset_y = canvas_y + (canvas_h - used_h) * 0.5;

    // Prepare color scale parameters over rendered nodes.
    let mut depths: Vec<f64> = Vec::with_capacity(kept_count);
    let mut bin_names: BTreeMap<String, usize> = BTreeMap::new();
    for (_, nodes) in &selected_comps {
        for &u in nodes {
            depths.push(graph.segments[u].effective_depth().max(0.0));
            if let Some(bm) = bins {
                if let Some(b) = bm.get(&u) {
                    *bin_names.entry(b.clone()).or_insert(0) += 1;
                }
            }
        }
    }
    depths.sort_by(|a, b| a.total_cmp(b));
    let min_depth = depths.first().copied().unwrap_or(0.0);
    let p95_depth = if depths.is_empty() {
        10.0
    } else {
        let idx = ((depths.len() - 1) as f64 * 0.95).round() as usize;
        depths[idx].max(min_depth + 1.0)
    };
    let bin_palette_idx: HashMap<String, usize> = bin_names
        .keys()
        .enumerate()
        .map(|(i, k)| (k.clone(), i))
        .collect();

    // Assemble standalone inline SVG XML.
    let mut svg = String::with_capacity(kept_count * 420 + rendered_edges * 180 + 4096);
    svg.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" width=\"{}\" height=\"{}\">\n",
        cfg.width, cfg.height, cfg.width, cfg.height
    ));
    svg.push_str("  <defs>\n");
    svg.push_str("    <linearGradient id=\"grad-depth\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"0%\">\n");
    svg.push_str("      <stop offset=\"0%\" stop-color=\"#3b528b\"/>\n");
    svg.push_str("      <stop offset=\"33%\" stop-color=\"#21918c\"/>\n");
    svg.push_str("      <stop offset=\"67%\" stop-color=\"#5ec962\"/>\n");
    svg.push_str("      <stop offset=\"100%\" stop-color=\"#fde725\"/>\n");
    svg.push_str("    </linearGradient>\n");
    svg.push_str("    <linearGradient id=\"grad-gc\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"0%\">\n");
    svg.push_str("      <stop offset=\"0%\" stop-color=\"#2563eb\"/>\n");
    svg.push_str("      <stop offset=\"50%\" stop-color=\"#94a3b8\"/>\n");
    svg.push_str("      <stop offset=\"100%\" stop-color=\"#ea580c\"/>\n");
    svg.push_str("    </linearGradient>\n");
    svg.push_str("  </defs>\n");
    svg.push_str("  <style>\n");
    svg.push_str("    .bg { fill: #f8fafc; }\n");
    svg.push_str("    .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; }\n");
    svg.push_str("    .title { font-family: ui-sans-serif, system-ui, -apple-system, sans-serif; font-size: 16px; font-weight: 700; fill: #0f172a; }\n");
    svg.push_str("    .subtitle { font-family: ui-sans-serif, system-ui, -apple-system, sans-serif; font-size: 12px; fill: #475569; }\n");
    svg.push_str("    .legend-text { font-family: ui-sans-serif, system-ui, -apple-system, sans-serif; font-size: 11px; fill: #334155; }\n");
    svg.push_str("    .edge { fill: none; stroke: #1e293b; stroke-opacity: 0.72; stroke-linecap: round; }\n");
    svg.push_str("    .node-ribbon { fill: none; stroke-linecap: round; stroke-linejoin: round; cursor: pointer; }\n");
    svg.push_str("    .node-outline { fill: none; stroke: #0f172a; stroke-opacity: 0.32; stroke-linecap: round; stroke-linejoin: round; }\n");
    svg.push_str("    .node:hover .node-ribbon { filter: brightness(1.12); }\n");
    svg.push_str("    .node-label { font-family: ui-monospace, SFMono-Regular, monospace; font-size: 9px; font-weight: 600; fill: #0f172a; paint-order: stroke; stroke: #ffffff; stroke-width: 2.8px; stroke-linejoin: round; text-anchor: middle; dominant-baseline: central; pointer-events: none; }\n");
    svg.push_str("  </style>\n");

    // Background and header card.
    svg.push_str(&format!(
        "  <rect class=\"bg\" x=\"0\" y=\"0\" width=\"{}\" height=\"{}\"/>\n",
        cfg.width, cfg.height
    ));
    svg.push_str(&format!(
        "  <rect class=\"card\" x=\"12\" y=\"10\" width=\"{}\" height=\"42\" rx=\"8\"/>\n",
        cfg.width.saturating_sub(24)
    ));
    let total_mb = (info.total_length_bp as f64) / 1_000_000.0;
    svg.push_str(&format!(
        "  <text class=\"title\" x=\"26\" y=\"30\">{}</text>\n",
        xml_escape(&cfg.title)
    ));
    svg.push_str(&format!(
        "  <text class=\"subtitle\" x=\"26\" y=\"45\">Rendered: {} / {} nodes | {} edges | {} components | Total graph: {:.2} Mb | Circular: {} single, {} multi | Bubbles: {} | Hubs: {}</text>\n",
        kept_count,
        info.node_count,
        rendered_edges,
        selected_comps.len(),
        total_mb,
        info.single_node_circular,
        info.multi_node_circular,
        info.simple_bubbles,
        info.repeat_hubs
    ));

    // Map every rendered node to its transformed geometry so edges and nodes align exactly.
    let mut node_geom_global: HashMap<usize, NodeGeom> = HashMap::with_capacity(kept_count);
    let mut circular_rings = 0usize;

    for (lay, &(px, py)) in layouts.iter().zip(placements.iter()) {
        let tx = offset_x + (px - lay.min_x) * scale;
        let ty = offset_y + (py - lay.min_y) * scale;
        for (u, geom) in &lay.nodes {
            let g = match geom {
                NodeGeom::Ring {
                    cx,
                    cy,
                    radius,
                    stroke_w,
                } => {
                    circular_rings += 1;
                    NodeGeom::Ring {
                        cx: tx + cx * scale,
                        cy: ty + cy * scale,
                        radius: (radius * scale).max(6.0),
                        stroke_w: (stroke_w * scale.sqrt()).clamp(2.2, 18.0),
                    }
                }
                NodeGeom::Ribbon { pts, stroke_w } => NodeGeom::Ribbon {
                    pts: pts
                        .iter()
                        .map(|&(x, y)| (tx + x * scale, ty + y * scale))
                        .collect(),
                    stroke_w: (stroke_w * scale.sqrt()).clamp(2.2, 18.0),
                },
            };
            node_geom_global.insert(*u, g);
        }
    }

    // Layer 1: Smooth oriented cubic Bezier links (`L` records) underneath node ribbons.
    svg.push_str("  <g id=\"edges\">\n");
    let edge_stroke = (1.6 * scale.sqrt()).clamp(1.0, 3.0);
    for lay in &layouts {
        for &ei in &lay.edges {
            let edge = &graph.canonical_edges[ei];
            if let Some(path_d) = edge_bezier_path(edge, &node_geom_global) {
                svg.push_str(&format!(
                    "    <path class=\"edge\" stroke-width=\"{:.2}\" d=\"{}\"/>\n",
                    edge_stroke, path_d
                ));
            }
        }
    }
    svg.push_str("  </g>\n");

    // Layer 2: Bandage-style colored node ribbons and circular rings with `<title>` hover tooltips.
    svg.push_str("  <g id=\"nodes\">\n");
    let mut label_entries: Vec<(f64, f64, String)> = Vec::new();
    for lay in &layouts {
        let comp_summary = &info.components[lay.comp_rank];
        for (u, _) in &lay.nodes {
            let seg = &graph.segments[*u];
            let geom = &node_geom_global[u];
            let bin_opt = bins.and_then(|bm| bm.get(u)).map(|s| s.as_str());
            let fill_color = node_color(
                *u,
                seg.effective_depth(),
                seg.gc,
                bin_opt,
                lay.comp_rank,
                comp_summary.topology,
                info,
                cfg.color,
                min_depth,
                p95_depth,
                &bin_palette_idx,
            );

            let tooltip = format!(
                "Node: {} | Length: {} bp | Depth: {:.2}x | GC: {:.1}% | Component: {} ({}) | Bin: {}",
                seg.id,
                format_commas(seg.len),
                seg.effective_depth(),
                seg.gc * 100.0,
                comp_summary.component_id,
                comp_summary.topology,
                bin_opt.unwrap_or("unbinned")
            );

            svg.push_str("    <g class=\"node\">\n");
            svg.push_str(&format!("      <title>{}</title>\n", xml_escape(&tooltip)));
            match geom {
                NodeGeom::Ring {
                    cx,
                    cy,
                    radius,
                    stroke_w,
                } => {
                    svg.push_str(&format!(
                        "      <circle class=\"node-outline\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" stroke-width=\"{:.2}\"/>\n",
                        cx,
                        cy,
                        radius,
                        stroke_w + 1.8
                    ));
                    svg.push_str(&format!(
                        "      <circle class=\"node-ribbon\" cx=\"{:.2}\" cy=\"{:.2}\" r=\"{:.2}\" stroke=\"{}\" stroke-width=\"{:.2}\"/>\n",
                        cx, cy, radius, fill_color, stroke_w
                    ));
                    // Subtle closure seam tick at the top of the circular ring.
                    let tick_len = (stroke_w * 0.65).max(3.0);
                    svg.push_str(&format!(
                        "      <line x1=\"{:.2}\" y1=\"{:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"#0f172a\" stroke-width=\"1.4\" stroke-opacity=\"0.65\"/>\n",
                        cx,
                        cy - radius - tick_len * 0.5,
                        cx,
                        cy - radius + tick_len * 0.5
                    ));
                    if cfg.labels {
                        label_entries.push((*cx, *cy, seg.id.clone()));
                    }
                }
                NodeGeom::Ribbon { pts, stroke_w } => {
                    let path_d = smooth_ribbon_path(pts);
                    svg.push_str(&format!(
                        "      <path class=\"node-outline\" d=\"{}\" stroke-width=\"{:.2}\"/>\n",
                        path_d,
                        stroke_w + 1.8
                    ));
                    svg.push_str(&format!(
                        "      <path class=\"node-ribbon\" d=\"{}\" stroke=\"{}\" stroke-width=\"{:.2}\"/>\n",
                        path_d, fill_color, stroke_w
                    ));
                    if cfg.labels {
                        let mid = pts[pts.len() / 2];
                        label_entries.push((mid.0, mid.1, seg.id.clone()));
                    }
                }
            }
            svg.push_str("    </g>\n");
        }
    }
    svg.push_str("  </g>\n");

    // Layer 3: Optional node labels.
    if cfg.labels && !label_entries.is_empty() {
        svg.push_str("  <g id=\"labels\">\n");
        for (lx, ly, txt) in label_entries {
            svg.push_str(&format!(
                "    <text class=\"node-label\" x=\"{:.2}\" y=\"{:.2}\">{}</text>\n",
                lx,
                ly,
                xml_escape(&txt)
            ));
        }
        svg.push_str("  </g>\n");
    }

    // Layer 4: Legend bar at the bottom.
    write_legend(
        &mut svg,
        cfg,
        min_depth,
        p95_depth,
        &bin_names,
        &bin_palette_idx,
    );

    svg.push_str("</svg>\n");

    let stats = ImageStats {
        rendered_nodes: kept_count,
        rendered_edges,
        rendered_components: selected_comps.len(),
        circular_rings,
        svg_bytes: svg.len(),
    };
    (svg, stats)
}

/// Computes deterministic local layout for a single connected component.
fn layout_component(
    graph: &GfaGraph,
    info: &GraphInfo,
    comp_rank: usize,
    nodes: &[usize],
    edge_indices: &[usize],
) -> ComponentLayout {
    let comp_summary = &info.components[comp_rank];

    // Fast path 1: single-node circular self-loop -> clean ring.
    if nodes.len() == 1 && comp_summary.topology == "single_circular" {
        let u = nodes[0];
        let seg = &graph.segments[u];
        let draw_len = node_draw_len(seg.len);
        let stroke_w = node_stroke_width(seg.effective_depth());
        let radius = (draw_len / (2.0 * PI)).clamp(14.0, 58.0);
        let pad = stroke_w * 0.8 + 8.0;
        let span = 2.0 * (radius + pad);
        return ComponentLayout {
            comp_rank,
            nodes: vec![(
                u,
                NodeGeom::Ring {
                    cx: radius + pad,
                    cy: radius + pad,
                    radius,
                    stroke_w,
                },
            )],
            edges: Vec::new(),
            min_x: 0.0,
            min_y: 0.0,
            width: span,
            height: span,
        };
    }

    // Fast path 2: single linear node -> gently curved ribbon.
    if nodes.len() == 1 {
        let u = nodes[0];
        let seg = &graph.segments[u];
        let draw_len = node_draw_len(seg.len);
        let stroke_w = node_stroke_width(seg.effective_depth());
        let pad = stroke_w * 0.8 + 6.0;
        let pts = vec![
            (pad, pad + 3.0),
            (pad + draw_len * 0.5, pad),
            (pad + draw_len, pad + 3.0),
        ];
        return ComponentLayout {
            comp_rank,
            nodes: vec![(u, NodeGeom::Ribbon { pts, stroke_w })],
            edges: edge_indices.to_vec(),
            min_x: 0.0,
            min_y: 0.0,
            width: draw_len + 2.0 * pad,
            height: 6.0 + 2.0 * pad,
        };
    }

    // General multi-node component: Bandage multi-segment particle chain + Fruchterman-Reingold.
    let mut node_to_range: HashMap<usize, (usize, usize)> = HashMap::with_capacity(nodes.len());
    let mut seg_rest_lens: Vec<f64> = Vec::new();
    let mut pos: Vec<(f64, f64)> = Vec::new();
    let mut node_internal_edges: Vec<(usize, usize, f64)> = Vec::new();
    let mut node_triples: Vec<(usize, usize, usize)> = Vec::new();

    for &u in nodes {
        let draw_len = node_draw_len(graph.segments[u].len);
        let k_pts = ((draw_len / 28.0).ceil() as usize).clamp(2, 6);
        let start = pos.len();
        let step_len = draw_len / ((k_pts - 1) as f64);
        for i in 0..k_pts {
            pos.push((0.0, 0.0));
            if i > 0 {
                node_internal_edges.push((start + i - 1, start + i, step_len));
            }
            if i >= 2 {
                node_triples.push((start + i - 2, start + i - 1, start + i));
            }
        }
        seg_rest_lens.push(step_len);
        node_to_range.insert(u, (start, start + k_pts - 1));
    }

    // Build link springs between exact oriented endpoint particles (`5'` = start, `3'` = end).
    let mut link_springs: Vec<(usize, usize, f64)> = Vec::new();
    let mut node_adj_local: HashMap<usize, Vec<usize>> = HashMap::new();
    for &ei in edge_indices {
        let e = &graph.canonical_edges[ei];
        if let (Some(&(s1, e1)), Some(&(s2, e2))) =
            (node_to_range.get(&e.from), node_to_range.get(&e.to))
        {
            let p1 = if e.from_orient { e1 } else { s1 };
            let p2 = if e.to_orient { s2 } else { e2 };
            if p1 != p2 {
                link_springs.push((p1, p2, 16.0));
            }
            node_adj_local.entry(e.from).or_default().push(e.to);
            node_adj_local.entry(e.to).or_default().push(e.from);
        }
    }

    // Deterministic initial placement: clean circle for multi-node circular components,
    // BFS radial layout with deterministic SplitMix64 jitter for general components.
    let n_particles = pos.len();
    let mut rng = Rng(0x517cc1b727220a95u64 ^ ((comp_rank as u64).wrapping_mul(0x9e3779b97f4a7c15)));

    // Use ring placement only when the entire simple cycle is retained (not truncated by --max-nodes).
    let cycle_order = if comp_summary.topology == "multi_circular"
        && nodes.len() == comp_summary.node_indices.len()
    {
        order_simple_cycle(graph, nodes, &node_to_range)
    } else {
        None
    };

    if let Some(ordered) = cycle_order {
        let total_arc: f64 = nodes
            .iter()
            .map(|&u| node_draw_len(graph.segments[u].len) + 16.0)
            .sum();
        let rad = (total_arc / (2.0 * PI)).max(28.0);
        let mut angle = 0.0f64;
        for (u, orient) in ordered {
            let (s, e) = node_to_range[&u];
            let k = e - s + 1;
            let dl = node_draw_len(graph.segments[u].len);
            let d_theta = dl / rad;
            for i in 0..k {
                let frac = (i as f64) / ((k - 1).max(1) as f64);
                let a = angle + frac * d_theta;
                let idx = if orient { s + i } else { e - i };
                pos[idx] = (rad * a.cos(), rad * a.sin());
            }
            angle += (dl + 16.0) / rad;
        }
    } else {
        // BFS tree seeding over every connected fragment of `nodes` so truncated components
        // place all kept nodes cleanly without collapsing unvisited fragments onto the origin.
        let mut placed: HashMap<usize, (f64, f64)> = HashMap::new();
        let mut q = VecDeque::new();
        let mut ring_idx = 0usize;
        let mut frag_idx = 0usize;
        for &seed in nodes {
            if placed.contains_key(&seed) {
                continue;
            }
            let origin = if frag_idx == 0 {
                (0.0, 0.0)
            } else {
                let ang = (frag_idx as f64) * 2.399963229728653;
                let dist = 90.0 + 36.0 * (frag_idx as f64).sqrt();
                (dist * ang.cos(), dist * ang.sin())
            };
            frag_idx += 1;
            placed.insert(seed, origin);
            q.push_back(seed);
            while let Some(u) = q.pop_front() {
                let (ux, uy) = placed[&u];
                if let Some(nbrs) = node_adj_local.get(&u) {
                    for &v in nbrs {
                        if !placed.contains_key(&v) {
                            ring_idx += 1;
                            let ang = (ring_idx as f64) * 2.399963229728653; // golden angle
                            let dist = 42.0 + 18.0 * (ring_idx as f64).sqrt();
                            placed.insert(v, (ux + dist * ang.cos(), uy + dist * ang.sin()));
                            q.push_back(v);
                        }
                    }
                }
            }
        }
        for &u in nodes {
            let (cx, cy) = placed[&u];
            let (s, e) = node_to_range[&u];
            let k = e - s + 1;
            let dl = node_draw_len(graph.segments[u].len);
            let dir = rng.next_f64() * 2.0 * PI;
            let dx = dir.cos();
            let dy = dir.sin();
            for i in 0..k {
                let t = ((i as f64) / ((k - 1).max(1) as f64) - 0.5) * dl;
                let jx = (rng.next_f64() - 0.5) * 2.0;
                let jy = (rng.next_f64() - 0.5) * 2.0;
                pos[s + i] = (cx + t * dx + jx, cy + t * dy + jy);
            }
        }
    }

    // Fruchterman-Reingold / spring-embedder relaxation (lighter for already-exact rings).
    let iters = if comp_summary.topology == "multi_circular" {
        35
    } else if n_particles <= 250 {
        160
    } else if n_particles <= 600 {
        95
    } else {
        55
    };
    let k_rep = 28.0f64;
    let k_rep_sq = k_rep * k_rep;
    let mut disp = vec![(0.0f64, 0.0f64); n_particles];
    let mut temp = 36.0f64;

    for iter in 0..iters {
        for d in &mut disp {
            *d = (0.0, 0.0);
        }

        // Pairwise repulsion between particles (cutoff beyond 6*k_rep for speed).
        let cutoff_sq = (6.5 * k_rep) * (6.5 * k_rep);
        for i in 0..n_particles {
            let (xi, yi) = pos[i];
            for j in (i + 1)..n_particles {
                let dx = xi - pos[j].0;
                let dy = yi - pos[j].1;
                let d2 = dx * dx + dy * dy;
                if d2 > cutoff_sq {
                    continue;
                }
                let d = d2.sqrt().max(0.5);
                let f = (k_rep_sq / d) * 0.55;
                let fx = (dx / d) * f;
                let fy = (dy / d) * f;
                disp[i].0 += fx;
                disp[i].1 += fy;
                disp[j].0 -= fx;
                disp[j].1 -= fy;
            }
        }

        // Stiff internal ribbon springs preserving contig drawn length.
        for &(a, b, rest) in &node_internal_edges {
            let dx = pos[b].0 - pos[a].0;
            let dy = pos[b].1 - pos[a].1;
            let d = (dx * dx + dy * dy).sqrt().max(0.1);
            let f = (d - rest) * 0.65;
            let fx = (dx / d) * f;
            let fy = (dy / d) * f;
            disp[a].0 += fx;
            disp[a].1 += fy;
            disp[b].0 -= fx;
            disp[b].1 -= fy;
        }

        // Link springs pulling connected node endpoints close.
        for &(a, b, rest) in &link_springs {
            let dx = pos[b].0 - pos[a].0;
            let dy = pos[b].1 - pos[a].1;
            let d = (dx * dx + dy * dy).sqrt().max(0.1);
            let f = (d - rest) * 0.48;
            let fx = (dx / d) * f;
            let fy = (dy / d) * f;
            disp[a].0 += fx;
            disp[a].1 += fy;
            disp[b].0 -= fx;
            disp[b].1 -= fy;
        }

        // Bending smoothness along internal 3-point ribbon chains.
        for &(a, b, c) in &node_triples {
            let mx = 0.5 * (pos[a].0 + pos[c].0);
            let my = 0.5 * (pos[a].1 + pos[c].1);
            let bx = (mx - pos[b].0) * 0.22;
            let by = (my - pos[b].1) * 0.22;
            disp[b].0 += bx;
            disp[b].1 += by;
            disp[a].0 -= bx * 0.5;
            disp[a].1 -= by * 0.5;
            disp[c].0 -= bx * 0.5;
            disp[c].1 -= by * 0.5;
        }

        // Weak central gravity to prevent drift.
        for i in 0..n_particles {
            disp[i].0 -= pos[i].0 * 0.004;
            disp[i].1 -= pos[i].1 * 0.004;
        }

        // Apply temperature-clamped displacements.
        for i in 0..n_particles {
            let (dx, dy) = disp[i];
            let mag = (dx * dx + dy * dy).sqrt();
            if mag > 1e-6 {
                let step = mag.min(temp);
                pos[i].0 += (dx / mag) * step;
                pos[i].1 += (dy / mag) * step;
            }
        }
        temp *= 0.965;
        if iter + 1 == iters || temp < 0.2 {
            break;
        }
    }

    // Build final ribbons and component bounding box.
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut geom_nodes = Vec::with_capacity(nodes.len());

    for &u in nodes {
        let (s, e) = node_to_range[&u];
        let stroke_w = node_stroke_width(graph.segments[u].effective_depth());
        let pad = stroke_w * 0.75 + 8.0;
        let pts = pos[s..=e].to_vec();
        for &(x, y) in &pts {
            min_x = min_x.min(x - pad);
            min_y = min_y.min(y - pad);
            max_x = max_x.max(x + pad);
            max_y = max_y.max(y + pad);
        }
        geom_nodes.push((u, NodeGeom::Ribbon { pts, stroke_w }));
    }

    ComponentLayout {
        comp_rank,
        nodes: geom_nodes,
        edges: edge_indices.to_vec(),
        min_x,
        min_y,
        width: (max_x - min_x).max(20.0),
        height: (max_y - min_y).max(20.0),
    }
}

/// Orders nodes along a simple multi-node oriented cycle when every walked node is present
/// in `node_to_range` and the closed walk visits all `nodes.len()` distinct segments.
fn order_simple_cycle(
    graph: &GfaGraph,
    nodes: &[usize],
    node_to_range: &HashMap<usize, (usize, usize)>,
) -> Option<Vec<(usize, bool)>> {
    if nodes.is_empty() {
        return None;
    }
    let mut out = Vec::with_capacity(nodes.len());
    let mut visited = HashSet::with_capacity(nodes.len());
    let mut cur = nodes[0];
    let mut cur_o = true;
    for _ in 0..nodes.len() {
        if !node_to_range.contains_key(&cur) || !visited.insert(cur) {
            return None;
        }
        out.push((cur, cur_o));
        let outs = &graph.out_adj[crate::gfa::orient_idx(cur, cur_o)];
        if outs.is_empty() {
            return None;
        }
        cur = outs[0].to;
        cur_o = outs[0].to_orient;
    }
    if out.len() == nodes.len() && cur == nodes[0] && cur_o {
        Some(out)
    } else {
        None
    }
}

/// Packs component rectangles into a compact 2D canvas targeting `target_aspect = w / h`.
fn pack_components(layouts: &[ComponentLayout], target_aspect: f64) -> Vec<(f64, f64)> {
    if layouts.is_empty() {
        return Vec::new();
    }
    let gap = 18.0f64;
    let total_area: f64 = layouts
        .iter()
        .map(|l| (l.width + gap) * (l.height + gap))
        .sum();
    let max_w = layouts.iter().map(|l| l.width).fold(0.0f64, f64::max);
    let target_w = ((total_area * target_aspect.max(0.4)).sqrt() * 1.12).max(max_w + gap);

    // Pack in deterministic order (sorted by height desc, then component rank asc).
    let mut order: Vec<usize> = (0..layouts.len()).collect();
    order.sort_by(|&a, &b| {
        layouts[b]
            .height
            .total_cmp(&layouts[a].height)
            .then_with(|| layouts[a].comp_rank.cmp(&layouts[b].comp_rank))
    });

    let mut placements = vec![(0.0f64, 0.0f64); layouts.len()];
    let mut cur_x = 0.0f64;
    let mut cur_y = 0.0f64;
    let mut row_h = 0.0f64;

    for idx in order {
        let lay = &layouts[idx];
        if cur_x > 0.0 && cur_x + lay.width > target_w {
            cur_x = 0.0;
            cur_y += row_h + gap;
            row_h = 0.0;
        }
        placements[idx] = (cur_x, cur_y);
        cur_x += lay.width + gap;
        row_h = row_h.max(lay.height);
    }
    placements
}

/// Builds a smooth SVG cubic Bezier ribbon path passing through `pts`.
fn smooth_ribbon_path(pts: &[(f64, f64)]) -> String {
    if pts.is_empty() {
        return String::new();
    }
    if pts.len() == 1 {
        return format!("M {:.2},{:.2} L {:.2},{:.2}", pts[0].0, pts[0].1, pts[0].0 + 1.0, pts[0].1);
    }
    if pts.len() == 2 {
        return format!(
            "M {:.2},{:.2} L {:.2},{:.2}",
            pts[0].0, pts[0].1, pts[1].0, pts[1].1
        );
    }
    // Catmull-Rom to cubic Bezier conversion for smooth organic curves.
    let mut d = format!("M {:.2},{:.2}", pts[0].0, pts[0].1);
    let n = pts.len();
    for i in 0..(n - 1) {
        let p0 = if i == 0 { pts[0] } else { pts[i - 1] };
        let p1 = pts[i];
        let p2 = pts[i + 1];
        let p3 = if i + 2 < n { pts[i + 2] } else { pts[n - 1] };
        let c1x = p1.0 + (p2.0 - p0.0) / 6.0;
        let c1y = p1.1 + (p2.1 - p0.1) / 6.0;
        let c2x = p2.0 - (p3.0 - p1.0) / 6.0;
        let c2y = p2.1 - (p3.1 - p1.1) / 6.0;
        d.push_str(&format!(
            " C {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}",
            c1x, c1y, c2x, c2y, p2.0, p2.1
        ));
    }
    d
}

/// Returns `(endpoint_xy, outward_unit_tangent)` for a ribbon's `5'` (`is_3p = false`) or `3'` (`is_3p = true`) end.
fn ribbon_endpoint(geom: &NodeGeom, is_3p: bool) -> Option<((f64, f64), (f64, f64))> {
    match geom {
        NodeGeom::Ribbon { pts, .. } if pts.len() >= 2 => {
            if is_3p {
                let p = pts[pts.len() - 1];
                let prev = pts[pts.len() - 2];
                let dx = p.0 - prev.0;
                let dy = p.1 - prev.1;
                let len = (dx * dx + dy * dy).sqrt().max(1e-6);
                Some((p, (dx / len, dy / len)))
            } else {
                let p = pts[0];
                let next = pts[1];
                let dx = p.0 - next.0;
                let dy = p.1 - next.1;
                let len = (dx * dx + dy * dy).sqrt().max(1e-6);
                Some((p, (dx / len, dy / len)))
            }
        }
        _ => None,
    }
}

/// Builds a smooth oriented cubic Bezier SVG path for a canonical GFA link.
fn edge_bezier_path(edge: &CanonicalEdge, geoms: &HashMap<usize, NodeGeom>) -> Option<String> {
    let g1 = geoms.get(&edge.from)?;
    let g2 = geoms.get(&edge.to)?;
    // Outgoing end of `(from, from_orient)` is 3' if `+`, 5' if `-`.
    // Incoming end of `(to, to_orient)` is 5' if `+`, 3' if `-`.
    let (p1, t1) = ribbon_endpoint(g1, edge.from_orient)?;
    let (p2, t2) = ribbon_endpoint(g2, !edge.to_orient)?;
    let dx = p2.0 - p1.0;
    let dy = p2.1 - p1.1;
    let dist = (dx * dx + dy * dy).sqrt();
    let alpha = if edge.from == edge.to {
        (dist * 0.45).clamp(16.0, 48.0)
    } else {
        (dist * 0.35).clamp(6.0, 42.0)
    };
    let c1x = p1.0 + t1.0 * alpha;
    let c1y = p1.1 + t1.1 * alpha;
    let c2x = p2.0 + t2.0 * alpha;
    let c2y = p2.1 + t2.1 * alpha;
    Some(format!(
        "M {:.2},{:.2} C {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}",
        p1.0, p1.1, c1x, c1y, c2x, c2y, p2.0, p2.1
    ))
}

const CATEGORICAL_PALETTE: &[&str] = &[
    "#2563eb", "#059669", "#d97706", "#dc2626", "#7c3aed", "#0891b2", "#db2777", "#65a30d",
    "#ea580c", "#4f46e5", "#0d9488", "#9333ea",
];

fn lerp_rgb(c1: (u8, u8, u8), c2: (u8, u8, u8), t: f64) -> String {
    let t = t.clamp(0.0, 1.0);
    let r = (c1.0 as f64 + (c2.0 as f64 - c1.0 as f64) * t).round() as u8;
    let g = (c1.1 as f64 + (c2.1 as f64 - c1.1 as f64) * t).round() as u8;
    let b = (c1.2 as f64 + (c2.2 as f64 - c1.2 as f64) * t).round() as u8;
    format!("#{r:02x}{g:02x}{b:02x}")
}

fn depth_color(depth: f64, min_d: f64, p95_d: f64) -> String {
    let lo = (min_d.max(0.0) + 1.0).ln();
    let hi = (p95_d.max(min_d + 1.0) + 1.0).ln();
    let t = (((depth.max(0.0) + 1.0).ln() - lo) / (hi - lo).max(1e-6)).clamp(0.0, 1.0);
    let stops = [
        (59, 82, 139),
        (33, 145, 140),
        (94, 201, 98),
        (253, 231, 37),
    ];
    let scaled = t * ((stops.len() - 1) as f64);
    let idx = (scaled.floor() as usize).min(stops.len() - 2);
    lerp_rgb(stops[idx], stops[idx + 1], scaled - idx as f64)
}

fn gc_color(gc: f64) -> String {
    let t = ((gc - 0.25) / 0.50).clamp(0.0, 1.0);
    if t < 0.5 {
        lerp_rgb((37, 99, 235), (148, 163, 184), t * 2.0)
    } else {
        lerp_rgb((148, 163, 184), (234, 88, 12), (t - 0.5) * 2.0)
    }
}

#[allow(clippy::too_many_arguments)]
fn node_color(
    u: usize,
    depth: f64,
    gc: f64,
    bin_opt: Option<&str>,
    comp_rank: usize,
    comp_topo: &str,
    info: &GraphInfo,
    mode: ColorMode,
    min_d: f64,
    p95_d: f64,
    bin_palette: &HashMap<String, usize>,
) -> String {
    match mode {
        ColorMode::Depth => depth_color(depth, min_d, p95_d),
        ColorMode::Gc => gc_color(gc),
        ColorMode::Bin => match bin_opt {
            Some(b) => {
                let idx = bin_palette.get(b).copied().unwrap_or(0);
                CATEGORICAL_PALETTE[idx % CATEGORICAL_PALETTE.len()].to_string()
            }
            None => "#cbd5e1".to_string(),
        },
        ColorMode::Component => {
            CATEGORICAL_PALETTE[comp_rank % CATEGORICAL_PALETTE.len()].to_string()
        }
        ColorMode::Circular => {
            if comp_topo == "single_circular" {
                "#10b981".to_string()
            } else if comp_topo == "multi_circular" {
                "#0ea5e9".to_string()
            } else if info.repeat_hub_nodes.contains(&u) {
                "#f59e0b".to_string()
            } else if info.bubble_nodes.contains(&u) {
                "#f43f5e".to_string()
            } else {
                "#64748b".to_string()
            }
        }
    }
}

fn write_legend(
    svg: &mut String,
    cfg: &ImageConfig,
    min_d: f64,
    p95_d: f64,
    bin_names: &BTreeMap<String, usize>,
    bin_palette: &HashMap<String, usize>,
) {
    let y = cfg.height.saturating_sub(54);
    svg.push_str(&format!(
        "  <g id=\"legend\">\n    <rect class=\"card\" x=\"12\" y=\"{}\" width=\"{}\" height=\"44\" rx=\"8\"/>\n",
        y,
        cfg.width.saturating_sub(24)
    ));
    svg.push_str(&format!(
        "    <text class=\"legend-text\" x=\"26\" y=\"{}\" font-weight=\"700\">Color: {}</text>\n",
        y + 18,
        xml_escape(cfg.color.label())
    ));
    svg.push_str(&format!(
        "    <text class=\"legend-text\" x=\"26\" y=\"{}\">Ribbon length ~ bp (sqrt/log) | Ribbon width ~ coverage depth (log) | Hover nodes for details</text>\n",
        y + 34
    ));

    let rx = (cfg.width as f64 * 0.48).max(460.0);
    match cfg.color {
        ColorMode::Depth => {
            svg.push_str(&format!(
                "    <rect x=\"{:.1}\" y=\"{}\" width=\"220\" height=\"12\" rx=\"3\" fill=\"url(#grad-depth)\" stroke=\"#cbd5e1\"/>\n",
                rx,
                y + 10
            ));
            svg.push_str(&format!(
                "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\">{:.1}x</text>\n",
                rx,
                y + 35,
                min_d
            ));
            svg.push_str(&format!(
                "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\" text-anchor=\"end\">&gt;={:.1}x</text>\n",
                rx + 220.0,
                y + 35,
                p95_d
            ));
        }
        ColorMode::Gc => {
            svg.push_str(&format!(
                "    <rect x=\"{:.1}\" y=\"{}\" width=\"220\" height=\"12\" rx=\"3\" fill=\"url(#grad-gc)\" stroke=\"#cbd5e1\"/>\n",
                rx,
                y + 10
            ));
            svg.push_str(&format!(
                "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\">25% GC</text>\n",
                rx,
                y + 35
            ));
            svg.push_str(&format!(
                "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">50%</text>\n",
                rx + 110.0,
                y + 35
            ));
            svg.push_str(&format!(
                "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\" text-anchor=\"end\">75% GC</text>\n",
                rx + 220.0,
                y + 35
            ));
        }
        ColorMode::Circular => {
            let items = [
                ("#10b981", "Single circular"),
                ("#0ea5e9", "Multi circular"),
                ("#f59e0b", "Repeat hub"),
                ("#f43f5e", "Bubble"),
                ("#64748b", "Linear/other"),
            ];
            let mut sx = rx;
            for (col, lbl) in items {
                svg.push_str(&format!(
                    "    <rect x=\"{:.1}\" y=\"{}\" width=\"12\" height=\"12\" rx=\"2\" fill=\"{}\"/>\n",
                    sx,
                    y + 16,
                    col
                ));
                svg.push_str(&format!(
                    "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\">{}</text>\n",
                    sx + 16.0,
                    y + 26,
                    lbl
                ));
                sx += 108.0;
            }
        }
        ColorMode::Bin => {
            let mut sx = rx;
            for (i, (bname, _)) in bin_names.iter().take(5).enumerate() {
                let col = CATEGORICAL_PALETTE
                    [bin_palette.get(bname).copied().unwrap_or(i) % CATEGORICAL_PALETTE.len()];
                svg.push_str(&format!(
                    "    <rect x=\"{:.1}\" y=\"{}\" width=\"12\" height=\"12\" rx=\"2\" fill=\"{}\"/>\n",
                    sx,
                    y + 16,
                    col
                ));
                svg.push_str(&format!(
                    "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\">{}</text>\n",
                    sx + 16.0,
                    y + 26,
                    xml_escape(bname)
                ));
                sx += 92.0;
            }
            svg.push_str(&format!(
                "    <rect x=\"{:.1}\" y=\"{}\" width=\"12\" height=\"12\" rx=\"2\" fill=\"#cbd5e1\"/>\n",
                sx,
                y + 16
            ));
            svg.push_str(&format!(
                "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\">Unbinned</text>\n",
                sx + 16.0,
                y + 26
            ));
        }
        ColorMode::Component => {
            let mut sx = rx;
            for i in 0..5 {
                let col = CATEGORICAL_PALETTE[i % CATEGORICAL_PALETTE.len()];
                svg.push_str(&format!(
                    "    <rect x=\"{:.1}\" y=\"{}\" width=\"12\" height=\"12\" rx=\"2\" fill=\"{}\"/>\n",
                    sx,
                    y + 16,
                    col
                ));
                svg.push_str(&format!(
                    "    <text class=\"legend-text\" x=\"{:.1}\" y=\"{}\">Comp {}</text>\n",
                    sx + 16.0,
                    y + 26,
                    i + 1
                ));
                sx += 88.0;
            }
        }
    }
    svg.push_str("  </g>\n");
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c => out.push(c),
        }
    }
    out
}

fn format_commas(n: usize) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (bytes.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}
