//! Stage 4b: Standalone inline SVG pangenome report (`pangenome_report.svg`, 0 external resource URLs).
//! Renders Pan/Core rarefaction accumulation curves with min/median/max bands + Heaps' fit,
//! tier donut & bar breakdown, and UPGMA-clustered gene presence-absence barcode matrix.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::io::Genome;
use crate::stats::{
    jaccard_genome_distances, ClusterReportRow, CoreAlignmentStats, OpennessFit, PanTier, TierCounts,
};

/// Escapes XML special characters for safe inline SVG text.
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

/// UPGMA tree node for genome ordering and dendrogram drawing.
#[derive(Clone, Debug)]
struct UpgmaNode {
    leaves: Vec<usize>,
    height: f64,
    left: Option<usize>,
    right: Option<usize>,
    y_pos: f64,
}

/// Computes UPGMA hierarchical clustering over Jaccard distances for barcode row ordering.
fn build_upgma(dist: &[Vec<f64>]) -> (Vec<usize>, Vec<UpgmaNode>, usize) {
    let n = dist.len();
    if n == 0 {
        return (Vec::new(), Vec::new(), 0);
    }
    if n == 1 {
        return (
            vec![0],
            vec![UpgmaNode {
                leaves: vec![0],
                height: 0.0,
                left: None,
                right: None,
                y_pos: 0.0,
            }],
            0,
        );
    }

    let mut nodes: Vec<UpgmaNode> = (0..n)
        .map(|i| UpgmaNode {
            leaves: vec![i],
            height: 0.0,
            left: None,
            right: None,
            y_pos: 0.0,
        })
        .collect();
    let mut active: Vec<usize> = (0..n).collect();

    // Average pairwise distance between two clusters.
    let cluster_dist = |a: &[usize], b: &[usize]| -> f64 {
        let mut sum = 0.0;
        for &i in a {
            for &j in b {
                sum += dist[i][j];
            }
        }
        sum / (a.len() * b.len()) as f64
    };

    while active.len() > 1 {
        let mut best_i = 0;
        let mut best_j = 1;
        let mut best_d = f64::INFINITY;
        for ai in 0..active.len() {
            for aj in (ai + 1)..active.len() {
                let d = cluster_dist(&nodes[active[ai]].leaves, &nodes[active[aj]].leaves);
                if d < best_d - 1e-12 {
                    best_d = d;
                    best_i = ai;
                    best_j = aj;
                }
            }
        }
        let na = active[best_i];
        let nb = active[best_j];
        let mut leaves = nodes[na].leaves.clone();
        leaves.extend_from_slice(&nodes[nb].leaves);
        let new_id = nodes.len();
        nodes.push(UpgmaNode {
            leaves,
            height: (best_d * 0.5).max(nodes[na].height).max(nodes[nb].height),
            left: Some(na),
            right: Some(nb),
            y_pos: 0.0,
        });
        active.remove(best_j);
        active.remove(best_i);
        active.push(new_id);
    }

    let root = active[0];
    let order = nodes[root].leaves.clone();
    (order, nodes, root)
}

/// Assigns leaf y-coordinates bottom-up for dendrogram rendering.
fn assign_dendro_y(nodes: &mut [UpgmaNode], root: usize, leaf_y: &[f64]) {
    if let (Some(l), Some(r)) = (nodes[root].left, nodes[root].right) {
        assign_dendro_y(nodes, l, leaf_y);
        assign_dendro_y(nodes, r, leaf_y);
        nodes[root].y_pos = 0.5 * (nodes[l].y_pos + nodes[r].y_pos);
    } else if let Some(&leaf_idx) = nodes[root].leaves.first() {
        nodes[root].y_pos = leaf_y[leaf_idx];
    }
}

/// Renders UPGMA dendrogram branches recursively.
fn emit_dendro_svg<W: Write>(
    w: &mut W,
    nodes: &[UpgmaNode],
    idx: usize,
    x_right: f64,
    x_left: f64,
    max_h: f64,
) -> io::Result<()> {
    let node = &nodes[idx];
    let x_cur = if max_h > 1e-9 {
        x_right - (node.height / max_h) * (x_right - x_left)
    } else {
        x_right
    };
    if let (Some(l), Some(r)) = (node.left, node.right) {
        let nl = &nodes[l];
        let nr = &nodes[r];
        let xl = if max_h > 1e-9 {
            x_right - (nl.height / max_h) * (x_right - x_left)
        } else {
            x_right
        };
        let xr = if max_h > 1e-9 {
            x_right - (nr.height / max_h) * (x_right - x_left)
        } else {
            x_right
        };
        writeln!(
            w,
            "    <path d=\"M{:.1},{:.1} H{:.1} V{:.1} H{:.1}\" fill=\"none\" stroke=\"#475569\" stroke-width=\"1.4\"/>",
            xl, nl.y_pos, x_cur, nr.y_pos, xr
        )?;
        emit_dendro_svg(w, nodes, l, x_right, x_left, max_h)?;
        emit_dendro_svg(w, nodes, r, x_right, x_left, max_h)?;
    }
    Ok(())
}

/// Parameters required to generate the standalone inline SVG report.
pub struct SvgReportParams<'a> {
    pub genomes: &'a [Genome],
    pub rows: &'a [ClusterReportRow],
    pub tiers: &'a TierCounts,
    pub openness: &'a OpennessFit,
    pub core_aln: &'a CoreAlignmentStats,
    pub paralog_clusters_split: usize,
    pub title: &'a str,
}

/// Writes the standalone inline SVG report (`pangenome_report.svg`, 0 external URLs).
pub fn write_pangenome_svg(path: &Path, p: &SvgReportParams<'_>) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    let n_genomes = p.genomes.len();
    let row_h = if n_genomes <= 12 {
        22.0
    } else {
        (260.0 / n_genomes as f64).clamp(6.0, 20.0)
    };
    let mat_h = (n_genomes as f64 * row_h).max(80.0);
    let total_h = (470.0 + mat_h + 50.0).max(740.0);
    let width = 1280.0;

    writeln!(w, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")?;
    writeln!(
        w,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {:.0} {:.0}\" width=\"{:.0}\" height=\"{:.0}\" font-family=\"system-ui, -apple-system, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif\">",
        width, total_h, width, total_h
    )?;

    // Background and shared styles (pure inline CSS, zero external imports).
    writeln!(w, "  <defs>")?;
    writeln!(
        w,
        "    <style>\n      .title {{ font-size: 20px; font-weight: 700; fill: #0f172a; }}\n      .subtitle {{ font-size: 12.5px; fill: #475569; }}\n      .panel-title {{ font-size: 14px; font-weight: 700; fill: #1e293b; }}\n      .axis-label {{ font-size: 11px; fill: #475569; }}\n      .tick {{ font-size: 10.5px; fill: #64748b; }}\n      .badge {{ font-size: 11px; font-weight: 600; fill: #1e293b; }}\n      .genome-lbl {{ font-size: 11px; fill: #1e293b; }}\n    </style>"
    )?;
    writeln!(w, "  </defs>")?;

    writeln!(w, "  <rect width=\"{:.0}\" height=\"{:.0}\" fill=\"#f8fafc\"/>", width, total_h)?;

    // Header bar.
    writeln!(
        w,
        "  <rect x=\"24\" y=\"16\" width=\"1232\" height=\"52\" rx=\"10\" fill=\"#ffffff\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>"
    )?;
    writeln!(
        w,
        "  <text x=\"42\" y=\"39\" class=\"title\">{}</text>",
        xml_escape(p.title)
    )?;
    let status_cap = if p.openness.status == "open" { "Open" } else { "Closed" };
    writeln!(
        w,
        "  <text x=\"42\" y=\"57\" class=\"subtitle\">{} genomes &#8226; {} total gene families (Core: {} &#8226; Soft-core: {} &#8226; Shell: {} &#8226; Cloud: {}) &#8226; Heaps&#39; &#945; = {:.2}, &#947; = {:.3} ({}) &#8226; Paralogs split: {}</text>",
        n_genomes,
        p.tiers.total,
        p.tiers.core,
        p.tiers.soft_core,
        p.tiers.shell,
        p.tiers.cloud,
        p.openness.heaps_alpha,
        p.openness.heaps_gamma,
        status_cap,
        p.paralog_clusters_split
    )?;

    // ==================== PANEL A: Pan/Core Rarefaction Curve ====================
    let pa_x = 24.0;
    let pa_y = 82.0;
    let pa_w = 640.0;
    let pa_h = 305.0;
    writeln!(
        w,
        "  <rect x=\"{:.0}\" y=\"{:.0}\" width=\"{:.0}\" height=\"{:.0}\" rx=\"10\" fill=\"#ffffff\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
        pa_x, pa_y, pa_w, pa_h
    )?;
    writeln!(
        w,
        "  <text x=\"{:.0}\" y=\"{:.0}\" class=\"panel-title\">Pan- &amp; Core-Genome Rarefaction ({} permutations, seed={})</text>",
        pa_x + 18.0,
        pa_y + 24.0,
        p.openness.permutations,
        p.openness.seed
    )?;

    let plot_x0 = pa_x + 68.0;
    let plot_y0 = pa_y + 44.0;
    let plot_w = pa_w - 94.0;
    let plot_h = pa_h - 92.0;

    let y_max_raw = p
        .openness
        .curve
        .iter()
        .map(|c| c.pan_max)
        .max()
        .unwrap_or(10)
        .max(1) as f64;
    let y_max = nice_ceil(y_max_raw * 1.08);
    let n_pts = p.openness.curve.len().max(1);

    let map_x = |n_val: f64| -> f64 {
        if n_pts <= 1 {
            plot_x0 + plot_w * 0.5
        } else {
            plot_x0 + ((n_val - 1.0) / (n_pts as f64 - 1.0)) * plot_w
        }
    };
    let map_y = |v: f64| -> f64 { plot_y0 + plot_h - (v / y_max).clamp(0.0, 1.0) * plot_h };

    // Horizontal grid lines + Y ticks.
    for t in 0..=5 {
        let frac = t as f64 / 5.0;
        let val = y_max * frac;
        let yy = map_y(val);
        writeln!(
            w,
            "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
            plot_x0, yy, plot_x0 + plot_w, yy
        )?;
        writeln!(
            w,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" class=\"tick\">{:.0}</text>",
            plot_x0 - 8.0,
            yy + 3.5,
            val
        )?;
    }
    // Axes lines.
    writeln!(
        w,
        "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#94a3b8\" stroke-width=\"1.2\"/>",
        plot_x0, plot_y0, plot_x0, plot_y0 + plot_h
    )?;
    writeln!(
        w,
        "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#94a3b8\" stroke-width=\"1.2\"/>",
        plot_x0, plot_y0 + plot_h, plot_x0 + plot_w, plot_y0 + plot_h
    )?;

    // X ticks.
    let x_step = ((n_pts as f64) / 8.0).ceil().max(1.0) as usize;
    for pt in &p.openness.curve {
        if pt.n == 1 || pt.n == n_pts || pt.n % x_step == 0 {
            let xx = map_x(pt.n as f64);
            writeln!(
                w,
                "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#94a3b8\" stroke-width=\"1\"/>",
                xx, plot_y0 + plot_h, xx, plot_y0 + plot_h + 4.0
            )?;
            writeln!(
                w,
                "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"tick\">{}</text>",
                xx,
                plot_y0 + plot_h + 16.0,
                pt.n
            )?;
        }
    }
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"axis-label\">Number of Genomes (n)</text>",
        plot_x0 + plot_w * 0.5,
        plot_y0 + plot_h + 34.0
    )?;
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"axis-label\" transform=\"rotate(-90 {:.1} {:.1})\">Gene Families</text>",
        pa_x + 18.0,
        plot_y0 + plot_h * 0.5,
        pa_x + 18.0,
        plot_y0 + plot_h * 0.5
    )?;

    if !p.openness.curve.is_empty() {
        // Shaded min-max band for Pangenome.
        let mut pan_poly = String::new();
        for pt in &p.openness.curve {
            pan_poly.push_str(&format!("{:.1},{:.1} ", map_x(pt.n as f64), map_y(pt.pan_max as f64)));
        }
        for pt in p.openness.curve.iter().rev() {
            pan_poly.push_str(&format!("{:.1},{:.1} ", map_x(pt.n as f64), map_y(pt.pan_min as f64)));
        }
        writeln!(
            w,
            "  <polygon points=\"{}\" fill=\"#3b82f6\" fill-opacity=\"0.18\" stroke=\"none\"/>",
            pan_poly.trim()
        )?;

        // Shaded min-max band for Core genome.
        let mut core_poly = String::new();
        for pt in &p.openness.curve {
            core_poly.push_str(&format!("{:.1},{:.1} ", map_x(pt.n as f64), map_y(pt.core_max as f64)));
        }
        for pt in p.openness.curve.iter().rev() {
            core_poly.push_str(&format!("{:.1},{:.1} ", map_x(pt.n as f64), map_y(pt.core_min as f64)));
        }
        writeln!(
            w,
            "  <polygon points=\"{}\" fill=\"#10b981\" fill-opacity=\"0.20\" stroke=\"none\"/>",
            core_poly.trim()
        )?;

        // Heaps' law fitted curve (dashed amber).
        if n_pts >= 2 {
            let mut heaps_d = String::new();
            let samples = 40usize;
            for s in 0..=samples {
                let n_val = 1.0 + (n_pts as f64 - 1.0) * (s as f64 / samples as f64);
                let pred = p.openness.heaps_kappa * n_val.powf(p.openness.heaps_gamma);
                let cmd = if s == 0 { "M" } else { "L" };
                heaps_d.push_str(&format!("{}{:.1},{:.1} ", cmd, map_x(n_val), map_y(pred)));
            }
            writeln!(
                w,
                "  <path d=\"{}\" fill=\"none\" stroke=\"#f59e0b\" stroke-width=\"2\" stroke-dasharray=\"5,4\"/>",
                heaps_d.trim()
            )?;
        }

        // Pan median line + dots.
        let mut pan_d = String::new();
        for (i, pt) in p.openness.curve.iter().enumerate() {
            let cmd = if i == 0 { "M" } else { "L" };
            pan_d.push_str(&format!("{}{:.1},{:.1} ", cmd, map_x(pt.n as f64), map_y(pt.pan_median)));
        }
        writeln!(
            w,
            "  <path d=\"{}\" fill=\"none\" stroke=\"#1d4ed8\" stroke-width=\"2.5\"/>",
            pan_d.trim()
        )?;

        // Core median line + dots.
        let mut core_d = String::new();
        for (i, pt) in p.openness.curve.iter().enumerate() {
            let cmd = if i == 0 { "M" } else { "L" };
            core_d.push_str(&format!("{}{:.1},{:.1} ", cmd, map_x(pt.n as f64), map_y(pt.core_median)));
        }
        writeln!(
            w,
            "  <path d=\"{}\" fill=\"none\" stroke=\"#059669\" stroke-width=\"2.5\"/>",
            core_d.trim()
        )?;

        if n_pts <= 30 {
            for pt in &p.openness.curve {
                let xx = map_x(pt.n as f64);
                writeln!(
                    w,
                    "  <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.2\" fill=\"#1d4ed8\" stroke=\"#ffffff\" stroke-width=\"1\"/>",
                    xx,
                    map_y(pt.pan_median)
                )?;
                writeln!(
                    w,
                    "  <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.2\" fill=\"#059669\" stroke=\"#ffffff\" stroke-width=\"1\"/>",
                    xx,
                    map_y(pt.core_median)
                )?;
            }
        }
    }

    // Legend & Heaps/Tettelin inset box inside Panel A.
    let lx = plot_x0 + 12.0;
    let ly = plot_y0 + 8.0;
    writeln!(
        w,
        "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"232\" height=\"82\" rx=\"6\" fill=\"#ffffff\" fill-opacity=\"0.92\" stroke=\"#cbd5e1\" stroke-width=\"0.9\"/>",
        lx, ly
    )?;
    writeln!(w, "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#1d4ed8\" stroke-width=\"2.5\"/>", lx + 10.0, ly + 16.0, lx + 28.0, ly + 16.0)?;
    writeln!(w, "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"tick\">Pangenome (median + min/max)</text>", lx + 34.0, ly + 19.5)?;
    writeln!(w, "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#059669\" stroke-width=\"2.5\"/>", lx + 10.0, ly + 33.0, lx + 28.0, ly + 33.0)?;
    writeln!(w, "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"tick\">Core genome (median + min/max)</text>", lx + 34.0, ly + 36.5)?;
    writeln!(w, "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#f59e0b\" stroke-width=\"2\" stroke-dasharray=\"5,3\"/>", lx + 10.0, ly + 50.0, lx + 28.0, ly + 50.0)?;
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"tick\">Heaps&#39;: &#947;={:.3}, &#954;={:.0} (R&#178;={:.3})</text>",
        lx + 34.0,
        ly + 53.5,
        p.openness.heaps_gamma,
        p.openness.heaps_kappa,
        p.openness.heaps_r2
    )?;
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"badge\">Status: {} &#8226; Tettelin &#937;={:.0}</text>",
        lx + 10.0,
        ly + 71.0,
        status_cap,
        p.openness.tettelin_omega
    )?;

    // ==================== PANEL B: Tier Donut & Bar Breakdown ====================
    let pb_x = 680.0;
    let pb_y = 82.0;
    let pb_w = 576.0;
    let pb_h = 305.0;
    writeln!(
        w,
        "  <rect x=\"{:.0}\" y=\"{:.0}\" width=\"{:.0}\" height=\"{:.0}\" rx=\"10\" fill=\"#ffffff\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
        pb_x, pb_y, pb_w, pb_h
    )?;
    writeln!(
        w,
        "  <text x=\"{:.0}\" y=\"{:.0}\" class=\"panel-title\">Pangenome Tier Breakdown</text>",
        pb_x + 18.0,
        pb_y + 24.0
    )?;

    let tier_items = [
        ("Core", "99% - 100%", p.tiers.core, "#1d4ed8"),
        ("Soft-core", "95% - 99%", p.tiers.soft_core, "#0ea5e9"),
        ("Shell", "15% - 95%", p.tiers.shell, "#f59e0b"),
        ("Cloud", "< 15% / unique", p.tiers.cloud, "#94a3b8"),
    ];
    let tot_f = p.tiers.total.max(1) as f64;

    // Donut chart on the left of Panel B.
    let cx = pb_x + 118.0;
    let cy = pb_y + 166.0;
    let r_outer = 84.0;
    let r_inner = 48.0;
    let mut start_angle = -std::f64::consts::FRAC_PI_2;

    for &(_, _, cnt, color) in &tier_items {
        if cnt == 0 {
            continue;
        }
        let frac = cnt as f64 / tot_f;
        let sweep = frac * 2.0 * std::f64::consts::PI;
        if frac >= 0.9999 {
            writeln!(
                w,
                "  <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{:.1}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{:.1}\"/>",
                cx,
                cy,
                0.5 * (r_outer + r_inner),
                color,
                r_outer - r_inner
            )?;
        } else {
            let end_angle = start_angle + sweep;
            let large_arc = if sweep > std::f64::consts::PI { 1 } else { 0 };
            let x1o = cx + r_outer * start_angle.cos();
            let y1o = cy + r_outer * start_angle.sin();
            let x2o = cx + r_outer * end_angle.cos();
            let y2o = cy + r_outer * end_angle.sin();
            let x2i = cx + r_inner * end_angle.cos();
            let y2i = cy + r_inner * end_angle.sin();
            let x1i = cx + r_inner * start_angle.cos();
            let y1i = cy + r_inner * start_angle.sin();
            writeln!(
                w,
                "  <path d=\"M{:.2},{:.2} A{:.1},{:.1} 0 {} 1 {:.2},{:.2} L{:.2},{:.2} A{:.1},{:.1} 0 {} 0 {:.2},{:.2} Z\" fill=\"{}\" stroke=\"#ffffff\" stroke-width=\"1.2\"/>",
                x1o, y1o, r_outer, r_outer, large_arc, x2o, y2o, x2i, y2i, r_inner, r_inner, large_arc, x1i, y1i, color
            )?;
        }
        start_angle += sweep;
    }
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"18\" font-weight=\"700\" fill=\"#0f172a\">{}</text>",
        cx,
        cy + 2.0,
        p.tiers.total
    )?;
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"tick\">families</text>",
        cx,
        cy + 18.0
    )?;

    // Horizontal bars on the right of Panel B.
    let bx = pb_x + 236.0;
    let bar_max_w = 240.0;
    for (idx, &(label, range, cnt, color)) in tier_items.iter().enumerate() {
        let yy = pb_y + 68.0 + idx as f64 * 46.0;
        let pct = (cnt as f64 / tot_f) * 100.0;
        let bw = (cnt as f64 / tot_f) * bar_max_w;
        writeln!(
            w,
            "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"10\" height=\"10\" rx=\"2\" fill=\"{}\"/>",
            bx, yy - 9.0, color
        )?;
        writeln!(
            w,
            "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"badge\">{} <tspan font-weight=\"400\" fill=\"#64748b\">({})</tspan></text>",
            bx + 16.0, yy, label, xml_escape(range)
        )?;
        writeln!(
            w,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" class=\"badge\">{} ({:.1}%)</text>",
            bx + bar_max_w + 74.0, yy, cnt, pct
        )?;
        writeln!(
            w,
            "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"11\" rx=\"4\" fill=\"#f1f5f9\"/>",
            bx, yy + 6.0, bar_max_w + 74.0
        )?;
        if bw > 0.5 {
            writeln!(
                w,
                "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"11\" rx=\"4\" fill=\"{}\"/>",
                bx,
                yy + 6.0,
                (bw / bar_max_w) * (bar_max_w + 74.0),
                color
            )?;
        }
    }

    // Core MSA & Paralog summary footer strip inside Panel B.
    writeln!(
        w,
        "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"36\" rx=\"6\" fill=\"#f8fafc\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
        pb_x + 18.0,
        pb_y + 255.0,
        pb_w - 36.0
    )?;
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"tick\">Core MSA: <tspan font-weight=\"600\" fill=\"#0f172a\">{} single-copy genes</tspan> ({} aa, {} variable sites) &#8226; Paralogs split: <tspan font-weight=\"600\" fill=\"#0f172a\">{}</tspan></text>",
        pb_x + 30.0,
        pb_y + 277.0,
        p.core_aln.core_genes_aligned,
        p.core_aln.alignment_length_aa,
        p.core_aln.variable_sites,
        p.paralog_clusters_split
    )?;

    // ==================== PANEL C: Presence-Absence Barcode Matrix ====================
    let pc_x = 24.0;
    let pc_y = 402.0;
    let pc_w = 1232.0;
    let pc_h = total_h - pc_y - 16.0;
    writeln!(
        w,
        "  <rect x=\"{:.0}\" y=\"{:.0}\" width=\"{:.0}\" height=\"{:.0}\" rx=\"10\" fill=\"#ffffff\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
        pc_x, pc_y, pc_w, pc_h
    )?;
    writeln!(
        w,
        "  <text x=\"{:.0}\" y=\"{:.0}\" class=\"panel-title\">Clustered Gene Presence / Absence Matrix ({} genomes &#215; {} gene families)</text>",
        pc_x + 18.0,
        pc_y + 24.0,
        n_genomes,
        p.rows.len()
    )?;

    let dendro_x0 = pc_x + 18.0;
    let dendro_x1 = pc_x + 104.0;
    let label_x = pc_x + 114.0;
    let mat_x0 = pc_x + 306.0;
    let mat_w = pc_w - 324.0;
    let mat_y0 = pc_y + 52.0;

    // Order genomes by UPGMA on Jaccard gene-content distance.
    let dist = jaccard_genome_distances(n_genomes, p.rows);
    let (genome_order, mut upgma_nodes, upgma_root) = build_upgma(&dist);

    let mut leaf_y = vec![0.0f64; n_genomes];
    for (row_pos, &g_idx) in genome_order.iter().enumerate() {
        leaf_y[g_idx] = mat_y0 + (row_pos as f64 + 0.5) * row_h;
    }
    if !upgma_nodes.is_empty() {
        assign_dendro_y(&mut upgma_nodes, upgma_root, &leaf_y);
        let max_h = upgma_nodes[upgma_root].height;
        emit_dendro_svg(&mut w, &upgma_nodes, upgma_root, dendro_x1, dendro_x0, max_h)?;
    }

    // Order gene columns by tier, frequency desc, and genome-order bit pattern desc.
    let mut col_order: Vec<usize> = (0..p.rows.len()).collect();
    col_order.sort_by(|&a, &b| {
        let ra = &p.rows[a];
        let rb = &p.rows[b];
        let ta = tier_rank(ra.tier);
        let tb = tier_rank(rb.tier);
        ta.cmp(&tb)
            .then_with(|| rb.n_isolates.cmp(&ra.n_isolates))
            .then_with(|| {
                // Lexicographic compare on presence pattern in UPGMA genome order.
                for &g in &genome_order {
                    let pa = !ra.per_genome[g].is_empty();
                    let pb = !rb.per_genome[g].is_empty();
                    if pa != pb {
                        return pb.cmp(&pa);
                    }
                }
                ra.name.cmp(&rb.name)
            })
    });

    // Tier header bar above the matrix.
    let n_cols = col_order.len();
    if n_cols > 0 {
        let tier_bar_y = mat_y0 - 12.0;
        let mut cursor = 0usize;
        for &(tier, color) in &[
            (PanTier::Core, "#1d4ed8"),
            (PanTier::SoftCore, "#0ea5e9"),
            (PanTier::Shell, "#f59e0b"),
            (PanTier::Cloud, "#94a3b8"),
        ] {
            let cnt = col_order[cursor..]
                .iter()
                .take_while(|&&idx| p.rows[idx].tier == tier)
                .count();
            if cnt > 0 {
                let x_s = mat_x0 + (cursor as f64 / n_cols as f64) * mat_w;
                let w_s = (cnt as f64 / n_cols as f64) * mat_w;
                writeln!(
                    w,
                    "  <rect x=\"{:.2}\" y=\"{:.1}\" width=\"{:.2}\" height=\"6\" fill=\"{}\"/>",
                    x_s, tier_bar_y, w_s, color
                )?;
                cursor += cnt;
            }
        }
    }

    // Matrix background frame.
    writeln!(
        w,
        "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#f1f5f9\" stroke=\"#cbd5e1\" stroke-width=\"0.8\"/>",
        mat_x0, mat_y0, mat_w, mat_h
    )?;

    // Render genome labels and presence-absence barcode rows (binned to <= 600 bins with run merging).
    let n_bins = n_cols.min(600);
    for (row_pos, &g_idx) in genome_order.iter().enumerate() {
        let ry = mat_y0 + row_pos as f64 * row_h;
        let gname = truncate_label(&p.genomes[g_idx].name, 26);
        writeln!(
            w,
            "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"genome-lbl\">{}</text>",
            label_x,
            ry + row_h * 0.68,
            xml_escape(&gname)
        )?;

        if n_bins == 0 {
            continue;
        }
        let bin_w = mat_w / n_bins as f64;
        // Quantize presence density in each bin into 0..=4 levels and merge adjacent equal-level runs.
        let mut levels: Vec<u8> = Vec::with_capacity(n_bins);
        for b in 0..n_bins {
            let c_start = (b * n_cols) / n_bins;
            let c_end = (((b + 1) * n_cols) / n_bins).max(c_start + 1).min(n_cols);
            let mut present = 0usize;
            for &col_idx in &col_order[c_start..c_end] {
                if !p.rows[col_idx].per_genome[g_idx].is_empty() {
                    present += 1;
                }
            }
            let frac = present as f64 / (c_end - c_start) as f64;
            let lvl = if frac <= 0.0 {
                0u8
            } else if frac < 0.35 {
                1u8
            } else if frac < 0.70 {
                2u8
            } else if frac < 0.99 {
                3u8
            } else {
                4u8
            };
            levels.push(lvl);
        }

        let mut b = 0usize;
        while b < n_bins {
            let lvl = levels[b];
            if lvl == 0 {
                b += 1;
                continue;
            }
            let mut e = b + 1;
            while e < n_bins && levels[e] == lvl {
                e += 1;
            }
            let rx = mat_x0 + b as f64 * bin_w;
            let rw = (e - b) as f64 * bin_w;
            let fill = match lvl {
                1 => "#93c5fd",
                2 => "#60a5fa",
                3 => "#2563eb",
                _ => "#1e40af",
            };
            writeln!(
                w,
                "  <rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{}\"/>",
                rx,
                ry + 1.0,
                rw.max(0.8),
                (row_h - 2.0).max(1.5),
                fill
            )?;
            b = e;
        }
    }

    // Bottom legend for matrix tiers.
    let ftr_y = mat_y0 + mat_h + 22.0;
    writeln!(
        w,
        "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"tick\">Rows ordered by UPGMA Jaccard gene-content distance &#8226; Columns ordered Core &#8594; Soft-core &#8594; Shell &#8594; Cloud (dark blue = gene present, light grey = absent)</text>",
        mat_x0, ftr_y
    )?;

    writeln!(w, "</svg>")?;
    w.flush()
}

fn tier_rank(t: PanTier) -> u8 {
    match t {
        PanTier::Core => 0,
        PanTier::SoftCore => 1,
        PanTier::Shell => 2,
        PanTier::Cloud => 3,
    }
}

fn truncate_label(s: &str, max_chars: usize) -> String {
    let chars: Vec<char> = s.chars().collect();
    if chars.len() <= max_chars {
        s.to_string()
    } else {
        let mut out: String = chars[..max_chars.saturating_sub(1)].iter().collect();
        out.push('…');
        out
    }
}

fn nice_ceil(v: f64) -> f64 {
    if v <= 1.0 {
        return 1.0;
    }
    let exp = v.log10().floor();
    let mag = 10f64.powf(exp);
    let norm = v / mag;
    let step = if norm <= 1.0 {
        1.0
    } else if norm <= 2.0 {
        2.0
    } else if norm <= 2.5 {
        2.5
    } else if norm <= 5.0 {
        5.0
    } else {
        10.0
    };
    step * mag
}
