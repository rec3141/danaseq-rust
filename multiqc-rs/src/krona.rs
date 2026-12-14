//! Krona-style multi-ring taxonomy sunburst tree builder, angular layout, and inline SVG renderer.

use std::f64::consts::PI;
use std::fmt::Write as _;

use crate::model::KrakenReport;

/// Default maximum number of concentric taxonomy rings rendered in the sunburst.
pub const DEFAULT_MAX_RINGS: usize = 5;

/// Minimum angular span (degrees) for rendering an individual taxon wedge before grouping into "Other".
const MIN_INDIVIDUAL_DEG: f64 = 1.5;

/// Internal taxonomy tree node reconstructed from Kraken2 indentation levels.
#[derive(Debug, Clone)]
struct TaxNode {
    name: String,
    rank: String,
    taxid: u64,
    clade_reads: u64,
    children: Vec<usize>,
}

/// Single annular wedge in the Krona sunburst layout.
#[derive(Debug, Clone)]
pub struct SunburstWedge {
    pub ring: usize,
    pub name: String,
    pub rank: String,
    pub taxid: u64,
    pub reads: u64,
    pub pct: f64,
    pub start_deg: f64,
    pub end_deg: f64,
    pub hue: f64,
    pub is_other: bool,
    pub is_unclassified: bool,
    #[allow(dead_code)]
    pub parent_index: Option<usize>,
}

/// Complete computed Krona sunburst layout across rings `1..=max_rings`.
#[derive(Debug, Clone)]
pub struct SunburstLayout {
    pub total_reads: u64,
    pub max_rings: usize,
    pub wedges: Vec<SunburstWedge>,
}

#[cfg(test)]
impl SunburstLayout {
    /// Returns the total angular sum (degrees) of all wedges in a given 1-based ring.
    pub fn ring_angle_sum(&self, ring: usize) -> f64 {
        self.wedges
            .iter()
            .filter(|w| w.ring == ring)
            .map(|w| w.end_deg - w.start_deg)
            .sum()
    }

    /// Returns the total percentage sum of all wedges in a given 1-based ring.
    pub fn ring_pct_sum(&self, ring: usize) -> f64 {
        self.wedges
            .iter()
            .filter(|w| w.ring == ring)
            .map(|w| w.pct)
            .sum()
    }
}

/// Builds a strictly angle-conserving multi-ring Krona layout from a Kraken2 / `taxkmer-rs` report.
pub fn build_sunburst_layout(report: &KrakenReport, max_rings: usize) -> SunburstLayout {
    let max_rings = max_rings.clamp(1, 6);
    if report.rows.is_empty() || report.total_reads == 0 {
        return SunburstLayout {
            total_reads: 0,
            max_rings,
            wedges: Vec::new(),
        };
    }

    // Reconstruct hierarchy from Kraken2 indentation levels.
    // Virtual node 0 represents the full dataset (Unclassified + Root).
    let mut nodes = vec![TaxNode {
        name: "All reads".to_string(),
        rank: "ALL".to_string(),
        taxid: 0,
        clade_reads: report.total_reads,
        children: Vec::new(),
    }];

    // Stack of (indent_level, node_index) for classified taxonomy rows.
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let mut root_idx: Option<usize> = None;
    let mut unclass_reads = 0u64;

    for row in &report.rows {
        if row.rank_code == "U" {
            unclass_reads += row.clade_reads;
            continue;
        }
        let idx = nodes.len();
        nodes.push(TaxNode {
            name: row.name.clone(),
            rank: row.rank_code.clone(),
            taxid: row.taxid,
            clade_reads: row.clade_reads,
            children: Vec::new(),
        });

        while let Some(&(top_indent, _)) = stack.last() {
            if top_indent >= row.indent {
                stack.pop();
            } else {
                break;
            }
        }

        if let Some(&(_, parent)) = stack.last() {
            nodes[parent].children.push(idx);
        } else {
            nodes[0].children.push(idx);
            if row.rank_code == "R" && root_idx.is_none() {
                root_idx = Some(idx);
            }
        }
        stack.push((row.indent, idx));
    }

    // Determine ring-1 top-level entries: unwrap single `root` (`R`) node so ring 1 shows Domains + Unclassified.
    let mut ring1_items: Vec<(Option<usize>, String, String, u64, bool, bool)> = Vec::new();
    let classified_parent = root_idx.unwrap_or(0);
    let mut classified_children: Vec<usize> = nodes[classified_parent].children.clone();

    // Unwrap single intermediate "cellular organisms" (`R1`) wrapper if present so Domains appear on ring 1.
    let mut expanded_ring1 = Vec::new();
    for cid in classified_children.drain(..) {
        if nodes[cid].name.eq_ignore_ascii_case("cellular organisms")
            && !nodes[cid].children.is_empty()
        {
            let child_sum: u64 = nodes[cid]
                .children
                .iter()
                .map(|&gc| nodes[gc].clade_reads)
                .sum();
            for &gc in &nodes[cid].children {
                expanded_ring1.push(gc);
            }
            let rem = nodes[cid].clade_reads.saturating_sub(child_sum);
            if rem > 0 {
                ring1_items.push((
                    None,
                    "Other cellular organisms".to_string(),
                    "R1".to_string(),
                    nodes[cid].taxid,
                    false,
                    true,
                ));
            }
        } else {
            expanded_ring1.push(cid);
        }
    }

    // Sort ring-1 nodes by reads descending.
    expanded_ring1.sort_by(|&a, &b| {
        nodes[b]
            .clade_reads
            .cmp(&nodes[a].clade_reads)
            .then_with(|| nodes[a].name.cmp(&nodes[b].name))
    });

    let mut assigned_reads = 0u64;
    for cid in expanded_ring1 {
        let n = &nodes[cid];
        if n.clade_reads == 0 {
            continue;
        }
        assigned_reads += n.clade_reads;
        ring1_items.push((
            Some(cid),
            n.name.clone(),
            n.rank.clone(),
            n.clade_reads,
            false,
            false,
        ));
    }

    let classified_target = report.classified_reads;
    if classified_target > assigned_reads {
        let rem = classified_target - assigned_reads;
        ring1_items.push((
            None,
            "Root / Other classified".to_string(),
            "R".to_string(),
            rem,
            false,
            true,
        ));
    }

    if unclass_reads > 0 {
        ring1_items.push((
            None,
            "Unclassified".to_string(),
            "U".to_string(),
            unclass_reads,
            true,
            false,
        ));
    }

    let total_reads: u64 = ring1_items.iter().map(|it| it.3).sum();
    if total_reads == 0 {
        return SunburstLayout {
            total_reads: 0,
            max_rings,
            wedges: Vec::new(),
        };
    }

    let mut wedges = Vec::new();
    let mut cursor = 0.0f64;

    for (item_i, (node_opt, name, rank, reads, is_unclass, is_other)) in
        ring1_items.into_iter().enumerate()
    {
        let frac = reads as f64 / total_reads as f64;
        let span = frac * 360.0;
        let start_deg = cursor;
        let end_deg = (cursor + span).min(360.0);
        cursor += span;

        let hue = domain_hue(&name, item_i, is_unclass);
        let taxid = node_opt.map(|id| nodes[id].taxid).unwrap_or(0);
        let wedge_idx = wedges.len();
        wedges.push(SunburstWedge {
            ring: 1,
            name,
            rank,
            taxid,
            reads,
            pct: frac * 100.0,
            start_deg,
            end_deg,
            hue,
            is_other,
            is_unclassified: is_unclass,
            parent_index: None,
        });

        if let Some(nid) = node_opt {
            if max_rings >= 2 {
                layout_children(
                    &nodes,
                    nid,
                    wedge_idx,
                    2,
                    max_rings,
                    start_deg,
                    end_deg,
                    hue,
                    total_reads,
                    &mut wedges,
                );
            }
        }
    }

    // Snap final ring-1 wedge to exact 360.0 to eliminate floating-point drift.
    if let Some(last_r1) = wedges.iter_mut().rev().find(|w| w.ring == 1) {
        last_r1.end_deg = 360.0;
    }

    SunburstLayout {
        total_reads,
        max_rings,
        wedges,
    }
}

#[allow(clippy::too_many_arguments)]
fn layout_children(
    nodes: &[TaxNode],
    parent_node: usize,
    parent_wedge: usize,
    ring: usize,
    max_rings: usize,
    p_start: f64,
    p_end: f64,
    parent_hue: f64,
    total_reads: u64,
    wedges: &mut Vec<SunburstWedge>,
) {
    let p_reads = nodes[parent_node].clade_reads;
    let p_span = p_end - p_start;
    if p_reads == 0 || p_span <= 0.25 {
        return;
    }

    let mut kids: Vec<usize> = nodes[parent_node]
        .children
        .iter()
        .copied()
        .filter(|&c| nodes[c].clade_reads > 0)
        .collect();
    if kids.is_empty() {
        return;
    }

    kids.sort_by(|&a, &b| {
        nodes[b]
            .clade_reads
            .cmp(&nodes[a].clade_reads)
            .then_with(|| nodes[a].name.cmp(&nodes[b].name))
    });

    // Separate visible children from tiny tail children grouped into "Other".
    let mut visible = Vec::new();
    let mut other_reads = 0u64;
    let mut child_sum = 0u64;
    for cid in kids {
        let cr = nodes[cid].clade_reads;
        child_sum += cr;
        let est_deg = p_span * (cr as f64 / p_reads as f64);
        if est_deg >= MIN_INDIVIDUAL_DEG {
            visible.push(cid);
        } else {
            other_reads += cr;
        }
    }
    let direct_rem = p_reads.saturating_sub(child_sum);
    let total_other = other_reads + direct_rem;

    let denom = p_reads.max(child_sum) as f64;
    let n_vis = visible.len().max(1);
    let mut cursor = p_start;

    for (ci, cid) in visible.into_iter().enumerate() {
        let n = &nodes[cid];
        let span = p_span * (n.clade_reads as f64 / denom);
        let start_deg = cursor;
        let end_deg = (cursor + span).min(p_end);
        cursor += span;

        // Subtle sibling hue spread around parent hue keeps clades visually grouped.
        let shift = if n_vis > 1 {
            ((ci as f64 / (n_vis - 1) as f64) - 0.5) * 26.0
        } else {
            0.0
        };
        let hue = (parent_hue + shift).rem_euclid(360.0);
        let w_idx = wedges.len();
        wedges.push(SunburstWedge {
            ring,
            name: n.name.clone(),
            rank: n.rank.clone(),
            taxid: n.taxid,
            reads: n.clade_reads,
            pct: n.clade_reads as f64 * 100.0 / total_reads as f64,
            start_deg,
            end_deg,
            hue,
            is_other: false,
            is_unclassified: false,
            parent_index: Some(parent_wedge),
        });

        if ring < max_rings {
            layout_children(
                nodes,
                cid,
                w_idx,
                ring + 1,
                max_rings,
                start_deg,
                end_deg,
                hue,
                total_reads,
                wedges,
            );
        }
    }

    if total_other > 0 && p_end - cursor > 1e-6 {
        let end_deg = p_end;
        wedges.push(SunburstWedge {
            ring,
            name: format!("Other / direct ({})", nodes[parent_node].name),
            rank: "-".to_string(),
            taxid: 0,
            reads: total_other,
            pct: total_other as f64 * 100.0 / total_reads as f64,
            start_deg: cursor,
            end_deg,
            hue: parent_hue,
            is_other: true,
            is_unclassified: false,
            parent_index: Some(parent_wedge),
        });
    }
}

fn domain_hue(name: &str, idx: usize, is_unclass: bool) -> f64 {
    if is_unclass {
        return 215.0;
    }
    let lower = name.to_ascii_lowercase();
    if lower.contains("bacteria") {
        175.0
    } else if lower.contains("archaea") {
        32.0
    } else if lower.contains("eukaryot") {
        262.0
    } else if lower.contains("virus") {
        348.0
    } else {
        ((idx as f64 * 67.0) + 195.0).rem_euclid(360.0)
    }
}

/// Renders an interactive inline SVG Krona-style multi-ring taxonomy sunburst with legend.
pub fn render_krona_svg(report: &KrakenReport, max_rings: usize) -> String {
    let layout = build_sunburst_layout(report, max_rings);
    if layout.wedges.is_empty() {
        return "<div class=\"empty-chart\">No taxonomy rows available for Krona sunburst.</div>"
            .to_string();
    }

    let width = 760.0;
    let height = 430.0;
    let cx = 215.0;
    let cy = 215.0;
    let r_inner = 42.0;
    let ring_w = 31.0;

    let mut svg = String::with_capacity(16 * 1024);
    let _ = writeln!(
        svg,
        "<svg class=\"chart-svg krona-svg\" viewBox=\"0 0 {width} {height}\" role=\"img\" aria-label=\"Krona taxonomy sunburst for {}\">",
        escape_xml(&report.sample)
    );

    // Center hub circle with sample summary
    let _ = writeln!(
        svg,
        "  <circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"{:.1}\" fill=\"#0f172a\" stroke=\"#e2e8f0\" stroke-width=\"1.5\"/>",
        r_inner - 2.0
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#f8fafc\" font-size=\"11\" font-weight=\"700\">{:.1}%</text>",
        cy - 2.0,
        report.classified_pct
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#94a3b8\" font-size=\"8.5\">classified</text>",
        cy + 12.0
    );

    // Render wedges from inner ring to outer ring
    for w in &layout.wedges {
        let r0 = r_inner + (w.ring - 1) as f64 * ring_w;
        let r1 = r0 + ring_w - 1.5;
        let fill = wedge_fill(w);
        let path = annular_sector_path(cx, cy, r0, r1, w.start_deg, w.end_deg);
        let tip = if w.taxid > 0 {
            format!(
                "{} [{}, taxid {}] — {} reads ({:.2}%)",
                w.name,
                w.rank,
                w.taxid,
                format_commas(w.reads),
                w.pct
            )
        } else {
            format!(
                "{} [{}] — {} reads ({:.2}%)",
                w.name,
                w.rank,
                format_commas(w.reads),
                w.pct
            )
        };
        let tip_esc = escape_xml(&tip);
        let _ = writeln!(
            svg,
            "  <path class=\"krona-wedge\" d=\"{path}\" fill=\"{fill}\" stroke=\"#ffffff\" stroke-width=\"0.9\" data-tip=\"{tip_esc}\"><title>{tip_esc}</title></path>"
        );

        // Add clean label on wide wedges
        let span = w.end_deg - w.start_deg;
        if span >= 16.0 && !w.is_other {
            let mid_deg = 0.5 * (w.start_deg + w.end_deg);
            let rad = (mid_deg - 90.0) * PI / 180.0;
            let r_mid = 0.5 * (r0 + r1);
            let tx = cx + r_mid * rad.cos();
            let ty = cy + r_mid * rad.sin();
            let max_chars = ((span / 8.5) as usize).clamp(4, 14);
            let short_label = truncate_label(&w.name, max_chars);
            let mut rot = mid_deg;
            if rot > 90.0 && rot < 270.0 {
                rot += 180.0;
            }
            let text_fill = if w.is_unclassified || w.ring >= 4 {
                "#0f172a"
            } else {
                "#ffffff"
            };
            let _ = writeln!(
                svg,
                "  <text x=\"{tx:.1}\" y=\"{ty:.1}\" text-anchor=\"middle\" dominant-baseline=\"central\" font-size=\"8.5\" font-weight=\"600\" fill=\"{text_fill}\" pointer-events=\"none\" transform=\"rotate({rot:.1} {tx:.1} {ty:.1})\">{}</text>",
                escape_xml(&short_label)
            );
        }
    }

    // Legend panel on the right showing top clades across rings 1-3
    let lx = 445.0;
    let _ = writeln!(
        svg,
        "  <text x=\"{lx:.1}\" y=\"32\" font-size=\"13\" font-weight=\"700\" fill=\"#0f172a\">Taxonomy Breakdown</text>"
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{lx:.1}\" y=\"49\" font-size=\"10.5\" fill=\"#475569\">{} total reads · {} taxa · {} rings</text>",
        format_commas(layout.total_reads),
        report.rows.len(),
        layout.max_rings
    );

    let mut legend_wedges: Vec<&SunburstWedge> = layout
        .wedges
        .iter()
        .filter(|w| !w.is_other && (w.ring <= 2 || w.pct >= 2.0))
        .collect();
    legend_wedges.sort_by(|a, b| {
        a.ring
            .cmp(&b.ring)
            .then_with(|| {
                b.reads
                    .cmp(&a.reads)
                    .then_with(|| a.name.cmp(&b.name))
            })
    });
    legend_wedges.truncate(14);

    for (i, w) in legend_wedges.iter().enumerate() {
        let y = 74.0 + i as f64 * 23.0;
        let fill = wedge_fill(w);
        let indent_x = lx + ((w.ring - 1).min(2) as f64) * 10.0;
        let _ = writeln!(
            svg,
            "  <rect x=\"{indent_x:.1}\" y=\"{:.1}\" width=\"11\" height=\"11\" rx=\"2.5\" fill=\"{fill}\"/>",
            y - 9.0
        );
        let label = format!("[{}] {}", w.rank, truncate_label(&w.name, 26));
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{y:.1}\" font-size=\"10.5\" fill=\"#1e293b\">{}</text>",
            indent_x + 16.0,
            escape_xml(&label)
        );
        let _ = writeln!(
            svg,
            "  <text x=\"745\" y=\"{y:.1}\" text-anchor=\"end\" font-size=\"10.5\" font-weight=\"600\" fill=\"#334155\">{:.1}%</text>",
            w.pct
        );
    }

    svg.push_str("</svg>\n");
    svg
}

fn wedge_fill(w: &SunburstWedge) -> String {
    if w.is_unclassified {
        return "#cbd5e1".to_string();
    }
    if w.is_other {
        return format!("hsl({:.0}, 18%, 84%)", w.hue);
    }
    let sat = (68.0 - (w.ring.saturating_sub(1) as f64) * 5.0).max(40.0);
    let light = (40.0 + (w.ring.saturating_sub(1) as f64) * 9.5).min(78.0);
    format!("hsl({:.0}, {:.0}%, {:.0}%)", w.hue, sat, light)
}

fn annular_sector_path(
    cx: f64,
    cy: f64,
    r_in: f64,
    r_out: f64,
    start_deg: f64,
    end_deg: f64,
) -> String {
    let span = (end_deg - start_deg).clamp(0.0, 360.0);
    if span >= 359.95 {
        // Split full ring into two 180-degree half-rings so SVG arc endpoints stay distinct.
        let p1 = annular_sector_path(cx, cy, r_in, r_out, 0.0, 180.0);
        let p2 = annular_sector_path(cx, cy, r_in, r_out, 180.0, 360.0);
        return format!("{p1} {p2}");
    }
    let a0 = (start_deg - 90.0) * PI / 180.0;
    let a1 = (end_deg - 90.0) * PI / 180.0;
    let x0_out = cx + r_out * a0.cos();
    let y0_out = cy + r_out * a0.sin();
    let x1_out = cx + r_out * a1.cos();
    let y1_out = cy + r_out * a1.sin();
    let x1_in = cx + r_in * a1.cos();
    let y1_in = cy + r_in * a1.sin();
    let x0_in = cx + r_in * a0.cos();
    let y0_in = cy + r_in * a0.sin();
    let large = if span > 180.0 { 1 } else { 0 };
    format!(
        "M {x0_out:.2} {y0_out:.2} A {r_out:.2} {r_out:.2} 0 {large} 1 {x1_out:.2} {y1_out:.2} L {x1_in:.2} {y1_in:.2} A {r_in:.2} {r_in:.2} 0 {large} 0 {x0_in:.2} {y0_in:.2} Z"
    )
}

pub fn escape_xml(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            c => out.push(c),
        }
    }
    out
}

pub fn truncate_label(s: &str, max_chars: usize) -> String {
    if s.chars().count() <= max_chars {
        return s.to_string();
    }
    let mut out: String = s.chars().take(max_chars.saturating_sub(1)).collect();
    out.push('…');
    out
}

pub fn format_commas(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out.chars().rev().collect()
}
