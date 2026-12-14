//! Pure-Rust inline SVG chart generators for MAG quality, Read QC funnel, KEGG heatmap, and binning recovery.

use std::fmt::Write as _;

use crate::krona::{escape_xml, format_commas, truncate_label};
use crate::model::{ExecutiveMagRow, FunnelStage, KeggMatrix, MagTier, StarMetricsEntry};

/// Renders the MAG Completeness vs Contamination scatter plot with shaded HQ (`>=90/<=5`) and MQ (`>=50/<=10`) zones.
pub fn render_mag_scatter_svg(mags: &[ExecutiveMagRow]) -> String {
    let pts: Vec<&ExecutiveMagRow> = mags
        .iter()
        .filter(|m| m.completeness.is_some() && m.contamination.is_some())
        .collect();
    if pts.is_empty() {
        return "<div class=\"empty-chart\">No MAG completeness/contamination records found.</div>"
            .to_string();
    }

    let width = 760.0;
    let height = 370.0;
    let pad_l = 64.0;
    let pad_r = 165.0;
    let pad_t = 28.0;
    let pad_b = 52.0;
    let plot_w = width - pad_l - pad_r;
    let plot_h = height - pad_t - pad_b;

    let max_cont = pts
        .iter()
        .filter_map(|p| p.contamination)
        .fold(15.0f64, f64::max);
    let y_max = (max_cont * 1.15).ceil().max(15.0);

    let x_map = |comp: f64| pad_l + (comp.clamp(0.0, 100.0) / 100.0) * plot_w;
    let y_map = |cont: f64| pad_t + plot_h - (cont.clamp(0.0, y_max) / y_max) * plot_h;

    let mut svg = String::with_capacity(8192);
    let _ = writeln!(
        svg,
        "<svg class=\"chart-svg\" viewBox=\"0 0 {width} {height}\" role=\"img\" aria-label=\"MAG Completeness vs Contamination scatter plot\">"
    );

    // Plot background
    let _ = writeln!(
        svg,
        "  <rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{plot_w}\" height=\"{plot_h}\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>"
    );

    // Shaded MQ region: completeness 50..100, contamination 0..10
    let mq_x0 = x_map(50.0);
    let mq_x1 = x_map(100.0);
    let mq_y0 = y_map(10.0_f64.min(y_max));
    let mq_y1 = y_map(0.0);
    let _ = writeln!(
        svg,
        "  <rect x=\"{mq_x0:.1}\" y=\"{mq_y0:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#fef3c7\" fill-opacity=\"0.62\"/>",
        mq_x1 - mq_x0,
        mq_y1 - mq_y0
    );

    // Shaded HQ quadrant: completeness 90..100, contamination 0..5
    let hq_x0 = x_map(90.0);
    let hq_x1 = x_map(100.0);
    let hq_y0 = y_map(5.0_f64.min(y_max));
    let hq_y1 = y_map(0.0);
    let _ = writeln!(
        svg,
        "  <rect x=\"{hq_x0:.1}\" y=\"{hq_y0:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#dcfce7\" fill-opacity=\"0.85\"/>",
        hq_x1 - hq_x0,
        hq_y1 - hq_y0
    );

    // Gridlines and ticks
    for tick in [0, 20, 40, 50, 60, 80, 90, 100] {
        let x = x_map(tick as f64);
        let is_thresh = tick == 50 || tick == 90;
        let stroke = if is_thresh { "#64748b" } else { "#e2e8f0" };
        let dash = if is_thresh {
            " stroke-dasharray=\"4 3\""
        } else {
            ""
        };
        let _ = writeln!(
            svg,
            "  <line x1=\"{x:.1}\" y1=\"{pad_t}\" x2=\"{x:.1}\" y2=\"{:.1}\" stroke=\"{stroke}\" stroke-width=\"1\"{dash}/>",
            pad_t + plot_h
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10.5\" fill=\"#475569\">{tick}%</text>",
            pad_t + plot_h + 17.0
        );
    }

    let y_steps = 5;
    for s in 0..=y_steps {
        let val = y_max * (s as f64 / y_steps as f64);
        let y = y_map(val);
        let _ = writeln!(
            svg,
            "  <line x1=\"{pad_l}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
            pad_l + plot_w
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"10.5\" fill=\"#475569\">{val:.0}%</text>",
            pad_l - 8.0,
            y + 3.5
        );
    }

    // Threshold lines at 5% and 10% contamination
    for (thresh, color) in [(5.0, "#15803d"), (10.0, "#b45309")] {
        if thresh <= y_max {
            let y = y_map(thresh);
            let _ = writeln!(
                svg,
                "  <line x1=\"{pad_l}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\" stroke=\"{color}\" stroke-width=\"1.2\" stroke-dasharray=\"4 3\"/>",
                pad_l + plot_w
            );
        }
    }

    // Zone labels
    let _ = writeln!(
        svg,
        "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"10\" font-weight=\"700\" fill=\"#15803d\">HQ (&ge;90% / &le;5%)</text>",
        hq_x1 - 5.0,
        hq_y0 + 13.0
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10\" font-weight=\"700\" fill=\"#b45309\">MQ (&ge;50% / &le;10%)</text>",
        mq_x0 + 6.0,
        mq_y0 + 13.0
    );

    // Plot dots (size scaled gently by genome size in Mb)
    let mut n_hq = 0usize;
    let mut n_mq = 0usize;
    let mut n_lq = 0usize;
    for m in &pts {
        let comp = m.completeness.unwrap_or(0.0);
        let cont = m.contamination.unwrap_or(0.0);
        let cx = x_map(comp);
        let cy = y_map(cont);
        let mb = m.genome_size.unwrap_or(2_000_000) as f64 / 1_000_000.0;
        let r = (3.8 + mb.sqrt() * 2.2).clamp(4.5, 11.0);
        let (fill, stroke) = match m.tier {
            MagTier::Hq => {
                n_hq += 1;
                ("#16a34a", "#14532d")
            }
            MagTier::Mq => {
                n_mq += 1;
                ("#f59e0b", "#78350f")
            }
            MagTier::Lq => {
                n_lq += 1;
                ("#64748b", "#334155")
            }
        };
        let size_str = match m.genome_size {
            Some(bp) => format!("{:.2} Mb", bp as f64 / 1e6),
            None => "n/a".to_string(),
        };
        let tip = format!(
            "{} [{}] — Comp: {:.2}%, Cont: {:.2}%, Size: {}",
            m.mag_id,
            m.tier.as_str(),
            comp,
            cont,
            size_str
        );
        let tip_esc = escape_xml(&tip);
        let _ = writeln!(
            svg,
            "  <circle class=\"scatter-pt\" cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"{r:.1}\" fill=\"{fill}\" fill-opacity=\"0.85\" stroke=\"{stroke}\" stroke-width=\"1.2\" data-tip=\"{tip_esc}\"><title>{tip_esc}</title></circle>"
        );
    }

    // Axis titles
    let _ = writeln!(
        svg,
        "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" font-weight=\"600\" fill=\"#0f172a\">Completeness (%)</text>",
        pad_l + plot_w * 0.5,
        height - 12.0
    );
    let _ = writeln!(
        svg,
        "  <text x=\"18\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" font-weight=\"600\" fill=\"#0f172a\" transform=\"rotate(-90 18 {:.1})\">Contamination (%)</text>",
        pad_t + plot_h * 0.5,
        pad_t + plot_h * 0.5
    );

    // Right legend
    let lx = pad_l + plot_w + 18.0;
    let _ = writeln!(
        svg,
        "  <text x=\"{lx:.1}\" y=\"46\" font-size=\"12\" font-weight=\"700\" fill=\"#0f172a\">MAG Quality Tiers</text>"
    );
    let items = [
        ("HQ (>=90% / <=5%)", n_hq, "#16a34a"),
        ("MQ (>=50% / <=10%)", n_mq, "#f59e0b"),
        ("LQ (other)", n_lq, "#64748b"),
    ];
    for (i, (label, count, color)) in items.iter().enumerate() {
        let y = 74.0 + i as f64 * 28.0;
        let _ = writeln!(
            svg,
            "  <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"6\" fill=\"{color}\"/>",
            lx + 7.0,
            y - 3.5
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{y:.1}\" font-size=\"10.5\" fill=\"#1e293b\">{}</text>",
            lx + 19.0,
            escape_xml(label)
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10\" font-weight=\"700\" fill=\"#475569\">{count} MAGs</text>",
            lx + 19.0,
            y + 13.0
        );
    }
    let _ = writeln!(
        svg,
        "  <text x=\"{lx:.1}\" y=\"180\" font-size=\"10\" fill=\"#64748b\">Dot radius scales</text>"
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{lx:.1}\" y=\"193\" font-size=\"10\" fill=\"#64748b\">with genome size (Mb)</text>"
    );

    svg.push_str("</svg>\n");
    svg
}

/// Renders a horizontal Read QC & Mapping funnel bar chart SVG.
pub fn render_funnel_svg(stages: &[FunnelStage]) -> String {
    if stages.is_empty() {
        return "<div class=\"empty-chart\">No read-level QC or mapping funnel metrics detected.</div>"
            .to_string();
    }

    let width = 760.0;
    let row_h = 38.0;
    let pad_t = 22.0;
    let pad_b = 20.0;
    let height = pad_t + pad_b + stages.len() as f64 * row_h;
    let label_w = 178.0;
    let bar_max_w = 430.0;
    let bar_x = label_w;

    let palette = [
        "#0ea5e9", "#0284c7", "#2563eb", "#4f46e5", "#7c3aed", "#0d9488", "#16a34a",
    ];

    let mut svg = String::with_capacity(4096);
    let _ = writeln!(
        svg,
        "<svg class=\"chart-svg\" viewBox=\"0 0 {width} {height:.0}\" role=\"img\" aria-label=\"Read QC retention funnel\">"
    );

    for (i, st) in stages.iter().enumerate() {
        let y = pad_t + i as f64 * row_h;
        let bar_w = (bar_max_w * (st.pct_of_initial / 100.0)).max(3.0);
        let fill = palette[i % palette.len()];
        let tip = format!(
            "{} ({}) — {} ({:.2}%)",
            st.label,
            st.source,
            format_commas(st.count),
            st.pct_of_initial
        );
        let tip_esc = escape_xml(&tip);

        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"11.5\" font-weight=\"600\" fill=\"#1e293b\">{}</text>",
            label_w - 12.0,
            y + 15.0,
            escape_xml(&st.label)
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"9.5\" fill=\"#64748b\">{}</text>",
            label_w - 12.0,
            y + 27.0,
            escape_xml(&st.source)
        );
        let _ = writeln!(
            svg,
            "  <rect x=\"{bar_x:.1}\" y=\"{:.1}\" width=\"{bar_max_w:.1}\" height=\"24\" rx=\"5\" fill=\"#f1f5f9\"/>",
            y + 3.0
        );
        let _ = writeln!(
            svg,
            "  <rect class=\"funnel-bar\" x=\"{bar_x:.1}\" y=\"{:.1}\" width=\"{bar_w:.1}\" height=\"24\" rx=\"5\" fill=\"{fill}\" data-tip=\"{tip_esc}\"><title>{tip_esc}</title></rect>",
            y + 3.0
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" font-weight=\"600\" fill=\"#0f172a\">{} ({:.1}%)</text>",
            bar_x + bar_max_w + 10.0,
            y + 19.0,
            format_commas(st.count),
            st.pct_of_initial
        );
    }

    svg.push_str("</svg>\n");
    svg
}

/// Renders a compact KEGG pathway completeness heatmap SVG (`MAGs x modules`).
pub fn render_kegg_heatmap_svg(matrix: &KeggMatrix) -> String {
    if matrix.mags.is_empty() || matrix.modules.is_empty() {
        return "<div class=\"empty-chart\">No KEGG pathway completeness cells found.</div>"
            .to_string();
    }

    // Select up to 36 highest-signal modules (prefer modules with highest max completeness, then sum).
    let mut col_order: Vec<(usize, f64, f64)> = (0..matrix.modules.len())
        .map(|ci| {
            let mut max_v = 0.0f64;
            let mut sum_v = 0.0f64;
            for row in &matrix.values {
                let v = row.get(ci).copied().unwrap_or(0.0);
                if v > max_v {
                    max_v = v;
                }
                sum_v += v;
            }
            (ci, max_v, sum_v)
        })
        .collect();
    col_order.sort_by(|a, b| {
        b.1.partial_cmp(&a.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.2.partial_cmp(&a.2).unwrap_or(std::cmp::Ordering::Equal))
            .then_with(|| matrix.modules[a.0].id.cmp(&matrix.modules[b.0].id))
    });
    // Keep non-zero columns when available, capped at 36 for readability and compact file size.
    let non_zero: Vec<usize> = col_order
        .iter()
        .filter(|(_, mx, _)| *mx > 0.0)
        .map(|(ci, _, _)| *ci)
        .take(36)
        .collect();
    let cols: Vec<usize> = if non_zero.is_empty() {
        col_order.iter().map(|(ci, _, _)| *ci).take(24).collect()
    } else {
        non_zero
    };

    let max_mags = matrix.mags.len().min(40);
    let cell_w = (540.0 / cols.len().max(1) as f64).clamp(14.0, 32.0);
    let cell_h = 20.0;
    let pad_l = 138.0;
    let pad_t = 76.0;
    let pad_r = 28.0;
    let pad_b = 46.0;
    let width = (pad_l + cols.len() as f64 * cell_w + pad_r).max(480.0);
    let height = pad_t + max_mags as f64 * cell_h + pad_b;

    let mut svg = String::with_capacity(8192);
    let _ = writeln!(
        svg,
        "<svg class=\"chart-svg\" viewBox=\"0 0 {width:.0} {height:.0}\" role=\"img\" aria-label=\"KEGG pathway completeness heatmap\">"
    );

    // Rotated column headers
    for (j, &ci) in cols.iter().enumerate() {
        let m = &matrix.modules[ci];
        let x = pad_l + j as f64 * cell_w + cell_w * 0.5;
        let y = pad_t - 6.0;
        let label = escape_xml(&truncate_label(&m.id, 10));
        let _ = writeln!(
            svg,
            "  <text x=\"{x:.1}\" y=\"{y:.1}\" font-size=\"9.5\" font-weight=\"600\" fill=\"#334155\" transform=\"rotate(-45 {x:.1} {y:.1})\">{label}</text>"
        );
    }

    // Rows and cells
    for (ri, mag) in matrix.mags.iter().take(max_mags).enumerate() {
        let y = pad_t + ri as f64 * cell_h;
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"10.5\" font-weight=\"600\" fill=\"#0f172a\">{}</text>",
            pad_l - 8.0,
            y + cell_h * 0.68,
            escape_xml(&truncate_label(mag, 18))
        );

        for (j, &ci) in cols.iter().enumerate() {
            let v = matrix.values[ri].get(ci).copied().unwrap_or(0.0);
            let x = pad_l + j as f64 * cell_w;
            let fill = heatmap_color(v);
            let m = &matrix.modules[ci];
            let tip = format!("{} | {} ({}) — {:.1}%", mag, m.id, m.name, v * 100.0);
            let tip_esc = escape_xml(&tip);
            let _ = writeln!(
                svg,
                "  <rect class=\"hm-cell\" x=\"{x:.1}\" y=\"{y:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"2\" fill=\"{fill}\" stroke=\"#ffffff\" stroke-width=\"1\" data-tip=\"{tip_esc}\"><title>{tip_esc}</title></rect>",
                cell_w - 1.0,
                cell_h - 1.0
            );
        }
    }

    // Colorbar legend along the bottom
    let ly = pad_t + max_mags as f64 * cell_h + 18.0;
    let _ = writeln!(
        svg,
        "  <text x=\"{pad_l:.1}\" y=\"{:.1}\" font-size=\"10\" fill=\"#475569\">Completeness:</text>",
        ly + 11.0
    );
    let stops = [0.0, 0.25, 0.5, 0.75, 1.0];
    for (i, &val) in stops.iter().enumerate() {
        let bx = pad_l + 82.0 + i as f64 * 42.0;
        let fill = heatmap_color(val);
        let _ = writeln!(
            svg,
            "  <rect x=\"{bx:.1}\" y=\"{ly:.1}\" width=\"18\" height=\"12\" rx=\"2\" fill=\"{fill}\" stroke=\"#cbd5e1\" stroke-width=\"0.6\"/>"
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"9.5\" fill=\"#334155\">{:.0}%</text>",
            bx + 21.0,
            ly + 10.0,
            val * 100.0
        );
    }

    svg.push_str("</svg>\n");
    svg
}

/// Maps completeness in `[0.0, 1.0]` onto a colorblind-safe 5-stop slate-to-teal-to-emerald ramp.
fn heatmap_color(v: f64) -> &'static str {
    let v = v.clamp(0.0, 1.0);
    if v <= 0.001 {
        "#f1f5f9"
    } else if v < 0.25 {
        "#cbd5e1"
    } else if v < 0.50 {
        "#7dd3fc"
    } else if v < 0.75 {
        "#38bdf8"
    } else if v < 0.999 {
        "#0d9488"
    } else {
        "#15803d"
    }
}

/// Renders a compact Star-Metrics binning recovery SVG comparing In-HQ+MQ vs Out-HQ+MQ across binners.
pub fn render_star_metrics_svg(entry: &StarMetricsEntry) -> String {
    let rows = if !entry.by_binner.is_empty() {
        entry.by_binner.as_slice()
    } else {
        std::slice::from_ref(&entry.primary)
    };
    let width = 760.0;
    let row_h = 34.0;
    let pad_t = 34.0;
    let pad_b = 18.0;
    let height = pad_t + pad_b + rows.len() as f64 * row_h;
    let label_w = 135.0;
    let bar_w = 240.0;

    let mut svg = String::with_capacity(4096);
    let _ = writeln!(
        svg,
        "<svg class=\"chart-svg\" viewBox=\"0 0 {width} {height:.0}\" role=\"img\" aria-label=\"Star metrics binning recovery\">"
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{label_w:.1}\" y=\"20\" font-size=\"11\" font-weight=\"700\" fill=\"#0f172a\">Assembly bp in HQ+MQ (%)</text>"
    );
    let _ = writeln!(
        svg,
        "  <text x=\"{:.1}\" y=\"20\" font-size=\"11\" font-weight=\"700\" fill=\"#0f172a\">Depth proxy in HQ+MQ (%)</text>",
        label_w + bar_w + 55.0
    );

    for (i, b) in rows.iter().enumerate() {
        let y = pad_t + i as f64 * row_h;
        let is_prim = b.binner == entry.primary_binner;
        let name_lbl = if is_prim {
            format!("{} ★", b.binner)
        } else {
            b.binner.clone()
        };
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"11\" font-weight=\"{}\" fill=\"#0f172a\">{}</text>",
            label_w - 10.0,
            y + 16.0,
            if is_prim { "700" } else { "500" },
            escape_xml(&truncate_label(&name_lbl, 16))
        );

        // bp bar
        let bp_in_w = (bar_w * (b.bp_in_pct.clamp(0.0, 100.0) / 100.0)).max(1.5);
        let tip_bp = format!(
            "{}: {:.2}% bp in HQ+MQ ({:.2}% out) | HQ={} MQ={} LQ={}",
            b.binner, b.bp_in_pct, b.bp_out_pct, b.hq, b.mq, b.lq
        );
        let _ = writeln!(
            svg,
            "  <rect x=\"{label_w:.1}\" y=\"{:.1}\" width=\"{bar_w:.1}\" height=\"18\" rx=\"4\" fill=\"#e2e8f0\"/>",
            y + 3.0
        );
        let _ = writeln!(
            svg,
            "  <rect class=\"funnel-bar\" x=\"{label_w:.1}\" y=\"{:.1}\" width=\"{bp_in_w:.1}\" height=\"18\" rx=\"4\" fill=\"#0ea5e9\" data-tip=\"{}\"><title>{}</title></rect>",
            y + 3.0,
            escape_xml(&tip_bp),
            escape_xml(&tip_bp)
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10.5\" font-weight=\"600\" fill=\"#334155\">{:.1}%</text>",
            label_w + bar_w + 6.0,
            y + 16.0,
            b.bp_in_pct
        );

        // depth proxy bar
        let dp_x = label_w + bar_w + 55.0;
        let dp_in_w = (bar_w * (b.depth_proxy_in_pct.clamp(0.0, 100.0) / 100.0)).max(1.5);
        let tip_dp = format!(
            "{}: {:.2}% depth proxy in HQ+MQ ({:.2}% out)",
            b.binner, b.depth_proxy_in_pct, b.depth_proxy_out_pct
        );
        let _ = writeln!(
            svg,
            "  <rect x=\"{dp_x:.1}\" y=\"{:.1}\" width=\"{bar_w:.1}\" height=\"18\" rx=\"4\" fill=\"#e2e8f0\"/>",
            y + 3.0
        );
        let _ = writeln!(
            svg,
            "  <rect class=\"funnel-bar\" x=\"{dp_x:.1}\" y=\"{:.1}\" width=\"{dp_in_w:.1}\" height=\"18\" rx=\"4\" fill=\"#10b981\" data-tip=\"{}\"><title>{}</title></rect>",
            y + 3.0,
            escape_xml(&tip_dp),
            escape_xml(&tip_dp)
        );
        let _ = writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10.5\" font-weight=\"600\" fill=\"#334155\">{:.1}%</text>",
            dp_x + bar_w + 6.0,
            y + 16.0,
            b.depth_proxy_in_pct
        );
    }

    svg.push_str("</svg>\n");
    svg
}
