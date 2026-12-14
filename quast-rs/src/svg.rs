//! Standalone inline SVG generator for cumulative-length, Nx, and genome-fraction plots.

use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

use crate::index::RefIndex;
use crate::report::AssemblyResult;

const PALETTE: [&str; 8] = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#333333", "#8C564B",
];

/// Renders a standalone inline SVG chart (zero external URLs) and writes it to `path`.
pub fn write_svg(
    path: &Path,
    results: &[AssemblyResult],
    ref_index: Option<&RefIndex>,
) -> io::Result<()> {
    let svg = render_svg(results, ref_index);
    let mut f = File::create(path)?;
    f.write_all(svg.as_bytes())
}

/// Renders the standalone SVG document into a string.
pub fn render_svg(results: &[AssemblyResult], ref_index: Option<&RefIndex>) -> String {
    let has_ref = ref_index.is_some() && results.iter().any(|r| r.ref_eval.is_some());
    let width: usize = 1120;
    let legend_rows = results.len().max(1);
    let legend_h = 34 + legend_rows * 22;
    let ref_panel_h = if has_ref {
        if let Some(idx) = ref_index {
            if idx.is_metaquast() && results.len() == 1 {
                let n_bars = idx.species.len().min(24);
                78 + n_bars * 22
            } else {
                84 + results.len() * 34
            }
        } else {
            0
        }
    } else {
        0
    };
    let top_panels_y = 76;
    let panel_h = 310;
    let legend_y = top_panels_y + panel_h + 44;
    let ref_panel_y = legend_y + legend_h + 18;
    let total_h = if has_ref {
        ref_panel_y + ref_panel_h + 24
    } else {
        legend_y + legend_h + 24
    };

    let mut s = String::with_capacity(16 * 1024);
    let _ = writeln!(
        s,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" width=\"{}\" height=\"{}\">",
        width, total_h, width, total_h
    );
    let _ = writeln!(s, "<style>");
    let _ = writeln!(
        s,
        "  text {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif; fill: #1f2937; }}"
    );
    let _ = writeln!(s, "  .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }}");
    let _ = writeln!(s, "  .title {{ font-size: 19px; font-weight: 700; fill: #0f172a; }}");
    let _ = writeln!(s, "  .subtitle {{ font-size: 12px; fill: #475569; }}");
    let _ = writeln!(s, "  .panel-title {{ font-size: 14px; font-weight: 600; fill: #0f172a; }}");
    let _ = writeln!(s, "  .axis-label {{ font-size: 11px; fill: #475569; }}");
    let _ = writeln!(s, "  .tick {{ font-size: 10px; fill: #64748b; }}");
    let _ = writeln!(s, "  .grid {{ stroke: #e2e8f0; stroke-width: 1; }}");
    let _ = writeln!(s, "  .axis {{ stroke: #94a3b8; stroke-width: 1.2; }}");
    let _ = writeln!(s, "</style>");

    // Background card.
    let _ = writeln!(
        s,
        "<rect x=\"0\" y=\"0\" width=\"{}\" height=\"{}\" fill=\"#ffffff\"/>",
        width, total_h
    );
    let _ = writeln!(
        s,
        "<rect x=\"0\" y=\"0\" width=\"{}\" height=\"58\" fill=\"#f8fafc\"/>",
        width
    );
    let _ = writeln!(
        s,
        "<line x1=\"0\" y1=\"58\" x2=\"{}\" y2=\"58\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
        width
    );

    // Header.
    let subtitle = if let Some(idx) = ref_index {
        let mode = if idx.is_metaquast() {
            format!("metaQUAST ({} reference species, {})", idx.species.len(), fmt_bp(idx.total_ref_bp))
        } else {
            format!("QUAST reference ({})", fmt_bp(idx.total_ref_bp))
        };
        format!("{} assembly(s)  |  {}", results.len(), mode)
    } else {
        format!("{} assembly(s)  |  Reference-free evaluation", results.len())
    };
    let _ = writeln!(
        s,
        "<text x=\"24\" y=\"28\" class=\"title\">quast-rs Assembly Evaluation</text>"
    );
    let _ = writeln!(
        s,
        "<text x=\"24\" y=\"47\" class=\"subtitle\">{}</text>",
        xml_escape(&subtitle)
    );

    // Panel 1: Cumulative assembly length (left).
    draw_cumulative_panel(&mut s, results, ref_index, 68, top_panels_y, 464, panel_h);

    // Panel 2: Nx curve (right).
    draw_nx_panel(&mut s, results, 616, top_panels_y, 464, panel_h);

    // Legend table.
    draw_legend(&mut s, results, has_ref, 24, legend_y, width - 48, legend_h);

    // Panel 3: Genome fraction comparison (when reference is present).
    if has_ref {
        if let Some(idx) = ref_index {
            draw_ref_panel(&mut s, results, idx, 24, ref_panel_y, width - 48, ref_panel_h);
        }
    }

    let _ = writeln!(s, "</svg>");
    s
}

fn draw_cumulative_panel(
    s: &mut String,
    results: &[AssemblyResult],
    ref_index: Option<&RefIndex>,
    x0: usize,
    y0: usize,
    pw: usize,
    ph: usize,
) {
    let _ = writeln!(
        s,
        "<text x=\"{}\" y=\"{}\" class=\"panel-title\">Cumulative Assembly Length</text>",
        x0,
        y0.saturating_sub(8)
    );
    let _ = writeln!(
        s,
        "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"#fcfdff\" stroke=\"#e2e8f0\"/>",
        x0, y0, pw, ph
    );

    let max_contigs = results
        .iter()
        .map(|r| r.ref_free.sorted_lengths.len())
        .max()
        .unwrap_or(1)
        .max(1);
    let mut max_len: u64 = results
        .iter()
        .map(|r| r.ref_free.total_length)
        .max()
        .unwrap_or(1)
        .max(1);
    if let Some(idx) = ref_index {
        max_len = max_len.max(idx.total_ref_bp);
    }
    let y_max = nice_ceil(max_len as f64);

    // Horizontal gridlines & Y ticks.
    for t in 0..=4 {
        let frac = (t as f64) / 4.0;
        let y = (y0 as f64) + (ph as f64) * (1.0 - frac);
        let val = y_max * frac;
        let _ = writeln!(
            s,
            "<line x1=\"{}\" y1=\"{:.1}\" x2=\"{}\" y2=\"{:.1}\" class=\"grid\"/>",
            x0,
            y,
            x0 + pw,
            y
        );
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{:.1}\" text-anchor=\"end\" class=\"tick\">{}</text>",
            x0 - 6,
            y + 3.5,
            xml_escape(&fmt_bp(val.round() as u64))
        );
    }

    // Vertical gridlines & X ticks.
    for t in 0..=4 {
        let frac = (t as f64) / 4.0;
        let x = (x0 as f64) + (pw as f64) * frac;
        let c_val = ((max_contigs as f64) * frac).round() as usize;
        let _ = writeln!(
            s,
            "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" class=\"grid\"/>",
            x,
            y0,
            x,
            y0 + ph
        );
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\" class=\"tick\">{}</text>",
            x,
            y0 + ph + 15,
            c_val
        );
    }

    // Reference length dashed line.
    if let Some(idx) = ref_index {
        let ry = (y0 as f64) + (ph as f64) * (1.0 - (idx.total_ref_bp as f64) / y_max);
        let _ = writeln!(
            s,
            "<line x1=\"{}\" y1=\"{:.1}\" x2=\"{}\" y2=\"{:.1}\" stroke=\"#64748b\" stroke-width=\"1.2\" stroke-dasharray=\"5,4\"/>",
            x0, ry, x0 + pw, ry
        );
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{:.1}\" text-anchor=\"end\" class=\"tick\">Ref ({})</text>",
            x0 + pw - 4,
            (ry - 4.0).max((y0 + 12) as f64),
            xml_escape(&fmt_bp(idx.total_ref_bp))
        );
    }

    // Polylines per assembly (downsampled to <= 400 vertices).
    for (ai, r) in results.iter().enumerate() {
        let lens = &r.ref_free.sorted_lengths;
        if lens.is_empty() {
            continue;
        }
        let color = PALETTE[ai % PALETTE.len()];
        let n = lens.len();
        let step = (n / 400).max(1);
        let mut pts = String::new();
        let _ = write!(pts, "{:.1},{:.1}", x0 as f64, (y0 + ph) as f64);

        let mut cum: u64 = 0;
        for (i, &len) in lens.iter().enumerate() {
            cum += len as u64;
            if i == 0 || (i + 1) % step == 0 || i + 1 == n {
                let px = (x0 as f64) + (pw as f64) * ((i + 1) as f64) / (max_contigs as f64);
                let py = (y0 as f64) + (ph as f64) * (1.0 - (cum as f64) / y_max);
                let _ = write!(pts, " {:.1},{:.1}", px, py);
            }
        }
        let _ = writeln!(
            s,
            "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.2\" points=\"{}\"/>",
            color, pts
        );
    }

    // Axes & labels.
    let _ = writeln!(
        s,
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" class=\"axis\"/>",
        x0,
        y0 + ph,
        x0 + pw,
        y0 + ph
    );
    let _ = writeln!(
        s,
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" class=\"axis\"/>",
        x0,
        y0,
        x0,
        y0 + ph
    );
    let _ = writeln!(
        s,
        "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" class=\"axis-label\">Contig index (longest to shortest)</text>",
        x0 + pw / 2,
        y0 + ph + 32
    );
}

fn draw_nx_panel(
    s: &mut String,
    results: &[AssemblyResult],
    x0: usize,
    y0: usize,
    pw: usize,
    ph: usize,
) {
    let _ = writeln!(
        s,
        "<text x=\"{}\" y=\"{}\" class=\"panel-title\">Nx Contiguity Curve (N0–N100)</text>",
        x0,
        y0.saturating_sub(8)
    );
    let _ = writeln!(
        s,
        "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"#fcfdff\" stroke=\"#e2e8f0\"/>",
        x0, y0, pw, ph
    );

    let max_contig = results
        .iter()
        .map(|r| r.ref_free.largest_contig)
        .max()
        .unwrap_or(1)
        .max(1);
    let y_max = nice_ceil(max_contig as f64);

    for t in 0..=4 {
        let frac = (t as f64) / 4.0;
        let y = (y0 as f64) + (ph as f64) * (1.0 - frac);
        let val = y_max * frac;
        let _ = writeln!(
            s,
            "<line x1=\"{}\" y1=\"{:.1}\" x2=\"{}\" y2=\"{:.1}\" class=\"grid\"/>",
            x0,
            y,
            x0 + pw,
            y
        );
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{:.1}\" text-anchor=\"end\" class=\"tick\">{}</text>",
            x0 - 6,
            y + 3.5,
            xml_escape(&fmt_bp(val.round() as u64))
        );
    }

    for t in 0..=4 {
        let pct = t * 25;
        let x = (x0 as f64) + (pw as f64) * (pct as f64) / 100.0;
        let _ = writeln!(
            s,
            "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" class=\"grid\"/>",
            x,
            y0,
            x,
            y0 + ph
        );
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\" class=\"tick\">{}%</text>",
            x,
            y0 + ph + 15,
            pct
        );
    }

    // Dashed N50 marker line.
    let n50_x = (x0 as f64) + (pw as f64) * 0.5;
    let _ = writeln!(
        s,
        "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" stroke=\"#94a3b8\" stroke-width=\"1.2\" stroke-dasharray=\"4,4\"/>",
        n50_x, y0, n50_x, y0 + ph
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{}\" class=\"tick\">N50</text>",
        n50_x + 4.0,
        y0 + 13
    );

    for (ai, r) in results.iter().enumerate() {
        if r.ref_free.nx_curve.is_empty() || r.ref_free.largest_contig == 0 {
            continue;
        }
        let color = PALETTE[ai % PALETTE.len()];
        let mut pts = String::new();
        for (pct, &val) in r.ref_free.nx_curve.iter().enumerate() {
            let px = (x0 as f64) + (pw as f64) * (pct as f64) / 100.0;
            let py = (y0 as f64) + (ph as f64) * (1.0 - (val as f64) / y_max);
            if pct > 0 {
                pts.push(' ');
            }
            let _ = write!(pts, "{:.1},{:.1}", px, py);
        }
        let _ = writeln!(
            s,
            "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.2\" points=\"{}\"/>",
            color, pts
        );
    }

    let _ = writeln!(
        s,
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" class=\"axis\"/>",
        x0,
        y0 + ph,
        x0 + pw,
        y0 + ph
    );
    let _ = writeln!(
        s,
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" class=\"axis\"/>",
        x0,
        y0,
        x0,
        y0 + ph
    );
    let _ = writeln!(
        s,
        "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" class=\"axis-label\">x (% of total assembly length)</text>",
        x0 + pw / 2,
        y0 + ph + 32
    );
}

fn draw_legend(
    s: &mut String,
    results: &[AssemblyResult],
    has_ref: bool,
    x0: usize,
    y0: usize,
    w: usize,
    h: usize,
) {
    let _ = writeln!(
        s,
        "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" rx=\"6\" fill=\"#f8fafc\" stroke=\"#e2e8f0\"/>",
        x0, y0, w, h
    );
    let hdr = if has_ref {
        "Assembly                                  Contigs    Total Length        N50        auN       GF(%)    NGA50   Misassemblies"
    } else {
        "Assembly                                  Contigs    Total Length        N50        auN        GC(%)    N's/100kbp"
    };
    let _ = writeln!(
        s,
        "<text x=\"{}\" y=\"{}\" class=\"mono tick\" font-weight=\"700\">{}</text>",
        x0 + 28,
        y0 + 19,
        xml_escape(hdr)
    );

    for (ai, r) in results.iter().enumerate() {
        let color = PALETTE[ai % PALETTE.len()];
        let ry = y0 + 39 + ai * 22;
        let _ = writeln!(
            s,
            "<rect x=\"{}\" y=\"{}\" width=\"12\" height=\"12\" rx=\"2\" fill=\"{}\"/>",
            x0 + 10,
            ry - 10,
            color
        );
        let lbl = truncate_label(&r.ref_free.label, 38);
        let line = if let Some(ev) = &r.ref_eval {
            format!(
                "{:<38} {:>10} {:>15} {:>10} {:>10} {:>10.2} {:>8} {:>15}",
                lbl,
                r.ref_free.num_contigs,
                fmt_bp(r.ref_free.total_length),
                fmt_bp(r.ref_free.n50 as u64),
                fmt_bp(r.ref_free.aun.round() as u64),
                ev.genome_fraction,
                if ev.nga50 > 0 { fmt_bp(ev.nga50 as u64) } else { "-".to_string() },
                ev.extensive_misassemblies
            )
        } else {
            format!(
                "{:<38} {:>10} {:>15} {:>10} {:>10} {:>12.2} {:>13.2}",
                lbl,
                r.ref_free.num_contigs,
                fmt_bp(r.ref_free.total_length),
                fmt_bp(r.ref_free.n50 as u64),
                fmt_bp(r.ref_free.aun.round() as u64),
                r.ref_free.gc_percent,
                r.ref_free.ns_per_100kbp
            )
        };
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{}\" class=\"mono tick\">{}</text>",
            x0 + 28,
            ry,
            xml_escape(&line)
        );
    }
}

fn draw_ref_panel(
    s: &mut String,
    results: &[AssemblyResult],
    idx: &RefIndex,
    x0: usize,
    y0: usize,
    w: usize,
    h: usize,
) {
    let _ = writeln!(
        s,
        "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" rx=\"6\" fill=\"#fcfdff\" stroke=\"#e2e8f0\"/>",
        x0, y0, w, h
    );

    if idx.is_metaquast() && results.len() == 1 {
        let ev = match &results[0].ref_eval {
            Some(e) => e,
            None => return,
        };
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{}\" class=\"panel-title\">metaQUAST Per-Species Genome Fraction (%) — {}</text>",
            x0 + 16,
            y0 + 26,
            xml_escape(&results[0].ref_free.label)
        );

        let mut species_sorted = ev.per_species.clone();
        species_sorted.sort_by(|a, b| {
            b.genome_fraction
                .total_cmp(&a.genome_fraction)
                .then_with(|| a.species_name.cmp(&b.species_name))
        });

        let bar_x = x0 + 250;
        let bar_max_w = w.saturating_sub(470);
        for (i, sp) in species_sorted.iter().take(24).enumerate() {
            let by = y0 + 46 + i * 22;
            let _ = writeln!(
                s,
                "<text x=\"{}\" y=\"{}\" text-anchor=\"end\" class=\"tick\">{}</text>",
                bar_x - 10,
                by + 11,
                xml_escape(&truncate_label(&sp.species_name, 34))
            );
            let _ = writeln!(
                s,
                "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"14\" rx=\"2\" fill=\"#e2e8f0\"/>",
                bar_x, by, bar_max_w
            );
            let bw = ((bar_max_w as f64) * (sp.genome_fraction.clamp(0.0, 100.0) / 100.0)).round();
            let fill = if sp.genome_fraction >= 95.0 {
                "#009E73"
            } else if sp.genome_fraction >= 50.0 {
                "#0072B2"
            } else {
                "#E69F00"
            };
            let _ = writeln!(
                s,
                "<rect x=\"{}\" y=\"{}\" width=\"{:.1}\" height=\"14\" rx=\"2\" fill=\"{}\"/>",
                bar_x, by, bw, fill
            );
            let info = format!(
                "{:5.1}%  NGA50={}  mis={}",
                sp.genome_fraction,
                if sp.nga50 > 0 { fmt_bp(sp.nga50 as u64) } else { "-".to_string() },
                sp.extensive_misassemblies
            );
            let _ = writeln!(
                s,
                "<text x=\"{}\" y=\"{}\" class=\"mono tick\">{}</text>",
                bar_x + bar_max_w + 10,
                by + 11,
                xml_escape(&info)
            );
        }
    } else {
        let _ = writeln!(
            s,
            "<text x=\"{}\" y=\"{}\" class=\"panel-title\">Genome Fraction (%) Comparison</text>",
            x0 + 16,
            y0 + 26
        );
        let bar_x = x0 + 210;
        let bar_max_w = w.saturating_sub(430);
        for (ai, r) in results.iter().enumerate() {
            let ev = match &r.ref_eval {
                Some(e) => e,
                None => continue,
            };
            let color = PALETTE[ai % PALETTE.len()];
            let by = y0 + 48 + ai * 34;
            let _ = writeln!(
                s,
                "<text x=\"{}\" y=\"{}\" text-anchor=\"end\" class=\"tick\">{}</text>",
                bar_x - 10,
                by + 14,
                xml_escape(&truncate_label(&r.ref_free.label, 28))
            );
            let _ = writeln!(
                s,
                "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"18\" rx=\"3\" fill=\"#e2e8f0\"/>",
                bar_x, by, bar_max_w
            );
            let bw = ((bar_max_w as f64) * (ev.genome_fraction.clamp(0.0, 100.0) / 100.0)).round();
            let _ = writeln!(
                s,
                "<rect x=\"{}\" y=\"{}\" width=\"{:.1}\" height=\"18\" rx=\"3\" fill=\"{}\"/>",
                bar_x, by, bw, color
            );
            let info = format!(
                "{:5.2}%  dup={:.3}  mis={}",
                ev.genome_fraction, ev.duplication_ratio, ev.extensive_misassemblies
            );
            let _ = writeln!(
                s,
                "<text x=\"{}\" y=\"{}\" class=\"mono tick\">{}</text>",
                bar_x + bar_max_w + 10,
                by + 14,
                xml_escape(&info)
            );
        }
    }
}

fn nice_ceil(v: f64) -> f64 {
    if v <= 0.0 {
        return 1.0;
    }
    let exp = v.log10().floor();
    let mag = 10f64.powf(exp);
    let norm = v / mag;
    let nice = if norm <= 1.0 {
        1.0
    } else if norm <= 2.0 {
        2.0
    } else if norm <= 5.0 {
        5.0
    } else {
        10.0
    };
    nice * mag
}

fn fmt_bp(bp: u64) -> String {
    if bp >= 1_000_000 {
        format!("{:.2} Mbp", (bp as f64) / 1_000_000.0)
    } else if bp >= 1_000 {
        format!("{:.1} kbp", (bp as f64) / 1_000.0)
    } else {
        format!("{} bp", bp)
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

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}
