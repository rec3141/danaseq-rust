//! Self-contained interactive SVG/HTML FastQC report generator (zero external JS/CSS/CDN deps).

use std::fmt::Write as FmtWrite;

use crate::adapters::ADAPTERS;
use crate::stats::{FastqcReport, ModuleStatus};
use crate::text_out::{format_length_range, format_total_bases};

fn html_escape(s: &str) -> String {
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

fn badge_class(st: ModuleStatus) -> &'static str {
    match st {
        ModuleStatus::Pass => "pass",
        ModuleStatus::Warn => "warn",
        ModuleStatus::Fail => "fail",
        ModuleStatus::Skipped => "skip",
    }
}

fn badge_symbol(st: ModuleStatus) -> &'static str {
    match st {
        ModuleStatus::Pass => "&#10003;",
        ModuleStatus::Warn => "!",
        ModuleStatus::Fail => "&#10007;",
        ModuleStatus::Skipped => "&ndash;",
    }
}

/// Render a standalone HTML document with inline SVG plots for all 11 FastQC modules.
pub fn render_html_report(r: &FastqcReport) -> String {
    let mut h = String::with_capacity(96 * 1024);
    let b = &r.basic_stats;
    let esc_file = html_escape(&b.filename);

    let _ = write!(
        h,
        r#"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc_file} FastQC Report (fastqc-rs)</title>
<style>
:root {{
  --bg: #f8fafc; --card: #ffffff; --ink: #0f172a; --muted: #475569; --border: #e2e8f0;
  --pass: #16a34a; --pass-bg: #dcfce7;
  --warn: #d97706; --warn-bg: #fef3c7;
  --fail: #dc2626; --fail-bg: #fee2e2;
  --skip: #64748b; --skip-bg: #f1f5f9;
  --accent: #2563eb;
}}
* {{ box-sizing: border-box; }}
body {{ margin: 0; font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; background: var(--bg); color: var(--ink); display: flex; min-height: 100vh; }}
nav {{ width: 270px; flex-shrink: 0; background: #0f172a; color: #f8fafc; padding: 20px 16px; position: sticky; top: 0; height: 100vh; overflow-y: auto; }}
nav h1 {{ font-size: 1.05rem; margin: 0 0 4px 0; letter-spacing: 0.01em; }}
nav .sub {{ font-size: 0.78rem; color: #94a3b8; margin-bottom: 18px; word-break: break-all; }}
nav ul {{ list-style: none; padding: 0; margin: 0; }}
nav li {{ margin: 4px 0; }}
nav a {{ display: flex; align-items: center; gap: 8px; padding: 7px 10px; border-radius: 6px; color: #e2e8f0; text-decoration: none; font-size: 0.85rem; }}
nav a:hover {{ background: #1e293b; }}
.dot {{ width: 20px; height: 20px; border-radius: 50%; display: inline-flex; align-items: center; justify-content: center; font-weight: 700; font-size: 0.72rem; flex-shrink: 0; }}
.dot.pass {{ background: var(--pass); color: #fff; }}
.dot.warn {{ background: var(--warn); color: #fff; }}
.dot.fail {{ background: var(--fail); color: #fff; }}
.dot.skip {{ background: var(--skip); color: #fff; }}
main {{ flex: 1; padding: 24px 32px; max-width: 1120px; }}
.kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 12px; margin-bottom: 24px; }}
.kpi {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 14px 16px; }}
.kpi .label {{ font-size: 0.74rem; text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted); }}
.kpi .val {{ font-size: 1.35rem; font-weight: 700; margin-top: 4px; }}
section.mod {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 20px 24px; margin-bottom: 22px; }}
section.mod h2 {{ margin: 0 0 14px 0; font-size: 1.12rem; display: flex; align-items: center; gap: 10px; }}
.pill {{ font-size: 0.72rem; font-weight: 700; padding: 2px 9px; border-radius: 999px; letter-spacing: 0.04em; }}
.pill.pass {{ background: var(--pass-bg); color: var(--pass); }}
.pill.warn {{ background: var(--warn-bg); color: var(--warn); }}
.pill.fail {{ background: var(--fail-bg); color: var(--fail); }}
.pill.skip {{ background: var(--skip-bg); color: var(--skip); }}
table {{ border-collapse: collapse; width: 100%; font-size: 0.88rem; }}
th, td {{ text-align: left; padding: 8px 12px; border-bottom: 1px solid var(--border); }}
th {{ background: #f8fafc; font-weight: 600; color: var(--muted); }}
td.mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 0.82rem; word-break: break-all; }}
.chart-wrap {{ width: 100%; overflow-x: auto; }}
svg {{ max-width: 100%; height: auto; display: block; }}
.note {{ color: var(--muted); font-size: 0.88rem; margin: 6px 0; }}
footer {{ color: var(--muted); font-size: 0.78rem; margin-top: 12px; text-align: center; }}
@media (max-width: 860px) {{ body {{ flex-direction: column; }} nav {{ width: 100%; height: auto; position: static; }} main {{ padding: 16px; }} }}
</style>
</head>
<body>
<nav>
  <h1>FastQC Report</h1>
  <div class="sub">{esc_file}<br>fastqc-rs 0.1.0 (FastQC 0.12 compat)</div>
  <ul>
"#
    );

    let anchors = [
        ("m0", "Basic Statistics", b.status),
        ("m1", "Per base sequence quality", r.per_base_quality.status),
        ("m2", "Per tile sequence quality", r.per_tile_quality.status),
        ("m3", "Per sequence quality scores", r.per_seq_quality.status),
        ("m4", "Per base sequence content", r.per_base_content.status),
        ("m5", "Per sequence GC content", r.per_seq_gc.status),
        ("m6", "Per base N content", r.per_base_n.status),
        ("m7", "Sequence Length Distribution", r.length_dist.status),
        ("m8", "Sequence Duplication Levels", r.duplication.status),
        ("m9", "Overrepresented sequences", r.overrepresented.status),
        ("m10", "Adapter Content", r.adapter_content.status),
    ];

    for &(id, name, st) in &anchors {
        let cls = badge_class(st);
        let sym = badge_symbol(st);
        let _ = writeln!(
            h,
            "    <li><a href=\"#{id}\"><span class=\"dot {cls}\">{sym}</span><span>{name}</span></a></li>"
        );
    }

    h.push_str("  </ul>\n</nav>\n<main>\n");

    // Top KPI summary cards
    let _ = write!(
        h,
        r#"<div class="kpi-grid">
  <div class="kpi"><div class="label">Total Reads</div><div class="val">{}</div></div>
  <div class="kpi"><div class="label">Total Bases</div><div class="val">{}</div></div>
  <div class="kpi"><div class="label">Mean Q / Q30</div><div class="val">{:.1} / {:.1}%</div></div>
  <div class="kpi"><div class="label">GC Content</div><div class="val">{:.2}%</div></div>
  <div class="kpi"><div class="label">Read Length</div><div class="val">{} bp</div></div>
  <div class="kpi"><div class="label">Deduplicated</div><div class="val">{:.1}%</div></div>
</div>
"#,
        format_commas(b.total_sequences),
        format_total_bases(b.total_bases),
        b.mean_q,
        b.q30_pct,
        b.gc_pct,
        format_length_range(b.min_length, b.max_length),
        r.duplication.total_deduplicated_pct,
    );

    // Module 1: Basic Statistics
    open_section(&mut h, "m0", "Basic Statistics", b.status);
    let _ = write!(
        h,
        r#"<table>
<thead><tr><th>Measure</th><th>Value</th></tr></thead>
<tbody>
<tr><td>Filename</td><td class="mono">{esc_file}</td></tr>
<tr><td>File type</td><td>{}</td></tr>
<tr><td>Encoding</td><td>{}</td></tr>
<tr><td>Total Sequences</td><td>{}</td></tr>
<tr><td>Total Bases</td><td>{} ({} bp)</td></tr>
<tr><td>Sequences flagged as poor quality</td><td>{}</td></tr>
<tr><td>Sequence length</td><td>{}</td></tr>
<tr><td>%GC</td><td>{}% ({:.2}%)</td></tr>
<tr><td>Q20 / Q30 Bases</td><td>{:.2}% / {:.2}%</td></tr>
<tr><td>Mean Phred Quality</td><td>{:.2}</td></tr>
</tbody>
</table>
</section>
"#,
        b.file_type,
        b.encoding,
        format_commas(b.total_sequences),
        format_total_bases(b.total_bases),
        format_commas(b.total_bases),
        b.poor_quality_sequences,
        format_length_range(b.min_length, b.max_length),
        b.gc_pct_rounded,
        b.gc_pct,
        b.q20_pct,
        b.q30_pct,
        b.mean_q,
    );

    // Module 2: Per base sequence quality
    open_section(&mut h, "m1", "Per base sequence quality", r.per_base_quality.status);
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_per_base_quality(r));
    h.push_str("</div></section>\n");

    // Module 3: Per tile sequence quality
    open_section(&mut h, "m2", "Per tile sequence quality", r.per_tile_quality.status);
    if r.per_tile_quality.status == ModuleStatus::Skipped {
        h.push_str("<p class=\"note\">Skipped: input FASTQ headers do not contain native Illumina flowcell tile identifiers (&ge;6 colons).</p>");
    } else {
        let _ = writeln!(
            h,
            "<p class=\"note\">{} Illumina tiles observed (deviation range: {:.2} to {:+.2} Phred vs cycle mean).</p>",
            r.per_tile_quality.tile_ids.len(),
            r.per_tile_quality.min_delta,
            r.per_tile_quality.max_delta
        );
        h.push_str("<div class=\"chart-wrap\">");
        h.push_str(&svg_per_tile_quality(r));
        h.push_str("</div>");
    }
    h.push_str("</section>\n");

    // Module 4: Per sequence quality scores
    open_section(&mut h, "m3", "Per sequence quality scores", r.per_seq_quality.status);
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_per_seq_quality(r));
    h.push_str("</div></section>\n");

    // Module 5: Per base sequence content
    open_section(&mut h, "m4", "Per base sequence content", r.per_base_content.status);
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_per_base_content(r));
    h.push_str("</div></section>\n");

    // Module 6: Per sequence GC content
    open_section(&mut h, "m5", "Per sequence GC content", r.per_seq_gc.status);
    let _ = writeln!(
        h,
        "<p class=\"note\">Modal GC: {}% | Estimated SD: {:.2}% | Deviation from theoretical normal: {:.2}%</p>",
        r.per_seq_gc.mode, r.per_seq_gc.stdev, r.per_seq_gc.deviation_pct
    );
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_per_seq_gc(r));
    h.push_str("</div></section>\n");

    // Module 7: Per base N content
    open_section(&mut h, "m6", "Per base N content", r.per_base_n.status);
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_per_base_n(r));
    h.push_str("</div></section>\n");

    // Module 8: Sequence Length Distribution
    open_section(&mut h, "m7", "Sequence Length Distribution", r.length_dist.status);
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_length_dist(r));
    h.push_str("</div></section>\n");

    // Module 9: Sequence Duplication Levels
    open_section(&mut h, "m8", "Sequence Duplication Levels", r.duplication.status);
    let _ = writeln!(
        h,
        "<p class=\"note\">Percent of sequences remaining if deduplicated: <strong>{:.2}%</strong></p>",
        r.duplication.total_deduplicated_pct
    );
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_duplication(r));
    h.push_str("</div></section>\n");

    // Module 10: Overrepresented sequences
    open_section(&mut h, "m9", "Overrepresented sequences", r.overrepresented.status);
    if r.overrepresented.rows.is_empty() {
        h.push_str("<p class=\"note\">No overrepresented sequences (&ge;0.1% of total reads).</p>");
    } else {
        h.push_str("<table><thead><tr><th>Sequence (50 bp prefix)</th><th>Count</th><th>Percentage</th><th>Possible Source</th></tr></thead><tbody>\n");
        for row in r.overrepresented.rows.iter().take(50) {
            let _ = writeln!(
                h,
                "<tr><td class=\"mono\">{}</td><td>{}</td><td>{:.3}%</td><td>{}</td></tr>",
                html_escape(&row.sequence),
                format_commas(row.count),
                row.percentage,
                html_escape(&row.possible_source)
            );
        }
        h.push_str("</tbody></table>\n");
    }
    h.push_str("</section>\n");

    // Module 11: Adapter Content
    open_section(&mut h, "m10", "Adapter Content", r.adapter_content.status);
    let _ = writeln!(
        h,
        "<p class=\"note\">Peak cumulative adapter content across all tracked 12-mers: <strong>{:.2}%</strong></p>",
        r.adapter_content.max_pct
    );
    h.push_str("<div class=\"chart-wrap\">");
    h.push_str(&svg_adapter_content(r));
    h.push_str("</div></section>\n");

    h.push_str("<footer>Generated by fastqc-rs 0.1.0 &mdash; zero-dependency pure-Rust streaming QC</footer>\n");
    h.push_str("</main>\n</body>\n</html>\n");
    h
}

fn open_section(h: &mut String, id: &str, title: &str, st: ModuleStatus) {
    let cls = badge_class(st);
    let _ = writeln!(
        h,
        "<section class=\"mod\" id=\"{id}\"><h2>{title} <span class=\"pill {cls}\">{}</span></h2>",
        st.as_upper()
    );
}

fn format_commas(n: u64) -> String {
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

fn svg_per_base_quality(r: &FastqcReport) -> String {
    let rows = &r.per_base_quality.rows;
    if rows.is_empty() {
        return "<p class=\"note\">No base quality data.</p>".to_string();
    }
    let w = 820.0f64;
    let h = 320.0f64;
    let (pl, pr, pt, pb) = (54.0, 20.0, 24.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;

    let max_q = rows
        .iter()
        .map(|x| x.p90.max(x.mean))
        .fold(40.0f64, f64::max)
        .ceil()
        .max(40.0);
    let y_of = |q: f64| pt + ch * (1.0 - (q / max_q).clamp(0.0, 1.0));
    let n = rows.len() as f64;
    let step = cw / n.max(1.0);
    let box_w = (step * 0.68).clamp(2.0, 14.0);

    let mut s = String::with_capacity(16 * 1024);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );

    // Classic FastQC background quality zones: Q>=28 green, 20..28 amber, <20 red.
    let y28 = y_of(28.0);
    let y20 = y_of(20.0);
    let y0 = pt + ch;
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt:.1}\" width=\"{cw}\" height=\"{:.1}\" fill=\"#dcfce7\"/>",
        (y28 - pt).max(0.0)
    );
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{y28:.1}\" width=\"{cw}\" height=\"{:.1}\" fill=\"#fef3c7\"/>",
        (y20 - y28).max(0.0)
    );
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{y20:.1}\" width=\"{cw}\" height=\"{:.1}\" fill=\"#fee2e2\"/>",
        (y0 - y20).max(0.0)
    );

    // Horizontal grid & Y labels
    let mut q = 0.0;
    while q <= max_q + 0.1 {
        let y = y_of(q);
        let _ = writeln!(
            s,
            "<line x1=\"{pl}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\" stroke=\"#94a3b8\" stroke-opacity=\"0.35\" stroke-dasharray=\"2,3\"/>",
            pl + cw
        );
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" fill=\"#475569\">{:.0}</text>",
            pl - 8.0,
            y + 4.0,
            q
        );
        q += 5.0;
    }

    // Boxplots + tooltips
    let mut mean_pts = String::with_capacity(rows.len() * 14);
    let tick_every = (rows.len() / 16).max(1);

    for (i, row) in rows.iter().enumerate() {
        let cx = pl + (i as f64 + 0.5) * step;
        let y_p10 = y_of(row.p10);
        let y_p90 = y_of(row.p90);
        let y_q25 = y_of(row.lower_quartile);
        let y_q75 = y_of(row.upper_quartile);
        let y_med = y_of(row.median);
        let y_mean = y_of(row.mean);

        let _ = write!(mean_pts, "{cx:.1},{y_mean:.1} ");

        // Whisker + IQR box + median
        let _ = write!(
            s,
            "<g><title>Pos {}: Mean {:.2}, Median {:.1}, IQR {:.1}-{:.1}, P10-P90 {:.1}-{:.1}</title>",
            row.base, row.mean, row.median, row.lower_quartile, row.upper_quartile, row.p10, row.p90
        );
        let _ = write!(
            s,
            "<line x1=\"{cx:.1}\" y1=\"{y_p90:.1}\" x2=\"{cx:.1}\" y2=\"{y_p10:.1}\" stroke=\"#334155\" stroke-width=\"1\"/>"
        );
        let bh = (y_q25 - y_q75).max(1.5);
        let _ = write!(
            s,
            "<rect x=\"{:.1}\" y=\"{y_q75:.1}\" width=\"{box_w:.1}\" height=\"{bh:.1}\" fill=\"#facc15\" stroke=\"#854d0e\" stroke-width=\"0.7\"/>",
            cx - box_w * 0.5
        );
        let _ = write!(
            s,
            "<line x1=\"{:.1}\" y1=\"{y_med:.1}\" x2=\"{:.1}\" y2=\"{y_med:.1}\" stroke=\"#dc2626\" stroke-width=\"1.6\"/></g>",
            cx - box_w * 0.5,
            cx + box_w * 0.5
        );

        if i == 0 || (i + 1) % tick_every == 0 || i + 1 == rows.len() {
            let _ = writeln!(
                s,
                "<text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#475569\">{}</text>",
                pt + ch + 16.0,
                row.base
            );
        }
    }

    // Blue mean quality curve
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#1d4ed8\" stroke-width=\"1.8\" points=\"{mean_pts}\"/>"
    );

    // Axis frame & labels
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Position in read (bp)</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    let _ = writeln!(
        s,
        "<text x=\"16\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\" transform=\"rotate(-90 16 {:.1})\">Phred Quality Score</text>",
        pt + ch * 0.5,
        pt + ch * 0.5
    );
    s.push_str("</svg>");
    s
}

fn svg_per_tile_quality(r: &FastqcReport) -> String {
    let tids = &r.per_tile_quality.tile_ids;
    let n_groups = r.per_tile_quality.base_labels.len().max(1);
    if tids.is_empty() {
        return String::new();
    }
    let w = 820.0f64;
    let row_h = (220.0 / tids.len() as f64).clamp(4.0, 18.0);
    let ch = row_h * tids.len() as f64;
    let (pl, pr, pt, pb) = (64.0, 20.0, 18.0, 38.0);
    let h = pt + ch + pb;
    let cw = w - pl - pr;
    let col_w = cw / n_groups as f64;

    let mut tile_to_row = std::collections::HashMap::with_capacity(tids.len());
    for (idx, &tid) in tids.iter().enumerate() {
        tile_to_row.insert(tid, idx);
    }

    let mut s = String::with_capacity(16 * 1024);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h:.1}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"10\">"
    );
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch:.1}\" fill=\"#e2e8f0\"/>"
    );

    for row in &r.per_tile_quality.rows {
        if let Some(&ri) = tile_to_row.get(&row.tile) {
            let x = pl + (row.group_idx as f64) * col_w;
            let y = pt + (ri as f64) * row_h;
            let color = tile_delta_color(row.delta);
            let _ = write!(
                s,
                "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{:.2}\" height=\"{row_h:.2}\" fill=\"{color}\"><title>Tile {} Pos {}: {:+.2}</title></rect>",
                col_w + 0.3,
                row.tile,
                row.base,
                row.delta
            );
        }
    }

    let label_step = (tids.len() / 12).max(1);
    for (idx, &tid) in tids.iter().enumerate() {
        if idx % label_step == 0 || idx + 1 == tids.len() {
            let y = pt + (idx as f64 + 0.7) * row_h;
            let _ = writeln!(
                s,
                "<text x=\"{:.1}\" y=\"{y:.1}\" text-anchor=\"end\" fill=\"#475569\">{tid}</text>",
                pl - 6.0
            );
        }
    }
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch:.1}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Position in read (bp)</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn tile_delta_color(delta: f64) -> &'static str {
    if delta <= -5.0 {
        "#b91c1c"
    } else if delta <= -2.0 {
        "#f97316"
    } else if delta <= -0.75 {
        "#fde047"
    } else if delta < 0.75 {
        "#bfdbfe"
    } else {
        "#2563eb"
    }
}

fn svg_per_seq_quality(r: &FastqcReport) -> String {
    let rows = &r.per_seq_quality.rows;
    if rows.is_empty() {
        return "<p class=\"note\">No sequence quality data.</p>".to_string();
    }
    let min_q = rows.first().unwrap().0.saturating_sub(2);
    let max_q = (rows.last().unwrap().0 + 2).max(min_q + 5);
    let max_c = rows.iter().map(|&(_, c)| c).max().unwrap_or(1).max(1) as f64;

    let w = 820.0;
    let h = 260.0;
    let (pl, pr, pt, pb) = (68.0, 20.0, 20.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;

    let x_of = |q: usize| pl + cw * ((q - min_q) as f64 / (max_q - min_q) as f64);
    let y_of = |c: u64| pt + ch * (1.0 - (c as f64 / max_c));

    let mut pts = String::new();
    for &(q, c) in rows {
        let _ = write!(pts, "{:.1},{:.1} ", x_of(q), y_of(c));
    }

    let mut s = String::with_capacity(4096);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    draw_y_grid_counts(&mut s, pl, pt, cw, ch, max_c);
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"2.2\" points=\"{pts}\"/>"
    );
    let step = ((max_q - min_q) / 10).max(1);
    let mut q = min_q;
    while q <= max_q {
        let x = x_of(q);
        let _ = writeln!(
            s,
            "<text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#475569\">{q}</text>",
            pt + ch + 16.0
        );
        q += step;
    }
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Mean Sequence Quality (Phred Score)</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn svg_per_base_content(r: &FastqcReport) -> String {
    let rows = &r.per_base_content.rows;
    if rows.is_empty() {
        return "<p class=\"note\">No base composition data.</p>".to_string();
    }
    let w = 820.0;
    let h = 280.0;
    let (pl, pr, pt, pb) = (54.0, 20.0, 28.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;
    let n = (rows.len().saturating_sub(1)).max(1) as f64;

    let x_of = |i: usize| pl + cw * (i as f64 / n);
    let y_of = |pct: f64| pt + ch * (1.0 - (pct / 100.0).clamp(0.0, 1.0));

    let mut pa = String::new();
    let mut pc = String::new();
    let mut pg = String::new();
    let mut pt_s = String::new();
    for (i, row) in rows.iter().enumerate() {
        let x = x_of(i);
        let _ = write!(pa, "{x:.1},{:.1} ", y_of(row.a_pct));
        let _ = write!(pc, "{x:.1},{:.1} ", y_of(row.c_pct));
        let _ = write!(pg, "{x:.1},{:.1} ", y_of(row.g_pct));
        let _ = write!(pt_s, "{x:.1},{:.1} ", y_of(row.t_pct));
    }

    let mut s = String::with_capacity(8192);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    draw_y_grid_pct(&mut s, pl, pt, cw, ch, 100.0, 20.0);
    let _ = writeln!(s, "<polyline fill=\"none\" stroke=\"#16a34a\" stroke-width=\"1.8\" points=\"{pa}\"/>");
    let _ = writeln!(s, "<polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"1.8\" points=\"{pc}\"/>");
    let _ = writeln!(s, "<polyline fill=\"none\" stroke=\"#0f172a\" stroke-width=\"1.8\" points=\"{pg}\"/>");
    let _ = writeln!(s, "<polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"1.8\" points=\"{pt_s}\"/>");
    let labels: Vec<&str> = rows.iter().map(|r| r.base.as_str()).collect();
    draw_x_labels(&mut s, pl, pt + ch + 16.0, cw, &labels);
    // Legend
    let _ = writeln!(
        s,
        "<g font-size=\"11\" font-weight=\"600\"><text x=\"{:.1}\" y=\"16\" fill=\"#16a34a\">%A</text><text x=\"{:.1}\" y=\"16\" fill=\"#2563eb\">%C</text><text x=\"{:.1}\" y=\"16\" fill=\"#0f172a\">%G</text><text x=\"{:.1}\" y=\"16\" fill=\"#dc2626\">%T</text></g>",
        pl + cw - 150.0,
        pl + cw - 115.0,
        pl + cw - 80.0,
        pl + cw - 45.0
    );
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Position in read (bp)</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn svg_per_seq_gc(r: &FastqcReport) -> String {
    let obs = &r.per_seq_gc.observed;
    let theo = &r.per_seq_gc.theoretical;
    let max_v = obs
        .iter()
        .copied()
        .chain(theo.iter().copied())
        .fold(1.0f64, f64::max);

    let w = 820.0;
    let h = 270.0;
    let (pl, pr, pt, pb) = (68.0, 20.0, 26.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;

    let x_of = |gc: usize| pl + cw * (gc as f64 / 100.0);
    let y_of = |v: f64| pt + ch * (1.0 - (v / max_v).clamp(0.0, 1.0));

    let mut obs_pts = String::new();
    let mut theo_pts = String::new();
    for gc in 0..=100 {
        let x = x_of(gc);
        let _ = write!(obs_pts, "{x:.1},{:.1} ", y_of(obs[gc]));
        let _ = write!(theo_pts, "{x:.1},{:.1} ", y_of(theo[gc]));
    }

    let mut s = String::with_capacity(6144);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    draw_y_grid_counts(&mut s, pl, pt, cw, ch, max_v);
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"1.8\" stroke-dasharray=\"5,3\" points=\"{theo_pts}\"/>"
    );
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"2.1\" points=\"{obs_pts}\"/>"
    );
    for gc in (0..=100).step_by(10) {
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#475569\">{gc}%</text>",
            x_of(gc),
            pt + ch + 16.0
        );
    }
    let _ = writeln!(
        s,
        "<g font-size=\"11\" font-weight=\"600\"><text x=\"{:.1}\" y=\"16\" fill=\"#dc2626\">&#9473; Observed GC</text><text x=\"{:.1}\" y=\"16\" fill=\"#2563eb\">&#9476; Theoretical Normal</text></g>",
        pl + cw - 240.0,
        pl + cw - 130.0
    );
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Mean GC Content (%)</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn svg_per_base_n(r: &FastqcReport) -> String {
    let rows = &r.per_base_n.rows;
    if rows.is_empty() {
        return "<p class=\"note\">No N content data.</p>".to_string();
    }
    let w = 820.0;
    let h = 230.0;
    let (pl, pr, pt, pb) = (54.0, 20.0, 20.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;
    let n = (rows.len().saturating_sub(1)).max(1) as f64;
    let max_y = rows
        .iter()
        .map(|r| r.n_pct)
        .fold(10.0f64, f64::max)
        .min(100.0)
        .max(10.0);

    let x_of = |i: usize| pl + cw * (i as f64 / n);
    let y_of = |p: f64| pt + ch * (1.0 - (p / max_y).clamp(0.0, 1.0));

    let mut pts = String::new();
    for (i, row) in rows.iter().enumerate() {
        let _ = write!(pts, "{:.1},{:.1} ", x_of(i), y_of(row.n_pct));
    }

    let mut s = String::with_capacity(4096);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    let y_step = if max_y <= 25.0 { 5.0 } else { 20.0 };
    draw_y_grid_pct(&mut s, pl, pt, cw, ch, max_y, y_step);
    let y5 = y_of(5.0);
    let _ = writeln!(
        s,
        "<line x1=\"{pl}\" y1=\"{y5:.1}\" x2=\"{:.1}\" y2=\"{y5:.1}\" stroke=\"#d97706\" stroke-dasharray=\"4,4\"/>",
        pl + cw
    );
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"2.0\" points=\"{pts}\"/>"
    );
    let labels: Vec<&str> = rows.iter().map(|r| r.base.as_str()).collect();
    draw_x_labels(&mut s, pl, pt + ch + 16.0, cw, &labels);
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Position in read (bp) &mdash; %N</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn svg_length_dist(r: &FastqcReport) -> String {
    let rows = &r.length_dist.rows;
    if rows.is_empty() {
        return "<p class=\"note\">No sequence length data.</p>".to_string();
    }
    let w = 820.0;
    let h = 240.0;
    let (pl, pr, pt, pb) = (68.0, 20.0, 20.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;
    let max_c = rows.iter().map(|(_, c)| *c).max().unwrap_or(1).max(1) as f64;

    let mut s = String::with_capacity(4096);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    draw_y_grid_counts(&mut s, pl, pt, cw, ch, max_c);

    let step = cw / (rows.len().max(1) as f64);
    let bar_w = (step * 0.72).clamp(2.0, 36.0);
    let tick_every = (rows.len() / 12).max(1);
    for (i, (len, cnt)) in rows.iter().enumerate() {
        let cx = pl + (i as f64 + 0.5) * step;
        let bh = ch * (*cnt as f64 / max_c);
        let y = pt + ch - bh;
        let _ = writeln!(
            s,
            "<rect x=\"{:.1}\" y=\"{y:.1}\" width=\"{bar_w:.1}\" height=\"{bh:.1}\" fill=\"#2563eb\" rx=\"1\"><title>Length {len} bp: {} reads</title></rect>",
            cx - bar_w * 0.5,
            format_commas(*cnt)
        );
        if i == 0 || i % tick_every == 0 || i + 1 == rows.len() {
            let _ = writeln!(
                s,
                "<text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#475569\">{len}</text>",
                pt + ch + 16.0
            );
        }
    }
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Sequence Length (bp)</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn svg_duplication(r: &FastqcReport) -> String {
    let bins = &r.duplication.bins;
    let w = 820.0;
    let h = 270.0;
    let (pl, pr, pt, pb) = (54.0, 20.0, 26.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;
    let n = (bins.len().saturating_sub(1)).max(1) as f64;

    let x_of = |i: usize| pl + cw * (i as f64 / n);
    let y_of = |p: f64| pt + ch * (1.0 - (p / 100.0).clamp(0.0, 1.0));

    let mut pts_tot = String::new();
    let mut pts_dedup = String::new();
    for (i, row) in bins.iter().enumerate() {
        let x = x_of(i);
        let _ = write!(pts_tot, "{x:.1},{:.1} ", y_of(row.pct_total));
        let _ = write!(pts_dedup, "{x:.1},{:.1} ", y_of(row.pct_dedup));
    }

    let mut s = String::with_capacity(4096);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    draw_y_grid_pct(&mut s, pl, pt, cw, ch, 100.0, 20.0);
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"2.2\" points=\"{pts_tot}\"/>"
    );
    let _ = writeln!(
        s,
        "<polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"2.2\" points=\"{pts_dedup}\"/>"
    );
    for (i, row) in bins.iter().enumerate() {
        let x = x_of(i);
        let _ = writeln!(
            s,
            "<text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#475569\">{}</text>",
            pt + ch + 16.0,
            html_escape(row.label)
        );
    }
    let _ = writeln!(
        s,
        "<g font-size=\"11\" font-weight=\"600\"><text x=\"{:.1}\" y=\"16\" fill=\"#2563eb\">&#9473; % Total sequences</text><text x=\"{:.1}\" y=\"16\" fill=\"#dc2626\">&#9473; % Deduplicated sequences</text></g>",
        pl + cw - 290.0,
        pl + cw - 155.0
    );
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Sequence Duplication Level</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn svg_adapter_content(r: &FastqcReport) -> String {
    let rows = &r.adapter_content.rows;
    if rows.is_empty() {
        return "<p class=\"note\">Reads shorter than 12 bp &mdash; no adapter 12-mer windows.</p>".to_string();
    }
    let colors = ["#dc2626", "#2563eb", "#16a34a", "#9333ea", "#ea580c", "#0f172a"];
    let w = 820.0;
    let h = 290.0;
    let (pl, pr, pt, pb) = (54.0, 20.0, 44.0, 44.0);
    let cw = w - pl - pr;
    let ch = h - pt - pb;
    let n = (rows.len().saturating_sub(1)).max(1) as f64;
    let max_y = r.adapter_content.max_pct.max(15.0).min(100.0);

    let x_of = |i: usize| pl + cw * (i as f64 / n);
    let y_of = |p: f64| pt + ch * (1.0 - (p / max_y).clamp(0.0, 1.0));

    let mut s = String::with_capacity(8192);
    let _ = writeln!(
        s,
        "<svg viewBox=\"0 0 {w} {h}\" xmlns=\"http://www.w3.org/2000/svg\" font-family=\"system-ui,sans-serif\" font-size=\"11\">"
    );
    let y_step = if max_y <= 25.0 { 5.0 } else { 20.0 };
    draw_y_grid_pct(&mut s, pl, pt, cw, ch, max_y, y_step);

    // WARN (5%) and FAIL (10%) reference thresholds.
    let y5 = y_of(5.0);
    let y10 = y_of(10.0);
    let _ = writeln!(
        s,
        "<line x1=\"{pl}\" y1=\"{y5:.1}\" x2=\"{:.1}\" y2=\"{y5:.1}\" stroke=\"#d97706\" stroke-dasharray=\"4,4\"/>",
        pl + cw
    );
    let _ = writeln!(
        s,
        "<line x1=\"{pl}\" y1=\"{y10:.1}\" x2=\"{:.1}\" y2=\"{y10:.1}\" stroke=\"#dc2626\" stroke-dasharray=\"4,4\"/>",
        pl + cw
    );

    for (a_idx, a) in ADAPTERS.iter().enumerate() {
        let mut pts = String::new();
        for (i, row) in rows.iter().enumerate() {
            let _ = write!(pts, "{:.1},{:.1} ", x_of(i), y_of(row.pcts[a_idx]));
        }
        let _ = writeln!(
            s,
            "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"1.9\" points=\"{pts}\"><title>{} ({})</title></polyline>",
            colors[a_idx],
            html_escape(a.name),
            a.seq
        );
        // Compact 2-row legend at top.
        let lx = pl + ((a_idx % 3) as f64) * 255.0;
        let ly = 14.0 + ((a_idx / 3) as f64) * 16.0;
        let _ = writeln!(
            s,
            "<text x=\"{lx:.1}\" y=\"{ly:.1}\" fill=\"{}\" font-size=\"10.5\" font-weight=\"600\">&#9473; {}</text>",
            colors[a_idx],
            html_escape(a.name)
        );
    }

    let labels: Vec<&str> = rows.iter().map(|r| r.position.as_str()).collect();
    draw_x_labels(&mut s, pl, pt + ch + 16.0, cw, &labels);
    let _ = writeln!(
        s,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{cw}\" height=\"{ch}\" fill=\"none\" stroke=\"#64748b\"/>"
    );
    let _ = writeln!(
        s,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" fill=\"#334155\" font-weight=\"600\">Position in read (bp) &mdash; Cumulative % Adapter</text>",
        pl + cw * 0.5,
        h - 8.0
    );
    s.push_str("</svg>");
    s
}

fn draw_y_grid_pct(s: &mut String, pl: f64, pt: f64, cw: f64, ch: f64, max_y: f64, step: f64) {
    let mut p = 0.0;
    while p <= max_y + 0.01 {
        let y = pt + ch * (1.0 - p / max_y);
        let _ = writeln!(
            s,
            "<line x1=\"{pl}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\" stroke=\"#cbd5e1\" stroke-dasharray=\"2,3\"/>",
            pl + cw
        );
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" fill=\"#475569\">{:.0}%</text>",
            pl - 8.0,
            y + 4.0,
            p
        );
        p += step;
    }
}

fn draw_y_grid_counts(s: &mut String, pl: f64, pt: f64, cw: f64, ch: f64, max_c: f64) {
    for i in 0..=4 {
        let frac = (i as f64) / 4.0;
        let y = pt + ch * (1.0 - frac);
        let val = max_c * frac;
        let label = if val >= 1_000_000.0 {
            format!("{:.1}M", val / 1e6)
        } else if val >= 1_000.0 {
            format!("{:.0}k", val / 1e3)
        } else {
            format!("{:.0}", val)
        };
        let _ = writeln!(
            s,
            "<line x1=\"{pl}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\" stroke=\"#cbd5e1\" stroke-dasharray=\"2,3\"/>",
            pl + cw
        );
        let _ = writeln!(
            s,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" fill=\"#475569\">{label}</text>",
            pl - 8.0,
            y + 4.0
        );
    }
}

fn draw_x_labels(s: &mut String, pl: f64, y: f64, cw: f64, labels: &[&str]) {
    let len = labels.len();
    if len == 0 {
        return;
    }
    let denom = (len.saturating_sub(1)).max(1) as f64;
    let step = (len / 12).max(1);
    let mut i = 0;
    while i < len {
        let x = pl + cw * (i as f64 / denom);
        let _ = writeln!(
            s,
            "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"middle\" fill=\"#475569\">{}</text>",
            labels[i]
        );
        i += step;
    }
    if (len - 1) % step != 0 {
        let x = pl + cw;
        let _ = writeln!(
            s,
            "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"middle\" fill=\"#475569\">{}</text>",
            labels[len - 1]
        );
    }
}
