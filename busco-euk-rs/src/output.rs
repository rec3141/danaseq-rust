//! Output writers for `busco_euk_summary.tsv`, `full_table.tsv`, `summary.json`,
//! and standalone publication-grade inline SVG BUSCO stacked horizontal bar charts.

use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::assess::AssessmentResult;
use crate::odb::EukOdb;

/// Writes `busco_euk_summary.tsv` with the exact 14-column header.
pub fn write_summary_tsv(path: &Path, results: &[AssessmentResult]) -> io::Result<()> {
    ensure_parent(path)?;
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "Name\tDomain_Call\tCompleteness\tSingle_Copy\tDuplicated\tEst_Contamination\tFragmented\tMissing\tN_Markers\tGenome_Size\tGC\tContig_N50\tDiploid_Flag\tBUSCO_Notation"
    )?;
    for r in results {
        writeln!(
            w,
            "{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}\t{:.4}\t{}\t{}\t{}",
            r.name,
            r.domain_call,
            r.completeness_pct,
            r.single_copy_pct,
            r.duplicated_pct,
            r.est_contamination_pct,
            r.fragmented_pct,
            r.missing_pct,
            r.n_markers,
            r.stats.total_bp,
            r.stats.gc_fraction,
            r.stats.n50,
            r.diploid_flag,
            r.busco_notation
        )?;
    }
    w.flush()
}

/// Writes exact BUSCO-style `full_table.tsv` for one or more assessed samples.
pub fn write_full_table_tsv(path: &Path, results: &[AssessmentResult], odb: &EukOdb) -> io::Result<()> {
    ensure_parent(path)?;
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "# busco-euk-rs v0.1.0 | ODB: {} (n={})",
        odb.name,
        odb.markers.len()
    )?;
    writeln!(
        w,
        "# Sample\tBusco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\tCopy_Type\tPair_AA_Identity\tCategory\tDescription"
    )?;
    for res in results {
        for row in &res.rows {
            let pair_str = match row.pair_aa_identity {
                Some(v) => format!("{:.4}", v),
                None => "-".to_string(),
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.3}\t{}\t{}\t{}\t{}",
                res.name,
                row.marker_id,
                row.status.as_busco_str(),
                row.seq_id,
                row.gene_start,
                row.gene_end,
                row.strand,
                row.bitscore,
                row.aligned_len,
                row.identity,
                row.copy_class.as_str(),
                pair_str,
                row.category,
                row.description
            )?;
        }
    }
    w.flush()
}

/// Writes structured `summary.json` (zero-dependency deterministic JSON serializer).
pub fn write_summary_json(path: &Path, results: &[AssessmentResult], odb: &EukOdb) -> io::Result<()> {
    ensure_parent(path)?;
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"tool\": \"busco-euk-rs\",")?;
    writeln!(w, "  \"version\": \"0.1.0\",")?;
    writeln!(w, "  \"odb\": {{")?;
    writeln!(w, "    \"name\": \"{}\",", json_escape(&odb.name))?;
    writeln!(w, "    \"version\": \"{}\",", json_escape(&odb.version))?;
    writeln!(w, "    \"n_markers\": {}", odb.markers.len())?;
    writeln!(w, "  }},")?;
    writeln!(w, "  \"samples\": [")?;
    for (idx, r) in results.iter().enumerate() {
        let comma = if idx + 1 < results.len() { "," } else { "" };
        writeln!(w, "    {{")?;
        writeln!(w, "      \"name\": \"{}\",", json_escape(&r.name))?;
        writeln!(w, "      \"mode\": \"{}\",", json_escape(&r.mode))?;
        writeln!(w, "      \"domain_call\": \"{}\",", json_escape(&r.domain_call))?;
        writeln!(w, "      \"busco_notation\": \"{}\",", json_escape(&r.busco_notation))?;
        writeln!(w, "      \"n_markers\": {},", r.n_markers)?;
        writeln!(w, "      \"complete\": {},", r.n_complete)?;
        writeln!(w, "      \"single_copy\": {},", r.n_single)?;
        writeln!(w, "      \"duplicated\": {},", r.n_duplicated)?;
        writeln!(w, "      \"fragmented\": {},", r.n_fragmented)?;
        writeln!(w, "      \"missing\": {},", r.n_missing)?;
        writeln!(w, "      \"completeness_pct\": {:.2},", r.completeness_pct)?;
        writeln!(w, "      \"single_copy_pct\": {:.2},", r.single_copy_pct)?;
        writeln!(w, "      \"duplicated_pct\": {:.2},", r.duplicated_pct)?;
        writeln!(w, "      \"est_contamination_pct\": {:.2},", r.est_contamination_pct)?;
        writeln!(w, "      \"fragmented_pct\": {:.2},", r.fragmented_pct)?;
        writeln!(w, "      \"missing_pct\": {:.2},", r.missing_pct)?;
        writeln!(w, "      \"genome_size\": {},", r.stats.total_bp)?;
        writeln!(w, "      \"n_seqs\": {},", r.stats.n_seqs)?;
        writeln!(w, "      \"gc\": {:.4},", r.stats.gc_fraction)?;
        writeln!(w, "      \"contig_n50\": {},", r.stats.n50)?;
        writeln!(w, "      \"diploid_flag\": \"{}\",", json_escape(&r.diploid_flag))?;
        writeln!(w, "      \"ploidy_diagnostics\": {{")?;
        writeln!(w, "        \"n_dup_markers\": {},", r.ploidy.n_dup_markers)?;
        writeln!(w, "        \"n_extra_copies\": {},", r.ploidy.n_extra_copies)?;
        writeln!(w, "        \"n_allelic_copies\": {},", r.ploidy.n_allelic_copies)?;
        writeln!(w, "        \"n_divergent_copies\": {},", r.ploidy.n_divergent_copies)?;
        writeln!(w, "        \"median_dup_aa_identity\": {:.4},", r.ploidy.median_dup_aa_identity)?;
        writeln!(w, "        \"mean_dup_gc_diff\": {:.4},", r.ploidy.mean_dup_gc_diff)?;
        writeln!(w, "        \"mean_dup_tnf_cos\": {:.4}", r.ploidy.mean_dup_tnf_cos)?;
        writeln!(w, "      }},")?;
        writeln!(w, "      \"wall_sec\": {:.4}", r.wall_sec)?;
        writeln!(w, "    }}{}", comma)?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}

/// Renders a standalone inline SVG stacked horizontal BUSCO bar chart.
pub fn render_busco_svg(results: &[AssessmentResult], odb_name: &str) -> String {
    let n_rows = results.len().max(1);
    let label_w = 220.0_f64;
    let bar_w = 460.0_f64;
    let right_pad = 300.0_f64;
    let total_w = label_w + bar_w + right_pad;
    let row_h = 34.0_f64;
    let header_h = 84.0_f64;
    let footer_h = 46.0_f64;
    let total_h = header_h + (n_rows as f64) * row_h + footer_h;

    let mut s = String::with_capacity(4096 + results.len() * 512);
    s.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">\n",
        total_w, total_h, total_w, total_h
    ));
    s.push_str("  <style>\n");
    s.push_str("    .title { font: 700 16px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; fill: #1e293b; }\n");
    s.push_str("    .sub { font: 400 11px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; fill: #475569; }\n");
    s.push_str("    .lbl { font: 600 12px 'SFMono-Regular', Consolas, monospace; fill: #1e293b; }\n");
    s.push_str("    .note { font: 400 11px 'SFMono-Regular', Consolas, monospace; fill: #334155; }\n");
    s.push_str("    .axis { font: 400 10px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; fill: #64748b; }\n");
    s.push_str("  </style>\n");
    s.push_str(&format!(
        "  <rect width=\"{:.0}\" height=\"{:.0}\" fill=\"#ffffff\" rx=\"6\"/>\n",
        total_w, total_h
    ));
    s.push_str(&format!(
        "  <text x=\"20\" y=\"28\" class=\"title\">BUSCO-Euk Assessment Summary ({})</text>\n",
        xml_escape(odb_name)
    ));

    // Legend
    let legend = [
        ("#56B4E9", "Complete (S)"),
        ("#3492C7", "Complete (D)"),
        ("#F0E442", "Fragmented (F)"),
        ("#F04442", "Missing (M)"),
    ];
    let mut lx = 20.0_f64;
    for (color, text) in legend {
        s.push_str(&format!(
            "  <rect x=\"{:.1}\" y=\"44\" width=\"12\" height=\"12\" rx=\"2\" fill=\"{}\"/>\n",
            lx, color
        ));
        s.push_str(&format!(
            "  <text x=\"{:.1}\" y=\"54\" class=\"sub\">{}</text>\n",
            lx + 16.0,
            text
        ));
        lx += 118.0;
    }

    // Vertical grid lines at 0%, 25%, 50%, 75%, 100%
    let chart_top = header_h - 6.0;
    let chart_bot = header_h + (n_rows as f64) * row_h + 2.0;
    for pct in [0, 25, 50, 75, 100] {
        let x = label_w + bar_w * (pct as f64) / 100.0;
        s.push_str(&format!(
            "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>\n",
            x, chart_top, x, chart_bot
        ));
        s.push_str(&format!(
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" class=\"axis\">{}%</text>\n",
            x,
            chart_bot + 16.0,
            pct
        ));
    }

    // Stacked horizontal bars per sample
    for (idx, r) in results.iter().enumerate() {
        let y = header_h + (idx as f64) * row_h;
        let bar_h = 20.0_f64;
        let by = y + 4.0;

        let display_name = if r.name.len() > 26 {
            format!("{}...", &r.name[..23])
        } else {
            r.name.clone()
        };
        s.push_str(&format!(
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" class=\"lbl\">{}</text>\n",
            label_w - 10.0,
            by + 14.0,
            xml_escape(&display_name)
        ));

        let w_s = (bar_w * r.single_copy_pct / 100.0).clamp(0.0, bar_w);
        let w_d = (bar_w * r.duplicated_pct / 100.0).clamp(0.0, bar_w - w_s);
        let w_f = (bar_w * r.fragmented_pct / 100.0).clamp(0.0, bar_w - w_s - w_d);
        let w_m = (bar_w - w_s - w_d - w_f).max(0.0);

        let mut x = label_w;
        for (w, color) in [
            (w_s, "#56B4E9"),
            (w_d, "#3492C7"),
            (w_f, "#F0E442"),
            (w_m, "#F04442"),
        ] {
            if w > 0.2 {
                s.push_str(&format!(
                    "  <rect x=\"{:.2}\" y=\"{:.1}\" width=\"{:.2}\" height=\"{:.1}\" fill=\"{}\"/>\n",
                    x, by, w, bar_h, color
                ));
                x += w;
            }
        }

        // Right-side notation + contamination & ploidy tag
        s.push_str(&format!(
            "  <text x=\"{:.1}\" y=\"{:.1}\" class=\"note\">{} | contam:{:.1}% [{}]</text>\n",
            label_w + bar_w + 10.0,
            by + 14.0,
            xml_escape(&r.busco_notation),
            r.est_contamination_pct,
            xml_escape(&r.diploid_flag)
        ));
    }

    s.push_str("</svg>\n");
    s
}

/// Writes the SVG chart to disk.
pub fn write_busco_svg(path: &Path, results: &[AssessmentResult], odb_name: &str) -> io::Result<()> {
    ensure_parent(path)?;
    let svg = render_busco_svg(results, odb_name);
    fs::write(path, svg)
}

fn ensure_parent(path: &Path) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
