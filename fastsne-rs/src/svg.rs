//! Standalone SVG scatter plot renderer colored by categorical labels or continuous GC%.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::Path;

use crate::features::ItemMeta;
use crate::gzip::open_maybe_gz;

const CATEGORICAL_PALETTE: &[&str] = &[
    "#1f78b4", "#e31a1c", "#33a02c", "#ff7f00", "#6a3d9a", "#00bfc4", "#d01c8b", "#e6ab02",
    "#b15928", "#01665e", "#7b3294", "#a6d854", "#08306b", "#fb9a99", "#41b6c4", "#8c510a",
    "#386cb0", "#006d2c", "#f781bf", "#999999",
];

/// Loads an optional label mapping (`id` or `contig_id` -> label) from a TSV file.
///
/// Accepts headerless 2-column `id\tlabel` files as well as headed TSVs (e.g. `contig_id` +
/// `ref_genome`, `species`, `label`, or `bin`).
pub fn load_labels_tsv<P: AsRef<Path>>(path: P) -> Result<HashMap<String, String>, String> {
    let reader = open_maybe_gz(path.as_ref())
        .map_err(|e| format!("failed to open labels '{}': {e}", path.as_ref().display()))?;
    let mut lines = reader.lines();
    let Some(first_res) = lines.next() else {
        return Ok(HashMap::new());
    };
    let first = first_res.map_err(|e| format!("labels read error: {e}"))?;
    let header: Vec<&str> = first.trim_end_matches(['\r', '\n']).split('\t').collect();
    if header.len() < 2 {
        return Err("labels TSV requires at least 2 tab-separated columns".into());
    }

    let mut id_col = 0usize;
    let mut label_col = 1usize;
    let mut has_header = false;

    for (i, h) in header.iter().enumerate() {
        let lower = h.trim().to_ascii_lowercase();
        if matches!(lower.as_str(), "id" | "contig_id" | "contigname" | "seqid") {
            id_col = i;
            has_header = true;
        }
    }
    for pref in ["species", "ref_genome", "label", "taxon", "bin", "h14_bin", "cluster"] {
        if let Some(pos) = header
            .iter()
            .position(|h| h.trim().eq_ignore_ascii_case(pref))
        {
            label_col = pos;
            has_header = true;
            break;
        }
    }

    let mut map = HashMap::new();
    if !has_header {
        map.insert(header[0].trim().to_string(), header[1].trim().to_string());
    }

    for line_res in lines {
        let line = line_res.map_err(|e| format!("labels read error: {e}"))?;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if let (Some(k), Some(v)) = (cols.get(id_col), cols.get(label_col)) {
            let kt = k.trim();
            let vt = v.trim();
            if !kt.is_empty() && !vt.is_empty() {
                map.insert(kt.to_string(), vt.to_string());
            }
        }
    }
    Ok(map)
}

/// Writes a standalone vector SVG scatter plot of 2D embedding coordinates.
pub fn write_scatter_svg<P: AsRef<Path>>(
    path: P,
    items: &[ItemMeta],
    coords: &[[f64; 2]],
    labels: Option<&HashMap<String, String>>,
    title: &str,
) -> io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);

    let width = 1040.0f64;
    let height = 740.0f64;
    let pad_left = 68.0f64;
    let pad_top = 56.0f64;
    let pad_bottom = 54.0f64;
    let legend_w = 240.0f64;
    let plot_w = width - pad_left - legend_w - 20.0;
    let plot_h = height - pad_top - pad_bottom;

    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for xy in coords {
        if xy[0] < min_x {
            min_x = xy[0];
        }
        if xy[0] > max_x {
            max_x = xy[0];
        }
        if xy[1] < min_y {
            min_y = xy[1];
        }
        if xy[1] > max_y {
            max_y = xy[1];
        }
    }
    if !min_x.is_finite() {
        min_x = -1.0;
        max_x = 1.0;
        min_y = -1.0;
        max_y = 1.0;
    }
    let dx = (max_x - min_x).max(1e-6);
    let dy = (max_y - min_y).max(1e-6);
    min_x -= 0.05 * dx;
    max_x += 0.05 * dx;
    min_y -= 0.05 * dy;
    max_y += 0.05 * dy;

    let map_x = |x: f64| pad_left + ((x - min_x) / (max_x - min_x)) * plot_w;
    let map_y = |y: f64| pad_top + (1.0 - (y - min_y) / (max_y - min_y)) * plot_h;

    writeln!(
        w,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\">"
    )?;
    writeln!(w, "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>")?;
    writeln!(
        w,
        "<text x=\"{:.1}\" y=\"32\" font-family=\"sans-serif\" font-size=\"17\" font-weight=\"bold\" fill=\"#1a1a1a\">{}</text>",
        pad_left,
        xml_escape(title)
    )?;
    writeln!(
        w,
        "<rect x=\"{pad_left:.1}\" y=\"{pad_top:.1}\" width=\"{plot_w:.1}\" height=\"{plot_h:.1}\" fill=\"#fafafa\" stroke=\"#cccccc\" stroke-width=\"1\"/>"
    )?;

    // Axis labels
    writeln!(
        w,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#444444\">Dim 1</text>",
        pad_left + plot_w * 0.5,
        height - 16.0
    )?;
    writeln!(
        w,
        "<text x=\"20\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#444444\" transform=\"rotate(-90 20 {:.1})\">Dim 2</text>",
        pad_top + plot_h * 0.5,
        pad_top + plot_h * 0.5
    )?;

    // Build categorical legend order if labels are supplied.
    let mut cat_counts: HashMap<String, usize> = HashMap::new();
    if let Some(lmap) = labels {
        for item in items {
            let lbl = lmap
                .get(&item.id)
                .or_else(|| lmap.get(&item.contig_id))
                .map(|s| s.as_str())
                .unwrap_or("unlabeled");
            *cat_counts.entry(lbl.to_string()).or_insert(0) += 1;
        }
    }
    let mut cat_order: Vec<(String, usize)> = cat_counts.into_iter().collect();
    cat_order.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut cat_color: HashMap<String, &str> = HashMap::new();
    for (idx, (name, _)) in cat_order.iter().enumerate() {
        let color = if name == "unmapped" || name == "unlabeled" {
            "#bdbdbd"
        } else {
            CATEGORICAL_PALETTE[idx % CATEGORICAL_PALETTE.len()]
        };
        cat_color.insert(name.clone(), color);
    }

    let base_r = if items.len() > 5000 { 2.0 } else { 3.2 };
    let opacity = if items.len() > 5000 { 0.65 } else { 0.82 };

    writeln!(w, "<g fill-opacity=\"{opacity:.2}\" stroke=\"none\">")?;
    for (item, xy) in items.iter().zip(coords.iter()) {
        let sx = map_x(xy[0]);
        let sy = map_y(xy[1]);
        let r = if item.length_bp > 0 && items.len() <= 2000 {
            let log_scale = ((item.length_bp.max(2500) as f64) / 2500.0).log10();
            (base_r + 1.8 * log_scale).min(9.5)
        } else {
            base_r
        };
        let color_str: String = if let Some(lmap) = labels {
            let lbl = lmap
                .get(&item.id)
                .or_else(|| lmap.get(&item.contig_id))
                .map(|s| s.as_str())
                .unwrap_or("unlabeled");
            cat_color.get(lbl).copied().unwrap_or("#777777").to_string()
        } else {
            gc_to_hex(item.gc)
        };
        writeln!(
            w,
            "<circle cx=\"{sx:.2}\" cy=\"{sy:.2}\" r=\"{r:.2}\" fill=\"{color_str}\"/>"
        )?;
    }
    writeln!(w, "</g>")?;

    // Legend panel
    let lx = pad_left + plot_w + 20.0;
    let mut ly = pad_top + 14.0;
    if labels.is_some() {
        writeln!(
            w,
            "<text x=\"{lx:.1}\" y=\"{ly:.1}\" font-family=\"sans-serif\" font-size=\"12\" font-weight=\"bold\" fill=\"#222222\">Labels (n={})</text>",
            items.len()
        )?;
        ly += 18.0;
        for (name, count) in cat_order.iter().take(26) {
            let col = cat_color.get(name).copied().unwrap_or("#777777");
            writeln!(
                w,
                "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"4.5\" fill=\"{col}\"/>",
                lx + 5.0,
                ly - 4.0
            )?;
            let short = if name.len() > 24 {
                format!("{}...", &name[..21])
            } else {
                name.clone()
            };
            writeln!(
                w,
                "<text x=\"{:.1}\" y=\"{ly:.1}\" font-family=\"sans-serif\" font-size=\"10.5\" fill=\"#333333\">{} ({count})</text>",
                lx + 15.0,
                xml_escape(&short)
            )?;
            ly += 18.0;
        }
    } else {
        writeln!(
            w,
            "<text x=\"{lx:.1}\" y=\"{ly:.1}\" font-family=\"sans-serif\" font-size=\"12\" font-weight=\"bold\" fill=\"#222222\">GC fraction (n={})</text>",
            items.len()
        )?;
        ly += 16.0;
        for step in 0..=10 {
            let gc = 0.20 + 0.06 * (step as f64);
            let col = gc_to_hex(gc);
            writeln!(
                w,
                "<rect x=\"{lx:.1}\" y=\"{ly:.1}\" width=\"18\" height=\"14\" fill=\"{col}\"/>"
            )?;
            writeln!(
                w,
                "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"10.5\" fill=\"#333333\">{:.0}%</text>",
                lx + 24.0,
                ly + 11.0,
                gc * 100.0
            )?;
            ly += 16.0;
        }
    }

    writeln!(w, "</svg>")?;
    w.flush()
}

/// Maps GC fraction in `[0.20, 0.80]` to a high-contrast viridis-inspired RGB hex color.
fn gc_to_hex(gc: f64) -> String {
    let t = ((gc - 0.20) / 0.60).clamp(0.0, 1.0);
    // 5-stop viridis ramp
    const STOPS: [(f64, [f64; 3]); 5] = [
        (0.00, [68.0, 1.0, 84.0]),
        (0.25, [59.0, 82.0, 139.0]),
        (0.50, [33.0, 145.0, 140.0]),
        (0.75, [94.0, 201.0, 98.0]),
        (1.00, [253.0, 231.0, 37.0]),
    ];
    let mut rgb = STOPS[4].1;
    for w in STOPS.windows(2) {
        if t >= w[0].0 && t <= w[1].0 {
            let f = (t - w[0].0) / (w[1].0 - w[0].0);
            rgb = [
                w[0].1[0] + f * (w[1].1[0] - w[0].1[0]),
                w[0].1[1] + f * (w[1].1[1] - w[0].1[1]),
                w[0].1[2] + f * (w[1].1[2] - w[0].1[2]),
            ];
            break;
        }
    }
    format!(
        "#{:02x}{:02x}{:02x}",
        rgb[0].round() as u8,
        rgb[1].round() as u8,
        rgb[2].round() as u8
    )
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
    out
}
