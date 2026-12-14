//! Standalone zero-external-URL inline SVG renderers for rarefaction curves and PCoA ordinations.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::Path;

use crate::io::open_writer;
use crate::pcoa::PcoaResult;
use crate::rarefy::RarefactionCurve;

/// Colorblind-safe palette (Okabe-Ito extended with Tableau muted accents).
const PALETTE: [&str; 12] = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#8C564B", "#7F7F7F",
    "#BCBD22", "#17BECF", "#9467BD", "#2CA02C",
];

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

/// Generate nice human-readable tick positions spanning `[min_v, max_v]`.
fn nice_ticks(min_v: f64, max_v: f64, target_count: usize) -> Vec<f64> {
    if !min_v.is_finite() || !max_v.is_finite() || max_v <= min_v {
        return vec![min_v];
    }
    let range = max_v - min_v;
    let rough = range / (target_count.max(2) as f64);
    let exp10 = 10.0_f64.powf(rough.log10().floor());
    let frac = rough / exp10;
    let step = if frac <= 1.5 {
        1.0 * exp10
    } else if frac <= 3.0 {
        2.0 * exp10
    } else if frac <= 7.0 {
        5.0 * exp10
    } else {
        10.0 * exp10
    };
    let start = (min_v / step).ceil() * step;
    let mut ticks = Vec::new();
    let mut v = start;
    let mut guard = 0;
    while v <= max_v + step * 1e-6 && guard < 30 {
        let clean = if v.abs() < step * 1e-9 { 0.0 } else { v };
        ticks.push(clean);
        v += step;
        guard += 1;
    }
    if ticks.is_empty() {
        ticks.push(min_v);
        ticks.push(max_v);
    }
    ticks
}

fn format_tick(v: f64) -> String {
    let av = v.abs();
    if av == 0.0 {
        "0".to_string()
    } else if av >= 1_000_000.0 {
        format!("{:.1}M", v / 1_000_000.0)
    } else if av >= 10_000.0 {
        format!("{:.0}k", v / 1_000.0)
    } else if (v - v.round()).abs() < 1e-6 {
        format!("{}", v.round() as i64)
    } else if av >= 10.0 {
        format!("{:.1}", v)
    } else {
        format!("{:.2}", v)
    }
}

/// Render standalone inline SVG of exact Hurlbert (1971) rarefaction curves.
pub fn render_rarefaction_svg(
    curves: &[RarefactionCurve],
    target_depth: Option<u64>,
    title: &str,
) -> String {
    let width = 880.0_f64;
    let height = 540.0_f64;
    let ml = 76.0_f64;
    let mr = 200.0_f64;
    let mt = 52.0_f64;
    let mb = 64.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let mut max_x = 1.0_f64;
    let mut max_y = 1.0_f64;
    for c in curves {
        for &(d, e) in &c.points {
            if (d as f64) > max_x {
                max_x = d as f64;
            }
            if e > max_y {
                max_y = e;
            }
        }
    }
    if let Some(td) = target_depth {
        if (td as f64) > max_x {
            max_x = td as f64;
        }
    }
    max_x *= 1.04;
    max_y *= 1.08;

    let sx = |x: f64| -> f64 { ml + (x / max_x) * pw };
    let sy = |y: f64| -> f64 { mt + ph - (y / max_y) * ph };

    let mut out = String::with_capacity(8192);
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" width=\"{w}\" height=\"{h}\" role=\"img\">\n",
        w = width as u32,
        h = height as u32
    ));
    out.push_str("<style>text{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;fill:#1f2937;}</style>\n");
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{}\" height=\"{}\" fill=\"#ffffff\"/>\n",
        width as u32, height as u32
    ));
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"30\" text-anchor=\"middle\" font-size=\"16\" font-weight=\"600\">{}</text>\n",
        ml + pw * 0.5,
        xml_escape(title)
    ));

    // Plot frame and gridlines.
    out.push_str(&format!(
        "<rect x=\"{ml:.1}\" y=\"{mt:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#fafafa\" stroke=\"#d1d5db\" stroke-width=\"1\"/>\n"
    ));

    for tx in nice_ticks(0.0, max_x, 6) {
        let px = sx(tx);
        out.push_str(&format!(
            "<line x1=\"{px:.2}\" y1=\"{mt:.1}\" x2=\"{px:.2}\" y2=\"{:.1}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>\n",
            mt + ph
        ));
        out.push_str(&format!(
            "<text x=\"{px:.2}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"11\">{}</text>\n",
            mt + ph + 18.0,
            format_tick(tx)
        ));
    }
    for ty in nice_ticks(0.0, max_y, 6) {
        let py = sy(ty);
        out.push_str(&format!(
            "<line x1=\"{ml:.1}\" y1=\"{py:.2}\" x2=\"{:.1}\" y2=\"{py:.2}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>\n",
            ml + pw
        ));
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.2}\" text-anchor=\"end\" font-size=\"11\">{}</text>\n",
            ml - 8.0,
            py + 4.0,
            format_tick(ty)
        ));
    }

    // Optional target rarefaction depth line.
    if let Some(td) = target_depth {
        if td > 0 {
            let px = sx(td as f64);
            out.push_str(&format!(
                "<line x1=\"{px:.2}\" y1=\"{mt:.1}\" x2=\"{px:.2}\" y2=\"{:.1}\" stroke=\"#dc2626\" stroke-width=\"1.5\" stroke-dasharray=\"5,4\"/>\n",
                mt + ph
            ));
            out.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.1}\" font-size=\"10.5\" fill=\"#b91c1c\">depth={td}</text>\n",
                px + 4.0,
                mt + 14.0
            ));
        }
    }

    // Curves.
    for (idx, curve) in curves.iter().enumerate() {
        let color = PALETTE[idx % PALETTE.len()];
        if curve.points.is_empty() {
            continue;
        }
        let mut pts_str = String::new();
        for (k, &(d, e)) in curve.points.iter().enumerate() {
            if k > 0 {
                pts_str.push(' ');
            }
            pts_str.push_str(&format!("{:.2},{:.2}", sx(d as f64), sy(e)));
        }
        out.push_str(&format!(
            "<polyline fill=\"none\" stroke=\"{color}\" stroke-width=\"2\" stroke-opacity=\"0.88\" points=\"{pts_str}\"><title>{}: N={}, S_obs={}</title></polyline>\n",
            xml_escape(&curve.sample),
            curve.total_counts,
            curve.observed_richness
        ));
    }

    // Axis titles.
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"13\" font-weight=\"500\">Subsample Depth (N)</text>\n",
        ml + pw * 0.5,
        height - 16.0
    ));
    out.push_str(&format!(
        "<text x=\"22\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"13\" font-weight=\"500\" transform=\"rotate(-90 22 {:.1})\">Expected Richness E[S_n]</text>\n",
        mt + ph * 0.5,
        mt + ph * 0.5
    ));

    // Legend (capped at 22 rows for readability).
    let lx = ml + pw + 16.0;
    let max_legend = 22usize;
    for (idx, curve) in curves.iter().take(max_legend).enumerate() {
        let color = PALETTE[idx % PALETTE.len()];
        let ly = mt + 14.0 + (idx as f64) * 18.0;
        let label = if curve.sample.len() > 22 {
            format!("{}...", &curve.sample[..19])
        } else {
            curve.sample.clone()
        };
        out.push_str(&format!(
            "<line x1=\"{lx:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{color}\" stroke-width=\"2.5\"/>\n",
            ly - 4.0,
            lx + 16.0,
            ly - 4.0
        ));
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{ly:.1}\" font-size=\"11\">{}</text>\n",
            lx + 22.0,
            xml_escape(&label)
        ));
    }
    if curves.len() > max_legend {
        let ly = mt + 14.0 + (max_legend as f64) * 18.0;
        out.push_str(&format!(
            "<text x=\"{lx:.1}\" y=\"{ly:.1}\" font-size=\"10.5\" fill=\"#6b7280\">+{} more samples</text>\n",
            curves.len() - max_legend
        ));
    }

    out.push_str("</svg>\n");
    out
}

/// Write rarefaction curves SVG to `path`.
pub fn write_rarefaction_svg<P: AsRef<Path>>(
    path: P,
    curves: &[RarefactionCurve],
    target_depth: Option<u64>,
    title: &str,
) -> io::Result<()> {
    let svg = render_rarefaction_svg(curves, target_depth, title);
    let mut w = open_writer(path)?;
    w.write_all(svg.as_bytes())?;
    w.flush()
}

/// Compute 95% confidence ellipse parameters `(cx, cy, rx, ry, angle_deg)` for a 2D point cloud.
/// Returns `None` when fewer than 3 points or degenerate covariance.
fn confidence_ellipse_95(pts: &[(f64, f64)]) -> Option<(f64, f64, f64, f64, f64)> {
    let n = pts.len();
    if n < 3 {
        return None;
    }
    let nf = n as f64;
    let cx = pts.iter().map(|p| p.0).sum::<f64>() / nf;
    let cy = pts.iter().map(|p| p.1).sum::<f64>() / nf;
    let mut sxx = 0.0_f64;
    let mut syy = 0.0_f64;
    let mut sxy = 0.0_f64;
    for &(x, y) in pts {
        let dx = x - cx;
        let dy = y - cy;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let inv = 1.0 / ((n - 1) as f64);
    sxx *= inv;
    syy *= inv;
    sxy *= inv;

    // Exact 2x2 symmetric eigenvalues.
    let tr = sxx + syy;
    let diff = sxx - syy;
    let disc = (diff * diff + 4.0 * sxy * sxy).sqrt();
    let lam1 = (0.5 * (tr + disc)).max(0.0);
    let lam2 = (0.5 * (tr - disc)).max(0.0);
    if lam1 <= 1e-18 {
        return None;
    }
    // chi2(df=2, 0.95) = 5.991464547107979
    let scale = 5.991464547107979_f64.sqrt();
    let rx = scale * lam1.sqrt();
    let ry = scale * lam2.sqrt();
    let angle_rad = if sxy.abs() > 1e-18 {
        (lam1 - sxx).atan2(sxy)
    } else if sxx >= syy {
        0.0
    } else {
        std::f64::consts::FRAC_PI_2
    };
    Some((cx, cy, rx, ry, angle_rad.to_degrees()))
}

/// Render standalone inline SVG PCoA scatter plot colored by metadata group with 95% ellipses,
/// group centroids, optional biplot taxon vectors, and zero external URLs.
pub fn render_pcoa_svg(
    pcoa: &PcoaResult,
    group_labels: Option<&[String]>,
    title: &str,
) -> String {
    let width = 880.0_f64;
    let height = 620.0_f64;
    let ml = 76.0_f64;
    let mr = 190.0_f64;
    let mt = 54.0_f64;
    let mb = 64.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let n = pcoa.samples.len();
    let mut xs = Vec::with_capacity(n);
    let mut ys = Vec::with_capacity(n);
    for i in 0..n {
        let x = if pcoa.n_axes >= 1 {
            pcoa.coords[i * pcoa.n_axes]
        } else {
            0.0
        };
        let y = if pcoa.n_axes >= 2 {
            pcoa.coords[i * pcoa.n_axes + 1]
        } else {
            0.0
        };
        xs.push(x);
        ys.push(y);
    }

    // Group assignments in deterministic sorted order.
    let mut group_points: BTreeMap<String, Vec<(f64, f64)>> = BTreeMap::new();
    let sample_groups: Vec<String> = match group_labels {
        Some(gl) if gl.len() == n => gl.to_vec(),
        _ => vec!["All samples".to_string(); n],
    };
    for i in 0..n {
        group_points
            .entry(sample_groups[i].clone())
            .or_default()
            .push((xs[i], ys[i]));
    }
    let group_names: Vec<String> = group_points.keys().cloned().collect();
    let mut group_color: BTreeMap<String, &'static str> = BTreeMap::new();
    for (idx, name) in group_names.iter().enumerate() {
        group_color.insert(name.clone(), PALETTE[idx % PALETTE.len()]);
    }

    // Compute view bounds including ellipse extent.
    let mut min_x = xs.iter().copied().fold(f64::INFINITY, f64::min);
    let mut max_x = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut min_y = ys.iter().copied().fold(f64::INFINITY, f64::min);
    let mut max_y = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !min_x.is_finite() || !max_x.is_finite() {
        min_x = -1.0;
        max_x = 1.0;
    }
    if !min_y.is_finite() || !max_y.is_finite() {
        min_y = -1.0;
        max_y = 1.0;
    }

    // Include 95% ellipse bounding box so ellipses never clip.
    let mut ellipses: Vec<(String, f64, f64, f64, f64, f64)> = Vec::new();
    if group_labels.is_some() {
        for (g, pts) in &group_points {
            if let Some((cx, cy, rx, ry, deg)) = confidence_ellipse_95(pts) {
                let rad = deg.to_radians();
                let bx = (rx * rad.cos()).hypot(ry * rad.sin());
                let by = (rx * rad.sin()).hypot(ry * rad.cos());
                min_x = min_x.min(cx - bx);
                max_x = max_x.max(cx + bx);
                min_y = min_y.min(cy - by);
                max_y = max_y.max(cy + by);
                ellipses.push((g.clone(), cx, cy, rx, ry, deg));
            }
        }
    }

    let pad_x = ((max_x - min_x).abs() * 0.10).max(0.05);
    let pad_y = ((max_y - min_y).abs() * 0.10).max(0.05);
    min_x -= pad_x;
    max_x += pad_x;
    min_y -= pad_y;
    max_y += pad_y;

    let sx = |x: f64| -> f64 { ml + ((x - min_x) / (max_x - min_x)) * pw };
    let sy = |y: f64| -> f64 { mt + ph - ((y - min_y) / (max_y - min_y)) * ph };

    let mut out = String::with_capacity(12288);
    out.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" width=\"{w}\" height=\"{h}\" role=\"img\">\n",
        w = width as u32,
        h = height as u32
    ));
    out.push_str("<style>text{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;fill:#1f2937;}</style>\n");
    out.push_str(&format!(
        "<rect x=\"0\" y=\"0\" width=\"{}\" height=\"{}\" fill=\"#ffffff\"/>\n",
        width as u32, height as u32
    ));
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"30\" text-anchor=\"middle\" font-size=\"16\" font-weight=\"600\">{}</text>\n",
        ml + pw * 0.5,
        xml_escape(title)
    ));

    // Plot area background and gridlines.
    out.push_str(&format!(
        "<rect x=\"{ml:.1}\" y=\"{mt:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#fafafa\" stroke=\"#d1d5db\" stroke-width=\"1\"/>\n"
    ));

    for tx in nice_ticks(min_x, max_x, 6) {
        let px = sx(tx);
        out.push_str(&format!(
            "<line x1=\"{px:.2}\" y1=\"{mt:.1}\" x2=\"{px:.2}\" y2=\"{:.1}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>\n",
            mt + ph
        ));
        out.push_str(&format!(
            "<text x=\"{px:.2}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"11\">{}</text>\n",
            mt + ph + 18.0,
            format_tick(tx)
        ));
    }
    for ty in nice_ticks(min_y, max_y, 6) {
        let py = sy(ty);
        out.push_str(&format!(
            "<line x1=\"{ml:.1}\" y1=\"{py:.2}\" x2=\"{:.1}\" y2=\"{py:.2}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>\n",
            ml + pw
        ));
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.2}\" text-anchor=\"end\" font-size=\"11\">{}</text>\n",
            ml - 8.0,
            py + 4.0,
            format_tick(ty)
        ));
    }

    // Origin crosshairs when inside viewport.
    if min_x < 0.0 && max_x > 0.0 {
        let ox = sx(0.0);
        out.push_str(&format!(
            "<line x1=\"{ox:.2}\" y1=\"{mt:.1}\" x2=\"{ox:.2}\" y2=\"{:.1}\" stroke=\"#9ca3af\" stroke-width=\"1\" stroke-dasharray=\"3,3\"/>\n",
            mt + ph
        ));
    }
    if min_y < 0.0 && max_y > 0.0 {
        let oy = sy(0.0);
        out.push_str(&format!(
            "<line x1=\"{ml:.1}\" y1=\"{oy:.2}\" x2=\"{:.1}\" y2=\"{oy:.2}\" stroke=\"#9ca3af\" stroke-width=\"1\" stroke-dasharray=\"3,3\"/>\n",
            ml + pw
        ));
    }

    // 95% confidence ellipses (rendered as smooth 72-point polygons so non-uniform axis scaling stays exact).
    for (g, cx, cy, rx, ry, deg) in &ellipses {
        let color = group_color[g];
        let rad = deg.to_radians();
        let cos_a = rad.cos();
        let sin_a = rad.sin();
        let mut poly = String::new();
        let steps = 72usize;
        for k in 0..steps {
            let theta = 2.0 * std::f64::consts::PI * (k as f64) / (steps as f64);
            let ex = rx * theta.cos();
            let ey = ry * theta.sin();
            let wx = cx + ex * cos_a - ey * sin_a;
            let wy = cy + ex * sin_a + ey * cos_a;
            if k > 0 {
                poly.push(' ');
            }
            poly.push_str(&format!("{:.2},{:.2}", sx(wx), sy(wy)));
        }
        out.push_str(&format!(
            "<polygon points=\"{poly}\" fill=\"{color}\" fill-opacity=\"0.12\" stroke=\"{color}\" stroke-width=\"1.5\" stroke-dasharray=\"4,3\"><title>{} 95% ellipse</title></polygon>\n",
            xml_escape(g)
        ));
    }

    // Group centroids (diamond markers) when grouped.
    if group_labels.is_some() {
        for (g, pts) in &group_points {
            if pts.is_empty() {
                continue;
            }
            let color = group_color[g];
            let cx = pts.iter().map(|p| p.0).sum::<f64>() / (pts.len() as f64);
            let cy = pts.iter().map(|p| p.1).sum::<f64>() / (pts.len() as f64);
            let px = sx(cx);
            let py = sy(cy);
            let r = 6.5_f64;
            out.push_str(&format!(
                "<polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" fill=\"{color}\" stroke=\"#111827\" stroke-width=\"1.5\"><title>{} centroid (n={}): PC1={:.4}, PC2={:.4}</title></polygon>\n",
                px, py - r, px + r, py, px, py + r, px - r, py,
                xml_escape(g), pts.len(), cx, cy
            ));
        }
    }

    // Optional biplot loading vectors from origin.
    if !pcoa.biplot_loadings.is_empty() {
        let ox = sx(0.0);
        let oy = sy(0.0);
        let scale_x = 0.35 * (max_x - min_x);
        let scale_y = 0.35 * (max_y - min_y);
        for b in pcoa.biplot_loadings.iter().take(10) {
            let ex = sx(b.r_pc1 * scale_x);
            let ey = sy(b.r_pc2 * scale_y);
            out.push_str(&format!(
                "<line x1=\"{ox:.2}\" y1=\"{oy:.2}\" x2=\"{ex:.2}\" y2=\"{ey:.2}\" stroke=\"#374151\" stroke-width=\"1.2\" stroke-opacity=\"0.8\"/>\n"
            ));
            out.push_str(&format!(
                "<circle cx=\"{ex:.2}\" cy=\"{ey:.2}\" r=\"2.2\" fill=\"#374151\"/>\n"
            ));
            let label = if b.taxon.len() > 24 {
                format!("{}...", &b.taxon[..21])
            } else {
                b.taxon.clone()
            };
            out.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"9.5\" fill=\"#374151\">{}</text>\n",
                ex + 4.0,
                ey - 3.0,
                xml_escape(&label)
            ));
        }
    }

    // Sample points.
    let show_labels = n <= 30;
    let radius = if n <= 50 { 5.0 } else if n <= 200 { 3.8 } else { 2.8 };
    for i in 0..n {
        let g = &sample_groups[i];
        let color = group_color[g];
        let px = sx(xs[i]);
        let py = sy(ys[i]);
        out.push_str(&format!(
            "<circle cx=\"{px:.2}\" cy=\"{py:.2}\" r=\"{radius:.1}\" fill=\"{color}\" fill-opacity=\"0.88\" stroke=\"#ffffff\" stroke-width=\"1\"><title>{} [{}]: PC1={:.4}, PC2={:.4}</title></circle>\n",
            xml_escape(&pcoa.samples[i]),
            xml_escape(g),
            xs[i],
            ys[i]
        ));
        if show_labels {
            out.push_str(&format!(
                "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"9.5\" fill=\"#374151\">{}</text>\n",
                px + radius + 3.0,
                py + 3.0,
                xml_escape(&pcoa.samples[i])
            ));
        }
    }

    // Axis titles with variance explained.
    let pc1_pct = pcoa.pct_var_positive.first().copied().unwrap_or(0.0);
    let pc2_pct = pcoa.pct_var_positive.get(1).copied().unwrap_or(0.0);
    out.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"13\" font-weight=\"500\">PC1 ({pc1_pct:.1}%)</text>\n",
        ml + pw * 0.5,
        height - 16.0
    ));
    out.push_str(&format!(
        "<text x=\"22\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"13\" font-weight=\"500\" transform=\"rotate(-90 22 {:.1})\">PC2 ({pc2_pct:.1}%)</text>\n",
        mt + ph * 0.5,
        mt + ph * 0.5
    ));

    // Legend.
    let lx = ml + pw + 16.0;
    out.push_str(&format!(
        "<text x=\"{lx:.1}\" y=\"{:.1}\" font-size=\"12\" font-weight=\"600\">Groups</text>\n",
        mt + 12.0
    ));
    for (idx, g) in group_names.iter().take(22).enumerate() {
        let color = group_color[g];
        let ly = mt + 34.0 + (idx as f64) * 20.0;
        let cnt = group_points[g].len();
        let label = if g.len() > 16 {
            format!("{}... ({cnt})", &g[..13])
        } else {
            format!("{g} ({cnt})")
        };
        out.push_str(&format!(
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"5\" fill=\"{color}\" stroke=\"#ffffff\" stroke-width=\"1\"/>\n",
            lx + 6.0,
            ly - 4.0
        ));
        out.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{ly:.1}\" font-size=\"11\">{}</text>\n",
            lx + 18.0,
            xml_escape(&label)
        ));
    }

    out.push_str("</svg>\n");
    out
}

/// Write PCoA scatter SVG to `path`.
pub fn write_pcoa_svg<P: AsRef<Path>>(
    path: P,
    pcoa: &PcoaResult,
    group_labels: Option<&[String]>,
    title: &str,
) -> io::Result<()> {
    let svg = render_pcoa_svg(pcoa, group_labels, title);
    let mut w = open_writer(path)?;
    w.write_all(svg.as_bytes())?;
    w.flush()
}
