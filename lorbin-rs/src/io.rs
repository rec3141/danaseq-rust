//! Input/output parsers for FASTA (plain/gz), JGI depths, Flye assembly_info.txt,
//! precomputed feature TSVs, single-copy markers (JSON/HMMER tblout/TSV), and bin outputs.

use crate::gzip::open_maybe_gz;
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

pub struct Contig {
    pub name: String,
    pub seq: Vec<u8>,
}

pub struct DepthTable {
    pub n_samples: usize,
    pub has_var: bool,
    /// Maps contig name to (per-sample mean depth, per-sample depth variance).
    pub map: HashMap<String, (Vec<f32>, Vec<f32>)>,
    /// Contigs marked circular (`circ. == Y`) when loaded from Flye `assembly_info.txt`.
    pub circular: HashSet<String>,
}

pub struct PrecomputedFeatures {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    /// Precomputed CLR-transformed canonical 136-dim 4-mer TNF per contig (`[N * 136]`).
    pub clr_tnf4: Vec<f32>,
    pub n_samples: usize,
    pub has_var: bool,
    pub depth_mean: Vec<f32>,
    pub depth_var: Vec<f32>,
}

/// Reads a plain or gzipped FASTA file, retaining contigs with length >= `min_len`.
pub fn read_fasta(path: &Path, min_len: usize) -> Result<Vec<Contig>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("Failed to open FASTA {}: {}", path.display(), e))?;
    let mut contigs = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(65536);
    let mut line = Vec::with_capacity(4096);

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        if line.starts_with(b">") {
            if let Some(name) = cur_name.take() {
                if cur_seq.len() >= min_len {
                    contigs.push(Contig {
                        name,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let trimmed = trim_ascii(&line[1..]);
            let name_bytes = trimmed
                .split(|&b| b == b' ' || b == b'\t')
                .next()
                .unwrap_or(b"");
            cur_name = Some(String::from_utf8_lossy(name_bytes).into_owned());
        } else if cur_name.is_some() {
            for &b in &line {
                if b > b' ' {
                    cur_seq.push(b);
                }
            }
        }
    }
    if let Some(name) = cur_name {
        if cur_seq.len() >= min_len {
            contigs.push(Contig { name, seq: cur_seq });
        }
    }
    Ok(contigs)
}

fn trim_ascii(mut s: &[u8]) -> &[u8] {
    while let Some(&first) = s.first() {
        if first <= b' ' {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = s.last() {
        if last <= b' ' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

/// Parses a MetaBAT2 JGI depth table (`jgi_summarize_bam_contig_depths`),
/// Flye `assembly_info.txt` (`#seq_name\tlength\tcov.\tcirc....`), or plain contig-depth TSV.
pub fn read_depths(path: &Path) -> Result<DepthTable, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Error reading depths header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Depths file {} is empty", path.display()));
    }

    let hcols: Vec<&str> = header
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();

    let is_flye = hcols.len() >= 4
        && (hcols[0] == "#seq_name" || hcols[0].eq_ignore_ascii_case("seq_name"))
        && hcols[1].eq_ignore_ascii_case("length")
        && hcols[2].starts_with("cov");

    if is_flye {
        let mut map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
        let mut circular: HashSet<String> = HashSet::new();
        let mut buf = String::new();
        loop {
            buf.clear();
            let r = reader
                .read_line(&mut buf)
                .map_err(|e| format!("Error reading Flye info {}: {}", path.display(), e))?;
            if r == 0 {
                break;
            }
            let trimmed = buf.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 3 {
                continue;
            }
            let cname = cols[0].split_whitespace().next().unwrap_or("");
            if cname.is_empty() {
                continue;
            }
            let cov = cols[2].parse::<f32>().unwrap_or(0.0).max(0.0);
            map.insert(cname.to_string(), (vec![cov], vec![0.0]));
            if cols.len() >= 4 && cols[3].eq_ignore_ascii_case("Y") {
                circular.insert(cname.to_string());
            }
        }
        return Ok(DepthTable {
            n_samples: 1,
            has_var: false,
            map,
            circular,
        });
    }

    let is_jgi = hcols.len() >= 4
        && hcols[0].eq_ignore_ascii_case("contigName")
        && hcols[1].eq_ignore_ascii_case("contigLen");

    let (start_col, has_var, n_samples, first_line_is_data) = if is_jgi {
        let rem = hcols.len() - 3;
        let paired_var = rem >= 2 && rem % 2 == 0 && hcols[4].ends_with("-var");
        if paired_var {
            (3usize, true, rem / 2, false)
        } else {
            (3usize, false, rem.max(1), false)
        }
    } else {
        let is_data = hcols.len() >= 2 && hcols[1].parse::<f32>().is_ok();
        let rem = hcols.len().saturating_sub(1);
        (1usize, false, rem.max(1), is_data)
    };

    let mut map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
    let mut parse_row = |line: &str| {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            return;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let needed = start_col + if has_var { 2 * n_samples } else { n_samples };
        if cols.len() < needed {
            return;
        }
        let cname = cols[0].split_whitespace().next().unwrap_or("");
        if cname.is_empty() {
            return;
        }
        let mut means = Vec::with_capacity(n_samples);
        let mut vars = Vec::with_capacity(n_samples);
        if has_var {
            for s in 0..n_samples {
                let m = cols[start_col + 2 * s]
                    .parse::<f32>()
                    .unwrap_or(0.0)
                    .max(0.0);
                let v = cols[start_col + 2 * s + 1]
                    .parse::<f32>()
                    .unwrap_or(0.0)
                    .max(0.0);
                means.push(m);
                vars.push(v);
            }
        } else {
            for s in 0..n_samples {
                let m = cols[start_col + s].parse::<f32>().unwrap_or(0.0).max(0.0);
                means.push(m);
                vars.push(0.0);
            }
        }
        map.insert(cname.to_string(), (means, vars));
    };

    if first_line_is_data {
        parse_row(&header);
    }

    let mut buf = String::new();
    loop {
        buf.clear();
        let r = reader
            .read_line(&mut buf)
            .map_err(|e| format!("Error reading depths {}: {}", path.display(), e))?;
        if r == 0 {
            break;
        }
        parse_row(&buf);
    }

    Ok(DepthTable {
        n_samples,
        has_var,
        map,
        circular: HashSet::new(),
    })
}

/// Reads circular contig flags from Flye `assembly_info.txt`.
pub fn read_flye_circular(path: &Path) -> Result<HashSet<String>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("Failed to open assembly_info {}: {}", path.display(), e))?;
    let mut circular = HashSet::new();
    let mut line = String::new();
    loop {
        line.clear();
        let r = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading assembly_info {}: {}", path.display(), e))?;
        if r == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 4 && cols[3].eq_ignore_ascii_case("Y") {
            let cname = cols[0].split_whitespace().next().unwrap_or("");
            if !cname.is_empty() {
                circular.insert(cname.to_string());
            }
        }
    }
    Ok(circular)
}

/// Reads precomputed CLR-TNF and depth features TSV (`contig\tlength\td_0...\t[v_0...]\ttnf_0..tnf_135`).
pub fn read_features_tsv(path: &Path, min_len: usize) -> Result<PrecomputedFeatures, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("Failed to open features TSV {}: {}", path.display(), e))?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Error reading features header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Features TSV {} is empty", path.display()));
    }

    let cols: Vec<&str> = header
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();
    if cols.len() < 2 + 136 {
        return Err(format!(
            "Features TSV {} has too few columns ({})",
            path.display(),
            cols.len()
        ));
    }

    let mut d_cols = Vec::new();
    let mut v_cols = Vec::new();
    let mut tnf_cols = Vec::new();
    for (idx, &c) in cols.iter().enumerate() {
        if c.starts_with("d_") {
            d_cols.push(idx);
        } else if c.starts_with("v_") {
            v_cols.push(idx);
        } else if c.starts_with("tnf_") {
            tnf_cols.push(idx);
        }
    }
    if tnf_cols.len() != 136 {
        return Err(format!(
            "Features TSV {} expected 136 tnf_* columns, found {}",
            path.display(),
            tnf_cols.len()
        ));
    }
    let n_samples = d_cols.len();
    let has_var = !v_cols.is_empty() && v_cols.len() == n_samples;

    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut clr_tnf4 = Vec::new();
    let mut depth_mean = Vec::new();
    let mut depth_var = Vec::new();

    let mut line = String::new();
    loop {
        line.clear();
        let r = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading features TSV {}: {}", path.display(), e))?;
        if r == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < cols.len() {
            continue;
        }
        let len: usize = match parts[1].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if len < min_len {
            continue;
        }
        names.push(parts[0].to_string());
        lengths.push(len);

        for &idx in &d_cols {
            let v = parts[idx].parse::<f32>().unwrap_or(0.0);
            depth_mean.push(if v.is_finite() { v.max(0.0) } else { 0.0 });
        }
        if has_var {
            for &idx in &v_cols {
                let v = parts[idx].parse::<f32>().unwrap_or(0.0);
                depth_var.push(if v.is_finite() { v.max(0.0) } else { 0.0 });
            }
        } else {
            for _ in 0..n_samples {
                depth_var.push(0.0);
            }
        }
        for &idx in &tnf_cols {
            let v = parts[idx].parse::<f32>().unwrap_or(0.0);
            clr_tnf4.push(if v.is_finite() { v } else { 0.0 });
        }
    }

    Ok(PrecomputedFeatures {
        names,
        lengths,
        clr_tnf4,
        n_samples,
        has_var,
        depth_mean,
        depth_var,
    })
}

/// Reads per-contig single-copy markers from JSON (`{"contig": ["PF...", ...]}`),
/// HMMER `--tblout` format, or plain TSV (`contig\tmarker`).
pub fn read_markers(
    path: &Path,
    known_contigs: &HashSet<String>,
) -> Result<HashMap<String, Vec<String>>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("Failed to open markers {}: {}", path.display(), e))?;
    let mut text = String::new();
    reader
        .read_to_string(&mut text)
        .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;

    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        let raw = parse_markers_json(trimmed)?;
        return Ok(dedup_marker_map(raw));
    }

    let first_data = text
        .lines()
        .map(str::trim)
        .find(|l| !l.is_empty() && !l.starts_with('#'))
        .unwrap_or("");
    let is_hmmer = !first_data.contains('\t') && first_data.split_whitespace().count() >= 5;

    let mut out: HashMap<String, HashSet<String>> = HashMap::new();
    if is_hmmer {
        for line in text.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = l.split_whitespace().collect();
            if fields.len() < 5 {
                continue;
            }
            let evalue: f64 = match fields[4].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            if evalue > 1e-5 {
                continue;
            }
            let target = fields[0];
            let contig = resolve_hmmer_target_to_contig(target, known_contigs);
            let acc = fields[3];
            let marker = if acc != "-" && !acc.is_empty() {
                acc.split('.').next().unwrap_or(acc)
            } else {
                fields[2]
            };
            out.entry(contig).or_default().insert(marker.to_string());
        }
    } else {
        for line in text.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let mut it = l.split('\t');
            let c = match it.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            let m = match it.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            if c.eq_ignore_ascii_case("contig") || c.eq_ignore_ascii_case("contig_id") {
                continue;
            }
            if !c.is_empty() && !m.is_empty() {
                let contig = resolve_hmmer_target_to_contig(c, known_contigs);
                out.entry(contig).or_default().insert(m.to_string());
            }
        }
    }

    Ok(out
        .into_iter()
        .map(|(k, v)| {
            let mut vec: Vec<String> = v.into_iter().collect();
            vec.sort();
            (k, vec)
        })
        .collect())
}

fn resolve_hmmer_target_to_contig(target: &str, known: &HashSet<String>) -> String {
    if known.contains(target) {
        return target.to_string();
    }
    // Strip trailing Prodigal ORF index (`_1`, `_2`, ...).
    if let Some((prefix, suffix)) = target.rsplit_once('_') {
        if !prefix.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            if known.is_empty() || known.contains(prefix) {
                return prefix.to_string();
            }
        }
    }
    target.to_string()
}

fn dedup_marker_map(raw: HashMap<String, Vec<String>>) -> HashMap<String, Vec<String>> {
    raw.into_iter()
        .map(|(k, mut v)| {
            v.sort();
            v.dedup();
            (k, v)
        })
        .collect()
}

/// Minimal strict parser for JSON objects mapping contig strings to arrays of marker strings.
fn parse_markers_json(input: &str) -> Result<HashMap<String, Vec<String>>, String> {
    let bytes = input.as_bytes();
    let mut pos = 0usize;

    let skip_ws = |p: &mut usize| {
        while *p < bytes.len() && bytes[*p].is_ascii_whitespace() {
            *p += 1;
        }
    };

    let parse_str = |p: &mut usize| -> Result<String, String> {
        skip_ws(p);
        if *p >= bytes.len() || bytes[*p] != b'"' {
            return Err(format!("Expected '\"' at byte {}", *p));
        }
        *p += 1;
        let mut s = String::new();
        while *p < bytes.len() {
            let b = bytes[*p];
            *p += 1;
            if b == b'"' {
                return Ok(s);
            }
            if b == b'\\' {
                if *p >= bytes.len() {
                    return Err("Unexpected EOF in JSON string escape".to_string());
                }
                let esc = bytes[*p];
                *p += 1;
                match esc {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'/' => s.push('/'),
                    b'n' => s.push('\n'),
                    b'r' => s.push('\r'),
                    b't' => s.push('\t'),
                    _ => s.push(esc as char),
                }
            } else {
                s.push(b as char);
            }
        }
        Err("Unterminated JSON string".to_string())
    };

    skip_ws(&mut pos);
    if pos >= bytes.len() || bytes[pos] != b'{' {
        return Err("Markers JSON must start with '{'".to_string());
    }
    pos += 1;

    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    loop {
        skip_ws(&mut pos);
        if pos >= bytes.len() {
            return Err("Unterminated markers JSON object".to_string());
        }
        if bytes[pos] == b'}' {
            break;
        }
        let key = parse_str(&mut pos)?;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b':' {
            return Err(format!("Expected ':' after key '{}' at byte {}", key, pos));
        }
        pos += 1;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b'[' {
            return Err(format!("Expected '[' for key '{}' at byte {}", key, pos));
        }
        pos += 1;
        let mut vals = Vec::new();
        loop {
            skip_ws(&mut pos);
            if pos >= bytes.len() {
                return Err("Unterminated JSON array".to_string());
            }
            if bytes[pos] == b']' {
                pos += 1;
                break;
            }
            let item = parse_str(&mut pos)?;
            vals.push(item);
            skip_ws(&mut pos);
            if pos < bytes.len() && bytes[pos] == b',' {
                pos += 1;
            } else if pos < bytes.len() && bytes[pos] == b']' {
                pos += 1;
                break;
            } else {
                return Err(format!("Expected ',' or ']' in JSON array at byte {}", pos));
            }
        }
        map.insert(key, vals);
        skip_ws(&mut pos);
        if pos < bytes.len() && bytes[pos] == b',' {
            pos += 1;
        } else if pos < bytes.len() && bytes[pos] == b'}' {
            break;
        } else {
            return Err(format!("Expected ',' or '}}' in JSON object at byte {}", pos));
        }
    }
    Ok(map)
}

/// Writes DAS_Tool-format contig-to-bin TSV (`contig\tlorbin_rs_NNN`).
pub fn write_bins_tsv(
    path: &Path,
    names: &[String],
    lengths: &[usize],
    assignments: &[Option<usize>],
) -> Result<usize, String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| {
                format!(
                    "Failed to create output directory {}: {}",
                    parent.display(),
                    e
                )
            })?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create output TSV {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);

    let mut rows: Vec<(usize, usize, usize)> = Vec::new();
    for (i, &b) in assignments.iter().enumerate() {
        if let Some(bin_id) = b {
            rows.push((bin_id, lengths[i], i));
        }
    }
    // Sort by bin_id ascending, then contig length descending, then contig name ascending.
    rows.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| b.1.cmp(&a.1))
            .then_with(|| names[a.2].cmp(&names[b.2]))
    });

    for &(bin_id, _, idx) in &rows {
        writeln!(writer, "{}\tlorbin_rs_{:03}", names[idx], bin_id + 1)
            .map_err(|e| format!("Failed writing output TSV {}: {}", path.display(), e))?;
    }
    writer
        .flush()
        .map_err(|e| format!("Failed flushing output TSV {}: {}", path.display(), e))?;
    Ok(rows.len())
}

/// Writes per-bin FASTA files (`lorbin_rs_001.fa`, ...) to `bins_dir`.
pub fn write_bins_fasta(
    bins_dir: &Path,
    contigs: &[Contig],
    assignments: &[Option<usize>],
    n_bins: usize,
) -> Result<(), String> {
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("Failed to create bins dir {}: {}", bins_dir.display(), e))?;

    let mut by_bin: Vec<Vec<usize>> = vec![Vec::new(); n_bins];
    for (i, &b) in assignments.iter().enumerate() {
        if let Some(bin_id) = b {
            if bin_id < n_bins {
                by_bin[bin_id].push(i);
            }
        }
    }

    for (bin_id, members) in by_bin.iter_mut().enumerate() {
        if members.is_empty() {
            continue;
        }
        members.sort_by(|&a, &b| {
            contigs[b]
                .seq
                .len()
                .cmp(&contigs[a].seq.len())
                .then_with(|| contigs[a].name.cmp(&contigs[b].name))
        });
        let fname = bins_dir.join(format!("lorbin_rs_{:03}.fa", bin_id + 1));
        let file = File::create(&fname)
            .map_err(|e| format!("Failed to create bin FASTA {}: {}", fname.display(), e))?;
        let mut writer = BufWriter::with_capacity(256 * 1024, file);
        for &cid in members.iter() {
            let c = &contigs[cid];
            writeln!(writer, ">{}", c.name)
                .map_err(|e| format!("Write error on {}: {}", fname.display(), e))?;
            for chunk in c.seq.chunks(80) {
                writer
                    .write_all(chunk)
                    .map_err(|e| format!("Write error on {}: {}", fname.display(), e))?;
                writer
                    .write_all(b"\n")
                    .map_err(|e| format!("Write error on {}: {}", fname.display(), e))?;
            }
        }
        writer
            .flush()
            .map_err(|e| format!("Flush error on {}: {}", fname.display(), e))?;
    }
    Ok(())
}
