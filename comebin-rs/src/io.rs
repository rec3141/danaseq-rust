use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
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
}

pub struct PrecomputedFeatures {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    /// Precomputed CLR-transformed canonical 136-dim TNF per contig (`[N * 136]`).
    pub clr_tnf: Vec<f32>,
    pub n_samples: usize,
    pub has_var: bool,
    pub depth_mean: Vec<f32>,
    pub depth_var: Vec<f32>,
}

/// Reads a FASTA file into memory, keeping contigs with length >= `min_len`.
/// The contig name is the first whitespace-delimited token after `>`.
pub fn read_fasta(path: &Path, min_len: usize) -> Result<Vec<Contig>, String> {
    let file =
        File::open(path).map_err(|e| format!("Failed to open FASTA {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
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

/// Parses a MetaBAT2 JGI depth table (`jgi_summarize_bam_contig_depths`) or plain contig-depth TSV.
pub fn read_depths(path: &Path) -> Result<DepthTable, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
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
    let mut line_no = 0usize;
    let parse_f32_finite = |tok: &str, col_idx: usize, row: usize| -> Result<f32, String> {
        let v = tok.parse::<f32>().map_err(|_| {
            format!(
                "Invalid float '{}' at {} line {} column {}",
                tok,
                path.display(),
                row,
                col_idx + 1
            )
        })?;
        if !v.is_finite() {
            return Err(format!(
                "Non-finite float '{}' at {} line {} column {}",
                tok,
                path.display(),
                row,
                col_idx + 1
            ));
        }
        Ok(v)
    };
    let mut parse_row = |line: &str, row: usize| -> Result<(), String> {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            return Ok(());
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let needed = start_col + if has_var { 2 * n_samples } else { n_samples };
        if cols.len() < needed {
            return Ok(());
        }
        let cname = cols[0].split_whitespace().next().unwrap_or("");
        if cname.is_empty() {
            return Ok(());
        }
        let mut means = Vec::with_capacity(n_samples);
        let mut vars = Vec::with_capacity(n_samples);
        if has_var {
            for s in 0..n_samples {
                let m = parse_f32_finite(cols[start_col + 2 * s], start_col + 2 * s, row)?.max(0.0);
                let v = parse_f32_finite(cols[start_col + 2 * s + 1], start_col + 2 * s + 1, row)?
                    .max(0.0);
                means.push(m);
                vars.push(v);
            }
        } else {
            for s in 0..n_samples {
                let m = parse_f32_finite(cols[start_col + s], start_col + s, row)?.max(0.0);
                means.push(m);
                vars.push(0.0);
            }
        }
        map.insert(cname.to_string(), (means, vars));
        Ok(())
    };

    line_no += 1;
    if first_line_is_data {
        parse_row(&header, line_no)?;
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
        line_no += 1;
        parse_row(&buf, line_no)?;
    }

    Ok(DepthTable {
        n_samples,
        has_var,
        map,
    })
}

/// Reads precomputed CLR-TNF and depth features TSV (`contig\tlength\td_0...\t[v_0...]\ttnf_0..tnf_135`).
pub fn read_features_tsv(path: &Path, min_len: usize) -> Result<PrecomputedFeatures, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open features TSV {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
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
    let mut clr_tnf = Vec::new();
    let mut depth_mean = Vec::new();
    let mut depth_var = Vec::new();

    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        let r = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading features TSV {}: {}", path.display(), e))?;
        if r == 0 {
            break;
        }
        line_no += 1;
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
        let mut row_d = Vec::with_capacity(n_samples);
        for &idx in &d_cols {
            let v = parts[idx].parse::<f32>().map_err(|_| {
                format!(
                    "Invalid float '{}' in column '{}' at {} line {}",
                    parts[idx],
                    cols[idx],
                    path.display(),
                    line_no
                )
            })?;
            if !v.is_finite() {
                return Err(format!(
                    "Found non-finite value '{}' in column '{}' at {} line {}",
                    parts[idx],
                    cols[idx],
                    path.display(),
                    line_no
                ));
            }
            row_d.push(v.max(0.0));
        }
        let mut row_v = Vec::with_capacity(n_samples);
        if has_var {
            for &idx in &v_cols {
                let v = parts[idx].parse::<f32>().map_err(|_| {
                    format!(
                        "Invalid float '{}' in column '{}' at {} line {}",
                        parts[idx],
                        cols[idx],
                        path.display(),
                        line_no
                    )
                })?;
                if !v.is_finite() {
                    return Err(format!(
                        "Found non-finite value '{}' in column '{}' at {} line {}",
                        parts[idx],
                        cols[idx],
                        path.display(),
                        line_no
                    ));
                }
                row_v.push(v.max(0.0));
            }
        } else {
            row_v.resize(n_samples, 0.0);
        }
        let mut row_tnf = Vec::with_capacity(136);
        for &idx in &tnf_cols {
            let v = parts[idx].parse::<f32>().map_err(|_| {
                format!(
                    "Invalid float '{}' in column '{}' at {} line {}",
                    parts[idx],
                    cols[idx],
                    path.display(),
                    line_no
                )
            })?;
            if !v.is_finite() {
                return Err(format!(
                    "Found non-finite value '{}' in column '{}' at {} line {}",
                    parts[idx],
                    cols[idx],
                    path.display(),
                    line_no
                ));
            }
            row_tnf.push(v);
        }
        names.push(parts[0].to_string());
        lengths.push(len);
        depth_mean.extend_from_slice(&row_d);
        depth_var.extend_from_slice(&row_v);
        clr_tnf.extend_from_slice(&row_tnf);
    }

    Ok(PrecomputedFeatures {
        names,
        lengths,
        clr_tnf,
        n_samples,
        has_var,
        depth_mean,
        depth_var,
    })
}

/// Reads per-contig single-copy markers from JSON (`{"contig": ["PF...", ...]}`),
/// HMMER `--tblout` format, or plain TSV (`contig\tmarker`).
/// Markers are deduplicated per contig.
pub fn read_markers(
    path: &Path,
    known_contigs: &HashSet<String>,
) -> Result<HashMap<String, Vec<String>>, String> {
    let mut text = String::new();
    File::open(path)
        .map_err(|e| format!("Failed to open markers {}: {}", path.display(), e))?
        .read_to_string(&mut text)
        .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;

    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        let raw = parse_markers_json(trimmed)?;
        return Ok(dedup_marker_map(raw));
    }

    // Detect HMMER tblout vs plain TSV by inspecting the first non-comment, non-empty line.
    let first_data = text
        .lines()
        .map(str::trim)
        .find(|l| !l.is_empty() && !l.starts_with('#'))
        .unwrap_or("");
    let is_hmmer = !first_data.contains('\t') && first_data.split_whitespace().count() >= 5;

    let mut out: HashMap<String, HashSet<String>> = HashMap::new();
    if is_hmmer {
        // Retain the highest-scoring marker hit per protein so a single ORF cannot be
        // double-counted across paralogous marker families.
        let mut best_per_protein: HashMap<String, (String, String, f64, f64)> = HashMap::new();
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
            let score: f64 = fields
                .get(5)
                .and_then(|s| s.parse::<f64>().ok())
                .unwrap_or(0.0);
            let target = fields[0];
            let contig = resolve_hmmer_target_to_contig(target, known_contigs);
            let acc = fields[3];
            let marker = if acc != "-" && !acc.is_empty() {
                acc.split('.').next().unwrap_or(acc)
            } else {
                fields[2]
            };
            if contig.is_empty() || marker.is_empty() {
                continue;
            }
            match best_per_protein.get_mut(target) {
                Some(prev) => {
                    let better = score > prev.2 + 1e-9
                        || ((score - prev.2).abs() <= 1e-9
                            && (evalue < prev.3
                                || (evalue == prev.3 && marker < prev.1.as_str())));
                    if better {
                        *prev = (contig, marker.to_string(), score, evalue);
                    }
                }
                None => {
                    best_per_protein.insert(
                        target.to_string(),
                        (contig, marker.to_string(), score, evalue),
                    );
                }
            }
        }

        // Drop weak paralogous tail hits within each marker family when the family has
        // strong full-length hits (bitscore >= 60).
        let mut max_score_by_marker: HashMap<&str, f64> = HashMap::new();
        for (_, marker, score, _) in best_per_protein.values() {
            let e = max_score_by_marker.entry(marker.as_str()).or_insert(0.0);
            if *score > *e {
                *e = *score;
            }
        }
        for (contig, marker, score, _) in &best_per_protein.values().cloned().collect::<Vec<_>>() {
            let max_sc = max_score_by_marker
                .get(marker.as_str())
                .copied()
                .unwrap_or(0.0);
            if max_sc >= 60.0 && *score < 0.30 * max_sc {
                continue;
            }
            out.entry(contig.clone())
                .or_default()
                .insert(marker.clone());
        }
    } else {
        for line in text.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let mut parts = l.split('\t');
            let c = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            let m_col = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            if c.eq_ignore_ascii_case("contig") || c.eq_ignore_ascii_case("contig_id") {
                continue;
            }
            let entry = out.entry(c.to_string()).or_default();
            for m in m_col.split(',') {
                let mt = m.trim();
                if !mt.is_empty() {
                    entry.insert(mt.to_string());
                }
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

fn resolve_hmmer_target_to_contig(target: &str, known_contigs: &HashSet<String>) -> String {
    if known_contigs.is_empty() || known_contigs.contains(target) {
        return target.to_string();
    }
    // Prodigal/Pyrodigal names proteins as `<contig>_<orf_index>`.
    if let Some((prefix, suffix)) = target.rsplit_once('_') {
        if !suffix.is_empty()
            && suffix.bytes().all(|b| b.is_ascii_digit())
            && known_contigs.contains(prefix)
        {
            return prefix.to_string();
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
                    return Err("Unexpected EOF in JSON string escape".into());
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
                    other => s.push(other as char),
                }
            } else {
                s.push(b as char);
            }
        }
        Err("Unterminated JSON string".into())
    };

    skip_ws(&mut pos);
    if pos >= bytes.len() || bytes[pos] != b'{' {
        return Err("Expected '{' at start of markers JSON".into());
    }
    pos += 1;

    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    loop {
        skip_ws(&mut pos);
        if pos >= bytes.len() {
            return Err("Unexpected EOF in markers JSON object".into());
        }
        if bytes[pos] == b'}' {
            break;
        }
        let key = parse_str(&mut pos)?;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b':' {
            return Err(format!("Expected ':' after key at byte {}", pos));
        }
        pos += 1;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b'[' {
            return Err(format!("Expected '[' for marker array at byte {}", pos));
        }
        pos += 1;
        let mut vals = Vec::new();
        loop {
            skip_ws(&mut pos);
            if pos >= bytes.len() {
                return Err("Unexpected EOF inside JSON array".into());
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
            }
        }
        map.insert(key, vals);
        skip_ws(&mut pos);
        if pos < bytes.len() && bytes[pos] == b',' {
            pos += 1;
        }
    }
    Ok(map)
}

/// Writes contig-to-bin assignments as two-column TSV (`contig\tbin_id`) without header.
pub fn write_bins_tsv(
    path: &Path,
    names: &[String],
    assignments: &[Option<usize>],
) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create output dir {}: {}", parent.display(), e))?;
        }
    }
    let file =
        File::create(path).map_err(|e| format!("Failed to create {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(1 << 20, file);
    for (i, bin_opt) in assignments.iter().enumerate() {
        if let Some(bin_idx) = bin_opt {
            writeln!(writer, "{}\tcomebin_{:04}", names[i], bin_idx + 1)
                .map_err(|e| format!("Write error {}: {}", path.display(), e))?;
        }
    }
    writer
        .flush()
        .map_err(|e| format!("Flush error {}: {}", path.display(), e))
}

/// Streams the original FASTA file once and writes one `.fa` file per bin into `out_dir`.
pub fn write_bins_fasta_streaming(
    fasta_path: &Path,
    out_dir: &Path,
    contig_to_bin: &HashMap<String, usize>,
) -> Result<(), String> {
    fs::create_dir_all(out_dir)
        .map_err(|e| format!("Failed to create bins dir {}: {}", out_dir.display(), e))?;

    let mut writers: HashMap<usize, BufWriter<File>> = HashMap::new();
    let file = File::open(fasta_path)
        .map_err(|e| format!("Failed to reopen FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut line = Vec::with_capacity(4096);
    let mut cur_bin: Option<usize> = None;

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("Error streaming FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        if line.starts_with(b">") {
            let trimmed = trim_ascii(&line[1..]);
            let name_bytes = trimmed
                .split(|&b| b == b' ' || b == b'\t')
                .next()
                .unwrap_or(b"");
            let name = String::from_utf8_lossy(name_bytes);
            cur_bin = contig_to_bin.get(name.as_ref()).copied();
            if let Some(b) = cur_bin {
                let w = match writers.entry(b) {
                    std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                    std::collections::hash_map::Entry::Vacant(e) => {
                        let p = out_dir.join(format!("comebin_{:04}.fa", b + 1));
                        let f = File::create(&p)
                            .map_err(|er| format!("Failed to create {}: {}", p.display(), er))?;
                        e.insert(BufWriter::with_capacity(1 << 16, f))
                    }
                };
                w.write_all(&line)
                    .map_err(|e| format!("Failed writing bin FASTA: {}", e))?;
            }
        } else if let Some(b) = cur_bin {
            if let Some(w) = writers.get_mut(&b) {
                w.write_all(&line)
                    .map_err(|e| format!("Failed writing bin FASTA: {}", e))?;
            }
        }
    }

    for (_, mut w) in writers {
        w.flush()
            .map_err(|e| format!("Failed flushing bin FASTA: {}", e))?;
    }
    Ok(())
}
