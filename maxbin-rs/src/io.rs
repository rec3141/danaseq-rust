//! Streaming I/O for plain/gzipped FASTA assemblies, MaxBin2 / JGI abundance tables,
//! precomputed TNF+depth features TSVs, marker tables (JSON / TSV / HMMER tblout),
//! and MaxBin2 `.summary`, `.tsv`, and per-bin `.fasta` outputs.

use crate::math::log1p_depth;
use crate::tnf::{
    clr_to_freqs, freqs_to_feature, CanonicalTnfMap, TnfLengthModel, TnfMetric, TNF_DIM,
};
use crate::zlib::open_maybe_gzip;

use std::collections::{HashMap, HashSet};
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

/// In-memory dataset of filtered contigs with canonical TNF features, multi-sample depths,
/// precomputed length-specific MaxBin2 TNF models, and GC fractions.
pub struct Dataset {
    pub names: Vec<String>,
    pub name_to_idx: HashMap<String, usize>,
    pub lengths: Vec<usize>,
    pub gc: Vec<f32>,
    /// Active 136-dim TNF feature vectors (simplex for Euclidean, scaled CLR for CLR).
    pub tnf: Vec<[f32; TNF_DIM]>,
    pub tnf_models: Vec<TnfLengthModel>,
    pub n_samples: usize,
    /// Flattened raw depths `[N * n_samples]`.
    pub depths: Vec<f32>,
    /// Flattened `ln(1 + depth)` `[N * n_samples]`.
    pub log_depths: Vec<f32>,
    /// Mean raw depth per contig across samples (for `.summary` abundance reporting).
    pub mean_depth: Vec<f32>,
    pub metric: TnfMetric,
}

impl Dataset {
    #[inline]
    pub fn len(&self) -> usize {
        self.names.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    #[inline]
    pub fn log_depth_row(&self, i: usize) -> &[f32] {
        let s = self.n_samples;
        &self.log_depths[i * s..(i + 1) * s]
    }

    #[inline]
    pub fn total_depth(&self, i: usize) -> f32 {
        let s = self.n_samples;
        if s == 0 {
            return 0.0;
        }
        self.depths[i * s..(i + 1) * s].iter().copied().sum()
    }

    /// Drops contigs whose total coverage across samples is below `min_depth`.
    /// When `n_samples == 0` or `min_depth <= 0.0`, returns `(self, 0)` unchanged.
    pub fn filter_min_depth(self, min_depth: f32) -> (Self, usize) {
        if self.n_samples == 0 || min_depth <= 0.0 {
            return (self, 0);
        }
        let n = self.len();
        let s = self.n_samples;
        let mut names = Vec::with_capacity(n);
        let mut name_to_idx = HashMap::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);
        let mut gc = Vec::with_capacity(n);
        let mut tnf = Vec::with_capacity(n);
        let mut tnf_models = Vec::with_capacity(n);
        let mut depths = Vec::with_capacity(self.depths.len());
        let mut log_depths = Vec::with_capacity(self.log_depths.len());
        let mut mean_depth = Vec::with_capacity(n);
        let mut dropped = 0usize;

        for i in 0..n {
            let row = &self.depths[i * s..(i + 1) * s];
            let sum_d: f32 = row.iter().copied().sum();
            if sum_d < min_depth {
                dropped += 1;
                continue;
            }
            let new_idx = names.len();
            let name = self.names[i].clone();
            name_to_idx.insert(name.clone(), new_idx);
            names.push(name);
            lengths.push(self.lengths[i]);
            gc.push(self.gc[i]);
            tnf.push(self.tnf[i]);
            tnf_models.push(self.tnf_models[i]);
            depths.extend_from_slice(row);
            log_depths.extend_from_slice(&self.log_depths[i * s..(i + 1) * s]);
            mean_depth.push(self.mean_depth[i]);
        }

        (
            Self {
                names,
                name_to_idx,
                lengths,
                gc,
                tnf,
                tnf_models,
                n_samples: s,
                depths,
                log_depths,
                mean_depth,
                metric: self.metric,
            },
            dropped,
        )
    }
}

pub(crate) struct SingleDepthTable {
    pub(crate) n_samples: usize,
    pub(crate) rows: HashMap<String, Vec<f32>>,
}

fn parse_finite_f32(tok: &str, path: &Path, line_no: usize, col_label: &str) -> Result<f32, String> {
    let v = tok.parse::<f32>().map_err(|_| {
        format!(
            "Invalid float '{}' in column '{}' at {}:{}",
            tok,
            col_label,
            path.display(),
            line_no
        )
    })?;
    if !v.is_finite() {
        return Err(format!(
            "Non-finite value '{}' in column '{}' at {}:{}",
            tok,
            col_label,
            path.display(),
            line_no
        ));
    }
    Ok(v)
}

/// Parses a single abundance file: JGI depth table, MaxBin2 2-col `contig\tdepth`,
/// or multi-column plain TSV (plain or `.gz`, with or without header).
pub(crate) fn read_single_depth_file(path: &Path) -> Result<SingleDepthTable, String> {
    let raw = open_maybe_gzip(path)
        .map_err(|e| format!("Failed to open abundance file {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, raw);

    let mut first_line = String::new();
    let mut first_line_no = 0usize;
    loop {
        first_line.clear();
        let n = reader
            .read_line(&mut first_line)
            .map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
        if n == 0 {
            return Err(format!("Empty abundance file: {}", path.display()));
        }
        first_line_no += 1;
        if !first_line.trim().is_empty() {
            break;
        }
    }

    let first_trimmed = first_line.trim_end_matches(&['\r', '\n'][..]);
    let cols: Vec<&str> = split_ws_or_tab(first_trimmed);
    if cols.len() < 2 {
        return Err(format!(
            "Abundance file {} has fewer than 2 columns",
            path.display()
        ));
    }

    let is_jgi_prefix = cols.len() >= 3
        && cols[0].eq_ignore_ascii_case("contigName")
        && cols[1].eq_ignore_ascii_case("contigLen")
        && cols[2].eq_ignore_ascii_case("totalAvgDepth");

    let mut mean_cols = Vec::new();
    let first_is_data: bool;

    if is_jgi_prefix {
        first_is_data = false;
        if cols.len() == 3 {
            // Only contigName, contigLen, totalAvgDepth present.
            mean_cols.push(2);
        } else {
            let mut idx = 3usize;
            while idx < cols.len() {
                if idx + 1 < cols.len()
                    && (cols[idx + 1].ends_with("-var") || cols[idx + 1].ends_with(".var"))
                {
                    mean_cols.push(idx);
                    idx += 2;
                } else if cols[idx].ends_with("-var") || cols[idx].ends_with(".var") {
                    return Err(format!(
                        "Unexpected unpaired variance column '{}' in JGI abundance file {}",
                        cols[idx],
                        path.display()
                    ));
                } else {
                    mean_cols.push(idx);
                    idx += 1;
                }
            }
            if mean_cols.is_empty() {
                return Err(format!(
                    "No per-sample abundance columns found in JGI file {}",
                    path.display()
                ));
            }
        }
    } else {
        first_is_data = cols[1].parse::<f32>().is_ok();
        let start_col = if !first_is_data
            && (cols[1].eq_ignore_ascii_case("length")
                || cols[1].eq_ignore_ascii_case("contigLen"))
        {
            if cols.len() < 3 {
                return Err(format!(
                    "Abundance file {} has metadata header without any depth columns",
                    path.display()
                ));
            }
            2
        } else {
            1
        };
        for c in start_col..cols.len() {
            mean_cols.push(c);
        }
    }

    let n_samples = mean_cols.len();
    if n_samples == 0 {
        return Err(format!(
            "No abundance columns detected in {}",
            path.display()
        ));
    }
    let max_col = *mean_cols.iter().max().unwrap();

    let mut rows: HashMap<String, Vec<f32>> = HashMap::new();
    let mut parse_line = |trimmed: &str, line_no: usize| -> Result<(), String> {
        if trimmed.is_empty() || trimmed.starts_with('#') {
            return Ok(());
        }
        let parts = split_ws_or_tab(trimmed);
        if parts.len() <= max_col {
            return Err(format!(
                "Too few columns at {}:{} (found {}, expected at least {})",
                path.display(),
                line_no,
                parts.len(),
                max_col + 1
            ));
        }
        let cname = parts[0];
        if cname.is_empty() {
            return Ok(());
        }
        let mut vals = Vec::with_capacity(n_samples);
        for &c in &mean_cols {
            let label = if first_is_data {
                format!("col_{}", c + 1)
            } else {
                cols[c].to_string()
            };
            let v = parse_finite_f32(parts[c], path, line_no, &label)?;
            vals.push(v.max(0.0));
        }
        rows.insert(cname.to_string(), vals);
        Ok(())
    };

    if first_is_data {
        parse_line(first_trimmed, first_line_no)?;
    }

    let mut line = String::new();
    let mut line_no = first_line_no;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        parse_line(line.trim_end_matches(&['\r', '\n'][..]), line_no)?;
    }

    Ok(SingleDepthTable { n_samples, rows })
}

fn split_ws_or_tab(line: &str) -> Vec<&str> {
    if line.contains('\t') {
        line.split('\t').collect()
    } else {
        line.split_whitespace().collect()
    }
}

/// Expands `-abund` and `-abund_list` arguments into an ordered list of abundance file paths.
pub fn collect_abund_paths(
    abund_files: &[PathBuf],
    abund_list: Option<&Path>,
) -> Result<Vec<PathBuf>, String> {
    let mut all = abund_files.to_vec();
    if let Some(list_path) = abund_list {
        let raw = open_maybe_gzip(list_path)
            .map_err(|e| format!("Failed to open abund_list {}: {}", list_path.display(), e))?;
        let reader = BufReader::new(raw);
        let parent = list_path.parent().unwrap_or_else(|| Path::new("."));
        for line_res in reader.lines() {
            let line =
                line_res.map_err(|e| format!("Error reading {}: {}", list_path.display(), e))?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let p = PathBuf::from(trimmed);
            if p.is_absolute() || p.exists() {
                all.push(p);
            } else {
                all.push(parent.join(p));
            }
        }
    }
    Ok(all)
}

/// Loads a FASTA (plain or `.gz`) assembly and zero or more abundance files into a `Dataset`.
pub fn load_fasta_and_abunds(
    fasta_path: &Path,
    abund_paths: &[PathBuf],
    min_contig_len: usize,
    metric: TnfMetric,
) -> Result<Dataset, String> {
    let mut tables = Vec::with_capacity(abund_paths.len());
    let mut total_samples = 0usize;
    for p in abund_paths {
        let t = read_single_depth_file(p)?;
        total_samples += t.n_samples;
        tables.push(t);
    }

    let raw = open_maybe_gzip(fasta_path)
        .map_err(|e| format!("Failed to open FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, raw);

    let tnf_map = CanonicalTnfMap::new();
    let mut names = Vec::new();
    let mut name_to_idx = HashMap::new();
    let mut lengths = Vec::new();
    let mut gc = Vec::new();
    let mut tnf = Vec::new();
    let mut tnf_models = Vec::new();
    let mut depths = Vec::new();
    let mut log_depths = Vec::new();
    let mut mean_depth = Vec::new();

    let mut cur_name = String::new();
    let mut cur_seq: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut line = Vec::with_capacity(4096);
    let mut missing_per_table = vec![0usize; tables.len()];

    let mut flush = |name: &str, seq: &[u8]| {
        if name.is_empty() || seq.len() < min_contig_len {
            return;
        }
        let idx = names.len();
        let (freqs, gc_val) = tnf_map.compute_freqs_and_gc(seq);
        let feat = freqs_to_feature(&freqs, metric);
        names.push(name.to_string());
        name_to_idx.insert(name.to_string(), idx);
        lengths.push(seq.len());
        gc.push(gc_val);
        tnf.push(feat);
        tnf_models.push(TnfLengthModel::for_length(seq.len(), metric));

        if total_samples > 0 {
            let mut sum_d = 0.0f64;
            for (ti, tbl) in tables.iter().enumerate() {
                if let Some(vals) = tbl.rows.get(name) {
                    for &v in vals {
                        depths.push(v);
                        log_depths.push(log1p_depth(v));
                        sum_d += v as f64;
                    }
                } else {
                    missing_per_table[ti] += 1;
                    for _ in 0..tbl.n_samples {
                        depths.push(0.0);
                        log_depths.push(0.0);
                    }
                }
            }
            mean_depth.push((sum_d / total_samples as f64) as f32);
        } else {
            mean_depth.push(1.0);
        }
    };

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        if line.starts_with(b">") {
            flush(&cur_name, &cur_seq);
            cur_name.clear();
            let header = &line[1..];
            let trimmed = trim_ascii(header);
            let id_bytes = trimmed
                .split(|&b| b == b' ' || b == b'\t')
                .next()
                .unwrap_or(b"");
            cur_name.push_str(&String::from_utf8_lossy(id_bytes));
            cur_seq.clear();
        } else if !cur_name.is_empty() {
            for &b in &line {
                if b > b' ' {
                    cur_seq.push(b);
                }
            }
        }
    }
    flush(&cur_name, &cur_seq);

    let n_loaded = names.len();
    if n_loaded > 0 && !tables.is_empty() {
        for (ti, &miss) in missing_per_table.iter().enumerate() {
            if miss == n_loaded {
                return Err(format!(
                    "Abundance file {} matched 0 of {} contigs (>={} bp); check contig IDs",
                    abund_paths[ti].display(),
                    n_loaded,
                    min_contig_len
                ));
            } else if miss > 0 {
                eprintln!(
                    "[maxbin-rs] WARNING: {}/{} contigs (>={} bp) are missing from abundance file {}; treating missing coverages as 0.0",
                    miss,
                    n_loaded,
                    min_contig_len,
                    abund_paths[ti].display()
                );
            }
        }
    }

    Ok(Dataset {
        names,
        name_to_idx,
        lengths,
        gc,
        tnf,
        tnf_models,
        n_samples: total_samples,
        depths,
        log_depths,
        mean_depth,
        metric,
    })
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

/// Loads a precomputed features TSV (`contig\tlength\td_0...\t[v_0...]\ttnf_0...tnf_135`),
/// plain or `.gz`, accepting either simplex or CLR-transformed TNF columns.
pub fn load_features_tsv(
    path: &Path,
    min_contig_len: usize,
    metric: TnfMetric,
) -> Result<Dataset, String> {
    let raw = open_maybe_gzip(path)
        .map_err(|e| format!("Failed to open features TSV {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(2 << 20, raw);

    let mut header = String::new();
    if reader
        .read_line(&mut header)
        .map_err(|e| format!("Failed to read header of {}: {}", path.display(), e))?
        == 0
    {
        return Err(format!("Empty features TSV: {}", path.display()));
    }
    let cols: Vec<&str> = header.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    let mut d_cols = Vec::new();
    let mut tnf_cols = Vec::new();
    for (idx, &c) in cols.iter().enumerate() {
        if c.starts_with("d_") {
            d_cols.push(idx);
        } else if c.starts_with("tnf_") {
            tnf_cols.push(idx);
        }
    }
    if tnf_cols.len() != TNF_DIM {
        return Err(format!(
            "Expected {} tnf_* columns in {}, found {}",
            TNF_DIM,
            path.display(),
            tnf_cols.len()
        ));
    }
    let n_samples = d_cols.len();
    let tnf_map = CanonicalTnfMap::new();

    let mut names = Vec::new();
    let mut name_to_idx = HashMap::new();
    let mut lengths = Vec::new();
    let mut gc = Vec::new();
    let mut tnf = Vec::new();
    let mut tnf_models = Vec::new();
    let mut depths = Vec::new();
    let mut log_depths = Vec::new();
    let mut mean_depth = Vec::new();

    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < cols.len() {
            return Err(format!(
                "Too few columns at {}:{} (found {}, expected {})",
                path.display(),
                line_no,
                parts.len(),
                cols.len()
            ));
        }
        let length = parts[1].parse::<usize>().map_err(|_| {
            format!(
                "Invalid contig length '{}' at {}:{}",
                parts[1],
                path.display(),
                line_no
            )
        })?;
        if length < min_contig_len {
            continue;
        }

        let mut raw_tnf = [0.0f32; TNF_DIM];
        let mut any_neg = false;
        let mut sum_pos = 0.0f64;
        for (k, &ci) in tnf_cols.iter().enumerate() {
            let v = parse_finite_f32(parts[ci], path, line_no, cols[ci])?;
            if v < 0.0 {
                any_neg = true;
            }
            raw_tnf[k] = v;
            sum_pos += v as f64;
        }

        let mut row_depths = Vec::with_capacity(n_samples);
        for &ci in &d_cols {
            let v = parse_finite_f32(parts[ci], path, line_no, cols[ci])?;
            row_depths.push(v.max(0.0));
        }

        let freqs = if any_neg {
            clr_to_freqs(&raw_tnf)
        } else if sum_pos > 0.0 {
            let inv = (1.0 / sum_pos) as f32;
            let mut f = [0.0f32; TNF_DIM];
            for k in 0..TNF_DIM {
                f[k] = raw_tnf[k] * inv;
            }
            f
        } else {
            [1.0 / TNF_DIM as f32; TNF_DIM]
        };

        let idx = names.len();
        let name = parts[0].to_string();
        names.push(name.clone());
        name_to_idx.insert(name, idx);
        lengths.push(length);
        gc.push(tnf_map.estimate_gc_from_freqs(&freqs));
        tnf.push(freqs_to_feature(&freqs, metric));
        tnf_models.push(TnfLengthModel::for_length(length, metric));

        if n_samples > 0 {
            let mut sum_d = 0.0f64;
            for v in row_depths {
                depths.push(v);
                log_depths.push(log1p_depth(v));
                sum_d += v as f64;
            }
            mean_depth.push((sum_d / n_samples as f64) as f32);
        } else {
            mean_depth.push(1.0);
        }
    }

    Ok(Dataset {
        names,
        name_to_idx,
        lengths,
        gc,
        tnf,
        tnf_models,
        n_samples,
        depths,
        log_depths,
        mean_depth,
        metric,
    })
}

/// Reads precomputed per-contig marker hits from JSON (`{"contig": ["M1", ...]}`),
/// TSV (`contig\tmarker` or `contig\tM1,M2`), or HMMER `--tblout` format (plain or `.gz`).
pub fn read_markers(
    path: &Path,
    known_contigs: &HashMap<String, usize>,
) -> Result<HashMap<String, Vec<String>>, String> {
    let mut raw = open_maybe_gzip(path)
        .map_err(|e| format!("Failed to open markers {}: {}", path.display(), e))?;
    let mut text = String::new();
    raw.read_to_string(&mut text)
        .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;

    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        return parse_markers_json(trimmed);
    }

    // Detect HMMER tblout vs simple TSV.
    let mut out: HashMap<String, Vec<String>> = HashMap::new();
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        if l.contains('\t') {
            let mut parts = l.split('\t');
            let raw_c = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            let m_col = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            if raw_c.eq_ignore_ascii_case("contig")
                || raw_c.eq_ignore_ascii_case("contig_id")
                || raw_c.eq_ignore_ascii_case("target")
            {
                continue;
            }
            let contig = resolve_contig_name(raw_c, known_contigs);
            let entry = out.entry(contig).or_default();
            for m in m_col.split(',') {
                let mt = normalize_marker_id(m.trim());
                if !mt.is_empty() {
                    entry.push(mt);
                }
            }
        } else {
            // Whitespace-separated HMMER tblout: target_name acc query_name query_acc ...
            let cols: Vec<&str> = l.split_whitespace().collect();
            if cols.len() >= 4 {
                let raw_target = cols[0];
                let query_acc = if cols[3] != "-" { cols[3] } else { cols[2] };
                let contig = resolve_contig_name(raw_target, known_contigs);
                let marker = normalize_marker_id(query_acc);
                if !marker.is_empty() {
                    out.entry(contig).or_default().push(marker);
                }
            }
        }
    }

    // Sort marker lists per contig while preserving distinct copies for paralog detection.
    for v in out.values_mut() {
        v.sort();
    }
    Ok(out)
}

fn resolve_contig_name(raw: &str, known: &HashMap<String, usize>) -> String {
    if known.contains_key(raw) {
        return raw.to_string();
    }
    // Strip trailing Prodigal/orfcall-rs `_<orf_idx>` suffix when matching contig IDs.
    if let Some((prefix, suffix)) = raw.rsplit_once('_') {
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) && known.contains_key(prefix)
        {
            return prefix.to_string();
        }
    }
    raw.to_string()
}

fn normalize_marker_id(raw: &str) -> String {
    // Strip Pfam version suffix (e.g., `PF00177.24` -> `PF00177`) while keeping TIGR/COG/custom IDs intact.
    if raw.starts_with("PF") {
        if let Some((base, _)) = raw.split_once('.') {
            return base.to_string();
        }
    }
    raw.to_string()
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
            } else if b == b'\\' && *p < bytes.len() {
                let esc = bytes[*p];
                *p += 1;
                match esc {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'/' => s.push('/'),
                    b'n' => s.push('\n'),
                    b't' => s.push('\t'),
                    b'r' => s.push('\r'),
                    other => s.push(other as char),
                }
            } else {
                s.push(b as char);
            }
        }
        Err("Unterminated JSON string".to_string())
    };

    skip_ws(&mut pos);
    if pos >= bytes.len() || bytes[pos] != b'{' {
        return Err("Expected '{' at start of markers JSON".to_string());
    }
    pos += 1;
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    loop {
        skip_ws(&mut pos);
        if pos >= bytes.len() {
            return Err("Unexpected EOF in markers JSON".to_string());
        }
        if bytes[pos] == b'}' {
            break;
        }
        let key = parse_str(&mut pos)?;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b':' {
            return Err(format!("Expected ':' at byte {}", pos));
        }
        pos += 1;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b'[' {
            return Err(format!("Expected '[' at byte {}", pos));
        }
        pos += 1;
        let mut items = Vec::new();
        loop {
            skip_ws(&mut pos);
            if pos >= bytes.len() {
                return Err("Unexpected EOF inside marker array".to_string());
            }
            if bytes[pos] == b']' {
                pos += 1;
                break;
            }
            let m = normalize_marker_id(&parse_str(&mut pos)?);
            if !m.is_empty() {
                items.push(m);
            }
            skip_ws(&mut pos);
            if pos < bytes.len() && bytes[pos] == b',' {
                pos += 1;
            }
        }
        items.sort();
        map.insert(key, items);
        skip_ws(&mut pos);
        if pos < bytes.len() && bytes[pos] == b',' {
            pos += 1;
        }
    }
    Ok(map)
}

/// Optionally invokes external `orfcall-rs` + `hmmscan-rs` (when `--hmm-bin` and `--hmm-db` are provided)
/// to produce marker hits on the fly when `--markers` is absent.
pub fn run_external_hmm_markers(
    fasta_path: &Path,
    hmm_bin: &Path,
    hmm_db: &Path,
    orf_bin: Option<&Path>,
    threads: usize,
    work_prefix: &Path,
    known_contigs: &HashMap<String, usize>,
) -> Result<HashMap<String, Vec<String>>, String> {
    let parent = work_prefix
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)
        .map_err(|e| format!("Failed to create work dir {}: {}", parent.display(), e))?;

    let stem = work_prefix
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "maxbin".to_string());
    let faa_path = parent.join(format!("{}.orfs.faa", stem));
    let tbl_path = parent.join(format!("{}.hmm.tbl", stem));

    let orf_exe = orf_bin
        .map(|p| p.to_path_buf())
        .unwrap_or_else(|| PathBuf::from("orfcall-rs"));
    let orf_status = Command::new(&orf_exe)
        .arg("-i")
        .arg(fasta_path)
        .arg("-a")
        .arg(&faa_path)
        .arg("-t")
        .arg(threads.to_string())
        .status()
        .map_err(|e| format!("Failed to execute {}: {}", orf_exe.display(), e))?;
    if !orf_status.success() {
        return Err(format!(
            "ORF calling ({}) exited with status {}",
            orf_exe.display(),
            orf_status
        ));
    }

    let hmm_status = Command::new(hmm_bin)
        .arg("--tblout")
        .arg(&tbl_path)
        .arg("--cpu")
        .arg(threads.to_string())
        .arg(hmm_db)
        .arg(&faa_path)
        .status()
        .map_err(|e| format!("Failed to execute {}: {}", hmm_bin.display(), e))?;
    if !hmm_status.success() {
        return Err(format!(
            "HMM scan ({}) exited with status {}",
            hmm_bin.display(),
            hmm_status
        ));
    }

    read_markers(&tbl_path, known_contigs)
}

/// Summary statistics for one emitted bin.
pub struct BinSummary {
    pub genome_size: usize,
    pub n_contigs: usize,
}

/// Writes `<out_tsv>` (`contig\tbin`, no header) and `<summary_path>` (MaxBin2 5-column `.summary`).
pub fn write_tsv_and_summary(
    dataset: &Dataset,
    assignments: &[Option<usize>],
    n_bins: usize,
    out_tsv: &Path,
    summary_path: &Path,
    bin_prefix: &str,
    fasta_stem: &str,
    marker_completeness: Option<&[f64]>,
) -> Result<Vec<BinSummary>, String> {
    for p in [out_tsv, summary_path] {
        if let Some(parent) = p.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).map_err(|e| {
                    format!("Failed to create directory {}: {}", parent.display(), e)
                })?;
            }
        }
    }

    let mut bin_contigs: Vec<Vec<usize>> = vec![Vec::new(); n_bins];
    for (i, &opt_b) in assignments.iter().enumerate() {
        if let Some(b) = opt_b {
            if b < n_bins {
                bin_contigs[b].push(i);
            }
        }
    }

    // Write contig -> bin TSV sorted by bin index then contig name for deterministic output.
    {
        let file = File::create(out_tsv)
            .map_err(|e| format!("Failed to create {}: {}", out_tsv.display(), e))?;
        let mut w = BufWriter::with_capacity(1 << 20, file);
        for (b, contigs) in bin_contigs.iter().enumerate() {
            if contigs.is_empty() {
                continue;
            }
            let bin_name = format!("{}_{:03}", bin_prefix, b + 1);
            let mut idxs = contigs.clone();
            idxs.sort_by(|&a, &c| dataset.names[a].cmp(&dataset.names[c]));
            for idx in idxs {
                writeln!(w, "{}\t{}", dataset.names[idx], bin_name)
                    .map_err(|e| format!("Failed writing {}: {}", out_tsv.display(), e))?;
            }
        }
        w.flush()
            .map_err(|e| format!("Failed flushing {}: {}", out_tsv.display(), e))?;
    }

    // Compute and write MaxBin2 `.summary` table.
    let mut summaries = Vec::with_capacity(n_bins);
    {
        let file = File::create(summary_path)
            .map_err(|e| format!("Failed to create {}: {}", summary_path.display(), e))?;
        let mut w = BufWriter::new(file);
        writeln!(
            w,
            "Bin name\tAbundance\tCompleteness\tGenome size\tGC content"
        )
        .map_err(|e| format!("Failed writing {}: {}", summary_path.display(), e))?;

        for (b, contigs) in bin_contigs.iter().enumerate() {
            if contigs.is_empty() {
                continue;
            }
            let mut total_bp = 0usize;
            let mut weighted_abund = 0.0f64;
            let mut weighted_gc = 0.0f64;
            for &i in contigs {
                let l = dataset.lengths[i];
                total_bp += l;
                weighted_abund += (l as f64) * (dataset.mean_depth[i] as f64);
                weighted_gc += (l as f64) * (dataset.gc[i] as f64);
            }
            let denom = (total_bp.max(1)) as f64;
            let abund = weighted_abund / denom;
            let gc_pct = 100.0 * weighted_gc / denom;
            let comp = marker_completeness.map(|c| c[b]);
            let fasta_name = format!("{}.{:03}.fasta", fasta_stem, b + 1);

            let comp_str = match comp {
                Some(pct) => format!("{:.1}%", pct.clamp(0.0, 100.0)),
                None => "NA".to_string(),
            };
            writeln!(
                w,
                "{}\t{:.2}\t{}\t{}\t{:.1}",
                fasta_name, abund, comp_str, total_bp, gc_pct
            )
            .map_err(|e| format!("Failed writing {}: {}", summary_path.display(), e))?;

            summaries.push(BinSummary {
                genome_size: total_bp,
                n_contigs: contigs.len(),
            });
        }
        w.flush()
            .map_err(|e| format!("Failed flushing {}: {}", summary_path.display(), e))?;
    }

    Ok(summaries)
}

/// Streams the original FASTA (plain or `.gz`) and writes per-bin FASTA files in bounded
/// open-file batches so large bin counts never exceed OS file-descriptor limits.
pub fn write_bin_fastas(
    fasta_path: &Path,
    dataset: &Dataset,
    assignments: &[Option<usize>],
    n_bins: usize,
    out_paths: &[PathBuf],
) -> Result<(), String> {
    if n_bins == 0 {
        return Ok(());
    }
    debug_assert_eq!(out_paths.len(), n_bins);

    let mut contig_to_bin: HashMap<&str, usize> = HashMap::new();
    let mut active_bins: HashSet<usize> = HashSet::new();
    let mut expected_per_bin: HashMap<usize, usize> = HashMap::new();
    for (i, &opt_b) in assignments.iter().enumerate() {
        if let Some(b) = opt_b {
            if b < n_bins {
                if contig_to_bin.insert(dataset.names[i].as_str(), b).is_some() {
                    return Err(format!(
                        "Duplicate assigned contig ID '{}' in dataset; refusing ambiguous FASTA export",
                        dataset.names[i]
                    ));
                }
                active_bins.insert(b);
                *expected_per_bin.entry(b).or_insert(0) += 1;
            }
        }
    }
    if active_bins.is_empty() {
        return Ok(());
    }

    // Pass 1: validate complete, unambiguous 1-to-1 FASTA coverage before creating or truncating outputs.
    {
        let raw = open_maybe_gzip(fasta_path)
            .map_err(|e| format!("Failed to open FASTA {}: {}", fasta_path.display(), e))?;
        let mut reader = BufReader::with_capacity(1 << 20, raw);
        let mut line = Vec::with_capacity(4096);
        let mut seen: HashMap<&str, usize> = HashMap::with_capacity(contig_to_bin.len());
        loop {
            line.clear();
            let n = reader
                .read_until(b'\n', &mut line)
                .map_err(|e| format!("Error reading FASTA {}: {}", fasta_path.display(), e))?;
            if n == 0 {
                break;
            }
            if line.starts_with(b">") {
                let trimmed = trim_ascii(&line[1..]);
                let id_bytes = trimmed
                    .split(|&b| b == b' ' || b == b'\t')
                    .next()
                    .unwrap_or(b"");
                let id_str = String::from_utf8_lossy(id_bytes);
                if let Some((&key, _)) = contig_to_bin.get_key_value(id_str.as_ref()) {
                    let c = seen.entry(key).or_insert(0);
                    *c += 1;
                    if *c > 1 {
                        return Err(format!(
                            "Duplicate contig ID '{}' encountered in FASTA {}; refusing ambiguous bin FASTA export",
                            key,
                            fasta_path.display()
                        ));
                    }
                }
            }
        }
        if seen.len() != contig_to_bin.len() {
            let mut missing: Vec<&str> = contig_to_bin
                .keys()
                .copied()
                .filter(|k| !seen.contains_key(k))
                .collect();
            missing.sort_unstable();
            let sample = missing.first().copied().unwrap_or("");
            return Err(format!(
                "FASTA {} is missing {} of {} assigned contig(s) (first missing: '{}'); refusing to publish incomplete bin files",
                fasta_path.display(),
                missing.len(),
                contig_to_bin.len(),
                sample
            ));
        }
    }

    let mut sorted_bins: Vec<usize> = active_bins.into_iter().collect();
    sorted_bins.sort_unstable();

    for &b in &sorted_bins {
        if let Some(parent) = out_paths[b].parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).map_err(|e| {
                    format!("Failed to create bin FASTA dir {}: {}", parent.display(), e)
                })?;
            }
        }
    }

    let stage_tag = format!(
        ".tmp_maxbin_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    );

    // Stage all bin FASTA files first (batched to avoid EMFILE), then atomically rename into place.
    let mut staged_pairs: Vec<(PathBuf, PathBuf)> = Vec::with_capacity(sorted_bins.len());
    const MAX_OPEN_FILES: usize = 128;
    for chunk in sorted_bins.chunks(MAX_OPEN_FILES) {
        let mut writers: HashMap<usize, (PathBuf, BufWriter<File>)> =
            HashMap::with_capacity(chunk.len());
        let mut emitted_chunk = 0usize;
        let expected_chunk: usize = chunk.iter().map(|b| expected_per_bin[b]).sum();

        for &b in chunk {
            let final_p = &out_paths[b];
            let tmp_name = format!(
                "{}_{}",
                stage_tag,
                final_p
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_else(|| format!("bin_{}.fa", b))
            );
            let tmp_p = match final_p.parent() {
                Some(p) if !p.as_os_str().is_empty() => p.join(tmp_name),
                _ => PathBuf::from(tmp_name),
            };
            let f = OpenOptions::new()
                .create(true)
                .write(true)
                .truncate(true)
                .open(&tmp_p)
                .map_err(|e| {
                    for (_, (p, _)) in &writers {
                        let _ = fs::remove_file(p);
                    }
                    for (p, _) in &staged_pairs {
                        let _ = fs::remove_file(p);
                    }
                    format!("Failed to create {}: {}", tmp_p.display(), e)
                })?;
            writers.insert(b, (tmp_p, BufWriter::with_capacity(64 * 1024, f)));
        }

        let cleanup_all =
            |ws: &HashMap<usize, (PathBuf, BufWriter<File>)>, staged: &[(PathBuf, PathBuf)]| {
                for (_, (p, _)) in ws {
                    let _ = fs::remove_file(p);
                }
                for (p, _) in staged {
                    let _ = fs::remove_file(p);
                }
            };

        let raw = match open_maybe_gzip(fasta_path) {
            Ok(r) => r,
            Err(e) => {
                cleanup_all(&writers, &staged_pairs);
                return Err(format!("Failed to open FASTA {}: {}", fasta_path.display(), e));
            }
        };
        let mut reader = BufReader::with_capacity(1 << 20, raw);
        let mut line = Vec::with_capacity(4096);
        let mut active_bin: Option<usize> = None;

        loop {
            line.clear();
            let n = match reader.read_until(b'\n', &mut line) {
                Ok(n) => n,
                Err(e) => {
                    cleanup_all(&writers, &staged_pairs);
                    return Err(format!("Error reading FASTA {}: {}", fasta_path.display(), e));
                }
            };
            if n == 0 {
                break;
            }
            if line.starts_with(b">") {
                let trimmed = trim_ascii(&line[1..]);
                let id_bytes = trimmed
                    .split(|&b| b == b' ' || b == b'\t')
                    .next()
                    .unwrap_or(b"");
                let id_str = String::from_utf8_lossy(id_bytes);
                active_bin = contig_to_bin
                    .get(id_str.as_ref())
                    .copied()
                    .filter(|b| writers.contains_key(b));
                if active_bin.is_some() {
                    emitted_chunk += 1;
                }
            }
            if let Some(b) = active_bin {
                if let Some((_, w)) = writers.get_mut(&b) {
                    if let Err(e) = w.write_all(&line) {
                        cleanup_all(&writers, &staged_pairs);
                        return Err(format!("Failed writing bin FASTA: {}", e));
                    }
                }
            }
        }

        if emitted_chunk != expected_chunk {
            cleanup_all(&writers, &staged_pairs);
            return Err(format!(
                "FASTA export count mismatch: emitted {} records for {} assigned contigs",
                emitted_chunk, expected_chunk
            ));
        }

        for (b, (tmp_p, mut w)) in writers {
            if let Err(e) = w.flush() {
                let _ = fs::remove_file(&tmp_p);
                for (p, _) in &staged_pairs {
                    let _ = fs::remove_file(p);
                }
                return Err(format!("Failed flushing bin FASTA: {}", e));
            }
            drop(w);
            staged_pairs.push((tmp_p, out_paths[b].clone()));
        }
    }

    for (tmp_p, final_p) in staged_pairs {
        fs::rename(&tmp_p, &final_p).map_err(|e| {
            format!(
                "Failed publishing bin FASTA {} -> {}: {}",
                tmp_p.display(),
                final_p.display(),
                e
            )
        })?;
    }

    Ok(())
}
