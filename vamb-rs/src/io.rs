//! I/O routines for FASTA assemblies, JGI depth tables, VAMB abundance TSVs,
//! precomputed feature tables, SCG marker tables, and output bins.

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub struct ContigRecord {
    pub name: String,
    pub seq: Vec<u8>,
}

pub struct DepthTable {
    pub n_samples: usize,
    #[allow(dead_code)]
    pub sample_names: Vec<String>,
    pub depths: HashMap<String, Vec<f32>>,
}

pub struct PrecomputedTable {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub n_samples: usize,
    /// Row-major `(n_contigs, n_samples)` raw depths.
    pub depths: Vec<f32>,
    /// Row-major `(n_contigs, tnf_dim)` TNF values (either 136 raw freqs or 136 CLR).
    pub tnf: Vec<f32>,
    pub tnf_dim: usize,
    pub tnf_is_raw_freq: bool,
}

/// Read FASTA sequences with length >= `min_len`, keeping the first whitespace-delimited ID.
pub fn read_fasta(path: &Path, min_len: usize) -> Result<Vec<ContigRecord>, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open FASTA {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut records = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(8192);
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                if cur_seq.len() >= min_len {
                    records.push(ContigRecord {
                        name,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let id = header
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_string();
            cur_name = Some(id);
        } else if !trimmed.is_empty() {
            cur_seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    if let Some(name) = cur_name.take() {
        if cur_seq.len() >= min_len {
            records.push(ContigRecord { name, seq: cur_seq });
        }
    }
    Ok(records)
}

/// Read a MetaBAT2 JGI depth table (`contigName contigLen totalAvgDepth s1 s1-var ...`)
/// or a generic tab-separated depth table (`contig d1 d2 ...`).
pub fn read_depths_jgi(path: &Path) -> Result<DepthTable, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut header_line = String::new();
    let n = reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Error reading depths header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Empty depth file: {}", path.display()));
    }
    let cols: Vec<&str> = header_line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    if cols.len() < 2 {
        return Err(format!("Depth file {} has fewer than 2 columns", path.display()));
    }

    let is_jgi = cols.len() >= 3
        && (cols[0].eq_ignore_ascii_case("contigName")
            || cols[1].eq_ignore_ascii_case("contigLen")
            || cols[2].eq_ignore_ascii_case("totalAvgDepth"));

    let mut sample_col_indices = Vec::new();
    let mut sample_names = Vec::new();
    if is_jgi {
        // Pick per-sample depth columns (skip contigName, contigLen, totalAvgDepth, and *-var).
        for (idx, &col) in cols.iter().enumerate().skip(3) {
            if !col.ends_with("-var") && !col.ends_with(".var") {
                sample_col_indices.push(idx);
                sample_names.push(col.to_string());
            }
        }
        // Fallback to totalAvgDepth when no per-sample columns exist.
        if sample_col_indices.is_empty() {
            sample_col_indices.push(2);
            sample_names.push(cols[2].to_string());
        }
    } else {
        // Check if first row is header or data (if col 1 parses as float, treat as headerless).
        let first_is_data = cols[1].parse::<f32>().is_ok();
        if first_is_data {
            for idx in 1..cols.len() {
                sample_col_indices.push(idx);
                sample_names.push(format!("s{}", idx - 1));
            }
            let mut depths = HashMap::new();
            let mut vals = Vec::with_capacity(sample_col_indices.len());
            for &idx in &sample_col_indices {
                let v = cols[idx].parse::<f32>().unwrap_or(0.0);
                vals.push(if v.is_finite() && v > 0.0 { v } else { 0.0 });
            }
            depths.insert(cols[0].to_string(), vals);
            return read_depth_rows(&mut reader, &sample_col_indices, sample_names, depths);
        } else {
            for (idx, &col) in cols.iter().enumerate().skip(1) {
                sample_col_indices.push(idx);
                sample_names.push(col.to_string());
            }
        }
    }

    read_depth_rows(&mut reader, &sample_col_indices, sample_names, HashMap::new())
}

/// Read a VAMB abundance TSV (`contigname\ts1\ts2...`).
pub fn read_abundance_tsv(path: &Path) -> Result<DepthTable, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open abundance {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut header_line = String::new();
    let n = reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Error reading abundance header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Empty abundance file: {}", path.display()));
    }
    let cols: Vec<&str> = header_line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    if cols.len() < 2 {
        return Err(format!("Abundance file {} has fewer than 2 columns", path.display()));
    }
    let first_is_data = cols[1].parse::<f32>().is_ok();
    let mut sample_col_indices = Vec::new();
    let mut sample_names = Vec::new();
    let mut depths = HashMap::new();
    if first_is_data {
        for idx in 1..cols.len() {
            sample_col_indices.push(idx);
            sample_names.push(format!("s{}", idx - 1));
        }
        let mut vals = Vec::with_capacity(sample_col_indices.len());
        for &idx in &sample_col_indices {
            let v = cols[idx].parse::<f32>().unwrap_or(0.0);
            vals.push(if v.is_finite() && v > 0.0 { v } else { 0.0 });
        }
        depths.insert(cols[0].to_string(), vals);
    } else {
        for (idx, &col) in cols.iter().enumerate().skip(1) {
            sample_col_indices.push(idx);
            sample_names.push(col.to_string());
        }
    }
    read_depth_rows(&mut reader, &sample_col_indices, sample_names, depths)
}

fn read_depth_rows<R: BufRead>(
    reader: &mut R,
    sample_col_indices: &[usize],
    sample_names: Vec<String>,
    mut depths: HashMap<String, Vec<f32>>,
) -> Result<DepthTable, String> {
    let n_samples = sample_col_indices.len();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading depth row: {}", e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.is_empty() {
            continue;
        }
        let mut vals = Vec::with_capacity(n_samples);
        for &idx in sample_col_indices {
            let v = cols
                .get(idx)
                .and_then(|s| s.parse::<f32>().ok())
                .unwrap_or(0.0);
            vals.push(if v.is_finite() && v > 0.0 { v } else { 0.0 });
        }
        depths.insert(cols[0].to_string(), vals);
    }
    Ok(DepthTable {
        n_samples,
        sample_names,
        depths,
    })
}

/// Read precomputed features TSV:
/// `contig \t length \t d_0 ... d_{S-1} \t tnf_0 ... tnf_{K-1}`
/// Filters contigs with `length >= min_len` and auto-detects whether TNF columns
/// contain raw canonical 4-mer frequencies (all >= 0, row sum ~ 1) or CLR values.
pub fn read_features_tsv(path: &Path, min_len: usize) -> Result<PrecomputedTable, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open features {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Error reading features header: {}", e))?;
    if n == 0 {
        return Err(format!("Empty features file: {}", path.display()));
    }
    let cols: Vec<&str> = header.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    if cols.len() < 4 {
        return Err(format!("Invalid features TSV header in {}", path.display()));
    }
    let mut depth_cols = Vec::new();
    let mut tnf_cols = Vec::new();
    for (idx, &col) in cols.iter().enumerate().skip(2) {
        if col.starts_with("tnf_") || col.starts_with("TNF_") {
            tnf_cols.push(idx);
        } else {
            depth_cols.push(idx);
        }
    }
    if depth_cols.is_empty() || tnf_cols.is_empty() {
        return Err(format!(
            "Features TSV {} must have depth columns and tnf_* columns",
            path.display()
        ));
    }
    let n_samples = depth_cols.len();
    let tnf_dim = tnf_cols.len();

    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut depths = Vec::new();
    let mut tnf = Vec::new();
    let mut any_negative_tnf = false;
    let mut first_row_sum = 0.0f64;

    let mut line = String::new();
    loop {
        line.clear();
        let bytes = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading features TSV: {}", e))?;
        if bytes == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let mut iter = trimmed.split('\t');
        let cname = match iter.next() {
            Some(s) => s,
            None => continue,
        };
        let clen: usize = match iter.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        if clen < min_len {
            continue;
        }
        // Depth columns appear consecutively right after length, followed by tnf columns.
        // Fall back to indexed parsing only if column order differs.
        let mut row_d = Vec::with_capacity(n_samples);
        let mut row_t = Vec::with_capacity(tnf_dim);
        let mut col_idx = 2usize;
        let mut d_pos = 0usize;
        let mut t_pos = 0usize;
        for tok in iter {
            if d_pos < depth_cols.len() && col_idx == depth_cols[d_pos] {
                let v = tok.parse::<f32>().unwrap_or(0.0);
                row_d.push(if v.is_finite() && v > 0.0 { v } else { 0.0 });
                d_pos += 1;
            } else if t_pos < tnf_cols.len() && col_idx == tnf_cols[t_pos] {
                let v = tok.parse::<f32>().unwrap_or(0.0);
                let vf = if v.is_finite() { v } else { 0.0 };
                if vf < 0.0 {
                    any_negative_tnf = true;
                }
                row_t.push(vf);
                t_pos += 1;
            }
            col_idx += 1;
        }
        if row_d.len() != n_samples || row_t.len() != tnf_dim {
            continue;
        }
        if names.is_empty() {
            first_row_sum = row_t.iter().map(|&x| x as f64).sum();
        }
        names.push(cname.to_string());
        lengths.push(clen);
        depths.extend_from_slice(&row_d);
        tnf.extend_from_slice(&row_t);
    }

    let tnf_is_raw_freq = !any_negative_tnf && (first_row_sum - 1.0).abs() < 0.05;
    Ok(PrecomputedTable {
        names,
        lengths,
        n_samples,
        depths,
        tnf,
        tnf_dim,
        tnf_is_raw_freq,
    })
}

/// Read SCG markers from either a flat JSON object (`{"contig": ["PF001", ...]}`)
/// or a 2-column TSV (`contig\tmarker`).
pub fn read_markers(path: &Path) -> Result<HashMap<String, Vec<String>>, String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;
    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        parse_markers_json(trimmed)
    } else {
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        for line in trimmed.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let mut parts = l.split('\t');
            let contig = match parts.next() {
                Some(c) if !c.eq_ignore_ascii_case("contig") && !c.eq_ignore_ascii_case("contig_id") => c,
                _ => continue,
            };
            if let Some(marker) = parts.next() {
                map.entry(contig.to_string())
                    .or_default()
                    .push(marker.to_string());
            }
        }
        Ok(map)
    }
}

fn parse_markers_json(input: &str) -> Result<HashMap<String, Vec<String>>, String> {
    let bytes = input.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    let mut out: HashMap<String, Vec<String>> = HashMap::new();

    let skip_ws = |pos: &mut usize| {
        while *pos < n && bytes[*pos].is_ascii_whitespace() {
            *pos += 1;
        }
    };
    let read_str = |pos: &mut usize| -> Result<String, String> {
        skip_ws(pos);
        if *pos >= n || bytes[*pos] != b'"' {
            return Err(format!("Expected '\"' at byte {}", *pos));
        }
        *pos += 1;
        let mut s = String::new();
        while *pos < n {
            let b = bytes[*pos];
            *pos += 1;
            if b == b'"' {
                return Ok(s);
            } else if b == b'\\' && *pos < n {
                let esc = bytes[*pos];
                *pos += 1;
                s.push(esc as char);
            } else {
                s.push(b as char);
            }
        }
        Err("Unterminated JSON string".to_string())
    };

    skip_ws(&mut i);
    if i >= n || bytes[i] != b'{' {
        return Err("Expected '{' at start of markers JSON".to_string());
    }
    i += 1;
    loop {
        skip_ws(&mut i);
        if i >= n {
            break;
        }
        if bytes[i] == b'}' {
            break;
        }
        if bytes[i] == b',' {
            i += 1;
            continue;
        }
        let key = read_str(&mut i)?;
        skip_ws(&mut i);
        if i >= n || bytes[i] != b':' {
            return Err(format!("Expected ':' after key {} at byte {}", key, i));
        }
        i += 1;
        skip_ws(&mut i);
        if i >= n || bytes[i] != b'[' {
            return Err(format!("Expected '[' for key {} at byte {}", key, i));
        }
        i += 1;
        let mut vals = Vec::new();
        loop {
            skip_ws(&mut i);
            if i >= n {
                return Err("Unterminated array in markers JSON".to_string());
            }
            if bytes[i] == b']' {
                i += 1;
                break;
            }
            if bytes[i] == b',' {
                i += 1;
                continue;
            }
            vals.push(read_str(&mut i)?);
        }
        if !vals.is_empty() {
            out.insert(key, vals);
        }
    }
    Ok(out)
}

/// Write DAS_Tool-format `contig\tbin` TSV.
pub fn write_contig2bin(path: &Path, assignments: &[(String, String)]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create parent dir {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create output TSV {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(1 << 20, file);
    for (contig, bin_id) in assignments {
        writeln!(writer, "{}\t{}", contig, bin_id)
            .map_err(|e| format!("Write error on {}: {}", path.display(), e))?;
    }
    writer
        .flush()
        .map_err(|e| format!("Flush error on {}: {}", path.display(), e))?;
    Ok(())
}

/// Write per-bin FASTA files (`<bin_id>.fa`) into `bins_dir`.
pub fn write_bin_fastas(
    bins_dir: &Path,
    fasta_path: &Path,
    assignments: &[(String, String)],
) -> Result<usize, String> {
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("Failed to create bins dir {}: {}", bins_dir.display(), e))?;

    let mut contig_to_bin: HashMap<&str, &str> = HashMap::with_capacity(assignments.len());
    let mut bin_set: HashSet<&str> = HashSet::new();
    for (c, b) in assignments {
        contig_to_bin.insert(c.as_str(), b.as_str());
        bin_set.insert(b.as_str());
    }

    // Stream FASTA once and buffer per-bin sequences in memory before writing.
    let mut bin_seqs: HashMap<&str, Vec<(String, Vec<u8>)>> = HashMap::with_capacity(bin_set.len());
    let file = File::open(fasta_path)
        .map_err(|e| format!("Failed to reopen FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut line = String::new();
    let mut cur_name: Option<String> = None;
    let mut cur_bin: Option<&str> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    fn flush_rec<'a>(
        name: Option<String>,
        bin: Option<&'a str>,
        seq: &mut Vec<u8>,
        store: &mut HashMap<&'a str, Vec<(String, Vec<u8>)>>,
    ) {
        if let (Some(n), Some(b)) = (name, bin) {
            store.entry(b).or_default().push((n, std::mem::take(seq)));
        } else {
            seq.clear();
        }
    }

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(header) = trimmed.strip_prefix('>') {
            flush_rec(cur_name.take(), cur_bin.take(), &mut cur_seq, &mut bin_seqs);
            let id = header.split_whitespace().next().unwrap_or("");
            if let Some(&b) = contig_to_bin.get(id) {
                cur_name = Some(id.to_string());
                cur_bin = Some(b);
            }
        } else if cur_bin.is_some() && !trimmed.is_empty() {
            cur_seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    flush_rec(cur_name.take(), cur_bin.take(), &mut cur_seq, &mut bin_seqs);

    let mut written = 0usize;
    let mut bin_ids: Vec<&str> = bin_seqs.keys().copied().collect();
    bin_ids.sort_unstable();
    for bid in bin_ids {
        let out_path = bins_dir.join(format!("{}.fa", bid));
        let f = File::create(&out_path)
            .map_err(|e| format!("Failed to create {}: {}", out_path.display(), e))?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        if let Some(recs) = bin_seqs.get(bid) {
            for (cname, seq) in recs {
                writeln!(w, ">{}", cname)
                    .map_err(|e| format!("Write error {}: {}", out_path.display(), e))?;
                for chunk in seq.chunks(80) {
                    w.write_all(chunk)
                        .map_err(|e| format!("Write error {}: {}", out_path.display(), e))?;
                    w.write_all(b"\n")
                        .map_err(|e| format!("Write error {}: {}", out_path.display(), e))?;
                }
            }
        }
        w.flush()
            .map_err(|e| format!("Flush error {}: {}", out_path.display(), e))?;
        written += 1;
    }
    Ok(written)
}
