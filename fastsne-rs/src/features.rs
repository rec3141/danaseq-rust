//! FASTA k-mer extraction (contig-level or windowed), generic matrix loading, and depth joining.

use std::collections::HashMap;
use std::io::{self, BufRead};
use std::path::Path;

use crate::gzip::open_maybe_gz;

/// Metadata for a single embedded item (contig, window, or matrix row).
#[derive(Clone, Debug)]
pub struct ItemMeta {
    pub id: String,
    pub contig_id: String,
    pub start: usize,
    pub end: usize,
    pub length_bp: usize,
    pub gc: f64,
}

/// Row-major feature matrix paired with per-item metadata.
#[derive(Clone, Debug)]
pub struct FeatureDataset {
    pub items: Vec<ItemMeta>,
    pub n_rows: usize,
    pub n_dims: usize,
    /// Row-major `n_rows * n_dims` matrix.
    pub data: Vec<f32>,
}

/// Feature transformation mode applied to k-mer counts or input matrix values.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Transform {
    L1,
    Clr,
    FourthRoot,
    None,
}

impl Transform {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "l1" | "freq" | "rel" => Ok(Transform::L1),
            "clr" => Ok(Transform::Clr),
            "fourth-root" | "fourth_root" | "4th-root" | "root4" => Ok(Transform::FourthRoot),
            "none" | "raw" => Ok(Transform::None),
            _ => Err(format!(
                "unsupported transform '{s}' (expected l1, clr, fourth-root, or none)"
            )),
        }
    }
}

/// Precomputed canonical reverse-complement k-mer lookup table.
pub struct KmerTable {
    pub k: usize,
    pub n_dims: usize,
    pub mask: usize,
    pub bucket: Vec<u16>,
    pub base_lut: [u8; 256],
}

impl KmerTable {
    pub fn new(k: usize) -> Result<Self, String> {
        if k != 4 && k != 5 {
            return Err(format!("unsupported k-mer size {k} (expected 4 or 5)"));
        }
        let n_codes = 1usize << (2 * k);
        let mask = n_codes - 1;
        let mut canon = vec![0usize; n_codes];
        for code in 0..n_codes {
            let rc = revcomp_code(code, k);
            canon[code] = code.min(rc);
        }
        let mut unique = canon.clone();
        unique.sort_unstable();
        unique.dedup();
        let n_dims = unique.len();

        let mut code_to_bucket = vec![0u16; n_codes];
        for (b, &c) in unique.iter().enumerate() {
            code_to_bucket[c] = b as u16;
        }
        let mut bucket = vec![0u16; n_codes];
        for code in 0..n_codes {
            bucket[code] = code_to_bucket[canon[code]];
        }

        let mut base_lut = [4u8; 256];
        base_lut[b'A' as usize] = 0;
        base_lut[b'a' as usize] = 0;
        base_lut[b'C' as usize] = 1;
        base_lut[b'c' as usize] = 1;
        base_lut[b'G' as usize] = 2;
        base_lut[b'g' as usize] = 2;
        base_lut[b'T' as usize] = 3;
        base_lut[b't' as usize] = 3;

        Ok(Self {
            k,
            n_dims,
            mask,
            bucket,
            base_lut,
        })
    }

    /// Computes canonical k-mer feature vector and GC fraction for a DNA slice.
    pub fn extract_window(
        &self,
        seq: &[u8],
        transform: Transform,
        out_row: &mut [f32],
        counts_buf: &mut [u32],
    ) -> f64 {
        counts_buf.fill(0);
        let mut code = 0usize;
        let mut valid_run = 0usize;
        let mut gc = 0usize;
        let mut acgt = 0usize;
        let k = self.k;
        let mask = self.mask;

        for &b in seq {
            let v = self.base_lut[b as usize];
            if v < 4 {
                acgt += 1;
                if v == 1 || v == 2 {
                    gc += 1;
                }
                code = ((code << 2) | (v as usize)) & mask;
                valid_run += 1;
                if valid_run >= k {
                    let idx = self.bucket[code] as usize;
                    counts_buf[idx] += 1;
                }
            } else {
                valid_run = 0;
                code = 0;
            }
        }

        apply_transform(counts_buf, transform, out_row);
        if acgt > 0 {
            gc as f64 / acgt as f64
        } else {
            0.0
        }
    }
}

#[inline]
fn revcomp_code(mut code: usize, k: usize) -> usize {
    let mut rc = 0usize;
    for _ in 0..k {
        let base = code & 3;
        rc = (rc << 2) | (3 - base);
        code >>= 2;
    }
    rc
}

fn apply_transform(counts: &[u32], transform: Transform, out: &mut [f32]) {
    let n = counts.len();
    match transform {
        Transform::L1 => {
            let sum: u64 = counts.iter().map(|&c| c as u64).sum();
            if sum == 0 {
                out.fill(0.0);
            } else {
                let inv = 1.0 / (sum as f64);
                for i in 0..n {
                    out[i] = (counts[i] as f64 * inv) as f32;
                }
            }
        }
        Transform::FourthRoot => {
            let sum: u64 = counts.iter().map(|&c| c as u64).sum();
            if sum == 0 {
                out.fill(0.0);
            } else {
                let inv = 1.0 / (sum as f64);
                for i in 0..n {
                    let freq = counts[i] as f64 * inv;
                    out[i] = freq.sqrt().sqrt() as f32;
                }
            }
        }
        Transform::Clr => {
            let mut mean_log = 0.0f64;
            for i in 0..n {
                let v = ((counts[i] as f64) + 1.0).ln();
                out[i] = v as f32;
                mean_log += v;
            }
            mean_log /= n as f64;
            let mean_f32 = mean_log as f32;
            for v in out.iter_mut() {
                *v -= mean_f32;
            }
        }
        Transform::None => {
            for i in 0..n {
                out[i] = counts[i] as f32;
            }
        }
    }
}

/// Configuration for FASTA ingestion and windowing.
#[derive(Clone, Debug)]
pub struct FastaConfig {
    pub kmer: usize,
    pub min_len: usize,
    pub window: Option<usize>,
    pub step: Option<usize>,
    pub transform: Transform,
    pub threads: usize,
}

/// Computes window spans `(start, end)` for a single contig of length `len`.
pub fn compute_windows(
    len: usize,
    min_len: usize,
    window: Option<usize>,
    step: Option<usize>,
) -> Vec<(usize, usize)> {
    if len < min_len {
        return Vec::new();
    }
    let Some(w) = window else {
        return vec![(0, len)];
    };
    if w == 0 || len < w {
        return vec![(0, len)];
    }
    let s = step.unwrap_or(w).max(1);
    let mut spans = Vec::with_capacity((len / s) + 2);
    let mut start = 0usize;
    let mut last_end = 0usize;
    while start + w <= len {
        spans.push((start, start + w));
        last_end = start + w;
        start += s;
    }
    if last_end < len && (len - last_end) >= min_len {
        spans.push((last_end, len));
    }
    spans
}

struct ContigRecord {
    id: String,
    seq: Vec<u8>,
}

/// Loads a plain or gzipped FASTA file and extracts canonical k-mer features in parallel batches.
pub fn load_fasta_features<P: AsRef<Path>>(
    path: P,
    cfg: &FastaConfig,
) -> Result<FeatureDataset, String> {
    let table = KmerTable::new(cfg.kmer)?;
    let mut reader = open_maybe_gz(path.as_ref())
        .map_err(|e| format!("failed to open FASTA '{}': {e}", path.as_ref().display()))?;

    let mut items: Vec<ItemMeta> = Vec::new();
    let mut data: Vec<f32> = Vec::new();

    let mut batch: Vec<ContigRecord> = Vec::new();
    let mut batch_bytes = 0usize;
    const BATCH_BYTE_LIMIT: usize = 32 * 1024 * 1024;

    let mut cur_id: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line_buf = Vec::with_capacity(4096);

    loop {
        line_buf.clear();
        let n = reader
            .read_until(b'\n', &mut line_buf)
            .map_err(|e| format!("FASTA read error: {e}"))?;
        if n == 0 {
            break;
        }
        // Strip trailing CR/LF
        while line_buf
            .last()
            .is_some_and(|&b| b == b'\n' || b == b'\r')
        {
            line_buf.pop();
        }
        if line_buf.is_empty() {
            continue;
        }
        if line_buf[0] == b'>' {
            if let Some(id) = cur_id.take() {
                if cur_seq.len() >= cfg.min_len {
                    batch_bytes += cur_seq.len();
                    batch.push(ContigRecord {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                    if batch_bytes >= BATCH_BYTE_LIMIT {
                        process_contig_batch(&batch, &table, cfg, &mut items, &mut data);
                        batch.clear();
                        batch_bytes = 0;
                    }
                } else {
                    cur_seq.clear();
                }
            }
            let header = &line_buf[1..];
            let id_end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            cur_id = Some(String::from_utf8_lossy(&header[..id_end]).into_owned());
        } else {
            cur_seq.extend_from_slice(&line_buf);
        }
    }

    if let Some(id) = cur_id.take() {
        if cur_seq.len() >= cfg.min_len {
            batch.push(ContigRecord { id, seq: cur_seq });
        }
    }
    if !batch.is_empty() {
        process_contig_batch(&batch, &table, cfg, &mut items, &mut data);
    }

    let n_rows = items.len();
    Ok(FeatureDataset {
        items,
        n_rows,
        n_dims: table.n_dims,
        data,
    })
}

fn process_contig_batch(
    batch: &[ContigRecord],
    table: &KmerTable,
    cfg: &FastaConfig,
    out_items: &mut Vec<ItemMeta>,
    out_data: &mut Vec<f32>,
) {
    // Expand batch contigs into flat task descriptors so parallel chunks stay balanced.
    let mut tasks: Vec<(usize, usize, usize)> = Vec::new();
    for (ci, rec) in batch.iter().enumerate() {
        let spans = compute_windows(rec.seq.len(), cfg.min_len, cfg.window, cfg.step);
        for (start, end) in spans {
            tasks.push((ci, start, end));
        }
    }
    if tasks.is_empty() {
        return;
    }

    let n_tasks = tasks.len();
    let d = table.n_dims;
    let base_item_idx = out_items.len();
    let base_data_idx = out_data.len();

    out_items.reserve(n_tasks);
    for &(ci, start, end) in &tasks {
        let contig_id = batch[ci].id.clone();
        let id = if cfg.window.is_some() {
            format!("{contig_id}:{start}-{end}")
        } else {
            contig_id.clone()
        };
        out_items.push(ItemMeta {
            id,
            contig_id,
            start,
            end,
            length_bp: end - start,
            gc: 0.0,
        });
    }
    out_data.resize(base_data_idx + n_tasks * d, 0.0f32);

    let items_slice = &mut out_items[base_item_idx..];
    let data_slice = &mut out_data[base_data_idx..];
    let threads = cfg.threads.max(1).min(n_tasks);

    if threads == 1 {
        let mut counts = vec![0u32; d];
        for (ti, &(ci, start, end)) in tasks.iter().enumerate() {
            let gc = table.extract_window(
                &batch[ci].seq[start..end],
                cfg.transform,
                &mut data_slice[ti * d..(ti + 1) * d],
                &mut counts,
            );
            items_slice[ti].gc = gc;
        }
    } else {
        let chunk_size = (n_tasks + threads - 1) / threads;
        std::thread::scope(|s| {
            let mut item_chunks = items_slice.chunks_mut(chunk_size);
            let mut data_chunks = data_slice.chunks_mut(chunk_size * d);
            for t in 0..threads {
                let start_t = t * chunk_size;
                if start_t >= n_tasks {
                    break;
                }
                let end_t = (start_t + chunk_size).min(n_tasks);
                let task_chunk = &tasks[start_t..end_t];
                let ic = item_chunks.next().unwrap();
                let dc = data_chunks.next().unwrap();
                s.spawn(move || {
                    let mut counts = vec![0u32; d];
                    for (local_i, &(ci, st, en)) in task_chunk.iter().enumerate() {
                        let gc = table.extract_window(
                            &batch[ci].seq[st..en],
                            cfg.transform,
                            &mut dc[local_i * d..(local_i + 1) * d],
                            &mut counts,
                        );
                        ic[local_i].gc = gc;
                    }
                });
            }
        });
    }
}

/// Loads a generic TSV feature matrix (first column = item ID, remaining columns = float features).
pub fn load_matrix_tsv<P: AsRef<Path>>(
    path: P,
    transform: Transform,
) -> Result<FeatureDataset, String> {
    let reader = open_maybe_gz(path.as_ref())
        .map_err(|e| format!("failed to open matrix '{}': {e}", path.as_ref().display()))?;

    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| "matrix TSV is empty".to_string())?
        .map_err(|e| format!("matrix read error: {e}"))?;
    let header_cols: Vec<&str> = header_line.split('\t').collect();
    if header_cols.len() < 2 {
        return Err("matrix TSV requires at least 2 tab-separated columns (id + features)".into());
    }

    let n_dims = header_cols.len() - 1;
    let mut items = Vec::new();
    let mut data = Vec::new();

    // Check whether the first line is a numeric data row rather than a header.
    let first_is_data = header_cols[1..]
        .iter()
        .all(|tok| tok.trim().parse::<f64>().is_ok());
    if first_is_data {
        let mut row = Vec::with_capacity(n_dims);
        for tok in &header_cols[1..] {
            row.push(tok.trim().parse::<f64>().unwrap_or(0.0));
        }
        push_matrix_row(header_cols[0].trim(), &row, transform, &mut items, &mut data);
    }

    for (line_idx, line_res) in lines.enumerate() {
        let line = line_res.map_err(|e| format!("matrix read error at line {}: {e}", line_idx + 2))?;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() != n_dims + 1 {
            return Err(format!(
                "matrix line {} has {} columns, expected {}",
                line_idx + 2,
                cols.len(),
                n_dims + 1
            ));
        }
        let mut row = Vec::with_capacity(n_dims);
        for (c, tok) in cols[1..].iter().enumerate() {
            let v: f64 = tok.trim().parse().map_err(|_| {
                format!(
                    "non-numeric value '{}' at line {} col {}",
                    tok,
                    line_idx + 2,
                    c + 2
                )
            })?;
            row.push(if v.is_finite() { v } else { 0.0 });
        }
        push_matrix_row(cols[0].trim(), &row, transform, &mut items, &mut data);
    }

    let n_rows = items.len();
    Ok(FeatureDataset {
        items,
        n_rows,
        n_dims,
        data,
    })
}

fn push_matrix_row(
    id: &str,
    row: &[f64],
    transform: Transform,
    items: &mut Vec<ItemMeta>,
    data: &mut Vec<f32>,
) {
    items.push(ItemMeta {
        id: id.to_string(),
        contig_id: id.to_string(),
        start: 0,
        end: 0,
        length_bp: 0,
        gc: 0.0,
    });
    let n = row.len();
    match transform {
        Transform::None => {
            for &v in row {
                data.push(v as f32);
            }
        }
        Transform::L1 => {
            let sum: f64 = row.iter().map(|&v| v.max(0.0)).sum();
            if sum > 0.0 {
                for &v in row {
                    data.push((v.max(0.0) / sum) as f32);
                }
            } else {
                data.extend(std::iter::repeat_n(0.0f32, n));
            }
        }
        Transform::FourthRoot => {
            for &v in row {
                data.push(v.max(0.0).sqrt().sqrt() as f32);
            }
        }
        Transform::Clr => {
            let mut logs = Vec::with_capacity(n);
            let mut mean = 0.0f64;
            for &v in row {
                let lv = (v.max(0.0) + 1.0).ln();
                logs.push(lv);
                mean += lv;
            }
            mean /= n as f64;
            for lv in logs {
                data.push((lv - mean) as f32);
            }
        }
    }
}

/// Summary of a depth-table join onto a `FeatureDataset`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DepthJoinStats {
    pub columns_added: usize,
    pub matched_rows: usize,
    pub total_rows: usize,
}

/// Joins JGI `depths.txt` or 2-column `contig_id\tdepth` values onto `FeatureDataset`.
///
/// Depth columns are transformed with `ln(depth + 1)`, standardized to zero mean and unit
/// variance, and scaled by `depth_weight` times the mean per-column std of existing features.
/// Returns an error when zero items match the depth table, and warns on stderr on partial matches.
pub fn append_depths<P: AsRef<Path>>(
    ds: &mut FeatureDataset,
    path: P,
    depth_weight: f64,
) -> Result<usize, String> {
    Ok(append_depths_with_stats(ds, path, depth_weight)?.columns_added)
}

/// Joins JGI `depths.txt` or 2-column `contig_id\tdepth` values onto `FeatureDataset`, returning
/// both the number of appended depth columns and row-match statistics.
pub fn append_depths_with_stats<P: AsRef<Path>>(
    ds: &mut FeatureDataset,
    path: P,
    depth_weight: f64,
) -> Result<DepthJoinStats, String> {
    if ds.n_rows == 0 {
        return Ok(DepthJoinStats {
            columns_added: 0,
            matched_rows: 0,
            total_rows: 0,
        });
    }
    let reader = open_maybe_gz(path.as_ref())
        .map_err(|e| format!("failed to open depths '{}': {e}", path.as_ref().display()))?;

    let mut lines = reader.lines();
    let first = lines
        .next()
        .ok_or_else(|| "depths file is empty".to_string())?
        .map_err(|e| format!("depths read error: {e}"))?;
    let header: Vec<&str> = first.split('\t').collect();

    let mut depth_cols: Vec<usize> = Vec::new();
    let is_header;
    if header.len() >= 3 && header[0].eq_ignore_ascii_case("contigName") {
        is_header = true;
        // Prefer per-sample depth columns (skipping '-var' columns); fall back to totalAvgDepth.
        for (idx, name) in header.iter().enumerate().skip(3) {
            if !name.ends_with("-var") {
                depth_cols.push(idx);
            }
        }
        if depth_cols.is_empty() {
            depth_cols.push(2);
        }
    } else if header.len() >= 2 {
        is_header = header[1].trim().parse::<f64>().is_err();
        for idx in 1..header.len() {
            if !header[idx].ends_with("-var") {
                depth_cols.push(idx);
            }
        }
    } else {
        return Err("depths file must have at least 2 tab-separated columns".into());
    }

    let path_display = path.as_ref().display().to_string();
    let n_depth_cols = depth_cols.len();
    let mut map: HashMap<String, Vec<f64>> = HashMap::new();

    if !is_header {
        parse_depth_line(&header, &depth_cols, 1, &path_display, &mut map)?;
    }
    let mut line_num = 1usize;
    for line_res in lines {
        line_num += 1;
        let line = line_res.map_err(|e| format!("depths read error: {e}"))?;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        parse_depth_line(&cols, &depth_cols, line_num, &path_display, &mut map)?;
    }

    // Compute average per-column standard deviation of existing features for balanced scaling.
    let old_d = ds.n_dims;
    let n = ds.n_rows;
    let mut feat_std_sum = 0.0f64;
    for j in 0..old_d {
        let mut mean = 0.0f64;
        for i in 0..n {
            mean += ds.data[i * old_d + j] as f64;
        }
        mean /= n as f64;
        let mut var = 0.0f64;
        for i in 0..n {
            let diff = ds.data[i * old_d + j] as f64 - mean;
            var += diff * diff;
        }
        feat_std_sum += (var / n as f64).sqrt();
    }
    let scale = if old_d > 0 && feat_std_sum > 0.0 {
        (feat_std_sum / old_d as f64) * depth_weight
    } else {
        depth_weight
    };

    // Gather log1p depths per item.
    let mut depth_mat = vec![0.0f64; n * n_depth_cols];
    let mut matched_rows = 0usize;
    for (i, item) in ds.items.iter().enumerate() {
        if let Some(vals) = map.get(&item.contig_id).or_else(|| map.get(&item.id)) {
            matched_rows += 1;
            for (c, &v) in vals.iter().enumerate() {
                depth_mat[i * n_depth_cols + c] = (v.max(0.0) + 1.0).ln();
            }
        }
    }
    if n > 0 && matched_rows == 0 {
        return Err(format!(
            "depths file '{}' matched 0 of {} items (check contig/item IDs)",
            path.as_ref().display(),
            n
        ));
    }
    if matched_rows < n {
        eprintln!(
            "[fastsne-rs] warning: depths file '{}' matched {}/{} items ({} unmatched item(s) zero-filled)",
            path.as_ref().display(),
            matched_rows,
            n,
            n - matched_rows
        );
    }

    // Standardize each depth column.
    for c in 0..n_depth_cols {
        let mut mean = 0.0f64;
        for i in 0..n {
            mean += depth_mat[i * n_depth_cols + c];
        }
        mean /= n as f64;
        let mut var = 0.0f64;
        for i in 0..n {
            let diff = depth_mat[i * n_depth_cols + c] - mean;
            var += diff * diff;
        }
        let std = (var / n as f64).sqrt().max(1e-12);
        for i in 0..n {
            depth_mat[i * n_depth_cols + c] =
                ((depth_mat[i * n_depth_cols + c] - mean) / std) * scale;
        }
    }

    // Concatenate into row-major feature matrix.
    let new_d = old_d + n_depth_cols;
    let mut new_data = Vec::with_capacity(n * new_d);
    for i in 0..n {
        let row_start = i * old_d;
        new_data.extend_from_slice(&ds.data[row_start..row_start + old_d]);
        for c in 0..n_depth_cols {
            new_data.push(depth_mat[i * n_depth_cols + c] as f32);
        }
    }
    ds.data = new_data;
    ds.n_dims = new_d;
    Ok(DepthJoinStats {
        columns_added: n_depth_cols,
        matched_rows,
        total_rows: n,
    })
}

fn parse_depth_line(
    cols: &[&str],
    depth_cols: &[usize],
    line_num: usize,
    path_display: &str,
    map: &mut HashMap<String, Vec<f64>>,
) -> Result<(), String> {
    if cols.is_empty() {
        return Ok(());
    }
    let key = cols[0].trim();
    if key.is_empty() {
        return Ok(());
    }
    let mut vals = Vec::with_capacity(depth_cols.len());
    for &idx in depth_cols {
        let raw = cols
            .get(idx)
            .ok_or_else(|| {
                format!(
                    "missing depth column {} at line {} in '{}'",
                    idx + 1,
                    line_num,
                    path_display
                )
            })?
            .trim();
        let v = raw.parse::<f64>().map_err(|_| {
            format!(
                "invalid depth value '{}' at line {} column {} in '{}'",
                raw,
                line_num,
                idx + 1,
                path_display
            )
        })?;
        if !v.is_finite() || v < 0.0 {
            return Err(format!(
                "non-finite or negative depth value '{}' at line {} column {} in '{}'",
                raw,
                line_num,
                idx + 1,
                path_display
            ));
        }
        vals.push(v);
    }
    map.insert(key.to_string(), vals);
    Ok(())
}

/// Writes an embedding table with columns: `id contig_id start end length_bp gc x y`.
pub fn write_embedding_tsv<P: AsRef<Path>>(
    path: P,
    items: &[ItemMeta],
    coords: &[[f64; 2]],
) -> io::Result<()> {
    use std::fs::File;
    use std::io::{BufWriter, Write};

    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);
    writeln!(w, "id\tcontig_id\tstart\tend\tlength_bp\tgc\tx\ty")?;
    for (item, xy) in items.iter().zip(coords.iter()) {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}",
            item.id, item.contig_id, item.start, item.end, item.length_bp, item.gc, xy[0], xy[1]
        )?;
    }
    w.flush()
}
