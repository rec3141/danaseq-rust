//! Streaming FASTA, JGI depth table, precomputed features TSV, and bin output I/O.

use crate::math::effective_depth_var;
use crate::tnf::{freqs_to_hellinger, tnf_len_var_term, CanonicalTnfMap, TNF_DIM};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

/// Contig dataset holding sequence-derived TNF and multi-sample depth/variance profiles
/// with precomputed Normal/Poisson effective variance, std, and log-std arrays.
pub struct Dataset {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub tnf_freqs: Vec<[f32; TNF_DIM]>,
    pub tnf_hellinger: Vec<[f32; TNF_DIM]>,
    pub len_var: Vec<f64>,
    pub n_samples: usize,
    pub has_var: bool,
    pub depths: Vec<f32>,
    pub eff_vars: Vec<f32>,
    pub eff_stds: Vec<f32>,
    pub log_eff_stds: Vec<f32>,
}

impl Dataset {
    pub fn build_depth_stats(depths: &[f32], raw_vars: &[f32], has_var: bool) -> (Vec<f32>, Vec<f32>, Vec<f32>) {
        let len = depths.len();
        let mut eff_vars = Vec::with_capacity(len);
        let mut eff_stds = Vec::with_capacity(len);
        let mut log_eff_stds = Vec::with_capacity(len);
        for i in 0..len {
            let rv = if has_var { raw_vars[i] } else { 0.0 };
            let v = effective_depth_var(depths[i], rv, has_var);
            let s = v.sqrt();
            eff_vars.push(v as f32);
            eff_stds.push(s as f32);
            log_eff_stds.push(s.ln() as f32);
        }
        (eff_vars, eff_stds, log_eff_stds)
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.names.len()
    }

    #[inline]
    pub fn depth_row(&self, i: usize) -> &[f32] {
        let m = self.n_samples;
        &self.depths[i * m..(i + 1) * m]
    }

    #[inline]
    pub fn eff_var_row(&self, i: usize) -> &[f32] {
        let m = self.n_samples;
        &self.eff_vars[i * m..(i + 1) * m]
    }

    #[inline]
    pub fn eff_std_row(&self, i: usize) -> &[f32] {
        let m = self.n_samples;
        &self.eff_stds[i * m..(i + 1) * m]
    }

    #[inline]
    pub fn log_eff_std_row(&self, i: usize) -> &[f32] {
        let m = self.n_samples;
        &self.log_eff_stds[i * m..(i + 1) * m]
    }

    /// Drops contigs whose sum of per-sample coverages meeting `min_cv` is below `min_cv_sum`.
    /// Returns the filtered dataset and the number of dropped contigs.
    pub fn filter_min_cv(self, min_cv: f32, min_cv_sum: f32) -> (Self, usize) {
        if self.n_samples == 0 || min_cv_sum <= 0.0 {
            return (self, 0);
        }
        let n = self.len();
        let m = self.n_samples;
        let mut names = Vec::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);
        let mut tnf_freqs = Vec::with_capacity(n);
        let mut tnf_hellinger = Vec::with_capacity(n);
        let mut len_var = Vec::with_capacity(n);
        let mut depths = Vec::with_capacity(self.depths.len());
        let mut eff_vars = Vec::with_capacity(self.eff_vars.len());
        let mut eff_stds = Vec::with_capacity(self.eff_stds.len());
        let mut log_eff_stds = Vec::with_capacity(self.log_eff_stds.len());
        let mut dropped = 0usize;

        for i in 0..n {
            let row = &self.depths[i * m..(i + 1) * m];
            let cv_sum: f32 = row.iter().copied().filter(|&d| d >= min_cv).sum();
            if cv_sum < min_cv_sum {
                dropped += 1;
                continue;
            }
            names.push(self.names[i].clone());
            lengths.push(self.lengths[i]);
            tnf_freqs.push(self.tnf_freqs[i]);
            tnf_hellinger.push(self.tnf_hellinger[i]);
            len_var.push(self.len_var[i]);
            depths.extend_from_slice(row);
            eff_vars.extend_from_slice(&self.eff_vars[i * m..(i + 1) * m]);
            eff_stds.extend_from_slice(&self.eff_stds[i * m..(i + 1) * m]);
            log_eff_stds.extend_from_slice(&self.log_eff_stds[i * m..(i + 1) * m]);
        }

        (
            Self {
                names,
                lengths,
                tnf_freqs,
                tnf_hellinger,
                len_var,
                n_samples: m,
                has_var: self.has_var,
                depths,
                eff_vars,
                eff_stds,
                log_eff_stds,
            },
            dropped,
        )
    }
}

struct DepthTable {
    n_samples: usize,
    has_var: bool,
    /// Maps contig name -> (means, vars).
    rows: HashMap<String, (Vec<f32>, Vec<f32>)>,
}

/// Reads a JGI `jgi_summarize_bam_contig_depths` table or a plain `contig\td1\td2...` TSV.
fn read_jgi_depths(path: &Path) -> Result<DepthTable, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut header = String::new();
    if reader
        .read_line(&mut header)
        .map_err(|e| format!("Failed to read header of {}: {}", path.display(), e))?
        == 0
    {
        return Err(format!("Empty depth file: {}", path.display()));
    }
    let cols: Vec<&str> = header.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    if cols.len() < 2 {
        return Err(format!("Depth file {} has fewer than 2 columns", path.display()));
    }

    let is_jgi = cols.len() >= 4
        && (cols[0].eq_ignore_ascii_case("contigName")
            || cols[1].eq_ignore_ascii_case("contigLen")
            || cols[2].eq_ignore_ascii_case("totalAvgDepth"));

    let mut mean_cols = Vec::new();
    let mut var_cols = Vec::new();
    let has_var: bool;

    if is_jgi {
        let mut idx = 3usize;
        let mut detected_var = false;
        while idx < cols.len() {
            if idx + 1 < cols.len() && cols[idx + 1].ends_with("-var") {
                mean_cols.push(idx);
                var_cols.push(idx + 1);
                detected_var = true;
                idx += 2;
            } else if cols[idx].ends_with("-var") {
                idx += 1;
            } else {
                mean_cols.push(idx);
                idx += 1;
            }
        }
        has_var = detected_var && var_cols.len() == mean_cols.len();
    } else {
        // Check whether first line is numeric data (headerless) or a header row.
        let first_is_header = cols[1].parse::<f32>().is_err();
        let start_col = if cols.len() >= 3 && cols[1].eq_ignore_ascii_case("length") {
            2
        } else {
            1
        };
        for c in start_col..cols.len() {
            mean_cols.push(c);
        }
        has_var = false;
        if !first_is_header {
            // Re-open to include line 1 as data.
            return read_headerless_depths(path, start_col, mean_cols.len());
        }
    }

    let n_samples = mean_cols.len();
    if n_samples == 0 {
        return Err(format!("No sample depth columns found in {}", path.display()));
    }

    let mut rows = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() <= mean_cols[n_samples - 1] {
            continue;
        }
        let mut means = Vec::with_capacity(n_samples);
        for &c in &mean_cols {
            let v = parts[c].parse::<f32>().unwrap_or(0.0);
            means.push(if v.is_finite() && v >= 0.0 { v } else { 0.0 });
        }
        let mut vars = Vec::new();
        if has_var {
            vars.reserve(n_samples);
            for &c in &var_cols {
                let v = parts.get(c).and_then(|s| s.parse::<f32>().ok()).unwrap_or(0.0);
                vars.push(if v.is_finite() && v >= 0.0 { v } else { 0.0 });
            }
        }
        rows.insert(parts[0].to_string(), (means, vars));
    }

    Ok(DepthTable {
        n_samples,
        has_var,
        rows,
    })
}

fn read_headerless_depths(path: &Path, start_col: usize, n_samples: usize) -> Result<DepthTable, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let reader = BufReader::with_capacity(1 << 20, file);
    let mut rows = HashMap::new();
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("Error reading {}: {}", path.display(), e))?;
        if line.is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < start_col + n_samples {
            continue;
        }
        let mut means = Vec::with_capacity(n_samples);
        for c in start_col..(start_col + n_samples) {
            let v = parts[c].parse::<f32>().unwrap_or(0.0);
            means.push(if v.is_finite() && v >= 0.0 { v } else { 0.0 });
        }
        rows.insert(parts[0].to_string(), (means, Vec::new()));
    }
    Ok(DepthTable {
        n_samples,
        has_var: false,
        rows,
    })
}

/// Streams a FASTA assembly and optional JGI depths file into a `Dataset`,
/// keeping contigs with `length >= min_contig_len`.
pub fn load_fasta_and_depths(
    fasta_path: &Path,
    depths_path: Option<&Path>,
    min_contig_len: usize,
) -> Result<Dataset, String> {
    let depth_table = match depths_path {
        Some(p) => Some(read_jgi_depths(p)?),
        None => None,
    };
    let n_samples = depth_table.as_ref().map(|t| t.n_samples).unwrap_or(0);
    let has_var = depth_table.as_ref().map(|t| t.has_var).unwrap_or(false);

    let file = File::open(fasta_path)
        .map_err(|e| format!("Failed to open FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);

    let tnf_map = CanonicalTnfMap::new();
    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut tnf_freqs = Vec::new();
    let mut tnf_hellinger = Vec::new();
    let mut len_var = Vec::new();
    let mut depths = Vec::new();
    let mut vars = Vec::new();

    let mut cur_name = String::new();
    let mut cur_seq: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut line = String::new();
    let mut missing_depths = 0usize;

    let mut flush = |name: &str, seq: &[u8]| {
        if name.is_empty() || seq.len() < min_contig_len {
            return;
        }
        let freqs = tnf_map.compute_freqs(seq);
        let hell = freqs_to_hellinger(&freqs);
        names.push(name.to_string());
        lengths.push(seq.len());
        tnf_freqs.push(freqs);
        tnf_hellinger.push(hell);
        len_var.push(tnf_len_var_term(seq.len()));

        if let Some(ref dt) = depth_table {
            if let Some((ms, vs)) = dt.rows.get(name) {
                depths.extend_from_slice(ms);
                if has_var {
                    vars.extend_from_slice(vs);
                }
            } else {
                missing_depths += 1;
                depths.resize(depths.len() + n_samples, 0.0);
                if has_var {
                    vars.resize(vars.len() + n_samples, 0.0);
                }
            }
        }
    };

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(hdr) = trimmed.strip_prefix('>') {
            flush(&cur_name, &cur_seq);
            cur_name.clear();
            if let Some(id) = hdr.split_whitespace().next() {
                cur_name.push_str(id);
            }
            cur_seq.clear();
        } else if !trimmed.is_empty() {
            cur_seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    flush(&cur_name, &cur_seq);

    if let Some(dp) = depths_path {
        if missing_depths > 0 {
            eprintln!(
                "[metabat-rs] WARNING: {}/{} contigs (>={} bp) are missing from depth file {}; defaulting missing coverages to 0.0",
                missing_depths,
                names.len(),
                min_contig_len,
                dp.display()
            );
        }
    }

    let (eff_vars, eff_stds, log_eff_stds) = Dataset::build_depth_stats(&depths, &vars, has_var);
    Ok(Dataset {
        names,
        lengths,
        tnf_freqs,
        tnf_hellinger,
        len_var,
        n_samples,
        has_var,
        depths,
        eff_vars,
        eff_stds,
        log_eff_stds,
    })
}

/// Reads a precomputed features TSV (`contig\tlength\td_0...\t[v_0...]\ttnf_0...tnf_135`),
/// filtering contigs with `length >= min_contig_len`.
/// Accepts either raw canonical 136-dim TNF frequencies or CLR-transformed TNF.
pub fn load_features_tsv(path: &Path, min_contig_len: usize) -> Result<Dataset, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open features TSV {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(2 << 20, file);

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
    if tnf_cols.len() != TNF_DIM {
        return Err(format!(
            "Expected {} tnf_* columns in {}, found {}",
            TNF_DIM,
            path.display(),
            tnf_cols.len()
        ));
    }
    let n_samples = d_cols.len();
    let has_var = !v_cols.is_empty() && v_cols.len() == n_samples;

    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut tnf_freqs = Vec::new();
    let mut tnf_hellinger = Vec::new();
    let mut len_var = Vec::new();
    let mut depths = Vec::new();
    let mut vars = Vec::new();

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading {}: {}", path.display(), e))?;
        if n == 0 {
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
        let length = parts[1].parse::<usize>().unwrap_or(0);
        if length < min_contig_len {
            continue;
        }

        let mut raw_tnf = [0.0f32; TNF_DIM];
        let mut any_neg = false;
        let mut sum_pos = 0.0f64;
        for (k, &ci) in tnf_cols.iter().enumerate() {
            let v = parts[ci].parse::<f32>().unwrap_or(0.0);
            let v = if v.is_finite() { v } else { 0.0 };
            if v < 0.0 {
                any_neg = true;
            }
            raw_tnf[k] = v;
            sum_pos += v as f64;
        }

        let mut freqs = [0.0f32; TNF_DIM];
        if any_neg {
            // Convert CLR-transformed TNF back to simplex probabilities via softmax.
            let max_v = raw_tnf.iter().copied().fold(f32::NEG_INFINITY, f32::max);
            let mut denom = 0.0f64;
            let mut exps = [0.0f64; TNF_DIM];
            for k in 0..TNF_DIM {
                let e = ((raw_tnf[k] - max_v) as f64).exp();
                exps[k] = e;
                denom += e;
            }
            let inv = if denom > 0.0 { 1.0 / denom } else { 1.0 / TNF_DIM as f64 };
            for k in 0..TNF_DIM {
                freqs[k] = (exps[k] * inv) as f32;
            }
        } else if sum_pos > 0.0 {
            let inv = (1.0 / sum_pos) as f32;
            for k in 0..TNF_DIM {
                freqs[k] = raw_tnf[k] * inv;
            }
        } else {
            freqs.fill(1.0 / TNF_DIM as f32);
        }

        let hell = freqs_to_hellinger(&freqs);
        names.push(parts[0].to_string());
        lengths.push(length);
        tnf_freqs.push(freqs);
        tnf_hellinger.push(hell);
        len_var.push(tnf_len_var_term(length));

        for &ci in &d_cols {
            let v = parts[ci].parse::<f32>().unwrap_or(0.0);
            depths.push(if v.is_finite() && v >= 0.0 { v } else { 0.0 });
        }
        if has_var {
            for &ci in &v_cols {
                let v = parts[ci].parse::<f32>().unwrap_or(0.0);
                vars.push(if v.is_finite() && v >= 0.0 { v } else { 0.0 });
            }
        }
    }

    let (eff_vars, eff_stds, log_eff_stds) = Dataset::build_depth_stats(&depths, &vars, has_var);
    Ok(Dataset {
        names,
        lengths,
        tnf_freqs,
        tnf_hellinger,
        len_var,
        n_samples,
        has_var,
        depths,
        eff_vars,
        eff_stds,
        log_eff_stds,
    })
}

/// Writes `contig_id\tbin_id\n` TSV sorted deterministically by bin number and contig name.
pub fn write_contig2bin(
    path: &Path,
    names: &[String],
    assignments: &[Option<usize>],
    bin_prefix: &str,
) -> Result<(usize, usize), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create parent dir {}: {}", parent.display(), e))?;
        }
    }
    let mut pairs: Vec<(usize, &str)> = Vec::new();
    let mut max_bin = 0usize;
    for (i, &bid_opt) in assignments.iter().enumerate() {
        if let Some(bid) = bid_opt {
            pairs.push((bid, names[i].as_str()));
            if bid > max_bin {
                max_bin = bid;
            }
        }
    }
    pairs.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(b.1)));

    let file = File::create(path)
        .map_err(|e| format!("Failed to create output {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(1 << 20, file);
    for &(bid, name) in &pairs {
        writeln!(writer, "{}\t{}_{:04}", name, bin_prefix, bid)
            .map_err(|e| format!("Write error on {}: {}", path.display(), e))?;
    }
    writer
        .flush()
        .map_err(|e| format!("Flush error on {}: {}", path.display(), e))?;
    Ok((max_bin, pairs.len()))
}

/// Streams the source FASTA once to write per-bin FASTA files into `bins_dir`.
pub fn write_bin_fastas(
    fasta_path: &Path,
    bins_dir: &Path,
    names: &[String],
    assignments: &[Option<usize>],
    bin_prefix: &str,
) -> Result<usize, String> {
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("Failed to create bins dir {}: {}", bins_dir.display(), e))?;

    let mut contig_to_bin: HashMap<&str, usize> = HashMap::new();
    for (i, &bid_opt) in assignments.iter().enumerate() {
        if let Some(bid) = bid_opt {
            contig_to_bin.insert(names[i].as_str(), bid);
        }
    }
    if contig_to_bin.is_empty() {
        return Ok(0);
    }

    let file = File::open(fasta_path)
        .map_err(|e| format!("Failed to re-open FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut writers: HashMap<usize, BufWriter<File>> = HashMap::new();

    let mut line = String::new();
    let mut cur_bin: Option<usize> = None;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        if let Some(hdr) = line.strip_prefix('>') {
            let id = hdr.split_whitespace().next().unwrap_or("");
            cur_bin = contig_to_bin.get(id).copied();
            if let Some(bid) = cur_bin {
                let w = match writers.entry(bid) {
                    std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                    std::collections::hash_map::Entry::Vacant(e) => {
                        let out_path = bins_dir.join(format!("{}_{:04}.fa", bin_prefix, bid));
                        let f = File::create(&out_path)
                            .map_err(|err| format!("Failed to create {}: {}", out_path.display(), err))?;
                        e.insert(BufWriter::with_capacity(64 << 10, f))
                    }
                };
                w.write_all(line.as_bytes())
                    .map_err(|e| format!("Failed writing bin FASTA: {}", e))?;
            }
        } else if let Some(bid) = cur_bin {
            if let Some(w) = writers.get_mut(&bid) {
                w.write_all(line.as_bytes())
                    .map_err(|e| format!("Failed writing bin FASTA: {}", e))?;
            }
        }
    }

    for (_, mut w) in writers {
        w.flush()
            .map_err(|e| format!("Failed flushing bin FASTA: {}", e))?;
    }
    Ok(contig_to_bin.len())
}
