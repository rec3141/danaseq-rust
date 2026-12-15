//! Multi-sample `quant.sf` merger producing `counts_matrix.tsv` and `tpm_matrix.tsv`
//! directly compatible with `diffexpr-rs de`.

use crate::io::{fx_hashmap_with_capacity, open_reader, open_writer, trim_line_end, FxHashMap};
use std::io::Write;
use std::path::{Component, Path, PathBuf};

/// Computes a normalized path identity for collision checks before creating output files.
fn normalized_output_path(path: &Path) -> PathBuf {
    if let Ok(canon) = std::fs::canonicalize(path) {
        return canon;
    }
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    if let (Some(parent), Some(fname)) = (abs.parent(), abs.file_name()) {
        if let Ok(canon_parent) = std::fs::canonicalize(parent) {
            return canon_parent.join(fname);
        }
    }
    let mut norm = PathBuf::new();
    for comp in abs.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                norm.pop();
            }
            other => norm.push(other.as_os_str()),
        }
    }
    norm
}

/// Configuration for `salmon-rs quant-matrix`.
#[derive(Clone, Debug)]
pub struct MatrixConfig {
    pub inputs: Vec<PathBuf>,
    pub sample_names: Vec<String>,
    pub out_dir: Option<PathBuf>,
    pub counts_out: Option<PathBuf>,
    pub tpm_out: Option<PathBuf>,
    pub round_counts: bool,
}

/// Summary returned by `run_quant_matrix`.
#[derive(Clone, Debug)]
pub struct MatrixSummary {
    pub n_genes: usize,
    pub n_samples: usize,
    pub counts_path: PathBuf,
    pub tpm_path: PathBuf,
}

/// Derives a default sample name from a `quant.sf` path (parent directory name when basename is `quant.sf`).
pub fn infer_sample_name(path: &Path, idx: usize) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("");
    if fname.eq_ignore_ascii_case("quant.sf") || fname.eq_ignore_ascii_case("quant.sf.gz") {
        if let Some(parent) = path.parent().and_then(|p| p.file_name()).and_then(|s| s.to_str()) {
            if !parent.is_empty() && parent != "." && parent != ".." {
                return parent.to_string();
            }
        }
    }
    let stem = fname
        .strip_suffix(".gz")
        .unwrap_or(fname)
        .strip_suffix(".sf")
        .or_else(|| fname.strip_suffix(".tsv"))
        .unwrap_or(fname);
    if stem.is_empty() {
        format!("sample_{}", idx + 1)
    } else {
        stem.to_string()
    }
}

/// Parses a single `quant.sf` file into `(name, tpm, num_reads)` triples.
pub fn parse_quant_sf<P: AsRef<Path>>(path: P) -> Result<Vec<(String, f64, f64)>, String> {
    let p = path.as_ref();
    let mut reader = open_reader(p)?;
    let mut line = String::with_capacity(256);
    let mut rows = Vec::with_capacity(4096);
    let mut header_seen = false;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {}: {e}", p.display()))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut cols = line.split('\t');
        let name = cols
            .next()
            .ok_or_else(|| format!("Malformed line in {}", p.display()))?;
        if !header_seen && name == "Name" {
            header_seen = true;
            continue;
        }
        let _len = cols.next();
        let _eff_len = cols.next();
        let tpm_s = cols
            .next()
            .ok_or_else(|| format!("Missing TPM column in {}", p.display()))?;
        let reads_s = cols
            .next()
            .ok_or_else(|| format!("Missing NumReads column in {}", p.display()))?;
        let tpm: f64 = tpm_s
            .parse()
            .map_err(|_| format!("Invalid TPM value '{tpm_s}' in {}", p.display()))?;
        let reads: f64 = reads_s
            .parse()
            .map_err(|_| format!("Invalid NumReads value '{reads_s}' in {}", p.display()))?;
        if !tpm.is_finite() || !reads.is_finite() {
            return Err(format!(
                "Non-finite numeric value in {} for '{}'",
                p.display(),
                name
            ));
        }
        rows.push((name.to_string(), tpm, reads));
    }
    Ok(rows)
}

/// Merges multiple `quant.sf` files into `counts_matrix.tsv` and `tpm_matrix.tsv`.
pub fn run_quant_matrix(cfg: &MatrixConfig) -> Result<MatrixSummary, String> {
    if cfg.inputs.is_empty() {
        return Err("quant-matrix requires at least one input quant.sf file".to_string());
    }
    let n_samples = cfg.inputs.len();
    let sample_names: Vec<String> = if cfg.sample_names.is_empty() {
        cfg.inputs
            .iter()
            .enumerate()
            .map(|(i, p)| infer_sample_name(p, i))
            .collect()
    } else if cfg.sample_names.len() == n_samples {
        cfg.sample_names.clone()
    } else {
        return Err(format!(
            "--samples count ({}) does not match input file count ({})",
            cfg.sample_names.len(),
            n_samples
        ));
    };

    let mut seen_samples: FxHashMap<&str, usize> = fx_hashmap_with_capacity(n_samples);
    for (i, name) in sample_names.iter().enumerate() {
        if name.trim().is_empty() {
            return Err(format!(
                "Empty sample name resolved for input #{} ({})",
                i + 1,
                cfg.inputs[i].display()
            ));
        }
        if let Some(prev) = seen_samples.insert(name.as_str(), i) {
            return Err(format!(
                "Duplicate sample column name '{}' for inputs #{} ({}) and #{} ({}); pass unique names via --samples",
                name,
                prev + 1,
                cfg.inputs[prev].display(),
                i + 1,
                cfg.inputs[i].display()
            ));
        }
    }

    let (counts_path, tpm_path) = match (&cfg.out_dir, &cfg.counts_out, &cfg.tpm_out) {
        (_, Some(c), Some(t)) => (c.clone(), t.clone()),
        (Some(dir), c_opt, t_opt) => (
            c_opt
                .clone()
                .unwrap_or_else(|| dir.join("counts_matrix.tsv")),
            t_opt.clone().unwrap_or_else(|| dir.join("tpm_matrix.tsv")),
        ),
        (None, Some(c), None) => {
            let dir = c.parent().unwrap_or_else(|| Path::new("."));
            (c.clone(), dir.join("tpm_matrix.tsv"))
        }
        (None, None, Some(t)) => {
            let dir = t.parent().unwrap_or_else(|| Path::new("."));
            (dir.join("counts_matrix.tsv"), t.clone())
        }
        (None, None, None) => (
            PathBuf::from("counts_matrix.tsv"),
            PathBuf::from("tpm_matrix.tsv"),
        ),
    };

    if normalized_output_path(&counts_path) == normalized_output_path(&tpm_path) {
        return Err(format!(
            "Counts output and TPM output resolve to the same destination: {}",
            counts_path.display()
        ));
    }

    let mut gene_order: Vec<String> = Vec::new();
    let mut gene_idx: FxHashMap<String, usize> = fx_hashmap_with_capacity(16384);
    let mut counts_cols: Vec<Vec<f64>> = Vec::with_capacity(n_samples);
    let mut tpm_cols: Vec<Vec<f64>> = Vec::with_capacity(n_samples);

    for (s_i, path) in cfg.inputs.iter().enumerate() {
        let rows = parse_quant_sf(path)?;
        if s_i == 0 {
            gene_order.reserve(rows.len());
            let mut c_col = Vec::with_capacity(rows.len());
            let mut t_col = Vec::with_capacity(rows.len());
            for (name, tpm, reads) in rows {
                if let Some(&idx) = gene_idx.get(&name) {
                    c_col[idx] += reads;
                    t_col[idx] += tpm;
                } else {
                    let idx = gene_order.len();
                    gene_idx.insert(name.clone(), idx);
                    gene_order.push(name);
                    c_col.push(reads);
                    t_col.push(tpm);
                }
            }
            counts_cols.push(c_col);
            tpm_cols.push(t_col);
        } else {
            let mut c_col = vec![0.0f64; gene_order.len()];
            let mut t_col = vec![0.0f64; gene_order.len()];
            for (name, tpm, reads) in rows {
                if let Some(&idx) = gene_idx.get(&name) {
                    c_col[idx] += reads;
                    t_col[idx] += tpm;
                } else {
                    let idx = gene_order.len();
                    gene_idx.insert(name.clone(), idx);
                    gene_order.push(name);
                    for prev_c in &mut counts_cols {
                        prev_c.push(0.0);
                    }
                    for prev_t in &mut tpm_cols {
                        prev_t.push(0.0);
                    }
                    c_col.push(reads);
                    t_col.push(tpm);
                }
            }
            counts_cols.push(c_col);
            tpm_cols.push(t_col);
        }
    }

    let n_genes = gene_order.len();
    let mut cw = open_writer(&counts_path)?;
    let mut tw = open_writer(&tpm_path)?;

    write!(cw, "gene_id").map_err(|e| format!("Write error: {e}"))?;
    write!(tw, "gene_id").map_err(|e| format!("Write error: {e}"))?;
    for s in &sample_names {
        write!(cw, "\t{s}").map_err(|e| format!("Write error: {e}"))?;
        write!(tw, "\t{s}").map_err(|e| format!("Write error: {e}"))?;
    }
    writeln!(cw).map_err(|e| format!("Write error: {e}"))?;
    writeln!(tw).map_err(|e| format!("Write error: {e}"))?;

    for g in 0..n_genes {
        write!(cw, "{}", gene_order[g]).map_err(|e| format!("Write error: {e}"))?;
        write!(tw, "{}", gene_order[g]).map_err(|e| format!("Write error: {e}"))?;
        for s in 0..n_samples {
            let cnt = counts_cols[s][g];
            if cfg.round_counts {
                write!(cw, "\t{}", cnt.round() as u64).map_err(|e| format!("Write error: {e}"))?;
            } else {
                write!(cw, "\t{:.3}", cnt).map_err(|e| format!("Write error: {e}"))?;
            }
            write!(tw, "\t{:.6}", tpm_cols[s][g]).map_err(|e| format!("Write error: {e}"))?;
        }
        writeln!(cw).map_err(|e| format!("Write error: {e}"))?;
        writeln!(tw).map_err(|e| format!("Write error: {e}"))?;
    }

    cw.finish().map_err(|e| format!("Finalize error: {e}"))?;
    tw.finish().map_err(|e| format!("Finalize error: {e}"))?;

    Ok(MatrixSummary {
        n_genes,
        n_samples,
        counts_path,
        tpm_path,
    })
}
