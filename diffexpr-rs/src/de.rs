//! Differential gene expression engine implementing DESeq2 median-of-ratios normalization,
//! Cox-Reid APL dispersion estimation, parametric mean-dispersion trend fitting,
//! Negative Binomial Quasi-Likelihood GLM with Smyth Empirical Bayes moderation (`nb-ql`),
//! optional `limma-voom` precision-weighted linear modeling (`voom`), and per-MAG activity rollup.

use crate::io::{
    fx_hashmap_with_capacity, fx_hashset_with_capacity, json_escape, json_f64, open_reader,
    open_writer, trim_line_end, FxHashMap,
};
use crate::math::{
    bh_adjust, cholesky_decompose, cholesky_logdet, cholesky_quad_inv, cholesky_solve_in_place,
    digamma, f_survival, inv_trigamma, ln_gamma, median_and_mad, median_in_place, t_two_sided_p,
    trigamma, INV_LN2,
};
use std::fmt::Write as _;
use std::io::Write;

/// Statistical model family for differential expression.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeMethod {
    NbQl,
    Voom,
}

impl DeMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            DeMethod::NbQl => "nb-ql",
            DeMethod::Voom => "voom",
        }
    }
}

/// CLI and library configuration for `diffexpr-rs de`.
#[derive(Debug, Clone)]
pub struct DeConfig {
    pub counts_path: String,
    pub metadata_path: String,
    pub contrast: String,
    pub output_path: String,
    pub summary_path: Option<String>,
    pub bins_path: Option<String>,
    pub gff_path: Option<String>,
    pub mag_output_path: Option<String>,
    pub min_count: f64,
    pub alpha: f64,
    pub lfc_thresh: f64,
    pub threads: usize,
    pub method: DeMethod,
}

/// Sample metadata row.
#[derive(Debug, Clone)]
pub struct SampleMeta {
    pub sample: String,
    pub condition: String,
    pub batch: Option<String>,
}

/// Dense count matrix for metadata-matched samples.
#[derive(Debug, Clone)]
pub struct CountMatrix {
    pub gene_ids: Vec<String>,
    pub gene_contigs: Vec<String>,
    pub sample_names: Vec<String>,
    /// Row-major `counts[gene_idx * n_samples + sample_idx]`.
    pub counts: Vec<f64>,
}

impl CountMatrix {
    #[inline]
    pub fn n_genes(&self) -> usize {
        self.gene_ids.len()
    }

    #[inline]
    pub fn n_samples(&self) -> usize {
        self.sample_names.len()
    }

    #[inline]
    pub fn row(&self, gene_idx: usize) -> &[f64] {
        let ns = self.n_samples();
        let off = gene_idx * ns;
        &self.counts[off..off + ns]
    }
}

/// Design matrix and contrast specification.
#[derive(Debug, Clone)]
pub struct Design {
    pub n_samples: usize,
    pub n_params: usize,
    pub n_conditions: usize,
    /// Full design matrix `X` stored row-major (`n_samples * n_params`).
    pub x: Vec<f64>,
    /// Null design matrix `X_0` merging `control` (col 0) and `treat` (col 1), row-major (`n_samples * (n_params - 1)`).
    pub x0: Vec<f64>,
    /// Contrast vector `c` (`c[1] = +1` for treat, `c[0] = -1` for control).
    pub contrast_vec: Vec<f64>,
    /// Condition index per sample (`0` = control, `1` = treat, `>=2` = other).
    pub sample_cond: Vec<usize>,
    /// Number of samples per condition.
    pub cond_counts: Vec<usize>,
    /// True when the model is a 2-condition cell-means design without batch covariates.
    pub is_two_group_simple: bool,
    pub treat_name: String,
    pub control_name: String,
    pub n_batches_used: usize,
}

/// Per-gene differential expression result.
#[derive(Debug, Clone)]
pub struct GeneDeResult {
    pub gene_id: String,
    pub base_mean: f64,
    pub log2_fc: f64,
    pub lfc_se: f64,
    pub stat: f64,
    pub pvalue: Option<f64>,
    pub padj: Option<f64>,
    pub status: &'static str,
    pub dispersion: f64,
    pub mean_norm_treat: f64,
    pub mean_norm_control: f64,
    pub tested: bool,
}

/// Empirical Bayes hyperparameters and model diagnostics.
#[derive(Debug, Clone)]
pub struct DeModelStats {
    pub method: DeMethod,
    pub size_factors: Vec<f64>,
    pub trend_a0: f64,
    pub trend_a1: f64,
    pub eb_d0: f64,
    pub eb_s0_sq: f64,
    pub residual_df: usize,
    pub n_genes_total: usize,
    pub n_genes_tested: usize,
    pub n_up: usize,
    pub n_down: usize,
    pub n_ns: usize,
    pub n_filtered: usize,
}

/// Per-MAG transcriptional activity rollup record.
#[derive(Debug, Clone)]
pub struct MagRollupRecord {
    pub mag_id: String,
    pub n_genes_total: usize,
    pub n_genes_tested: usize,
    pub n_up: usize,
    pub n_down: usize,
    pub n_ns: usize,
    pub mean_lfc: f64,
    pub median_lfc: f64,
    pub mean_base_mean: f64,
    pub sum_norm_treat: f64,
    pub sum_norm_control: f64,
    pub mag_log2fc: f64,
    pub activity_stat: f64,
    pub activity_pvalue: Option<f64>,
    pub activity_padj: Option<f64>,
}

/// Parses sample metadata (`sample\tcondition[\tbatch]`) with automatic header detection.
pub fn parse_metadata(path: &str) -> Result<Vec<SampleMeta>, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(256);
    let mut rows = Vec::new();
    let mut seen_samples = fx_hashset_with_capacity(16);
    let mut sample_col = 0usize;
    let mut cond_col = 1usize;
    let mut batch_col: Option<usize> = None;
    let mut first_data_checked = false;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in metadata {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 2 {
            return Err(format!(
                "Metadata line requires at least 2 tab-separated columns (sample, condition): {line}"
            ));
        }
        if !first_data_checked {
            first_data_checked = true;
            let c0 = cols[0].trim().to_ascii_lowercase();
            let c1 = cols[1].trim().to_ascii_lowercase();
            let looks_header = matches!(c0.as_str(), "sample" | "sample_id" | "sampleid" | "name" | "id")
                || matches!(c1.as_str(), "condition" | "group" | "treatment" | "status" | "phenotype");
            if looks_header {
                for (idx, h) in cols.iter().enumerate() {
                    match h.trim().to_ascii_lowercase().as_str() {
                        "sample" | "sample_id" | "sampleid" | "name" | "id" => sample_col = idx,
                        "condition" | "group" | "treatment" | "status" | "phenotype" => {
                            cond_col = idx
                        }
                        "batch" | "block" | "replicate_batch" | "donor" => batch_col = Some(idx),
                        _ => {}
                    }
                }
                continue;
            } else if cols.len() >= 3 {
                batch_col = Some(2);
            }
        }

        let sample = cols
            .get(sample_col)
            .ok_or_else(|| format!("Missing sample column in metadata line: {line}"))?
            .trim()
            .to_string();
        let condition = cols
            .get(cond_col)
            .ok_or_else(|| format!("Missing condition column in metadata line: {line}"))?
            .trim()
            .to_string();
        let batch = batch_col
            .and_then(|idx| cols.get(idx))
            .map(|s| s.trim())
            .filter(|s| !s.is_empty() && *s != "." && *s != "NA")
            .map(|s| s.to_string());
        if sample.is_empty() || condition.is_empty() {
            continue;
        }
        if !seen_samples.insert(sample.clone()) {
            return Err(format!(
                "Duplicate sample ID '{sample}' in metadata file {path}"
            ));
        }
        rows.push(SampleMeta {
            sample,
            condition,
            batch,
        });
    }

    if rows.is_empty() {
        return Err(format!("No samples found in metadata file {path}"));
    }
    Ok(rows)
}

/// Parses a `featcount-rs` / `featureCounts` or generic `gene_id\ts1\ts2...` count matrix,
/// keeping only the columns matching `meta` in metadata order.
pub fn parse_counts(path: &str, meta: &[SampleMeta]) -> Result<CountMatrix, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(4096);

    // Find first non-empty non-comment header line.
    let header_cols: Vec<String> = loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in counts {path}: {e}"))?;
        if n == 0 {
            return Err(format!("Empty counts file {path}"));
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        break line.split('\t').map(|s| s.trim().to_string()).collect();
    };

    if header_cols.len() < 2 {
        return Err(format!("Counts header in {path} has fewer than 2 columns"));
    }

    // Detect featureCounts 6-column prefix: Geneid Chr Start End Strand Length <samples...>
    let is_featurecounts = header_cols.len() >= 7
        && header_cols[1].eq_ignore_ascii_case("chr")
        && header_cols[2].eq_ignore_ascii_case("start")
        && header_cols[3].eq_ignore_ascii_case("end")
        && header_cols[4].eq_ignore_ascii_case("strand")
        && header_cols[5].eq_ignore_ascii_case("length");

    let first_sample_col = if is_featurecounts { 6 } else { 1 };
    let mut exact_map: FxHashMap<String, Option<usize>> =
        fx_hashmap_with_capacity(header_cols.len().saturating_sub(first_sample_col));
    let mut alias_map: FxHashMap<String, Option<usize>> =
        fx_hashmap_with_capacity(header_cols.len().saturating_sub(first_sample_col) * 2);

    let insert_unique = |map: &mut FxHashMap<String, Option<usize>>, key: String, idx: usize| {
        match map.get_mut(&key) {
            None => {
                map.insert(key, Some(idx));
            }
            Some(slot) => {
                if *slot != Some(idx) {
                    *slot = None;
                }
            }
        }
    };

    for (idx, name) in header_cols.iter().enumerate().skip(first_sample_col) {
        insert_unique(&mut exact_map, name.clone(), idx);
        // Also index basename without path or `.bam`/`.cram`/`.sam` suffix for featureCounts compatibility.
        let base = name.rsplit('/').next().unwrap_or(name);
        let stripped = base
            .strip_suffix(".bam")
            .or_else(|| base.strip_suffix(".cram"))
            .or_else(|| base.strip_suffix(".sam"))
            .unwrap_or(base);
        insert_unique(&mut alias_map, base.to_string(), idx);
        insert_unique(&mut alias_map, stripped.to_string(), idx);
    }

    let mut sample_col_indices = Vec::with_capacity(meta.len());
    let mut sample_names = Vec::with_capacity(meta.len());
    let mut used_cols: FxHashMap<usize, &str> = fx_hashmap_with_capacity(meta.len());
    for m in meta {
        let col_idx = match exact_map.get(&m.sample) {
            Some(Some(idx)) => *idx,
            Some(None) => {
                return Err(format!(
                    "Duplicate counts header column '{}' matched by metadata sample in {}",
                    m.sample, path
                ));
            }
            None => match alias_map.get(&m.sample) {
                Some(Some(idx)) => *idx,
                Some(None) => {
                    return Err(format!(
                        "Ambiguous sample alias '{}' matches multiple counts columns in {}",
                        m.sample, path
                    ));
                }
                None => {
                    return Err(format!(
                        "Sample '{}' from metadata not found in counts header of {}",
                        m.sample, path
                    ));
                }
            },
        };
        if let Some(&prev) = used_cols.get(&col_idx) {
            return Err(format!(
                "Metadata samples '{}' and '{}' map to the same counts column '{}' in {}",
                prev, m.sample, header_cols[col_idx], path
            ));
        }
        used_cols.insert(col_idx, m.sample.as_str());
        sample_col_indices.push(col_idx);
        sample_names.push(m.sample.clone());
    }

    let n_samples = sample_col_indices.len();
    let max_needed_col = sample_col_indices.iter().copied().max().unwrap_or(0);
    let mut gene_ids = Vec::with_capacity(4096);
    let mut gene_contigs = Vec::new();
    if is_featurecounts {
        gene_contigs.reserve(4096);
    }
    let mut counts = Vec::with_capacity(4096 * n_samples);
    let mut row_num = 1usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in counts {path}: {e}"))?;
        if n == 0 {
            break;
        }
        row_num += 1;
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() <= max_needed_col {
            return Err(format!(
                "Line {row_num} in {path} has {} columns, expected at least {}",
                fields.len(),
                max_needed_col + 1
            ));
        }
        let gid = fields[0].trim();
        if gid.is_empty() {
            continue;
        }
        gene_ids.push(gid.to_string());
        if is_featurecounts {
            // featureCounts multi-exon Chr entries repeat the contig separated by `;`.
            let chr = fields[1].trim().split(';').next().unwrap_or("").to_string();
            gene_contigs.push(chr);
        }
        for &cidx in &sample_col_indices {
            let val: f64 = fields[cidx].trim().parse().map_err(|_| {
                format!(
                    "Non-numeric count '{}' at line {row_num} col {} in {path}",
                    fields[cidx],
                    cidx + 1
                )
            })?;
            if !val.is_finite() {
                return Err(format!(
                    "Non-finite count '{}' at line {row_num} col {} in {path}",
                    fields[cidx],
                    cidx + 1
                ));
            }
            counts.push(val.max(0.0));
        }
    }

    if gene_ids.is_empty() {
        return Err(format!("No gene rows found in counts file {path}"));
    }

    Ok(CountMatrix {
        gene_ids,
        gene_contigs,
        sample_names,
        counts,
    })
}

/// Builds the full design matrix `X`, null design matrix `X_0`, and contrast vector `c`.
pub fn build_design(meta: &[SampleMeta], contrast: &str) -> Result<Design, String> {
    let (treat_name, control_name) = contrast
        .split_once(':')
        .ok_or_else(|| format!("Invalid --contrast '{contrast}'; expected format treat:control"))?;
    let treat_name = treat_name.trim().to_string();
    let control_name = control_name.trim().to_string();
    if treat_name.is_empty() || control_name.is_empty() || treat_name == control_name {
        return Err(format!(
            "Invalid --contrast '{contrast}'; treat and control must be non-empty and distinct"
        ));
    }

    let mut seen_meta_samples = fx_hashset_with_capacity(meta.len());
    for m in meta {
        if !seen_meta_samples.insert(m.sample.as_str()) {
            return Err(format!("Duplicate sample ID '{}' in metadata", m.sample));
        }
    }

    let mut cond_list = vec![control_name.clone(), treat_name.clone()];
    for m in meta {
        if !cond_list.contains(&m.condition) {
            cond_list.push(m.condition.clone());
        }
    }
    let n_conditions = cond_list.len();
    let mut sample_cond = Vec::with_capacity(meta.len());
    let mut cond_counts = vec![0usize; n_conditions];
    for m in meta {
        let idx = cond_list.iter().position(|c| c == &m.condition).unwrap();
        sample_cond.push(idx);
        cond_counts[idx] += 1;
    }

    if cond_counts[0] == 0 {
        return Err(format!(
            "Control condition '{control_name}' has 0 samples in metadata"
        ));
    }
    if cond_counts[1] == 0 {
        return Err(format!(
            "Treatment condition '{treat_name}' has 0 samples in metadata"
        ));
    }

    let n_samples = meta.len();

    // Collect distinct batch levels if present; reject partial batch annotations.
    let mut batch_levels: Vec<String> = Vec::new();
    let has_any_batch = meta.iter().any(|m| m.batch.is_some());
    let has_all_batch = meta.iter().all(|m| m.batch.is_some());
    if has_any_batch && !has_all_batch {
        return Err(
            "Incomplete batch metadata: batch must be specified for either all samples or none"
                .to_string(),
        );
    }
    if has_all_batch {
        for m in meta {
            if let Some(ref b) = m.batch {
                if !batch_levels.contains(b) {
                    batch_levels.push(b.clone());
                }
            }
        }
    }

    // Build condition columns and supplied batch indicator columns to verify estimability and df.
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(n_conditions + batch_levels.len());
    for c in 0..n_conditions {
        let mut col = vec![0.0; n_samples];
        for (i, &sc) in sample_cond.iter().enumerate() {
            if sc == c {
                col[i] = 1.0;
            }
        }
        cols.push(col);
    }

    let mut batch_cols: Vec<Vec<f64>> = Vec::new();
    if batch_levels.len() >= 2 {
        for b_lvl in batch_levels.iter().skip(1) {
            let mut candidate = vec![0.0; n_samples];
            for (i, m) in meta.iter().enumerate() {
                if m.batch.as_deref() == Some(b_lvl.as_str()) {
                    candidate[i] = 1.0;
                }
            }
            batch_cols.push(candidate);
        }
    }

    let mut full_supplied: Vec<Vec<f64>> = cols.clone();
    full_supplied.extend(batch_cols.iter().cloned());

    let mut null_supplied: Vec<Vec<f64>> = Vec::with_capacity(full_supplied.len().saturating_sub(1));
    let merged_ct: Vec<f64> = (0..n_samples).map(|i| cols[0][i] + cols[1][i]).collect();
    null_supplied.push(merged_ct);
    for col in cols.iter().skip(2) {
        null_supplied.push(col.clone());
    }
    null_supplied.extend(batch_cols.iter().cloned());

    let rank_full = matrix_rank(&full_supplied);
    let rank_null = matrix_rank(&null_supplied);
    if rank_full <= rank_null {
        return Err(format!(
            "Contrast '{treat_name}:{control_name}' is not estimable in the supplied design (confounded with batch)"
        ));
    }
    if n_samples <= rank_full {
        return Err(format!(
            "Design is saturated with 0 residual degrees of freedom ({n_samples} samples for {rank_full} estimable parameters); replicates are required"
        ));
    }

    let mut n_batches_used = 0usize;
    for candidate in batch_cols {
        cols.push(candidate);
        if is_full_rank(&cols, n_samples) {
            n_batches_used += 1;
        } else {
            cols.pop();
        }
    }

    let n_params = cols.len();
    if n_samples <= n_params {
        return Err(format!(
            "Design has 0 residual degrees of freedom ({n_samples} samples for {n_params} parameters); replicates are required"
        ));
    }

    // Convert column-major `cols` into row-major `x`.
    let mut x = vec![0.0; n_samples * n_params];
    for i in 0..n_samples {
        for j in 0..n_params {
            x[i * n_params + j] = cols[j][i];
        }
    }

    // Null design X_0 merges col 0 (control) and col 1 (treat).
    let p0 = n_params - 1;
    let mut x0 = vec![0.0; n_samples * p0];
    for i in 0..n_samples {
        x0[i * p0] = cols[0][i] + cols[1][i];
        for j in 2..n_params {
            x0[i * p0 + (j - 1)] = cols[j][i];
        }
    }

    let mut contrast_vec = vec![0.0; n_params];
    contrast_vec[0] = -1.0;
    contrast_vec[1] = 1.0;

    let is_two_group_simple = n_params == 2 && n_conditions == 2 && n_batches_used == 0;

    Ok(Design {
        n_samples,
        n_params,
        n_conditions,
        x,
        x0,
        contrast_vec,
        sample_cond,
        cond_counts,
        is_two_group_simple,
        treat_name,
        control_name,
        n_batches_used,
    })
}

fn matrix_rank(cols: &[Vec<f64>]) -> usize {
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
    for col in cols {
        let mut v = col.clone();
        let orig_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if orig_norm <= 1e-12 {
            continue;
        }
        for _ in 0..2 {
            for b in &basis {
                let dot: f64 = v.iter().zip(b.iter()).map(|(a, b)| a * b).sum();
                for (vi, &bi) in v.iter_mut().zip(b.iter()) {
                    *vi -= dot * bi;
                }
            }
        }
        let rem_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if rem_norm > 1e-8 * orig_norm {
            let inv = 1.0 / rem_norm;
            for vi in &mut v {
                *vi *= inv;
            }
            basis.push(v);
        }
    }
    basis.len()
}

fn is_full_rank(cols: &[Vec<f64>], n: usize) -> bool {
    let p = cols.len();
    let mut xtx = vec![0.0; p * p];
    for i in 0..p {
        for j in 0..=i {
            let mut s = 0.0;
            for k in 0..n {
                s += cols[i][k] * cols[j][k];
            }
            xtx[i * p + j] = s;
            xtx[j * p + i] = s;
        }
    }
    // Require eigenvalues well above numerical noise.
    if !cholesky_decompose(&mut xtx, p) {
        return false;
    }
    for i in 0..p {
        if xtx[i * p + i] < 1e-6 {
            return false;
        }
    }
    true
}

/// DESeq2 median-of-ratios size factor normalization.
///
/// Computes per-gene geometric means across samples where all counts are positive
/// (falling back to positive-count geometric means on sparse matrices), takes the
/// per-sample median ratio `K_ij / gm_i`, and scales so the geometric mean of size factors is 1.
/// Returns an error naming any sample with no estimable normalization factor.
pub fn estimate_size_factors(counts: &[f64], n_genes: usize, n_samples: usize) -> Result<Vec<f64>, String> {
    estimate_size_factors_named(counts, n_genes, n_samples, None)
}

/// Named variant of `estimate_size_factors` that includes sample IDs in error diagnostics.
pub fn estimate_size_factors_named(
    counts: &[f64],
    n_genes: usize,
    n_samples: usize,
    sample_names: Option<&[String]>,
) -> Result<Vec<f64>, String> {
    if n_samples == 0 {
        return Ok(Vec::new());
    }
    let sample_label = |s: usize| -> String {
        sample_names
            .and_then(|names| names.get(s))
            .cloned()
            .unwrap_or_else(|| format!("sample_{s}"))
    };
    if n_genes == 0 {
        return Err("Cannot estimate normalization factors: count matrix has 0 genes".to_string());
    }

    // Primary DESeq2 pass: genes with strictly positive counts in every sample.
    let mut log_gms: Vec<(usize, f64)> = Vec::with_capacity(n_genes);
    let inv_n = 1.0 / (n_samples as f64);
    for g in 0..n_genes {
        let row = &counts[g * n_samples..(g + 1) * n_samples];
        let mut all_pos = true;
        let mut sum_ln = 0.0;
        for &k in row {
            if k <= 0.0 {
                all_pos = false;
                break;
            }
            sum_ln += k.ln();
        }
        if all_pos {
            log_gms.push((g, sum_ln * inv_n));
        }
    }

    // Fallback (`poscounts`) when fewer than 10 genes are all-positive:
    // matches DESeq2 `geoMeanNZ` by dividing sum of positive log-counts by `n_samples`.
    if log_gms.len() < 10 {
        log_gms.clear();
        for g in 0..n_genes {
            let row = &counts[g * n_samples..(g + 1) * n_samples];
            let mut sum_ln = 0.0;
            let mut n_pos = 0usize;
            for &k in row {
                if k > 0.0 {
                    sum_ln += k.ln();
                    n_pos += 1;
                }
            }
            if n_pos >= 1 {
                log_gms.push((g, sum_ln * inv_n));
            }
        }
    }

    if log_gms.is_empty() {
        let all_names: Vec<String> = (0..n_samples).map(sample_label).collect();
        return Err(format!(
            "Cannot estimate normalization factors: all samples have zero counts ({})",
            all_names.join(", ")
        ));
    }

    let mut sf = vec![0.0; n_samples];
    let mut missing_samples: Vec<String> = Vec::new();
    let mut ratios = Vec::with_capacity(log_gms.len());
    for s in 0..n_samples {
        ratios.clear();
        for &(g, lgm) in &log_gms {
            let k = counts[g * n_samples + s];
            if k > 0.0 {
                ratios.push(k.ln() - lgm);
            }
        }
        if ratios.is_empty() {
            missing_samples.push(sample_label(s));
        } else {
            let factor = median_in_place(&mut ratios).exp();
            if !factor.is_finite() || factor <= 0.0 {
                missing_samples.push(sample_label(s));
            } else {
                sf[s] = factor;
            }
        }
    }

    if !missing_samples.is_empty() {
        return Err(format!(
            "Cannot estimate normalization factors: sample(s) have no positive counts/ratios: {}",
            missing_samples.join(", ")
        ));
    }

    // Normalize size factors so their geometric mean equals 1.0.
    let log_mean: f64 = sf.iter().map(|v| v.ln()).sum::<f64>() / (n_samples as f64);
    let scale = (-log_mean).exp();
    for v in &mut sf {
        *v *= scale;
    }
    Ok(sf)
}

/// Negative binomial unit deviance contribution for a single observation.
#[inline]
fn nb_unit_deviance(k: f64, mu: f64, alpha: f64) -> f64 {
    let mu_c = mu.max(1e-15);
    let inv_a = 1.0 / alpha;
    if k <= 0.0 {
        if mu <= 1e-12 {
            0.0
        } else {
            2.0 * inv_a * (1.0 + alpha * mu_c).ln()
        }
    } else {
        let term1 = k * (k / mu_c).ln();
        let term2 = (k + inv_a) * ((1.0 + alpha * k) / (1.0 + alpha * mu_c)).ln();
        (2.0 * (term1 - term2)).max(0.0)
    }
}

/// Negative binomial log-likelihood up to constants independent of `mu`, with tiny ridge penalty.
#[inline]
fn nb_penalized_ll(counts: &[f64], mu: &[f64], alpha: f64, beta: &[f64], ridge: f64) -> f64 {
    let inv_a = 1.0 / alpha;
    let mut ll = 0.0;
    for (&k, &m) in counts.iter().zip(mu.iter()) {
        let mc = m.max(1e-15);
        if k > 0.0 {
            ll += k * mc.ln() - (k + inv_a) * (1.0 + alpha * mc).ln();
        } else {
            ll -= inv_a * (1.0 + alpha * mc).ln();
        }
    }
    if ridge > 0.0 {
        let pen: f64 = beta.iter().map(|b| b * b).sum();
        ll -= 0.5 * ridge * pen;
    }
    ll
}

/// Scratch workspace reused per thread during GLM and APL fitting to avoid heap allocations.
struct GlmScratch {
    beta: Vec<f64>,
    beta_try: Vec<f64>,
    mu: Vec<f64>,
    mu_try: Vec<f64>,
    grad: Vec<f64>,
    hess: Vec<f64>,
    quad_buf: Vec<f64>,
}

impl GlmScratch {
    fn new(n_samples: usize, n_params: usize) -> Self {
        Self {
            beta: vec![0.0; n_params],
            beta_try: vec![0.0; n_params],
            mu: vec![0.0; n_samples],
            mu_try: vec![0.0; n_samples],
            grad: vec![0.0; n_params],
            hess: vec![0.0; n_params * n_params],
            quad_buf: vec![0.0; n_params],
        }
    }
}

/// Fits a Negative Binomial GLM `ln(mu_j) = ln(sf_j) + x_j^T beta` via damped Fisher scoring (IRLS).
/// Returns `(deviance, beta_written_in_scratch)`.
fn fit_nb_glm(
    counts: &[f64],
    sf: &[f64],
    log_sf: &[f64],
    x: &[f64],
    n: usize,
    p: usize,
    alpha: f64,
    ridge: f64,
    is_diagonal_groups: bool,
    sample_cond: &[usize],
    scratch: &mut GlmScratch,
) -> f64 {
    // Initialize beta from group-wise normalized means.
    for b in &mut scratch.beta[..p] {
        *b = 0.0;
    }
    if is_diagonal_groups {
        let mut num = [0.0_f64; 2];
        let mut den = [0.0_f64; 2];
        for j in 0..n {
            let c = sample_cond[j];
            num[c] += counts[j];
            den[c] += sf[j];
        }
        for c in 0..2 {
            scratch.beta[c] = if num[c] > 0.0 {
                (num[c] / den[c].max(1e-12)).ln().clamp(-18.0, 20.0)
            } else {
                -15.0
            };
        }
    } else if p == 1 {
        let sum_k: f64 = counts.iter().sum();
        let sum_s: f64 = sf.iter().sum();
        scratch.beta[0] = if sum_k > 0.0 {
            (sum_k / sum_s.max(1e-12)).ln().clamp(-18.0, 20.0)
        } else {
            -15.0
        };
    } else {
        // Initialize each column c where x is nonnegative indicator using weighted average, others 0.
        let sum_k: f64 = counts.iter().sum();
        let sum_s: f64 = sf.iter().sum();
        let grand = ((sum_k + 0.125) / sum_s.max(1e-12)).ln().clamp(-15.0, 20.0);
        for k in 0..p {
            let mut nk = 0.0;
            let mut dk = 0.0;
            let mut is_cond_col = true;
            for j in 0..n {
                let xjk = x[j * p + k];
                if xjk != 0.0 && xjk != 1.0 {
                    is_cond_col = false;
                }
                if xjk > 0.0 {
                    nk += counts[j];
                    dk += sf[j];
                }
            }
            if is_cond_col && k < 2 && dk > 0.0 {
                scratch.beta[k] = ((nk + 0.125) / dk).ln().clamp(-15.0, 20.0);
            } else if k == 0 {
                scratch.beta[k] = grand;
            }
        }
    }

    // Evaluate initial mu and penalized log-likelihood.
    eval_mu(x, log_sf, &scratch.beta[..p], n, p, &mut scratch.mu[..n]);
    let mut cur_ll = nb_penalized_ll(counts, &scratch.mu[..n], alpha, &scratch.beta[..p], ridge);

    if is_diagonal_groups {
        // Fast scalar Newton path for 2-group designs without batch covariates.
        for _ in 0..16 {
            let mut g = [0.0_f64; 2];
            let mut h = [ridge; 2];
            for j in 0..n {
                let c = sample_cond[j];
                let m = scratch.mu[j];
                let inv_denom = 1.0 / (1.0 + alpha * m);
                g[c] += (counts[j] - m) * inv_denom;
                h[c] += m * inv_denom;
            }
            let d0 = (g[0] - ridge * scratch.beta[0]) / h[0];
            let d1 = (g[1] - ridge * scratch.beta[1]) / h[1];
            let max_step = d0.abs().max(d1.abs());
            if max_step < 1e-7 {
                break;
            }

            let mut step = 1.0;
            let mut accepted = false;
            for _ in 0..8 {
                scratch.beta_try[0] = (scratch.beta[0] + step * d0).clamp(-18.0, 22.0);
                scratch.beta_try[1] = (scratch.beta[1] + step * d1).clamp(-18.0, 22.0);
                for j in 0..n {
                    let c = sample_cond[j];
                    scratch.mu_try[j] = (log_sf[j] + scratch.beta_try[c]).exp();
                }
                let try_ll = nb_penalized_ll(
                    counts,
                    &scratch.mu_try[..n],
                    alpha,
                    &scratch.beta_try[..2],
                    ridge,
                );
                if try_ll >= cur_ll - 1e-11 {
                    scratch.beta[0] = scratch.beta_try[0];
                    scratch.beta[1] = scratch.beta_try[1];
                    scratch.mu[..n].copy_from_slice(&scratch.mu_try[..n]);
                    cur_ll = try_ll;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if !accepted || step * max_step < 1e-7 {
                break;
            }
        }
    } else if p == 1 {
        // Fast scalar Newton path for 1-parameter null model.
        for _ in 0..16 {
            let mut g = -ridge * scratch.beta[0];
            let mut h = ridge;
            for j in 0..n {
                let m = scratch.mu[j];
                let inv_denom = 1.0 / (1.0 + alpha * m);
                g += (counts[j] - m) * inv_denom;
                h += m * inv_denom;
            }
            let d0 = g / h;
            if d0.abs() < 1e-7 {
                break;
            }
            let mut step = 1.0;
            let mut accepted = false;
            for _ in 0..8 {
                scratch.beta_try[0] = (scratch.beta[0] + step * d0).clamp(-18.0, 22.0);
                for j in 0..n {
                    scratch.mu_try[j] = (log_sf[j] + scratch.beta_try[0]).exp();
                }
                let try_ll = nb_penalized_ll(
                    counts,
                    &scratch.mu_try[..n],
                    alpha,
                    &scratch.beta_try[..1],
                    ridge,
                );
                if try_ll >= cur_ll - 1e-11 {
                    scratch.beta[0] = scratch.beta_try[0];
                    scratch.mu[..n].copy_from_slice(&scratch.mu_try[..n]);
                    cur_ll = try_ll;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if !accepted || step * d0.abs() < 1e-7 {
                break;
            }
        }
    } else {
        // General p x p Cholesky IRLS path.
        for _ in 0..24 {
            for v in &mut scratch.grad[..p] {
                *v = 0.0;
            }
            for v in &mut scratch.hess[..p * p] {
                *v = 0.0;
            }
            for j in 0..n {
                let m = scratch.mu[j];
                let inv_denom = 1.0 / (1.0 + alpha * m);
                let r = (counts[j] - m) * inv_denom;
                let w = m * inv_denom;
                let x_row = &x[j * p..(j + 1) * p];
                for a in 0..p {
                    let xa = x_row[a];
                    if xa == 0.0 {
                        continue;
                    }
                    scratch.grad[a] += xa * r;
                    let wxa = w * xa;
                    for b in 0..=a {
                        scratch.hess[a * p + b] += wxa * x_row[b];
                    }
                }
            }
            for a in 0..p {
                scratch.grad[a] -= ridge * scratch.beta[a];
                scratch.hess[a * p + a] += ridge;
                for b in 0..a {
                    scratch.hess[b * p + a] = scratch.hess[a * p + b];
                }
            }

            if !cholesky_decompose(&mut scratch.hess[..p * p], p) {
                break;
            }
            cholesky_solve_in_place(&scratch.hess[..p * p], p, &mut scratch.grad[..p]);

            let max_step = scratch.grad[..p]
                .iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max);
            if !max_step.is_finite() || max_step < 1e-7 {
                break;
            }

            let mut step = 1.0;
            let mut accepted = false;
            for _ in 0..10 {
                for a in 0..p {
                    scratch.beta_try[a] =
                        (scratch.beta[a] + step * scratch.grad[a]).clamp(-18.0, 22.0);
                }
                eval_mu(x, log_sf, &scratch.beta_try[..p], n, p, &mut scratch.mu_try[..n]);
                let try_ll = nb_penalized_ll(
                    counts,
                    &scratch.mu_try[..n],
                    alpha,
                    &scratch.beta_try[..p],
                    ridge,
                );
                if try_ll >= cur_ll - 1e-11 {
                    scratch.beta[..p].copy_from_slice(&scratch.beta_try[..p]);
                    scratch.mu[..n].copy_from_slice(&scratch.mu_try[..n]);
                    cur_ll = try_ll;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if !accepted || step * max_step < 1e-7 {
                break;
            }
        }
    }

    let mut dev = 0.0;
    for j in 0..n {
        dev += nb_unit_deviance(counts[j], scratch.mu[j], alpha);
    }
    dev
}

#[inline]
fn eval_mu(x: &[f64], log_sf: &[f64], beta: &[f64], n: usize, p: usize, out: &mut [f64]) {
    for j in 0..n {
        let mut eta = log_sf[j];
        let x_row = &x[j * p..(j + 1) * p];
        for a in 0..p {
            eta += x_row[a] * beta[a];
        }
        out[j] = eta.clamp(-20.0, 24.0).exp();
    }
}

/// Evaluates Cox-Reid Adjusted Profile Likelihood at dispersion `alpha` given fitted `mu`.
fn cox_reid_apl(
    counts: &[f64],
    mu: &[f64],
    design: &Design,
    alpha: f64,
    hess_buf: &mut [f64],
) -> f64 {
    let inv_a = 1.0 / alpha;
    let lg_inv_a = ln_gamma(inv_a);
    let mut ll = 0.0;
    for (&k, &m) in counts.iter().zip(mu.iter()) {
        let mc = m.max(1e-15);
        let one_plus = 1.0 + alpha * mc;
        if k > 0.0 {
            ll += ln_gamma(k + inv_a) - lg_inv_a - inv_a * one_plus.ln()
                + k * (alpha * mc / one_plus).ln();
        } else {
            ll -= inv_a * one_plus.ln();
        }
    }

    // Cox-Reid penalty: -0.5 * ln det(X^T W(alpha) X).
    let cr_half_logdet = if design.is_two_group_simple {
        let mut h0 = 1e-12_f64;
        let mut h1 = 1e-12_f64;
        for j in 0..design.n_samples {
            let m = mu[j].max(1e-15);
            let w = m / (1.0 + alpha * m);
            if design.sample_cond[j] == 0 {
                h0 += w;
            } else {
                h1 += w;
            }
        }
        0.5 * (h0.ln() + h1.ln())
    } else {
        let p = design.n_params;
        for v in &mut hess_buf[..p * p] {
            *v = 0.0;
        }
        for j in 0..design.n_samples {
            let m = mu[j].max(1e-15);
            let w = m / (1.0 + alpha * m);
            let x_row = &design.x[j * p..(j + 1) * p];
            for a in 0..p {
                let wxa = w * x_row[a];
                if wxa == 0.0 {
                    continue;
                }
                for b in 0..=a {
                    hess_buf[a * p + b] += wxa * x_row[b];
                }
            }
        }
        for a in 0..p {
            hess_buf[a * p + a] += 1e-12;
            for b in 0..a {
                hess_buf[b * p + a] = hess_buf[a * p + b];
            }
        }
        if cholesky_decompose(&mut hess_buf[..p * p], p) {
            0.5 * cholesky_logdet(&hess_buf[..p * p], p)
        } else {
            0.0
        }
    };

    ll - cr_half_logdet
}

/// Estimates per-gene Cox-Reid APL dispersion in `[1e-4, 10.0]` via golden-section search in `ln(alpha)`.
fn estimate_gene_dispersion_apl(
    counts: &[f64],
    mu: &[f64],
    design: &Design,
    hess_buf: &mut [f64],
) -> f64 {
    const INV_PHI: f64 = 0.6180339887498949;
    const INV_PHI2: f64 = 0.3819660112501051;

    let mut a = (1e-4_f64).ln();
    let mut b = (10.0_f64).ln();
    let mut c = a + INV_PHI2 * (b - a);
    let mut d = a + INV_PHI * (b - a);
    let mut fc = cox_reid_apl(counts, mu, design, c.exp(), hess_buf);
    let mut fd = cox_reid_apl(counts, mu, design, d.exp(), hess_buf);

    for _ in 0..18 {
        if fc < fd {
            a = c;
            c = d;
            fc = fd;
            d = a + INV_PHI * (b - a);
            fd = cox_reid_apl(counts, mu, design, d.exp(), hess_buf);
        } else {
            b = d;
            d = c;
            fd = fc;
            c = a + INV_PHI2 * (b - a);
            fc = cox_reid_apl(counts, mu, design, c.exp(), hess_buf);
        }
    }
    (0.5 * (a + b)).exp().clamp(1e-4, 10.0)
}

/// Fits the DESeq2 parametric mean-dispersion trend `alpha_tr(mu) = a0 + a1 / mu`
/// via binned robust Gamma-weighted IRLS.
fn fit_dispersion_trend(base_means: &[f64], raw_disps: &[f64]) -> (f64, f64) {
    let mut pts: Vec<(f64, f64)> = base_means
        .iter()
        .zip(raw_disps.iter())
        .filter_map(|(&m, &d)| {
            if m >= 1.0 && d.is_finite() && d > 2e-4 && d < 9.5 {
                Some((m, d))
            } else {
                None
            }
        })
        .collect();

    if pts.is_empty() {
        let mut all_d: Vec<f64> = raw_disps
            .iter()
            .copied()
            .filter(|d| d.is_finite() && *d > 0.0)
            .collect();
        if all_d.is_empty() {
            return (0.1, 0.0);
        }
        return (median_in_place(&mut all_d).clamp(1e-4, 5.0), 0.0);
    }

    if pts.len() < 40 {
        let mut ds: Vec<f64> = pts.iter().map(|p| p.1).collect();
        return (median_in_place(&mut ds).clamp(1e-4, 5.0), 0.0);
    }

    pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

    // Aggregate into up to 20 quantile bins by baseMean, taking bin medians.
    let n_bins = (pts.len() / 15).clamp(4, 20);
    let mut bin_mu = Vec::with_capacity(n_bins);
    let mut bin_disp = Vec::with_capacity(n_bins);
    let mut tmp_m = Vec::new();
    let mut tmp_d = Vec::new();
    for b in 0..n_bins {
        let start = b * pts.len() / n_bins;
        let end = (b + 1) * pts.len() / n_bins;
        if end <= start {
            continue;
        }
        tmp_m.clear();
        tmp_d.clear();
        for &(m, d) in &pts[start..end] {
            tmp_m.push(m);
            tmp_d.push(d);
        }
        bin_mu.push(median_in_place(&mut tmp_m));
        // 15%-trimmed mean reduces right-skew median bias at small df while rejecting outliers.
        tmp_d.sort_unstable_by(|a, b| a.total_cmp(b));
        let trim = (tmp_d.len() * 15) / 100;
        let slice = if tmp_d.len() > 2 * trim + 2 {
            &tmp_d[trim..tmp_d.len() - trim]
        } else {
            &tmp_d[..]
        };
        let tmean = slice.iter().sum::<f64>() / (slice.len() as f64);
        bin_disp.push(tmean);
    }

    // Fit y = a0 + a1 * (1 / mu) via Gamma-like IRLS (weights = 1 / y_hat^2 with Huber damping).
    let mut a0 = bin_disp.last().copied().unwrap_or(0.1).max(1e-4);
    let mut a1 = 0.0_f64;

    for _ in 0..25 {
        let mut s00 = 0.0;
        let mut s01 = 0.0;
        let mut s11 = 0.0;
        let mut rhs0 = 0.0;
        let mut rhs1 = 0.0;

        for (&m, &y) in bin_mu.iter().zip(bin_disp.iter()) {
            let x = 1.0 / m;
            let yhat = (a0 + a1 * x).max(1e-4);
            let rel_err = (y - yhat).abs() / yhat;
            let huber = if rel_err > 1.5 { 1.5 / rel_err } else { 1.0 };
            let w = huber / (yhat * yhat);
            s00 += w;
            s01 += w * x;
            s11 += w * x * x;
            rhs0 += w * y;
            rhs1 += w * x * y;
        }

        let det = s00 * s11 - s01 * s01;
        if det <= 1e-24 {
            break;
        }
        let mut new_a0 = (s11 * rhs0 - s01 * rhs1) / det;
        let mut new_a1 = (-s01 * rhs0 + s00 * rhs1) / det;

        // Enforce non-negativity constraints a0 >= 1e-4, a1 >= 0.
        if new_a1 < 0.0 {
            new_a1 = 0.0;
            new_a0 = (rhs0 / s00.max(1e-12)).max(1e-4);
        }
        if new_a0 < 1e-4 {
            new_a0 = 1e-4;
            new_a1 = ((rhs1 - new_a0 * s01) / s11.max(1e-12)).max(0.0);
        }

        let delta = (new_a0 - a0).abs() + (new_a1 - a1).abs();
        a0 = new_a0;
        a1 = new_a1;
        if delta < 1e-9 {
            break;
        }
    }

    (a0.clamp(1e-4, 5.0), a1.max(0.0))
}

/// Smyth (2004) Empirical Bayes estimation of `(d0, s0_sq)` from per-gene variances and dfs.
fn fit_f_dist_eb(s2_vals: &[f64], dfs: &[f64], use_mask: &[bool]) -> (f64, f64) {
    let mut zs = Vec::with_capacity(s2_vals.len());
    let mut tri_vals = Vec::with_capacity(s2_vals.len());

    for i in 0..s2_vals.len() {
        if !use_mask[i] {
            continue;
        }
        let s2 = s2_vals[i];
        let df = dfs[i];
        if s2.is_finite() && s2 > 1e-8 && df >= 1.0 {
            let half_df = 0.5 * df;
            let z = s2.ln() - digamma(half_df) + half_df.ln();
            if z.is_finite() {
                zs.push(z);
                tri_vals.push(trigamma(half_df));
            }
        }
    }

    if zs.len() < 4 {
        let mut valid_s2: Vec<f64> = s2_vals
            .iter()
            .copied()
            .filter(|v| v.is_finite() && *v > 1e-8)
            .collect();
        let s0 = if valid_s2.is_empty() {
            1.0
        } else {
            median_in_place(&mut valid_s2)
        };
        return (f64::INFINITY, s0.max(1e-6));
    }

    // Clip only extreme >6*MAD outliers so numerical spikes do not collapse d0.
    let (med, mad) = median_and_mad(&zs);
    let clip_radius = (6.0 * mad).max(4.0);
    let mut z_clipped = Vec::with_capacity(zs.len());
    let mut tri_sum = 0.0;
    for (&z, &t) in zs.iter().zip(tri_vals.iter()) {
        if (z - med).abs() <= clip_radius {
            z_clipped.push(z);
            tri_sum += t;
        }
    }
    if z_clipped.len() < 4 {
        z_clipped = zs;
        tri_sum = tri_vals.iter().sum();
    }

    let m = z_clipped.len() as f64;
    let z_mean: f64 = z_clipped.iter().sum::<f64>() / m;
    let z_var: f64 = z_clipped
        .iter()
        .map(|&z| {
            let d = z - z_mean;
            d * d
        })
        .sum::<f64>()
        / (m - 1.0);
    let mean_tri = tri_sum / m;
    let excess = z_var - mean_tri;

    if excess <= 1e-6 {
        let s0_sq = z_mean.exp().max(1e-6);
        (f64::INFINITY, s0_sq)
    } else {
        let half_d0 = inv_trigamma(excess);
        let d0 = (2.0 * half_d0).clamp(0.5, 1e6);
        let s0_sq = (z_mean + digamma(0.5 * d0) - (0.5 * d0).ln())
            .exp()
            .max(1e-6);
        (d0, s0_sq)
    }
}

/// Runs a parallel index chunk loop using `std::thread::scope`.
fn parallel_chunks<T, F>(n_items: usize, threads: usize, f: F) -> Vec<T>
where
    T: Send,
    F: Fn(usize, usize) -> T + Sync,
{
    let n_threads = threads.max(1).min(n_items.max(1));
    if n_threads <= 1 || n_items < 256 {
        return vec![f(0, n_items)];
    }
    let chunk = n_items.div_ceil(n_threads);
    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n_items {
                break;
            }
            let end = (start + chunk).min(n_items);
            let f_ref = &f;
            handles.push(s.spawn(move || f_ref(start, end)));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

/// Executes the core differential expression analysis in memory.
pub fn run_de_core(
    matrix: &CountMatrix,
    design: &Design,
    min_count: f64,
    alpha: f64,
    lfc_thresh: f64,
    threads: usize,
    method: DeMethod,
) -> Result<(Vec<GeneDeResult>, DeModelStats), String> {
    if design.n_samples <= design.n_params {
        return Err(format!(
            "Design has 0 residual degrees of freedom ({} samples for {} parameters); replicates are required",
            design.n_samples, design.n_params
        ));
    }
    let n_genes = matrix.n_genes();
    let n_samples = matrix.n_samples();
    let size_factors =
        estimate_size_factors_named(&matrix.counts, n_genes, n_samples, Some(&matrix.sample_names))?;
    let log_sf: Vec<f64> = size_factors.iter().map(|s| s.ln()).collect();

    // Identify tested genes passing `--min-count`.
    let mut tested_indices = Vec::with_capacity(n_genes);
    let mut base_means_all = vec![0.0; n_genes];
    let mut mean_treat_all = vec![0.0; n_genes];
    let mut mean_ctrl_all = vec![0.0; n_genes];

    let inv_n = 1.0 / (n_samples as f64);
    let inv_ctrl = 1.0 / (design.cond_counts[0] as f64);
    let inv_treat = 1.0 / (design.cond_counts[1] as f64);

    for g in 0..n_genes {
        let row = matrix.row(g);
        let mut raw_sum = 0.0;
        let mut norm_sum = 0.0;
        let mut norm_ctrl = 0.0;
        let mut norm_treat = 0.0;
        for j in 0..n_samples {
            let k = row[j];
            raw_sum += k;
            let kn = k / size_factors[j];
            norm_sum += kn;
            match design.sample_cond[j] {
                0 => norm_ctrl += kn,
                1 => norm_treat += kn,
                _ => {}
            }
        }
        base_means_all[g] = norm_sum * inv_n;
        mean_ctrl_all[g] = norm_ctrl * inv_ctrl;
        mean_treat_all[g] = norm_treat * inv_treat;
        if raw_sum >= min_count && raw_sum > 0.0 {
            tested_indices.push(g);
        }
    }

    let residual_df = design.n_samples.saturating_sub(design.n_params);
    let n_tested = tested_indices.len();

    let (
        trend_a0,
        trend_a1,
        eb_d0,
        eb_s0_sq,
        lfc_vec,
        se_vec,
        stat_vec,
        pval_vec,
        disp_vec,
    ) = match method {
        DeMethod::NbQl => run_nb_ql_engine(
            matrix,
            design,
            &size_factors,
            &log_sf,
            &base_means_all,
            &tested_indices,
            threads,
        ),
        DeMethod::Voom => run_voom_engine(
            matrix,
            design,
            &size_factors,
            &tested_indices,
            threads,
        ),
    };

    let padj_vec = bh_adjust(&pval_vec);

    let mut results: Vec<GeneDeResult> = (0..n_genes)
        .map(|g| GeneDeResult {
            gene_id: matrix.gene_ids[g].clone(),
            base_mean: base_means_all[g],
            log2_fc: 0.0,
            lfc_se: f64::NAN,
            stat: 0.0,
            pvalue: None,
            padj: None,
            status: "NS",
            dispersion: f64::NAN,
            mean_norm_treat: mean_treat_all[g],
            mean_norm_control: mean_ctrl_all[g],
            tested: false,
        })
        .collect();

    let mut n_up = 0usize;
    let mut n_down = 0usize;
    let mut n_ns = 0usize;

    for (ti, &g) in tested_indices.iter().enumerate() {
        let lfc = lfc_vec[ti];
        let padj = padj_vec[ti];
        let status = match padj {
            Some(q) if q <= alpha && lfc >= lfc_thresh => {
                n_up += 1;
                "UP"
            }
            Some(q) if q <= alpha && lfc <= -lfc_thresh => {
                n_down += 1;
                "DOWN"
            }
            _ => {
                n_ns += 1;
                "NS"
            }
        };
        let r = &mut results[g];
        r.log2_fc = lfc;
        r.lfc_se = se_vec[ti];
        r.stat = stat_vec[ti];
        r.pvalue = pval_vec[ti];
        r.padj = padj;
        r.status = status;
        r.dispersion = disp_vec[ti];
        r.tested = true;
    }

    let stats = DeModelStats {
        method,
        size_factors,
        trend_a0,
        trend_a1,
        eb_d0,
        eb_s0_sq,
        residual_df,
        n_genes_total: n_genes,
        n_genes_tested: n_tested,
        n_up,
        n_down,
        n_ns,
        n_filtered: n_genes - n_tested,
    };

    Ok((results, stats))
}

/// Negative Binomial Quasi-Likelihood GLM + Cox-Reid APL + Mean-Dispersion Trend + Smyth EB.
#[allow(clippy::type_complexity)]
fn run_nb_ql_engine(
    matrix: &CountMatrix,
    design: &Design,
    size_factors: &[f64],
    log_sf: &[f64],
    base_means_all: &[f64],
    tested_indices: &[usize],
    threads: usize,
) -> (
    f64,
    f64,
    f64,
    f64,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<Option<f64>>,
    Vec<f64>,
) {
    let n_tested = tested_indices.len();
    let n = design.n_samples;
    let p = design.n_params;
    let p0 = p - 1;
    let df_r = n.saturating_sub(p);

    if n_tested == 0 {
        return (
            0.1,
            0.0,
            f64::INFINITY,
            1.0,
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
        );
    }

    // Pass 1: Cox-Reid APL dispersion estimation on up to 8,000 evenly-spaced genes for trend fitting.
    let trend_indices: Vec<usize> = if n_tested <= 8000 {
        tested_indices.to_vec()
    } else {
        let target = 8000usize;
        (0..target)
            .map(|k| tested_indices[k * n_tested / target])
            .collect()
    };

    let raw_disps_chunks = parallel_chunks(trend_indices.len(), threads, |start, end| {
        let mut scratch = GlmScratch::new(n, p);
        let mut out = Vec::with_capacity(end - start);
        for &g in &trend_indices[start..end] {
            let row = matrix.row(g);
            fit_nb_glm(
                row,
                size_factors,
                log_sf,
                &design.x,
                n,
                p,
                0.1,
                1e-6,
                design.is_two_group_simple,
                &design.sample_cond,
                &mut scratch,
            );
            let alpha_hat = if df_r > 0 {
                estimate_gene_dispersion_apl(row, &scratch.mu[..n], design, &mut scratch.hess)
            } else {
                0.1
            };
            out.push(alpha_hat);
        }
        out
    });

    let mut raw_disps = Vec::with_capacity(trend_indices.len());
    for chunk in raw_disps_chunks {
        raw_disps.extend(chunk);
    }
    let tested_bms: Vec<f64> = trend_indices.iter().map(|&g| base_means_all[g]).collect();

    // Pass 2: Parametric DESeq2 mean-dispersion trend a0 + a1 / mu.
    let (trend_a0, trend_a1) = if df_r > 0 {
        fit_dispersion_trend(&tested_bms, &raw_disps)
    } else {
        (0.1, 0.0)
    };

    // Pass 3: Refit full & null NB GLMs under trended dispersion (parallel).
    struct Pass3Gene {
        lfc: f64,
        var_unscaled: f64,
        dev_drop: f64,
        s2: f64,
        eff_df: f64,
        alpha_tr: f64,
        use_for_eb: bool,
    }

    let pass3_chunks = parallel_chunks(n_tested, threads, |start, end| {
        let mut scratch = GlmScratch::new(n, p);
        let mut prior_counts = vec![0.0; n];
        let mut out = Vec::with_capacity(end - start);
        let mut cond_zero_counts = vec![0usize; design.n_conditions];

        for ti in start..end {
            let g = tested_indices[ti];
            let row = matrix.row(g);
            let bm = base_means_all[g];
            let alpha_tr = (trend_a0 + trend_a1 / bm.max(0.5)).clamp(1e-4, 10.0);

            // Fit full model under trended dispersion.
            let dev_full = fit_nb_glm(
                row,
                size_factors,
                log_sf,
                &design.x,
                n,
                p,
                alpha_tr,
                1e-7,
                design.is_two_group_simple,
                &design.sample_cond,
                &mut scratch,
            );

            // Detect all-zero condition groups for effective df and finite LFC reporting.
            for c in &mut cond_zero_counts {
                *c = 0;
            }
            for j in 0..n {
                if row[j] > 0.0 {
                    cond_zero_counts[design.sample_cond[j]] += 1;
                }
            }
            let mut zero_df_loss = 0usize;
            for c in 0..design.n_conditions {
                if cond_zero_counts[c] == 0 && design.cond_counts[c] > 1 {
                    zero_df_loss += design.cond_counts[c] - 1;
                }
            }
            let eff_df = df_r.saturating_sub(zero_df_loss).max(1) as f64;
            let s2 = if df_r > 0 { dev_full / eff_df } else { 1.0 };

            let treat_all_zero = cond_zero_counts[1] == 0;
            let ctrl_all_zero = cond_zero_counts[0] == 0;

            let (lfc, var_unscaled) = if !treat_all_zero && !ctrl_all_zero {
                let lfc_raw = (scratch.beta[1] - scratch.beta[0]) * INV_LN2;
                let v = contrast_variance(
                    &scratch.mu[..n],
                    design,
                    alpha_tr,
                    &mut scratch.hess,
                    &mut scratch.quad_buf,
                );
                (lfc_raw, v)
            } else {
                // Stabilize reported LFC and SE with edgeR-style prior count (0.125 * sf_j)
                // when one contrast group has all zeros, while preserving exact MLE deviance drop.
                for j in 0..n {
                    prior_counts[j] = row[j] + 0.125 * size_factors[j];
                }
                fit_nb_glm(
                    &prior_counts[..n],
                    size_factors,
                    log_sf,
                    &design.x,
                    n,
                    p,
                    alpha_tr,
                    1e-6,
                    design.is_two_group_simple,
                    &design.sample_cond,
                    &mut scratch,
                );
                let lfc_reg = (scratch.beta[1] - scratch.beta[0]) * INV_LN2;
                let v = contrast_variance(
                    &scratch.mu[..n],
                    design,
                    alpha_tr,
                    &mut scratch.hess,
                    &mut scratch.quad_buf,
                );
                (lfc_reg, v)
            };

            // Fit null model under H0: beta_treat == beta_control.
            let dev_null = fit_nb_glm(
                row,
                size_factors,
                log_sf,
                &design.x0,
                n,
                p0,
                alpha_tr,
                1e-7,
                false,
                &design.sample_cond,
                &mut scratch,
            );
            let dev_drop = (dev_null - dev_full).max(0.0);

            out.push(Pass3Gene {
                lfc,
                var_unscaled,
                dev_drop,
                s2,
                eff_df,
                alpha_tr,
                use_for_eb: bm >= 1.0 && !treat_all_zero && !ctrl_all_zero,
            });
        }
        out
    });

    let mut pass3 = Vec::with_capacity(n_tested);
    for chunk in pass3_chunks {
        pass3.extend(chunk);
    }

    // Pass 4: Smyth (2004) Empirical Bayes moderation of quasi-dispersions.
    let s2_all: Vec<f64> = pass3.iter().map(|g| g.s2).collect();
    let df_all: Vec<f64> = pass3.iter().map(|g| g.eff_df).collect();
    let mut mask_all: Vec<bool> = pass3.iter().map(|g| g.use_for_eb).collect();
    if mask_all.iter().filter(|&&b| b).count() < 10 {
        for m in &mut mask_all {
            *m = true;
        }
    }

    let (eb_d0, eb_s0_sq) = if df_r > 0 {
        let (raw_d0, s0) = fit_f_dist_eb(&s2_all, &df_all, &mask_all);
        // Cap prior df relative to residual df to counteract finite-sample NB deviance
        // log-variance compression that otherwise understates extreme F-tail uncertainty.
        let d0_cap = (5.0 * (df_r as f64)).max(10.0);
        (raw_d0.min(d0_cap), s0)
    } else {
        (f64::INFINITY, 1.0)
    };

    // Pass 5: Compute moderated QL F-statistics, exact F_{1, d0+df} p-values, and lfcSE.
    let mut lfc_vec = Vec::with_capacity(n_tested);
    let mut se_vec = Vec::with_capacity(n_tested);
    let mut stat_vec = Vec::with_capacity(n_tested);
    let mut pval_vec = Vec::with_capacity(n_tested);
    let mut disp_vec = Vec::with_capacity(n_tested);

    for g in &pass3 {
        // Phipson et al. (2016) robust upper-tail moderation protects hyper-variable genes
        // from excessive downward shrinkage toward s0^2.
        let mut d0_eff = eb_d0;
        if g.s2 > eb_s0_sq && eb_s0_sq > 0.0 {
            let p_var = f_survival(g.s2 / eb_s0_sq, g.eff_df, eb_d0);
            if p_var < 0.05 {
                d0_eff = eb_d0.min(20.0) * (p_var / 0.05);
            }
        }
        let (s2_post, df_tot) = if !d0_eff.is_finite() {
            (eb_s0_sq, f64::INFINITY)
        } else {
            let sp = (d0_eff * eb_s0_sq + g.eff_df * g.s2) / (d0_eff + g.eff_df);
            (sp.max(1e-12), d0_eff + g.eff_df)
        };

        let f_stat = (g.dev_drop / s2_post).max(0.0);
        let signed_stat = if g.lfc >= 0.0 {
            f_stat.sqrt()
        } else {
            -f_stat.sqrt()
        };
        let pval = f_survival(f_stat, 1.0, df_tot);
        let lfc_se = (s2_post * g.var_unscaled).max(0.0).sqrt() * INV_LN2;

        lfc_vec.push(g.lfc);
        se_vec.push(lfc_se);
        stat_vec.push(signed_stat);
        pval_vec.push(Some(pval));
        disp_vec.push(g.alpha_tr * s2_post);
    }

    (
        trend_a0, trend_a1, eb_d0, eb_s0_sq, lfc_vec, se_vec, stat_vec, pval_vec, disp_vec,
    )
}

/// Computes unscaled Wald contrast variance `c^T (X^T W X)^{-1} c` at fitted `mu`.
fn contrast_variance(
    mu: &[f64],
    design: &Design,
    alpha: f64,
    hess: &mut [f64],
    quad_buf: &mut [f64],
) -> f64 {
    if design.is_two_group_simple {
        let mut h0 = 1e-12_f64;
        let mut h1 = 1e-12_f64;
        for j in 0..design.n_samples {
            let m = mu[j].max(1e-15);
            let w = m / (1.0 + alpha * m);
            if design.sample_cond[j] == 0 {
                h0 += w;
            } else {
                h1 += w;
            }
        }
        (1.0 / h0) + (1.0 / h1)
    } else {
        let p = design.n_params;
        for v in &mut hess[..p * p] {
            *v = 0.0;
        }
        for j in 0..design.n_samples {
            let m = mu[j].max(1e-15);
            let w = m / (1.0 + alpha * m);
            let x_row = &design.x[j * p..(j + 1) * p];
            for a in 0..p {
                let wxa = w * x_row[a];
                if wxa == 0.0 {
                    continue;
                }
                for b in 0..=a {
                    hess[a * p + b] += wxa * x_row[b];
                }
            }
        }
        for a in 0..p {
            hess[a * p + a] += 1e-10;
            for b in 0..a {
                hess[b * p + a] = hess[a * p + b];
            }
        }
        if cholesky_decompose(&mut hess[..p * p], p) {
            cholesky_quad_inv(
                &hess[..p * p],
                p,
                &design.contrast_vec,
                &mut quad_buf[..p],
            )
        } else {
            f64::NAN
        }
    }
}

/// Optional `limma-voom` precision-weighted linear model + Smyth Empirical Bayes moderated t-test.
#[allow(clippy::type_complexity)]
fn run_voom_engine(
    matrix: &CountMatrix,
    design: &Design,
    size_factors: &[f64],
    tested_indices: &[usize],
    threads: usize,
) -> (
    f64,
    f64,
    f64,
    f64,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<Option<f64>>,
    Vec<f64>,
) {
    let n_tested = tested_indices.len();
    let n = design.n_samples;
    let p = design.n_params;
    let df_r = n.saturating_sub(p).max(1) as f64;

    if n_tested == 0 {
        return (
            0.0,
            0.0,
            f64::INFINITY,
            1.0,
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
        );
    }

    // Effective library sizes proportional to DESeq2 size factors.
    let mut raw_lib = vec![0.0; n];
    for g in 0..matrix.n_genes() {
        let row = matrix.row(g);
        for j in 0..n {
            raw_lib[j] += row[j];
        }
    }
    let mean_lib = (raw_lib.iter().sum::<f64>() / (n as f64)).max(1.0);
    let eff_lib: Vec<f64> = size_factors.iter().map(|s| (s * mean_lib).max(1.0)).collect();
    let log2_lib: Vec<f64> = eff_lib.iter().map(|l| (l + 1.0).log2()).collect();
    let mean_log2_lib = log2_lib.iter().sum::<f64>() / (n as f64);

    // Precompute unweighted Cholesky of X^T X.
    let mut xtx = vec![0.0; p * p];
    for j in 0..n {
        let xr = &design.x[j * p..(j + 1) * p];
        for a in 0..p {
            for b in 0..=a {
                xtx[a * p + b] += xr[a] * xr[b];
            }
        }
    }
    for a in 0..p {
        xtx[a * p + a] += 1e-10;
        for b in 0..a {
            xtx[b * p + a] = xtx[a * p + b];
        }
    }
    cholesky_decompose(&mut xtx, p);

    // Stage 1: Unweighted OLS on log2-CPM to collect (mean_log2_count, sqrt_sd) pairs.
    let stage1_chunks = parallel_chunks(n_tested, threads, |start, end| {
        let mut y = vec![0.0; n];
        let mut rhs = vec![0.0; p];
        let mut out = Vec::with_capacity(end - start);
        for &g in &tested_indices[start..end] {
            let row = matrix.row(g);
            let mut mean_y = 0.0;
            for j in 0..n {
                y[j] = ((row[j] + 0.5) / (eff_lib[j] + 1.0) * 1e6).log2();
                mean_y += y[j];
            }
            mean_y /= n as f64;
            for v in &mut rhs {
                *v = 0.0;
            }
            for j in 0..n {
                let xr = &design.x[j * p..(j + 1) * p];
                for a in 0..p {
                    rhs[a] += xr[a] * y[j];
                }
            }
            cholesky_solve_in_place(&xtx, p, &mut rhs);
            let mut rss = 0.0;
            let mut fitted = vec![0.0; n];
            for j in 0..n {
                let xr = &design.x[j * p..(j + 1) * p];
                let mut yh = 0.0;
                for a in 0..p {
                    yh += xr[a] * rhs[a];
                }
                fitted[j] = yh;
                let r = y[j] - yh;
                rss += r * r;
            }
            let sqrt_sd = (rss / df_r).sqrt().sqrt();
            let mean_log2_count = mean_y + mean_log2_lib - (1e6_f64).log2();
            out.push((mean_log2_count, sqrt_sd, y.clone(), fitted));
        }
        out
    });

    let mut s1_all = Vec::with_capacity(n_tested);
    for ch in stage1_chunks {
        s1_all.extend(ch);
    }

    // Fit binned piecewise-linear mean-variance trend (x = log2_count, y = sqrt(sd)).
    let mut trend_pts: Vec<(f64, f64)> = s1_all.iter().map(|v| (v.0, v.1)).collect();
    trend_pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let n_bins = (trend_pts.len() / 20).clamp(2, 24);
    let mut knots_x = Vec::with_capacity(n_bins);
    let mut knots_y = Vec::with_capacity(n_bins);
    let mut bx = Vec::new();
    let mut by = Vec::new();
    for b in 0..n_bins {
        let st = b * trend_pts.len() / n_bins;
        let en = (b + 1) * trend_pts.len() / n_bins;
        if en <= st {
            continue;
        }
        bx.clear();
        by.clear();
        for &(x, y) in &trend_pts[st..en] {
            bx.push(x);
            by.push(y);
        }
        knots_x.push(median_in_place(&mut bx));
        knots_y.push(median_in_place(&mut by).max(1e-3));
    }

    let interp_sqrt_sd = |xc: f64| -> f64 {
        if knots_x.len() == 1 || xc <= knots_x[0] {
            return knots_y[0];
        }
        let last = knots_x.len() - 1;
        if xc >= knots_x[last] {
            return knots_y[last];
        }
        let idx = knots_x.partition_point(|&v| v < xc).saturating_sub(1);
        let x0 = knots_x[idx];
        let x1 = knots_x[idx + 1];
        let t = if (x1 - x0).abs() > 1e-12 {
            (xc - x0) / (x1 - x0)
        } else {
            0.0
        };
        (knots_y[idx] + t * (knots_y[idx + 1] - knots_y[idx])).max(1e-3)
    };

    // Stage 2: Precision-weighted WLS per gene (parallel).
    let stage2_chunks = parallel_chunks(n_tested, threads, |start, end| {
        let mut h = vec![0.0; p * p];
        let mut rhs = vec![0.0; p];
        let mut qbuf = vec![0.0; p];
        let mut out = Vec::with_capacity(end - start);

        for ti in start..end {
            let (_, _, ref y, ref fitted) = s1_all[ti];
            for v in &mut h {
                *v = 0.0;
            }
            for v in &mut rhs {
                *v = 0.0;
            }
            let mut weights = [0.0_f64; 64];
            let mut w_dyn = Vec::new();
            let w_slice: &mut [f64] = if n <= 64 {
                &mut weights[..n]
            } else {
                w_dyn.resize(n, 0.0);
                &mut w_dyn[..n]
            };

            for j in 0..n {
                let pred_log2_count = fitted[j] + log2_lib[j] - (1e6_f64).log2();
                let s = interp_sqrt_sd(pred_log2_count);
                let w = 1.0 / (s * s * s * s);
                w_slice[j] = w;
                let xr = &design.x[j * p..(j + 1) * p];
                for a in 0..p {
                    let wxa = w * xr[a];
                    rhs[a] += wxa * y[j];
                    for b in 0..=a {
                        h[a * p + b] += wxa * xr[b];
                    }
                }
            }
            for a in 0..p {
                h[a * p + a] += 1e-10;
                for b in 0..a {
                    h[b * p + a] = h[a * p + b];
                }
            }
            let ok = cholesky_decompose(&mut h, p);
            let mut lfc = 0.0;
            let mut v_unscaled = 1.0;
            let mut s2 = 1.0;
            if ok {
                cholesky_solve_in_place(&h, p, &mut rhs);
                lfc = rhs[1] - rhs[0];
                v_unscaled = cholesky_quad_inv(&h, p, &design.contrast_vec, &mut qbuf);
                let mut wrss = 0.0;
                for j in 0..n {
                    let xr = &design.x[j * p..(j + 1) * p];
                    let mut yh = 0.0;
                    for a in 0..p {
                        yh += xr[a] * rhs[a];
                    }
                    let r = y[j] - yh;
                    wrss += w_slice[j] * r * r;
                }
                s2 = (wrss / df_r).max(1e-12);
            }
            out.push((lfc, v_unscaled, s2));
        }
        out
    });

    let mut s2_all = Vec::with_capacity(n_tested);
    let mut lfc_vec = Vec::with_capacity(n_tested);
    let mut var_vec = Vec::with_capacity(n_tested);
    for ch in stage2_chunks {
        for (lfc, v, s2) in ch {
            lfc_vec.push(lfc);
            var_vec.push(v);
            s2_all.push(s2);
        }
    }

    let dfs = vec![df_r; n_tested];
    let mask = vec![true; n_tested];
    let (eb_d0, eb_s0_sq) = fit_f_dist_eb(&s2_all, &dfs, &mask);

    let mut se_vec = Vec::with_capacity(n_tested);
    let mut stat_vec = Vec::with_capacity(n_tested);
    let mut pval_vec = Vec::with_capacity(n_tested);
    let mut disp_vec = Vec::with_capacity(n_tested);

    for ti in 0..n_tested {
        let (s2_post, df_tot) = if !eb_d0.is_finite() {
            (eb_s0_sq, f64::INFINITY)
        } else {
            ((eb_d0 * eb_s0_sq + df_r * s2_all[ti]) / (eb_d0 + df_r), eb_d0 + df_r)
        };
        let se = (s2_post * var_vec[ti]).max(1e-18).sqrt();
        let t_stat = lfc_vec[ti] / se;
        let pval = t_two_sided_p(t_stat, df_tot);
        se_vec.push(se);
        stat_vec.push(t_stat);
        pval_vec.push(Some(pval));
        disp_vec.push(s2_post);
    }

    let trend_y0 = knots_y.last().copied().unwrap_or(0.0);
    let trend_y1 = knots_y.first().copied().unwrap_or(0.0);
    (
        trend_y0, trend_y1, eb_d0, eb_s0_sq, lfc_vec, se_vec, stat_vec, pval_vec, disp_vec,
    )
}

/// Parses a `contig_id\tbin_id` table, skipping comments and optional header rows.
pub fn parse_bins(path: &str) -> Result<FxHashMap<String, String>, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(256);
    let mut map = fx_hashmap_with_capacity(4096);
    let mut first = true;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in bins {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(c0), Some(c1)) = (it.next(), it.next()) else {
            continue;
        };
        let contig = c0.trim();
        let bin = c1.trim();
        if first {
            first = false;
            let l0 = contig.to_ascii_lowercase();
            let l1 = bin.to_ascii_lowercase();
            if matches!(l0.as_str(), "contig" | "contig_id" | "sequence" | "seqid")
                && matches!(l1.as_str(), "bin" | "bin_id" | "mag" | "mag_id" | "cluster")
            {
                continue;
            }
        }
        if !contig.is_empty() && !bin.is_empty() {
            map.insert(contig.to_string(), bin.to_string());
        }
    }
    Ok(map)
}

/// Parses GFF3 gene/CDS identifiers (`ID=`, `locus_tag=`, `gene_id=`, `Name=`) -> `seqid`.
pub fn parse_gff_gene_to_contig(path: &str) -> Result<FxHashMap<String, String>, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut map = fx_hashmap_with_capacity(16384);

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in GFF3 {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line == "##FASTA" {
            break;
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let Some(seqid) = it.next() else {
            continue;
        };
        let attrs = match it.nth(7) {
            Some(a) => a,
            None => continue,
        };
        for field in attrs.split(';') {
            let Some((k, v)) = field.split_once('=') else {
                continue;
            };
            if matches!(k, "ID" | "locus_tag" | "gene_id" | "Name") && !v.is_empty() {
                map.entry(v.to_string())
                    .or_insert_with(|| seqid.to_string());
            }
        }
    }
    Ok(map)
}

/// Extracts contig name from Prodigal-style `<contig>_<orf_num>` identifiers.
fn fallback_contig_from_gene_id(gene_id: &str) -> Option<&str> {
    let (prefix, suffix) = gene_id.rsplit_once('_')?;
    if !prefix.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
        Some(prefix)
    } else {
        None
    }
}

/// Aggregates gene-level DE results into per-MAG transcriptional activity summaries.
pub fn compute_mag_rollup(
    results: &[GeneDeResult],
    gene_contigs: &[String],
    gff_map: Option<&FxHashMap<String, String>>,
    contig_to_bin: &FxHashMap<String, String>,
) -> Vec<MagRollupRecord> {
    #[derive(Default)]
    struct MagAcc {
        n_total: usize,
        n_tested: usize,
        n_up: usize,
        n_down: usize,
        n_ns: usize,
        lfcs: Vec<f64>,
        sum_bm: f64,
        sum_treat: f64,
        sum_ctrl: f64,
    }

    let mut accs: FxHashMap<String, MagAcc> = fx_hashmap_with_capacity(256);

    for (idx, r) in results.iter().enumerate() {
        let contig: Option<&str> = gff_map
            .and_then(|m| m.get(&r.gene_id).map(|s| s.as_str()))
            .or_else(|| {
                gene_contigs
                    .get(idx)
                    .filter(|s| !s.is_empty())
                    .map(|s| s.as_str())
            })
            .or_else(|| fallback_contig_from_gene_id(&r.gene_id));

        let Some(mag_id) = contig.and_then(|c| contig_to_bin.get(c)) else {
            continue;
        };

        let acc = accs.entry(mag_id.clone()).or_default();
        acc.n_total += 1;
        acc.sum_treat += r.mean_norm_treat;
        acc.sum_ctrl += r.mean_norm_control;
        if r.tested {
            acc.n_tested += 1;
            acc.sum_bm += r.base_mean;
            acc.lfcs.push(r.log2_fc);
            match r.status {
                "UP" => acc.n_up += 1,
                "DOWN" => acc.n_down += 1,
                _ => acc.n_ns += 1,
            }
        }
    }

    let mut records: Vec<MagRollupRecord> = Vec::with_capacity(accs.len());
    let mut pvals: Vec<Option<f64>> = Vec::with_capacity(accs.len());

    for (mag_id, mut acc) in accs {
        let n_t = acc.n_tested;
        let mean_lfc = if n_t > 0 {
            acc.lfcs.iter().sum::<f64>() / (n_t as f64)
        } else {
            0.0
        };
        let median_lfc = if n_t > 0 {
            median_in_place(&mut acc.lfcs)
        } else {
            0.0
        };
        let mean_bm = if n_t > 0 {
            acc.sum_bm / (n_t as f64)
        } else {
            0.0
        };
        let mag_log2fc = ((acc.sum_treat + 1e-6) / (acc.sum_ctrl + 1e-6)).log2();

        let (act_stat, act_p) = if n_t >= 2 {
            let var: f64 = acc
                .lfcs
                .iter()
                .map(|&v| {
                    let d = v - mean_lfc;
                    d * d
                })
                .sum::<f64>()
                / ((n_t - 1) as f64);
            if var > 1e-18 {
                let se = (var / (n_t as f64)).sqrt();
                let t = mean_lfc / se;
                (t, Some(t_two_sided_p(t, (n_t - 1) as f64)))
            } else {
                (0.0, Some(1.0))
            }
        } else {
            (0.0, None)
        };

        pvals.push(act_p);
        records.push(MagRollupRecord {
            mag_id,
            n_genes_total: acc.n_total,
            n_genes_tested: n_t,
            n_up: acc.n_up,
            n_down: acc.n_down,
            n_ns: acc.n_ns,
            mean_lfc,
            median_lfc,
            mean_base_mean: mean_bm,
            sum_norm_treat: acc.sum_treat,
            sum_norm_control: acc.sum_ctrl,
            mag_log2fc,
            activity_stat: act_stat,
            activity_pvalue: act_p,
            activity_padj: None,
        });
    }

    let padjs = bh_adjust(&pvals);
    for (rec, q) in records.iter_mut().zip(padjs) {
        rec.activity_padj = q;
    }

    records.sort_unstable_by(|a, b| {
        let pa = a.activity_pvalue.unwrap_or(2.0);
        let pb = b.activity_pvalue.unwrap_or(2.0);
        pa.total_cmp(&pb).then_with(|| a.mag_id.cmp(&b.mag_id))
    });

    records
}

/// Writes `de_results.tsv`.
pub fn write_de_results(path: &str, results: &[GeneDeResult]) -> Result<(), String> {
    let mut out = open_writer(path)?;
    out.write_all(b"gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tstatus\n")
        .map_err(|e| format!("Write error in {path}: {e}"))?;

    let mut buf = String::with_capacity(256);
    for r in results {
        buf.clear();
        if r.tested {
            let p_str = r
                .pvalue
                .map(|v| format!("{v:.6e}"))
                .unwrap_or_else(|| "NA".to_string());
            let q_str = r
                .padj
                .map(|v| format!("{v:.6e}"))
                .unwrap_or_else(|| "NA".to_string());
            let se_str = if r.lfc_se.is_finite() {
                format!("{:.6}", r.lfc_se)
            } else {
                "NA".to_string()
            };
            let _ = writeln!(
                buf,
                "{}\t{:.6}\t{:.6}\t{}\t{:.6}\t{}\t{}\t{}",
                r.gene_id, r.base_mean, r.log2_fc, se_str, r.stat, p_str, q_str, r.status
            );
        } else {
            let _ = writeln!(
                buf,
                "{}\t{:.6}\tNA\tNA\tNA\tNA\tNA\tNS",
                r.gene_id, r.base_mean
            );
        }
        out.write_all(buf.as_bytes())
            .map_err(|e| format!("Write error in {path}: {e}"))?;
    }
    out.flush()
        .map_err(|e| format!("Flush error in {path}: {e}"))?;
    Ok(())
}

/// Writes per-MAG differential transcriptional activity rollup TSV.
pub fn write_mag_rollup(path: &str, records: &[MagRollupRecord]) -> Result<(), String> {
    let mut out = open_writer(path)?;
    out.write_all(
        b"mag_id\tn_genes_total\tn_genes_tested\tn_up\tn_down\tn_ns\tpct_up\tpct_down\tmean_lfc\tmedian_lfc\tmean_baseMean\tsum_norm_treat\tsum_norm_control\tmag_log2fc\tactivity_stat\tactivity_pvalue\tactivity_padj\n",
    )
    .map_err(|e| format!("Write error in {path}: {e}"))?;

    let mut buf = String::with_capacity(256);
    for r in records {
        buf.clear();
        let denom = r.n_genes_tested.max(1) as f64;
        let pct_up = 100.0 * (r.n_up as f64) / denom;
        let pct_down = 100.0 * (r.n_down as f64) / denom;
        let p_str = r
            .activity_pvalue
            .map(|v| format!("{v:.6e}"))
            .unwrap_or_else(|| "NA".to_string());
        let q_str = r
            .activity_padj
            .map(|v| format!("{v:.6e}"))
            .unwrap_or_else(|| "NA".to_string());
        let _ = writeln!(
            buf,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}",
            r.mag_id,
            r.n_genes_total,
            r.n_genes_tested,
            r.n_up,
            r.n_down,
            r.n_ns,
            pct_up,
            pct_down,
            r.mean_lfc,
            r.median_lfc,
            r.mean_base_mean,
            r.sum_norm_treat,
            r.sum_norm_control,
            r.mag_log2fc,
            r.activity_stat,
            p_str,
            q_str
        );
        out.write_all(buf.as_bytes())
            .map_err(|e| format!("Write error in {path}: {e}"))?;
    }
    out.flush()
        .map_err(|e| format!("Flush error in {path}: {e}"))?;
    Ok(())
}

/// Writes the DE run summary JSON.
pub fn write_de_summary(
    path: &str,
    cfg: &DeConfig,
    design: &Design,
    sample_names: &[String],
    stats: &DeModelStats,
    mag_count: Option<usize>,
    elapsed_s: f64,
) -> Result<(), String> {
    let mut out = open_writer(path)?;
    let mut s = String::with_capacity(1024);
    s.push_str("{\n");
    let _ = writeln!(s, "  \"tool\": \"diffexpr-rs\",");
    let _ = writeln!(s, "  \"subcommand\": \"de\",");
    let _ = writeln!(s, "  \"method\": {},", json_escape(stats.method.as_str()));
    let _ = writeln!(s, "  \"contrast\": {},", json_escape(&cfg.contrast));
    let _ = writeln!(s, "  \"treat\": {},", json_escape(&design.treat_name));
    let _ = writeln!(s, "  \"control\": {},", json_escape(&design.control_name));
    let _ = writeln!(s, "  \"n_samples\": {},", design.n_samples);
    let _ = writeln!(s, "  \"n_params\": {},", design.n_params);
    let _ = writeln!(s, "  \"n_batches_used\": {},", design.n_batches_used);
    let _ = writeln!(s, "  \"residual_df\": {},", stats.residual_df);
    let _ = writeln!(s, "  \"min_count\": {},", json_f64(cfg.min_count));
    let _ = writeln!(s, "  \"alpha\": {},", json_f64(cfg.alpha));
    let _ = writeln!(s, "  \"lfc_thresh\": {},", json_f64(cfg.lfc_thresh));
    let _ = writeln!(s, "  \"threads\": {},", cfg.threads);
    let _ = writeln!(s, "  \"n_genes_total\": {},", stats.n_genes_total);
    let _ = writeln!(s, "  \"n_genes_tested\": {},", stats.n_genes_tested);
    let _ = writeln!(s, "  \"n_genes_filtered\": {},", stats.n_filtered);
    let _ = writeln!(s, "  \"n_up\": {},", stats.n_up);
    let _ = writeln!(s, "  \"n_down\": {},", stats.n_down);
    let _ = writeln!(s, "  \"n_ns\": {},", stats.n_ns);
    let _ = writeln!(s, "  \"trend_a0\": {},", json_f64(stats.trend_a0));
    let _ = writeln!(s, "  \"trend_a1\": {},", json_f64(stats.trend_a1));
    let _ = writeln!(s, "  \"eb_d0\": {},", json_f64(stats.eb_d0));
    let _ = writeln!(s, "  \"eb_s0_sq\": {},", json_f64(stats.eb_s0_sq));
    if let Some(mc) = mag_count {
        let _ = writeln!(s, "  \"n_mags_rolled_up\": {mc},");
    }
    s.push_str("  \"size_factors\": {\n");
    for (i, (name, &sf)) in sample_names.iter().zip(stats.size_factors.iter()).enumerate() {
        let comma = if i + 1 < sample_names.len() { "," } else { "" };
        let _ = writeln!(s, "    {}: {}{}", json_escape(name), json_f64(sf), comma);
    }
    s.push_str("  },\n");
    let _ = writeln!(s, "  \"wall_s\": {:.6}", elapsed_s);
    s.push_str("}\n");

    out.write_all(s.as_bytes())
        .map_err(|e| format!("Write error in {path}: {e}"))?;
    out.flush()
        .map_err(|e| format!("Flush error in {path}: {e}"))?;
    Ok(())
}

/// End-to-end runner for the `de` subcommand.
pub fn run_de(cfg: &DeConfig) -> Result<DeModelStats, String> {
    let t0 = std::time::Instant::now();
    let meta = parse_metadata(&cfg.metadata_path)?;
    let design = build_design(&meta, &cfg.contrast)?;
    let matrix = parse_counts(&cfg.counts_path, &meta)?;

    let (results, stats) = run_de_core(
        &matrix,
        &design,
        cfg.min_count,
        cfg.alpha,
        cfg.lfc_thresh,
        cfg.threads,
        cfg.method,
    )?;

    write_de_results(&cfg.output_path, &results)?;

    let mut mag_count = None;
    if let Some(ref bins_path) = cfg.bins_path {
        let contig_to_bin = parse_bins(bins_path)?;
        let gff_map = match cfg.gff_path {
            Some(ref gp) => Some(parse_gff_gene_to_contig(gp)?),
            None => None,
        };
        let mag_records =
            compute_mag_rollup(&results, &matrix.gene_contigs, gff_map.as_ref(), &contig_to_bin);
        mag_count = Some(mag_records.len());
        let mag_out = cfg
            .mag_output_path
            .clone()
            .unwrap_or_else(|| format!("{}.mag_rollup.tsv", cfg.output_path));
        write_mag_rollup(&mag_out, &mag_records)?;
        eprintln!(
            "[INFO] MAG rollup: {} MAGs written to {}",
            mag_records.len(),
            mag_out
        );
    }

    let elapsed_s = t0.elapsed().as_secs_f64();
    if let Some(ref spath) = cfg.summary_path {
        write_de_summary(
            spath,
            cfg,
            &design,
            &matrix.sample_names,
            &stats,
            mag_count,
            elapsed_s,
        )?;
    }

    eprintln!(
        "[INFO] diffexpr-rs de ({}) finished in {:.3}s: {} tested / {} total ({} UP, {} DOWN, {} NS); trend=({:.4}, {:.4}), d0={:.2}, s0^2={:.4}",
        stats.method.as_str(),
        elapsed_s,
        stats.n_genes_tested,
        stats.n_genes_total,
        stats.n_up,
        stats.n_down,
        stats.n_ns,
        stats.trend_a0,
        stats.trend_a1,
        stats.eb_d0,
        stats.eb_s0_sq,
    );

    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic xoshiro256** PRNG for reproducible NB simulation tests.
    struct Rng {
        s: [u64; 4],
    }

    impl Rng {
        fn new(seed: u64) -> Self {
            let mut z = seed;
            let mut splitmix = || -> u64 {
                z = z.wrapping_add(0x9e3779b97f4a7c15);
                let mut x = z;
                x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
                x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
                x ^ (x >> 31)
            };
            Self {
                s: [splitmix(), splitmix(), splitmix(), splitmix()],
            }
        }

        fn next_u64(&mut self) -> u64 {
            let result = (self.s[1].wrapping_mul(5)).rotate_left(7).wrapping_mul(9);
            let t = self.s[1] << 17;
            self.s[2] ^= self.s[0];
            self.s[3] ^= self.s[1];
            self.s[1] ^= self.s[2];
            self.s[0] ^= self.s[3];
            self.s[2] ^= t;
            self.s[3] = self.s[3].rotate_left(45);
            result
        }

        fn uniform(&mut self) -> f64 {
            ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
        }

        fn standard_normal(&mut self) -> f64 {
            let u1 = self.uniform().max(1e-15);
            let u2 = self.uniform();
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        }

        /// Marsaglia-Tsang Gamma(shape, scale=1) sampler.
        fn gamma(&mut self, shape: f64) -> f64 {
            if shape < 1.0 {
                let u = self.uniform().max(1e-15);
                return self.gamma(shape + 1.0) * u.powf(1.0 / shape);
            }
            let d = shape - 1.0 / 3.0;
            let c = 1.0 / (9.0 * d).sqrt();
            loop {
                let x = self.standard_normal();
                let v = 1.0 + c * x;
                if v <= 0.0 {
                    continue;
                }
                let v3 = v * v * v;
                let u = self.uniform();
                if u < 1.0 - 0.0331 * (x * x) * (x * x) {
                    return d * v3;
                }
                if u.ln() < 0.5 * x * x + d * (1.0 - v3 + v3.ln()) {
                    return d * v3;
                }
            }
        }

        /// Poisson(lambda) sampler (Knuth for small lambda, PTRS/normal-adjusted for large).
        fn poisson(&mut self, lambda: f64) -> f64 {
            if lambda <= 0.0 {
                return 0.0;
            }
            if lambda < 30.0 {
                let l = (-lambda).exp();
                let mut k = 0u64;
                let mut p = 1.0;
                loop {
                    k += 1;
                    p *= self.uniform();
                    if p <= l {
                        return (k - 1) as f64;
                    }
                }
            } else {
                // Ahrens-Dieter / Atkinson rejection or accurate large-lambda normal-gamma.
                // Exact rejection via Lorentzian envelope (Press et al.).
                let sq = (2.0 * lambda).sqrt();
                let alxm = lambda.ln();
                let g = lambda * alxm - ln_gamma(lambda + 1.0);
                loop {
                    let mut em;
                    let mut y;
                    loop {
                        y = (std::f64::consts::PI * self.uniform()).tan();
                        em = sq * y + lambda;
                        if em >= 0.0 {
                            break;
                        }
                    }
                    em = em.floor();
                    let t = 0.9 * (1.0 + y * y) * (em * alxm - ln_gamma(em + 1.0) - g).exp();
                    if self.uniform() <= t {
                        return em;
                    }
                }
            }
        }

        /// Exact Negative Binomial(mean = mu, dispersion = alpha) via Gamma-Poisson mixture.
        fn neg_binom(&mut self, mu: f64, alpha: f64) -> f64 {
            if mu <= 0.0 {
                return 0.0;
            }
            let r = 1.0 / alpha;
            let rate = self.gamma(r) * (mu * alpha);
            self.poisson(rate)
        }
    }

    fn compute_auroc(scores: &[f64], labels: &[bool]) -> f64 {
        let mut pairs: Vec<(f64, bool)> = scores
            .iter()
            .copied()
            .zip(labels.iter().copied())
            .collect();
        pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
        let n_pos = labels.iter().filter(|&&b| b).count() as f64;
        let n_neg = labels.iter().filter(|&&b| !b).count() as f64;
        let mut tp = 0.0;
        let mut fp = 0.0;
        let mut prev_tp = 0.0;
        let mut prev_fp = 0.0;
        let mut auc = 0.0;
        let mut i = 0;
        while i < pairs.len() {
            let mut j = i;
            while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
                if pairs[j].1 {
                    tp += 1.0;
                } else {
                    fp += 1.0;
                }
                j += 1;
            }
            auc += (fp - prev_fp) * 0.5 * (tp + prev_tp);
            prev_tp = tp;
            prev_fp = fp;
            i = j;
        }
        auc / (n_pos * n_neg)
    }

    #[test]
    fn test_deseq2_median_of_ratios_under_3x_skew_and_outliers() {
        // 1,000 genes x 6 samples: 3x library-size skew + 10% extreme 50x outlier genes.
        let n_genes = 1000;
        let n_samples = 6;
        let true_sf_raw = [0.5_f64, 0.75, 1.0, 1.25, 1.5, 1.5];
        let gm = (true_sf_raw.iter().map(|v| v.ln()).sum::<f64>() / (n_samples as f64)).exp();
        let true_sf: Vec<f64> = true_sf_raw.iter().map(|v| v / gm).collect();

        let mut counts = vec![0.0; n_genes * n_samples];
        for g in 0..n_genes {
            let base = 50.0 + (g as f64) * 2.0;
            for s in 0..n_samples {
                let mut val = base * true_sf[s];
                // 10% extreme asymmetric compositional outliers in samples 3..6.
                if g < 100 && s >= 3 {
                    val *= 50.0;
                }
                counts[g * n_samples + s] = val;
            }
        }

        let est = estimate_size_factors(&counts, n_genes, n_samples).unwrap();
        for s in 0..n_samples {
            let rel_err = (est[s] - true_sf[s]).abs() / true_sf[s];
            assert!(
                rel_err < 1e-12,
                "size factor mismatch for sample {s}: est={} true={} rel_err={rel_err}",
                est[s],
                true_sf[s]
            );
        }
    }

    #[test]
    fn test_nb_ground_truth_3v3_auroc_and_fdr() {
        // 2,000 genes, 200 true DE at |LFC| >= 1.5, 3 vs 3 replicates, realistic library skew.
        // Verifies single-run AUROC >= 0.99 and empirical FDR <= 0.05, plus 5-seed mean calibration.
        let n_genes = 2000;
        let n_samples = 6;
        let true_sf = [0.7, 1.0, 1.4, 0.8, 1.1, 1.3];
        let meta = vec![
            SampleMeta { sample: "c1".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "c2".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "c3".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "t1".into(), condition: "treat".into(), batch: None },
            SampleMeta { sample: "t2".into(), condition: "treat".into(), batch: None },
            SampleMeta { sample: "t3".into(), condition: "treat".into(), batch: None },
        ];
        let design = build_design(&meta, "treat:ctrl").unwrap();
        let gene_ids: Vec<String> = (0..n_genes).map(|g| format!("gene_{g:04}")).collect();
        let sample_names: Vec<String> = meta.iter().map(|m| m.sample.clone()).collect();

        let run_once = |seed: u64| -> (f64, f64, usize, usize, DeModelStats) {
            let mut rng = Rng::new(seed);
            let mut counts = vec![0.0; n_genes * n_samples];
            let mut is_true_de = vec![false; n_genes];
            for g in 0..n_genes {
                let base_mu = (30.0_f64.ln() + rng.uniform() * (1500.0_f64 / 30.0).ln()).exp();
                let trend_alpha = 0.04 + 2.0 / base_mu;
                let alpha_g =
                    (trend_alpha * (0.25 * rng.standard_normal()).exp()).clamp(0.01, 0.5);
                let lfc = if g < 200 {
                    is_true_de[g] = true;
                    let mag = 1.5 + rng.uniform() * 1.5;
                    if g % 2 == 0 { mag } else { -mag }
                } else {
                    0.0
                };
                for s in 0..n_samples {
                    let mult = if s >= 3 { 2.0_f64.powf(lfc) } else { 1.0 };
                    counts[g * n_samples + s] = rng.neg_binom(base_mu * true_sf[s] * mult, alpha_g);
                }
            }
            let matrix = CountMatrix {
                gene_ids: gene_ids.clone(),
                gene_contigs: Vec::new(),
                sample_names: sample_names.clone(),
                counts,
            };
            let (results, stats) = run_de_core(&matrix, &design, 10.0, 0.05, 0.0, 2, DeMethod::NbQl).unwrap();
            let mut scores = Vec::with_capacity(n_genes);
            let mut labels = Vec::with_capacity(n_genes);
            let mut called = 0usize;
            let mut tp = 0usize;
            let mut fp = 0usize;
            for (g, r) in results.iter().enumerate() {
                if !r.tested {
                    continue;
                }
                let p = r.pvalue.unwrap_or(1.0);
                scores.push(-p.max(1e-300).ln());
                labels.push(is_true_de[g]);
                if r.padj.unwrap_or(1.0) <= 0.05 {
                    called += 1;
                    if is_true_de[g] {
                        tp += 1;
                    } else {
                        fp += 1;
                    }
                }
            }
            let auroc = compute_auroc(&scores, &labels);
            let emp_fdr = if called > 0 { fp as f64 / called as f64 } else { 0.0 };
            (auroc, emp_fdr, tp, fp, stats)
        };

        let (auroc1, fdr1, tp1, fp1, stats1) = run_once(101);
        assert!(
            auroc1 >= 0.99,
            "AUROC {auroc1:.5} < 0.99 (TP={tp1}, FP={fp1}, d0={:.2})",
            stats1.eb_d0
        );
        assert!(
            fdr1 <= 0.05,
            "Empirical FDR {fdr1:.4} > 0.05 (TP={tp1}, FP={fp1}, d0={:.2})",
            stats1.eb_d0
        );
        assert!(tp1 >= 180, "Too few true positives recovered: {tp1}/200");

        // Multi-seed calibration check across 5 independent draws.
        let mut mean_auroc = 0.0;
        let mut mean_fdr = 0.0;
        for seed in [101u64, 102, 103, 104, 105] {
            let (a, f, tp, _, _) = run_once(seed);
            assert!(a >= 0.99, "seed {seed} AUROC {a:.5} < 0.99");
            assert!(tp >= 180, "seed {seed} TP {tp} < 180");
            mean_auroc += a;
            mean_fdr += f;
        }
        mean_auroc /= 5.0;
        mean_fdr /= 5.0;
        assert!(mean_auroc >= 0.995, "5-seed mean AUROC {mean_auroc:.5} < 0.995");
        assert!(mean_fdr <= 0.05, "5-seed mean empirical FDR {mean_fdr:.4} > 0.05");
    }

    #[test]
    fn test_nb_2v2_small_replicate_calibration() {
        // 1,000 genes, 100 true DE at |LFC| >= 2.0, 2 vs 2 replicates (df_r = 2).
        // Empirical Bayes d0 prevents variance collapse even with 2 replicates per group.
        let mut rng = Rng::new(222);
        let n_genes = 1000;
        let n_samples = 4;
        let meta = vec![
            SampleMeta { sample: "c1".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "c2".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "t1".into(), condition: "treat".into(), batch: None },
            SampleMeta { sample: "t2".into(), condition: "treat".into(), batch: None },
        ];
        let design = build_design(&meta, "treat:ctrl").unwrap();
        let mut counts = vec![0.0; n_genes * n_samples];
        let mut is_de = vec![false; n_genes];
        for g in 0..n_genes {
            let bm = (40.0_f64.ln() + rng.uniform() * (800.0_f64 / 40.0).ln()).exp();
            let alpha_g = 0.04 + 1.5 / bm;
            let lfc = if g < 100 {
                is_de[g] = true;
                if g % 2 == 0 { 2.2 } else { -2.2 }
            } else {
                0.0
            };
            for s in 0..n_samples {
                let mult = if s >= 2 { 2.0_f64.powf(lfc) } else { 1.0 };
                counts[g * n_samples + s] = rng.neg_binom(bm * mult, alpha_g);
            }
        }
        let matrix = CountMatrix {
            gene_ids: (0..n_genes).map(|g| format!("g{g}")).collect(),
            gene_contigs: Vec::new(),
            sample_names: meta.iter().map(|m| m.sample.clone()).collect(),
            counts,
        };
        let (res, stats) = run_de_core(&matrix, &design, 10.0, 0.05, 0.0, 2, DeMethod::NbQl).unwrap();
        let mut scores = Vec::new();
        let mut labels = Vec::new();
        let mut tp = 0usize;
        let mut fp = 0usize;
        for (g, r) in res.iter().enumerate() {
            if !r.tested {
                continue;
            }
            scores.push(-r.pvalue.unwrap_or(1.0).max(1e-300).ln());
            labels.push(is_de[g]);
            if r.padj.unwrap_or(1.0) <= 0.05 {
                if is_de[g] { tp += 1; } else { fp += 1; }
            }
        }
        let auroc = compute_auroc(&scores, &labels);
        let fdr = if tp + fp > 0 { fp as f64 / (tp + fp) as f64 } else { 0.0 };
        assert!(auroc >= 0.99, "2v2 AUROC {auroc:.5} < 0.99 (d0={:.2})", stats.eb_d0);
        assert!(fdr <= 0.06, "2v2 FDR {fdr:.4} > 0.06 (TP={tp}, FP={fp})");
        assert!(tp >= 90, "2v2 TP {tp} < 90");
    }

    #[test]
    fn test_nb_null_3v3_zero_false_positives() {
        // Pure null simulation: 2,000 genes, 0 true DE, 3 vs 3 replicates -> 0 false positives at padj <= 0.05.
        let mut rng = Rng::new(2026);
        let n_genes = 2000;
        let n_samples = 6;
        let true_sf = [0.75, 1.0, 1.35, 0.85, 1.1, 1.25];
        let meta = vec![
            SampleMeta { sample: "c1".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "c2".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "c3".into(), condition: "ctrl".into(), batch: None },
            SampleMeta { sample: "t1".into(), condition: "treat".into(), batch: None },
            SampleMeta { sample: "t2".into(), condition: "treat".into(), batch: None },
            SampleMeta { sample: "t3".into(), condition: "treat".into(), batch: None },
        ];
        let design = build_design(&meta, "treat:ctrl").unwrap();

        let mut gene_ids = Vec::with_capacity(n_genes);
        let mut counts = vec![0.0; n_genes * n_samples];
        for g in 0..n_genes {
            gene_ids.push(format!("null_{g:04}"));
            let base_mu = (25.0_f64.ln() + rng.uniform() * (1200.0_f64 / 25.0).ln()).exp();
            let trend_alpha = 0.05 + 2.5 / base_mu;
            let alpha_g = (trend_alpha * (0.25 * rng.standard_normal()).exp()).clamp(0.01, 0.6);
            for s in 0..n_samples {
                counts[g * n_samples + s] = rng.neg_binom(base_mu * true_sf[s], alpha_g);
            }
        }

        let matrix = CountMatrix {
            gene_ids,
            gene_contigs: Vec::new(),
            sample_names: meta.iter().map(|m| m.sample.clone()).collect(),
            counts,
        };

        let (results, stats) = run_de_core(&matrix, &design, 10.0, 0.05, 0.0, 2, DeMethod::NbQl).unwrap();
        let fp = results
            .iter()
            .filter(|r| r.tested && r.padj.unwrap_or(1.0) <= 0.05)
            .count();
        assert_eq!(
            fp, 0,
            "Expected 0 false positives under null at padj<=0.05, got {fp} (d0={:.2}, s0^2={:.4})",
            stats.eb_d0, stats.eb_s0_sq
        );
    }

    #[test]
    fn test_batch_adjustment_and_voom_and_mag_rollup() {
        // 4 vs 4 with strong 2x batch effect; verify batch design recovers true DE and MAG rollup works.
        let mut rng = Rng::new(777);
        let n_genes = 400;
        let n_samples = 8;
        let meta = vec![
            SampleMeta { sample: "c1".into(), condition: "ctrl".into(), batch: Some("b1".into()) },
            SampleMeta { sample: "c2".into(), condition: "ctrl".into(), batch: Some("b1".into()) },
            SampleMeta { sample: "c3".into(), condition: "ctrl".into(), batch: Some("b2".into()) },
            SampleMeta { sample: "c4".into(), condition: "ctrl".into(), batch: Some("b2".into()) },
            SampleMeta { sample: "t1".into(), condition: "treat".into(), batch: Some("b1".into()) },
            SampleMeta { sample: "t2".into(), condition: "treat".into(), batch: Some("b1".into()) },
            SampleMeta { sample: "t3".into(), condition: "treat".into(), batch: Some("b2".into()) },
            SampleMeta { sample: "t4".into(), condition: "treat".into(), batch: Some("b2".into()) },
        ];
        let design = build_design(&meta, "treat:ctrl").unwrap();
        assert_eq!(design.n_batches_used, 1);
        assert_eq!(design.n_params, 3);

        let mut gene_ids = Vec::with_capacity(n_genes);
        let mut gene_contigs = Vec::with_capacity(n_genes);
        let mut counts = vec![0.0; n_genes * n_samples];
        for g in 0..n_genes {
            gene_ids.push(format!("g{g:04}"));
            gene_contigs.push(if g < 40 { "ctg_mag1".into() } else { "ctg_mag2".into() });
            let base_mu = 200.0;
            let lfc = if g < 40 { 2.0 } else { 0.0 };
            for s in 0..n_samples {
                let cond_mult = if s >= 4 { 2.0_f64.powf(lfc) } else { 1.0 };
                let batch_mult = if meta[s].batch.as_deref() == Some("b2") { 2.0 } else { 1.0 };
                counts[g * n_samples + s] = rng.neg_binom(base_mu * cond_mult * batch_mult, 0.05);
            }
        }

        let matrix = CountMatrix {
            gene_ids,
            gene_contigs,
            sample_names: meta.iter().map(|m| m.sample.clone()).collect(),
            counts,
        };

        let (res_nb, stats_nb) = run_de_core(&matrix, &design, 10.0, 0.05, 1.0, 2, DeMethod::NbQl).unwrap();
        assert!(stats_nb.n_up >= 38 && stats_nb.n_down == 0, "nb-ql batch: up={} down={}", stats_nb.n_up, stats_nb.n_down);

        let (res_voom, stats_voom) = run_de_core(&matrix, &design, 10.0, 0.05, 1.0, 2, DeMethod::Voom).unwrap();
        assert!(stats_voom.n_up >= 38 && stats_voom.n_down == 0, "voom batch: up={} down={}", stats_voom.n_up, stats_voom.n_down);
        let _ = res_voom;

        let mut c2b = fx_hashmap_with_capacity(2);
        c2b.insert("ctg_mag1".to_string(), "MAG_01".to_string());
        c2b.insert("ctg_mag2".to_string(), "MAG_02".to_string());
        let rollup = compute_mag_rollup(&res_nb, &matrix.gene_contigs, None, &c2b);
        assert_eq!(rollup.len(), 2);
        let mag1 = rollup.iter().find(|r| r.mag_id == "MAG_01").unwrap();
        assert!(mag1.mean_lfc > 1.7 && mag1.n_up >= 38 && mag1.activity_padj.unwrap() < 1e-10);
    }

    #[test]
    fn test_featurecounts_and_gzip_io_roundtrip() {
        let dir = std::env::temp_dir().join("diffexpr_rs_test_fc_io");
        let _ = std::fs::create_dir_all(&dir);

        let meta_path = dir.join("samples.tsv");
        {
            let mut w = open_writer(&meta_path).unwrap();
            w.write_all(
                b"sample\tcondition\n\
                  s1\tctrl\n\
                  s2\tctrl\n\
                  s3\ttreat\n\
                  s4\ttreat\n",
            )
            .unwrap();
            w.flush().unwrap();
        }

        let counts_path = dir.join("counts.featureCounts.tsv.gz");
        {
            let mut w = open_writer(&counts_path).unwrap();
            w.write_all(
                b"# Program:featcount-rs v0.1.0\n\
                  Geneid\tChr\tStart\tEnd\tStrand\tLength\t/path/s1.bam\t/path/s2.bam\t/path/s3.bam\t/path/s4.bam\n\
                  geneA\tctg1\t1\t900\t+\t900\t100\t110\t400\t420\n\
                  geneB\tctg2\t1\t600\t-\t600\t200\t190\t205\t195\n",
            )
            .unwrap();
            w.flush().unwrap();
        }

        let meta = parse_metadata(meta_path.to_str().unwrap()).unwrap();
        let mat = parse_counts(counts_path.to_str().unwrap(), &meta).unwrap();
        assert_eq!(mat.n_genes(), 2);
        assert_eq!(mat.n_samples(), 4);
        assert_eq!(mat.gene_contigs, vec!["ctg1", "ctg2"]);
        assert_eq!(mat.row(0), &[100.0, 110.0, 400.0, 420.0]);
        assert_eq!(mat.row(1), &[200.0, 190.0, 205.0, 195.0]);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_sparse_size_factors_match_deseq2_poscounts() {
        // Sparse count matrix where every gene has at least one zero (including a single-positive gene).
        let n_samples = 6usize;
        let counts: Vec<f64> = vec![
            0.0, 10.0, 20.0,  7.0, 15.0, 10.0,
            5.0,  0.0, 22.0,  8.0, 16.0, 11.0,
            6.0, 12.0,  0.0,  9.0, 18.0, 12.0,
            4.0,  9.0, 19.0,  0.0, 14.0,  9.0,
            7.0, 14.0, 28.0, 10.0,  0.0, 14.0,
            5.0, 10.0, 21.0,  7.0, 15.0,  0.0,
            0.0,  0.0, 40.0,  0.0,  0.0,  0.0, // single positive sample
            0.0,  0.0,  0.0,  0.0,  0.0,  0.0, // all zero
        ];
        let n_genes = counts.len() / n_samples;
        let sf = estimate_size_factors(&counts, n_genes, n_samples).unwrap();

        // Reference DESeq2 `poscounts` formula: geoMeanNZ(row) = exp(sum(log(x[x>0])) / n_samples).
        let mut ref_lgm = Vec::new();
        for g in 0..n_genes {
            let row = &counts[g * n_samples..(g + 1) * n_samples];
            let pos: Vec<f64> = row.iter().copied().filter(|&x| x > 0.0).collect();
            if !pos.is_empty() {
                let lgm = pos.iter().map(|x| x.ln()).sum::<f64>() / (n_samples as f64);
                ref_lgm.push((g, lgm));
            }
        }
        let mut ref_sf = vec![1.0; n_samples];
        for s in 0..n_samples {
            let mut r: Vec<f64> = ref_lgm
                .iter()
                .filter_map(|&(g, lgm)| {
                    let k = counts[g * n_samples + s];
                    if k > 0.0 { Some(k.ln() - lgm) } else { None }
                })
                .collect();
            ref_sf[s] = median_in_place(&mut r).exp();
        }
        let scale = (-ref_sf.iter().map(|v| v.ln()).sum::<f64>() / (n_samples as f64)).exp();
        for v in &mut ref_sf {
            *v *= scale;
        }

        for s in 0..n_samples {
            assert!(
                (sf[s] - ref_sf[s]).abs() < 1e-12,
                "sample {s}: got {:.12}, expected {:.12}",
                sf[s],
                ref_sf[s]
            );
        }
    }

    #[test]
    fn test_rejects_saturated_confounded_duplicate_and_empty_samples() {
        // 1. Saturated 2-sample design (0 residual df) is rejected.
        let sat_meta = vec![
            SampleMeta { sample: "s1".into(), condition: "A".into(), batch: None },
            SampleMeta { sample: "s2".into(), condition: "B".into(), batch: None },
        ];
        assert!(build_design(&sat_meta, "B:A").is_err());

        // 2. Confounded batch design (A,A,B,B with batches x,x,y,y) is rejected.
        let conf_meta = vec![
            SampleMeta { sample: "s1".into(), condition: "A".into(), batch: Some("x".into()) },
            SampleMeta { sample: "s2".into(), condition: "A".into(), batch: Some("x".into()) },
            SampleMeta { sample: "s3".into(), condition: "B".into(), batch: Some("y".into()) },
            SampleMeta { sample: "s4".into(), condition: "B".into(), batch: Some("y".into()) },
        ];
        let conf_err = build_design(&conf_meta, "B:A").unwrap_err();
        assert!(conf_err.contains("confounded") || conf_err.contains("estimable"), "{conf_err}");

        // 3. Duplicate metadata sample IDs and filename alias collisions are rejected.
        let dir = std::env::temp_dir().join(format!("diffexpr_rs_test_dup_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let dup_meta = dir.join("dup_meta.tsv");
        std::fs::write(&dup_meta, "sample\tcondition\ns1\tA\ns1\tA\ns2\tB\ns2\tB\n").unwrap();
        assert!(parse_metadata(dup_meta.to_str().unwrap()).is_err());

        let alias_counts = dir.join("alias_counts.tsv");
        std::fs::write(
            &alias_counts,
            "gene_id\t/bam/s1.bam\t/bam/s2.bam\ng1\t100\t200\n",
        )
        .unwrap();
        let alias_meta = vec![
            SampleMeta { sample: "s1".into(), condition: "A".into(), batch: None },
            SampleMeta { sample: "/bam/s1.bam".into(), condition: "A".into(), batch: None },
            SampleMeta { sample: "s2".into(), condition: "B".into(), batch: None },
            SampleMeta { sample: "s2.bam".into(), condition: "B".into(), batch: None },
        ];
        assert!(parse_counts(alias_counts.to_str().unwrap(), &alias_meta).is_err());
        let _ = std::fs::remove_dir_all(&dir);

        // 4. Empty samples with no positive ratios are rejected and named in the error.
        let meta4 = vec![
            SampleMeta { sample: "a1".into(), condition: "A".into(), batch: None },
            SampleMeta { sample: "a2".into(), condition: "A".into(), batch: None },
            SampleMeta { sample: "b1".into(), condition: "B".into(), batch: None },
            SampleMeta { sample: "b2".into(), condition: "B".into(), batch: None },
        ];
        let design4 = build_design(&meta4, "B:A").unwrap();
        let mut counts = Vec::with_capacity(20 * 4);
        for _ in 0..20 {
            counts.extend_from_slice(&[0.0, 0.0, 100.0, 100.0]);
        }
        let mat4 = CountMatrix {
            gene_ids: (0..20).map(|i| format!("row{i}")).collect(),
            gene_contigs: Vec::new(),
            sample_names: meta4.iter().map(|m| m.sample.clone()).collect(),
            counts,
        };
        let err_nb = run_de_core(&mat4, &design4, 10.0, 0.05, 1.0, 1, DeMethod::NbQl).unwrap_err();
        assert!(err_nb.contains("a1") && err_nb.contains("a2"), "{err_nb}");
        let err_voom = run_de_core(&mat4, &design4, 10.0, 0.05, 1.0, 1, DeMethod::Voom).unwrap_err();
        assert!(err_voom.contains("a1") && err_voom.contains("a2"), "{err_voom}");
    }
}
