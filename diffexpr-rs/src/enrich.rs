//! Exact Fisher's exact / hypergeometric Over-Representation Analysis (ORA) engine
//! with Benjamini-Hochberg FDR separately for UP and DOWN regulated gene sets.

use crate::io::{
    fx_hashmap_with_capacity, fx_hashset_with_capacity, json_escape, json_f64, open_reader,
    open_writer, trim_line_end, FxHashMap, FxHashSet,
};
use crate::math::{bh_adjust, fisher_exact_greater};
use std::fmt::Write as _;
use std::io::Write;

/// Universe selection policy for enrichment testing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UniverseMode {
    /// Tested genes that have at least one annotation in `--terms`.
    Annotated,
    /// All tested genes in `de_results.tsv`.
    Tested,
}

impl UniverseMode {
    pub fn as_str(self) -> &'static str {
        match self {
            UniverseMode::Annotated => "annotated",
            UniverseMode::Tested => "tested",
        }
    }
}

/// CLI and library configuration for `diffexpr-rs enrich`.
#[derive(Debug, Clone)]
pub struct EnrichConfig {
    pub de_path: String,
    pub terms_path: String,
    pub term_names_path: Option<String>,
    pub output_path: String,
    pub summary_path: Option<String>,
    pub gene_col: Option<String>,
    pub term_col: Option<String>,
    pub name_col: Option<String>,
    pub alpha_override: Option<f64>,
    pub lfc_override: Option<f64>,
    pub enrich_alpha: f64,
    pub min_term_size: usize,
    pub max_term_size: usize,
    pub min_overlap: usize,
    pub universe_mode: UniverseMode,
    pub threads: usize,
}

/// Parsed DE gene sets from `de_results.tsv`.
#[derive(Debug, Clone)]
pub struct DeGeneSets {
    pub tested: FxHashSet<String>,
    pub up: FxHashSet<String>,
    pub down: FxHashSet<String>,
}

/// Parsed gene-to-term annotation mapping.
#[derive(Debug, Clone)]
pub struct TermDatabase {
    /// `term_id -> deduplicated list of gene_ids`.
    pub term_to_genes: FxHashMap<String, Vec<String>>,
    /// `term_id -> human-readable name`.
    pub term_names: FxHashMap<String, String>,
    /// Set of all genes having at least one term annotation.
    pub annotated_genes: FxHashSet<String>,
}

/// One row in `enrichment.tsv`.
#[derive(Debug, Clone)]
pub struct EnrichRecord {
    pub direction: &'static str,
    pub term_id: String,
    pub term_name: String,
    pub term_size: usize,
    pub de_size: usize,
    pub universe_size: usize,
    pub overlap: usize,
    pub expected: f64,
    pub fold_enrichment: f64,
    pub odds_ratio: f64,
    pub pvalue: f64,
    pub padj: f64,
    pub genes: Vec<String>,
}

/// Summary statistics from an enrichment run.
#[derive(Debug, Clone)]
pub struct EnrichSummary {
    pub universe_size: usize,
    pub up_in_universe: usize,
    pub down_in_universe: usize,
    pub n_terms_eligible: usize,
    pub n_up_tested_rows: usize,
    pub n_down_tested_rows: usize,
    pub n_up_sig: usize,
    pub n_down_sig: usize,
}

/// Parses `de_results.tsv` to extract tested, UP, and DOWN gene sets.
pub fn parse_de_results(
    path: &str,
    alpha_override: Option<f64>,
    lfc_override: Option<f64>,
) -> Result<DeGeneSets, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);

    let header: Vec<String> = loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in DE file {path}: {e}"))?;
        if n == 0 {
            return Err(format!("Empty DE results file {path}"));
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        break line.split('\t').map(|s| s.trim().to_string()).collect();
    };

    let mut gene_col = 0usize;
    let mut lfc_col: Option<usize> = None;
    let mut padj_col: Option<usize> = None;
    let mut pval_col: Option<usize> = None;
    let mut status_col: Option<usize> = None;

    for (i, h) in header.iter().enumerate() {
        match h.to_ascii_lowercase().as_str() {
            "gene_id" | "geneid" | "gene" | "protein_id" | "locus_tag" | "id" => gene_col = i,
            "log2foldchange" | "log2fc" | "lfc" | "logfc" => lfc_col = Some(i),
            "padj" | "fdr" | "qvalue" | "adj.p.val" => padj_col = Some(i),
            "pvalue" | "pval" | "p.value" => pval_col = Some(i),
            "status" | "direction" | "call" | "de_status" => status_col = Some(i),
            _ => {}
        }
    }

    let reclassify = alpha_override.is_some() || lfc_override.is_some() || status_col.is_none();
    let alpha = alpha_override.unwrap_or(0.05);
    let lfc_thresh = lfc_override.unwrap_or(1.0);

    let mut tested = fx_hashset_with_capacity(16384);
    let mut up = fx_hashset_with_capacity(1024);
    let mut down = fx_hashset_with_capacity(1024);

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in DE file {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let Some(gid) = fields.get(gene_col).map(|s| s.trim()) else {
            continue;
        };
        if gid.is_empty() {
            continue;
        }

        let padj_val = padj_col
            .and_then(|c| fields.get(c))
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite());
        let pval_val = pval_col
            .and_then(|c| fields.get(c))
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite());

        // Skip genes filtered out by `--min-count` (NA pvalue/padj).
        if padj_col.is_some() && padj_val.is_none() && pval_val.is_none() {
            continue;
        }

        tested.insert(gid.to_string());

        if !reclassify {
            if let Some(st) = status_col.and_then(|c| fields.get(c)).map(|s| s.trim()) {
                if st.eq_ignore_ascii_case("UP") {
                    up.insert(gid.to_string());
                } else if st.eq_ignore_ascii_case("DOWN") {
                    down.insert(gid.to_string());
                }
            }
        } else {
            let lfc_val = lfc_col
                .and_then(|c| fields.get(c))
                .and_then(|s| s.trim().parse::<f64>().ok())
                .filter(|v| v.is_finite());
            if let (Some(q), Some(lfc)) = (padj_val, lfc_val) {
                if q <= alpha && lfc >= lfc_thresh {
                    up.insert(gid.to_string());
                } else if q <= alpha && lfc <= -lfc_thresh {
                    down.insert(gid.to_string());
                }
            }
        }
    }

    Ok(DeGeneSets { tested, up, down })
}

fn resolve_col_spec(spec: &str, header: &[String]) -> Result<usize, String> {
    if let Ok(idx) = spec.parse::<usize>() {
        if idx < header.len() {
            return Ok(idx);
        }
        return Err(format!(
            "Column index {idx} out of range (header has {} columns)",
            header.len()
        ));
    }
    for (i, h) in header.iter().enumerate() {
        if h.eq_ignore_ascii_case(spec) {
            return Ok(i);
        }
    }
    Err(format!(
        "Column '{spec}' not found in header: {}",
        header.join(", ")
    ))
}

/// Parses a gene-to-term table (`gene_id\tterm_id[\tterm_name]` or `keggpath-rs merge` TSV).
pub fn parse_terms(
    path: &str,
    gene_col_spec: Option<&str>,
    term_col_spec: Option<&str>,
    name_col_spec: Option<&str>,
) -> Result<TermDatabase, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);

    // Peek first non-empty non-comment line to determine schema.
    let first_line: String = loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in terms file {path}: {e}"))?;
        if n == 0 {
            return Err(format!("Empty terms file {path}"));
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        break line.clone();
    };

    let first_cols: Vec<String> = first_line.split('\t').map(|s| s.trim().to_string()).collect();
    if first_cols.len() < 2 {
        return Err(format!(
            "Terms file {path} requires at least 2 tab-separated columns"
        ));
    }

    let c0_low = first_cols[0].to_ascii_lowercase();
    let c1_low = first_cols[1].to_ascii_lowercase();
    let looks_header = matches!(
        c0_low.as_str(),
        "gene_id" | "geneid" | "gene" | "protein_id" | "locus_tag" | "id" | "query"
    ) || matches!(
        c1_low.as_str(),
        "term_id"
            | "term"
            | "pathway"
            | "pathway_id"
            | "contig_id"
            | "ko"
            | "ko_ids"
            | "kegg_pathway"
            | "cog"
            | "go"
    );

    let (gene_col, term_col, name_col, process_first_as_data) = if looks_header {
        let gc = match gene_col_spec {
            Some(spec) => resolve_col_spec(spec, &first_cols)?,
            None => first_cols
                .iter()
                .position(|h| {
                    matches!(
                        h.to_ascii_lowercase().as_str(),
                        "gene_id" | "protein_id" | "geneid" | "locus_tag" | "gene"
                    )
                })
                .unwrap_or(0),
        };
        let tc = match term_col_spec {
            Some(spec) => resolve_col_spec(spec, &first_cols)?,
            None => {
                // Priority auto-detection across generic and keggpath-rs Unified/Danaseq headers.
                let priorities = [
                    "term_id",
                    "pathway_id",
                    "kegg_pathway",
                    "pathway",
                    "term",
                    "ko_ids",
                    "ko",
                    "cog_category",
                    "cog",
                    "gos",
                    "go",
                    "pfams",
                    "pfam",
                    "cazy",
                    "ec",
                ];
                let mut found = None;
                for &cand in &priorities {
                    if let Some(idx) = first_cols
                        .iter()
                        .position(|h| h.eq_ignore_ascii_case(cand))
                    {
                        found = Some(idx);
                        break;
                    }
                }
                found.unwrap_or(1)
            }
        };
        let nc = match name_col_spec {
            Some(spec) => Some(resolve_col_spec(spec, &first_cols)?),
            None => {
                let name_priorities = ["term_name", "pathway_name", "term_description", "name"];
                let mut found = None;
                for &cand in &name_priorities {
                    if let Some(idx) = first_cols
                        .iter()
                        .position(|h| h.eq_ignore_ascii_case(cand))
                    {
                        if idx != gc && idx != tc {
                            found = Some(idx);
                            break;
                        }
                    }
                }
                found
            }
        };
        (gc, tc, nc, false)
    } else {
        let gc = gene_col_spec
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(0);
        let tc = term_col_spec
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(1);
        let nc = name_col_spec
            .and_then(|s| s.parse::<usize>().ok())
            .or_else(|| if first_cols.len() >= 3 { Some(2) } else { None });
        (gc, tc, nc, true)
    };

    let mut term_sets: FxHashMap<String, FxHashSet<String>> = fx_hashmap_with_capacity(1024);
    let mut term_names: FxHashMap<String, String> = fx_hashmap_with_capacity(1024);
    let mut annotated_genes: FxHashSet<String> = fx_hashset_with_capacity(16384);

    let mut ingest_row = |fields: &[&str]| {
        let Some(gid) = fields.get(gene_col).map(|s| s.trim()) else {
            return;
        };
        let Some(raw_terms) = fields.get(term_col).map(|s| s.trim()) else {
            return;
        };
        if gid.is_empty() || raw_terms.is_empty() || raw_terms == "-" || raw_terms == "NA" {
            return;
        }
        let tname_opt = name_col
            .and_then(|c| fields.get(c))
            .map(|s| s.trim())
            .filter(|s| !s.is_empty() && *s != "-" && *s != "NA");

        let mut any_valid = false;
        for tok in raw_terms.split([',', ';']) {
            let tid = tok.trim();
            if tid.is_empty() || tid == "-" || tid == "NA" || tid == "." {
                continue;
            }
            any_valid = true;
            term_sets
                .entry(tid.to_string())
                .or_default()
                .insert(gid.to_string());
            if let Some(tn) = tname_opt {
                term_names
                    .entry(tid.to_string())
                    .or_insert_with(|| tn.to_string());
            }
        }
        if any_valid {
            annotated_genes.insert(gid.to_string());
        }
    };

    if process_first_as_data {
        let refs: Vec<&str> = first_cols.iter().map(|s| s.as_str()).collect();
        ingest_row(&refs);
    }

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in terms file {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        ingest_row(&fields);
    }

    let mut term_to_genes = fx_hashmap_with_capacity(term_sets.len());
    for (tid, gset) in term_sets {
        let mut gvec: Vec<String> = gset.into_iter().collect();
        gvec.sort_unstable();
        term_to_genes.insert(tid, gvec);
    }

    Ok(TermDatabase {
        term_to_genes,
        term_names,
        annotated_genes,
    })
}

/// Parses an optional `term_id\tterm_name` lookup file.
pub fn parse_term_names(path: &str) -> Result<FxHashMap<String, String>, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(256);
    let mut map = fx_hashmap_with_capacity(1024);
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in term names {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let (Some(tid), Some(tname)) = (it.next(), it.next()) else {
            continue;
        };
        let tid = tid.trim();
        let tname = tname.trim();
        if !tid.is_empty() && !tname.is_empty() {
            map.insert(tid.to_string(), tname.to_string());
        }
    }
    Ok(map)
}

/// Runs exact Fisher's exact ORA separately for `UP` and `DOWN` gene sets.
pub fn run_enrich_core(
    de_sets: &DeGeneSets,
    db: &TermDatabase,
    cfg: &EnrichConfig,
) -> (Vec<EnrichRecord>, EnrichSummary) {
    // Construct background universe U.
    let universe: FxHashSet<&str> = match cfg.universe_mode {
        UniverseMode::Annotated => de_sets
            .tested
            .iter()
            .filter(|g| db.annotated_genes.contains(g.as_str()))
            .map(|g| g.as_str())
            .collect(),
        UniverseMode::Tested => de_sets.tested.iter().map(|g| g.as_str()).collect(),
    };
    let big_n = universe.len();

    let up_u: FxHashSet<&str> = de_sets
        .up
        .iter()
        .map(|s| s.as_str())
        .filter(|g| universe.contains(g))
        .collect();
    let down_u: FxHashSet<&str> = de_sets
        .down
        .iter()
        .map(|s| s.as_str())
        .filter(|g| universe.contains(g))
        .collect();

    // Filter each term's gene list to the universe and apply size bounds.
    let mut eligible_terms: Vec<(&str, Vec<&str>)> = Vec::with_capacity(db.term_to_genes.len());
    for (tid, genes) in &db.term_to_genes {
        let in_u: Vec<&str> = genes
            .iter()
            .map(|g| g.as_str())
            .filter(|g| universe.contains(g))
            .collect();
        let big_k = in_u.len();
        if big_k >= cfg.min_term_size && big_k <= cfg.max_term_size {
            eligible_terms.push((tid.as_str(), in_u));
        }
    }
    eligible_terms.sort_unstable_by(|a, b| a.0.cmp(b.0));

    let mut all_records = Vec::new();
    let mut n_up_rows = 0usize;
    let mut n_down_rows = 0usize;
    let mut n_up_sig = 0usize;
    let mut n_down_sig = 0usize;

    for (dir_label, de_set) in [("UP", &up_u), ("DOWN", &down_u)] {
        let n_de = de_set.len();
        if n_de == 0 || big_n == 0 || eligible_terms.is_empty() {
            continue;
        }

        // Evaluate all eligible terms in this direction for unbiased BH denominator.
        let mut raw_pvals: Vec<Option<f64>> = Vec::with_capacity(eligible_terms.len());
        let mut candidates: Vec<(usize, &str, usize, usize, f64, f64, f64, Vec<String>)> =
            Vec::new();

        for (idx, (tid, term_genes)) in eligible_terms.iter().enumerate() {
            let big_k = term_genes.len();
            let mut hit_genes = Vec::new();
            for &g in term_genes {
                if de_set.contains(g) {
                    hit_genes.push(g.to_string());
                }
            }
            let k = hit_genes.len();
            let pval = if k == 0 {
                1.0
            } else {
                fisher_exact_greater(k, n_de, big_k, big_n)
            };
            raw_pvals.push(Some(pval));

            if k >= cfg.min_overlap {
                let expected = (n_de as f64) * (big_k as f64) / (big_n as f64);
                let fold = if expected > 0.0 {
                    (k as f64) / expected
                } else {
                    0.0
                };
                // 2x2 contingency table: a=k, b=K-k, c=n-k, d=N-K-n+k.
                let a = k as f64;
                let b = (big_k - k) as f64;
                let c = (n_de - k) as f64;
                let d = (big_n + k).saturating_sub(big_k + n_de) as f64;
                let odds = if b > 0.0 && c > 0.0 {
                    (a * d) / (b * c)
                } else {
                    ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
                };
                candidates.push((idx, *tid, big_k, k, expected, fold, odds, hit_genes));
            }
        }

        let padjs = bh_adjust(&raw_pvals);
        let mut dir_records = Vec::with_capacity(candidates.len());
        for (idx, tid, big_k, k, expected, fold, odds, hit_genes) in candidates {
            let pval = raw_pvals[idx].unwrap_or(1.0);
            let padj = padjs[idx].unwrap_or(1.0);
            let tname = db
                .term_names
                .get(tid)
                .cloned()
                .unwrap_or_else(|| tid.to_string());
            if padj <= cfg.enrich_alpha {
                if dir_label == "UP" {
                    n_up_sig += 1;
                } else {
                    n_down_sig += 1;
                }
            }
            dir_records.push(EnrichRecord {
                direction: dir_label,
                term_id: tid.to_string(),
                term_name: tname,
                term_size: big_k,
                de_size: n_de,
                universe_size: big_n,
                overlap: k,
                expected,
                fold_enrichment: fold,
                odds_ratio: odds,
                pvalue: pval,
                padj,
                genes: hit_genes,
            });
        }

        dir_records.sort_unstable_by(|a, b| {
            a.pvalue
                .total_cmp(&b.pvalue)
                .then_with(|| b.fold_enrichment.total_cmp(&a.fold_enrichment))
                .then_with(|| a.term_id.cmp(&b.term_id))
        });

        if dir_label == "UP" {
            n_up_rows = dir_records.len();
        } else {
            n_down_rows = dir_records.len();
        }
        all_records.extend(dir_records);
    }

    let summary = EnrichSummary {
        universe_size: big_n,
        up_in_universe: up_u.len(),
        down_in_universe: down_u.len(),
        n_terms_eligible: eligible_terms.len(),
        n_up_tested_rows: n_up_rows,
        n_down_tested_rows: n_down_rows,
        n_up_sig,
        n_down_sig,
    };

    (all_records, summary)
}

/// Writes `enrichment.tsv`.
pub fn write_enrichment_results(path: &str, records: &[EnrichRecord]) -> Result<(), String> {
    let mut out = open_writer(path)?;
    out.write_all(
        b"direction\tterm_id\tterm_name\tterm_size\tde_size\tuniverse_size\toverlap\texpected\tfold_enrichment\todds_ratio\tpvalue\tpadj\tgenes\n",
    )
    .map_err(|e| format!("Write error in {path}: {e}"))?;

    let mut buf = String::with_capacity(512);
    for r in records {
        buf.clear();
        let _ = write!(
            buf,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.6e}\t{:.6e}\t",
            r.direction,
            r.term_id,
            r.term_name,
            r.term_size,
            r.de_size,
            r.universe_size,
            r.overlap,
            r.expected,
            r.fold_enrichment,
            r.odds_ratio,
            r.pvalue,
            r.padj,
        );
        for (i, g) in r.genes.iter().enumerate() {
            if i > 0 {
                buf.push(',');
            }
            buf.push_str(g);
        }
        buf.push('\n');
        out.write_all(buf.as_bytes())
            .map_err(|e| format!("Write error in {path}: {e}"))?;
    }
    out.flush()
        .map_err(|e| format!("Flush error in {path}: {e}"))?;
    Ok(())
}

/// Writes optional JSON summary for `enrich`.
pub fn write_enrich_summary(
    path: &str,
    cfg: &EnrichConfig,
    summary: &EnrichSummary,
    elapsed_s: f64,
) -> Result<(), String> {
    let mut out = open_writer(path)?;
    let mut s = String::with_capacity(512);
    s.push_str("{\n");
    let _ = writeln!(s, "  \"tool\": \"diffexpr-rs\",");
    let _ = writeln!(s, "  \"subcommand\": \"enrich\",");
    let _ = writeln!(s, "  \"universe_mode\": {},", json_escape(cfg.universe_mode.as_str()));
    let _ = writeln!(s, "  \"universe_size\": {},", summary.universe_size);
    let _ = writeln!(s, "  \"up_in_universe\": {},", summary.up_in_universe);
    let _ = writeln!(s, "  \"down_in_universe\": {},", summary.down_in_universe);
    let _ = writeln!(s, "  \"n_terms_eligible\": {},", summary.n_terms_eligible);
    let _ = writeln!(s, "  \"n_up_rows\": {},", summary.n_up_tested_rows);
    let _ = writeln!(s, "  \"n_down_rows\": {},", summary.n_down_tested_rows);
    let _ = writeln!(s, "  \"n_up_sig\": {},", summary.n_up_sig);
    let _ = writeln!(s, "  \"n_down_sig\": {},", summary.n_down_sig);
    let _ = writeln!(s, "  \"enrich_alpha\": {},", json_f64(cfg.enrich_alpha));
    let _ = writeln!(s, "  \"min_term_size\": {},", cfg.min_term_size);
    let _ = writeln!(s, "  \"wall_s\": {:.6}", elapsed_s);
    s.push_str("}\n");

    out.write_all(s.as_bytes())
        .map_err(|e| format!("Write error in {path}: {e}"))?;
    out.flush()
        .map_err(|e| format!("Flush error in {path}: {e}"))?;
    Ok(())
}

/// End-to-end runner for the `enrich` subcommand.
pub fn run_enrich(cfg: &EnrichConfig) -> Result<EnrichSummary, String> {
    let t0 = std::time::Instant::now();
    let de_sets = parse_de_results(&cfg.de_path, cfg.alpha_override, cfg.lfc_override)?;
    let mut db = parse_terms(
        &cfg.terms_path,
        cfg.gene_col.as_deref(),
        cfg.term_col.as_deref(),
        cfg.name_col.as_deref(),
    )?;
    if let Some(ref names_path) = cfg.term_names_path {
        let extra_names = parse_term_names(names_path)?;
        for (k, v) in extra_names {
            db.term_names.insert(k, v);
        }
    }

    let (records, summary) = run_enrich_core(&de_sets, &db, cfg);
    write_enrichment_results(&cfg.output_path, &records)?;

    let elapsed_s = t0.elapsed().as_secs_f64();
    if let Some(ref spath) = cfg.summary_path {
        write_enrich_summary(spath, cfg, &summary, elapsed_s)?;
    }

    eprintln!(
        "[INFO] diffexpr-rs enrich finished in {:.3}s: universe={}, UP={} ({} sig terms), DOWN={} ({} sig terms), eligible_terms={}",
        elapsed_s,
        summary.universe_size,
        summary.up_in_universe,
        summary.n_up_sig,
        summary.down_in_universe,
        summary.n_down_sig,
        summary.n_terms_eligible,
    );

    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_enrich_exact_overrepresentation_up_and_down() {
        // Universe of 200 genes across 10 pathways (20 genes each).
        // Pathway P0 has 15/20 genes UP; Pathway P1 has 14/20 genes DOWN; P2..P9 have 0-1 random hits.
        let mut tested = fx_hashset_with_capacity(200);
        let mut up = fx_hashset_with_capacity(20);
        let mut down = fx_hashset_with_capacity(20);
        let mut term_to_genes: FxHashMap<String, Vec<String>> = fx_hashmap_with_capacity(10);
        let mut term_names: FxHashMap<String, String> = fx_hashmap_with_capacity(10);
        let mut annotated_genes = fx_hashset_with_capacity(200);

        for p in 0..10 {
            let tid = format!("map000{p}");
            term_names.insert(tid.clone(), format!("Pathway_{p}"));
            let mut gvec = Vec::new();
            for j in 0..20 {
                let gid = format!("g_{p}_{j}");
                tested.insert(gid.clone());
                annotated_genes.insert(gid.clone());
                gvec.push(gid.clone());
                if p == 0 && j < 15 {
                    up.insert(gid);
                } else if p == 1 && j < 14 {
                    down.insert(gid);
                } else if p >= 2 && j == 0 && p < 4 {
                    up.insert(gid);
                }
            }
            term_to_genes.insert(tid, gvec);
        }

        let de_sets = DeGeneSets { tested, up, down };
        let db = TermDatabase {
            term_to_genes,
            term_names,
            annotated_genes,
        };
        let cfg = EnrichConfig {
            de_path: String::new(),
            terms_path: String::new(),
            term_names_path: None,
            output_path: String::new(),
            summary_path: None,
            gene_col: None,
            term_col: None,
            name_col: None,
            alpha_override: None,
            lfc_override: None,
            enrich_alpha: 0.05,
            min_term_size: 2,
            max_term_size: 50000,
            min_overlap: 1,
            universe_mode: UniverseMode::Annotated,
            threads: 2,
        };

        let (records, summary) = run_enrich_core(&de_sets, &db, &cfg);
        assert_eq!(summary.universe_size, 200);
        assert_eq!(summary.n_up_sig, 1);
        assert_eq!(summary.n_down_sig, 1);

        let top_up = records.iter().find(|r| r.direction == "UP").unwrap();
        assert_eq!(top_up.term_id, "map0000");
        assert_eq!(top_up.overlap, 15);
        assert!(top_up.fold_enrichment > 8.0);
        assert!(top_up.padj < 1e-10);

        let top_down = records.iter().find(|r| r.direction == "DOWN").unwrap();
        assert_eq!(top_down.term_id, "map0001");
        assert_eq!(top_down.overlap, 14);
        assert!(top_down.fold_enrichment > 9.0);
        assert!(top_down.padj < 1e-10);
    }

    #[test]
    fn test_parse_keggpath_rs_unified_and_danaseq_schemas() {
        let dir = std::env::temp_dir().join("diffexpr_rs_test_enrich_schemas");
        let _ = std::fs::create_dir_all(&dir);

        // Unified schema from `keggpath-rs merge`.
        let unified_path = dir.join("merged_unified.tsv.gz");
        {
            let mut w = open_writer(&unified_path).unwrap();
            w.write_all(
                b"gene_id\tcontig_id\tko_ids\tcog\tpfam\tcazy\tec\tproduct\tsource\n\
                  g1\tc1\tK00001,K00002\tC\tPF001\t-\t1.1.1.1\tADH\tbakta\n\
                  g2\tc1\tK00001\tC\tPF001\t-\t1.1.1.1\tADH\tbakta\n\
                  g3\tc2\t-\tJ\tPF002\t-\t-\tRibosome\tbakta\n",
            )
            .unwrap();
            w.flush().unwrap();
        }
        let db_u = parse_terms(unified_path.to_str().unwrap(), None, None, None).unwrap();
        assert_eq!(db_u.term_to_genes.get("K00001").unwrap().len(), 2);
        assert_eq!(db_u.term_to_genes.get("K00002").unwrap().len(), 1);
        assert_eq!(db_u.annotated_genes.len(), 2);

        // Danaseq schema from `keggpath-rs merge --schema danaseq`.
        let danaseq_path = dir.join("merged_danaseq.tsv");
        {
            let mut w = open_writer(&danaseq_path).unwrap();
            w.write_all(
                b"protein_id\tcontig_id\tKO\tCOG_category\tGOs\tEC\tKEGG_Pathway\tPFAMs\tCAZy\tdescription\n\
                  p1\tc1\tK00001\tC\tGO:0001\t1.1.1.1\tko00010,ko00020\tPF001\t-\tdesc1\n\
                  p2\tc1\tK00002\tC\tGO:0001\t1.1.1.2\tko00010\tPF001\t-\tdesc2\n",
            )
            .unwrap();
            w.flush().unwrap();
        }
        let db_d = parse_terms(danaseq_path.to_str().unwrap(), None, None, None).unwrap();
        assert_eq!(db_d.term_to_genes.get("ko00010").unwrap().len(), 2);
        assert_eq!(db_d.term_to_genes.get("ko00020").unwrap().len(), 1);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
