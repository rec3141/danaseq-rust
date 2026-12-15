//! `rna-viz`: summarizes `featureCounts` / `featcount-rs` count + TPM matrices,
//! sample metadata, and optional Bakta/KEGG/MAG/rRNA tables into JSON bundles
//! for `danaSeq`'s RNA web viewer (`illumina_rna/modules/summarize.nf`).

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::io::{open_reader, trim_line_end, validate_non_aliasing_outputs, write_json_file};
use crate::json::JsonBuf;

const RRNA_RANKS: [&str; 6] = ["domain", "phylum", "class", "order", "family", "genus"];

#[derive(Clone, Debug)]
pub struct RnaVizConfig {
    pub counts: PathBuf,
    pub tpm: Option<PathBuf>,
    pub output_dir: PathBuf,
    pub ref_name: String,
    pub title: String,
    pub mag_url: Option<String>,
    pub metadata: Option<PathBuf>,
    pub annotation: Option<PathBuf>,
    pub kegg: Option<PathBuf>,
    pub ko_names: Option<PathBuf>,
    pub bins: Option<PathBuf>,
    pub checkm2: Option<PathBuf>,
    pub gtdbtk: Option<PathBuf>,
    pub rrna_tax_dir: Option<PathBuf>,
    pub top_genes: usize,
    pub top_functions: usize,
    pub top_taxa: usize,
    pub gzip: bool,
    pub _threads: usize,
}

pub fn print_rna_viz_help() {
    eprintln!(
        "Usage: vizprep-rs rna-viz --counts <TSV> --output <DIR> [OPTIONS]\n\
         \n\
         Summarizes featureCounts / featcount-rs count + TPM matrices, sample metadata,\n\
         and optional Bakta/KEGG/bins/rRNA tables into danaSeq RNA viewer JSONs:\n\
           expression_summary.json, index.json, samples.json, bins.json,\n\
           top_genes.json, functions.json (+ optional metadata.json, taxonomy.json)\n\
         \n\
         Options:\n\
           -c, --counts <FILE>         featureCounts / featcount-rs counts TSV (plain or .gz)\n\
               --tpm <FILE>            Optional precomputed TPM matrix TSV\n\
           -o, --output <DIR>          Output directory (required)\n\
               --ref <NAME>            Reference assembly name [assembly]\n\
               --title <STR>           Dashboard title\n\
               --mag-url <URL>         Optional MAG viewer URL\n\
               --metadata <FILE>       Optional sample metadata TSV/CSV\n\
               --annotation <FILE>     Optional Bakta/Prokka annotation.tsv or genes.tsv.gz\n\
               --kegg <FILE>           Optional merged_annotations.tsv or KOfamScan TSV\n\
               --ko-names <FILE>       Optional KO<TAB>definition TSV\n\
               --bins <FILE>           Optional contig2bin TSV for per-MAG expression rollups\n\
               --checkm2 <FILE>        Optional CheckM2 quality_report.tsv\n\
               --gtdbtk <FILE>         Optional GTDB-Tk taxonomy TSV\n\
               --rrna-tax-dir <DIR>    Optional directory of *.rrna_taxonomy.tsv files\n\
               --top-genes <N>         Top expressed genes to emit [200]\n\
               --top-functions <N>     Top KO/COG/CAZy functions to emit [100]\n\
               --top-taxa <N>          Top rRNA taxa per rank [30]\n\
               --gzip                  Also write .json.gz sidecars\n\
           -t, --threads <N>           Worker threads [2]\n\
           -h, --help                  Show this help"
    );
}

pub fn parse_rna_viz_args(args: &[String]) -> Result<RnaVizConfig, String> {
    let mut counts: Option<PathBuf> = None;
    let mut tpm: Option<PathBuf> = None;
    let mut output_dir: Option<PathBuf> = None;
    let mut ref_name = "assembly".to_string();
    let mut title = String::new();
    let mut mag_url: Option<String> = None;
    let mut metadata: Option<PathBuf> = None;
    let mut annotation: Option<PathBuf> = None;
    let mut kegg: Option<PathBuf> = None;
    let mut ko_names: Option<PathBuf> = None;
    let mut bins: Option<PathBuf> = None;
    let mut checkm2: Option<PathBuf> = None;
    let mut gtdbtk: Option<PathBuf> = None;
    let mut rrna_tax_dir: Option<PathBuf> = None;
    let mut top_genes: usize = 200;
    let mut top_functions: usize = 100;
    let mut top_taxa: usize = 30;
    let mut gzip = false;
    let mut threads: usize = 2;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_rna_viz_help();
                std::process::exit(0);
            }
            "-c" | "--counts" => {
                i += 1;
                counts = Some(PathBuf::from(req_arg(args, i, "--counts")?));
            }
            "--tpm" => {
                i += 1;
                tpm = Some(PathBuf::from(req_arg(args, i, "--tpm")?));
            }
            "-o" | "--output" => {
                i += 1;
                output_dir = Some(PathBuf::from(req_arg(args, i, "--output")?));
            }
            "--ref" => {
                i += 1;
                ref_name = req_arg(args, i, "--ref")?.to_string();
            }
            "--title" => {
                i += 1;
                title = req_arg(args, i, "--title")?.to_string();
            }
            "--mag-url" => {
                i += 1;
                mag_url = Some(req_arg(args, i, "--mag-url")?.to_string());
            }
            "--metadata" => {
                i += 1;
                metadata = Some(PathBuf::from(req_arg(args, i, "--metadata")?));
            }
            "--annotation" => {
                i += 1;
                annotation = Some(PathBuf::from(req_arg(args, i, "--annotation")?));
            }
            "--kegg" => {
                i += 1;
                kegg = Some(PathBuf::from(req_arg(args, i, "--kegg")?));
            }
            "--ko-names" => {
                i += 1;
                ko_names = Some(PathBuf::from(req_arg(args, i, "--ko-names")?));
            }
            "--bins" => {
                i += 1;
                bins = Some(PathBuf::from(req_arg(args, i, "--bins")?));
            }
            "--checkm2" => {
                i += 1;
                checkm2 = Some(PathBuf::from(req_arg(args, i, "--checkm2")?));
            }
            "--gtdbtk" => {
                i += 1;
                gtdbtk = Some(PathBuf::from(req_arg(args, i, "--gtdbtk")?));
            }
            "--rrna-tax-dir" => {
                i += 1;
                rrna_tax_dir = Some(PathBuf::from(req_arg(args, i, "--rrna-tax-dir")?));
            }
            "--top-genes" => {
                i += 1;
                top_genes = req_arg(args, i, "--top-genes")?
                    .parse()
                    .map_err(|_| "invalid --top-genes".to_string())?;
            }
            "--top-functions" => {
                i += 1;
                top_functions = req_arg(args, i, "--top-functions")?
                    .parse()
                    .map_err(|_| "invalid --top-functions".to_string())?;
            }
            "--top-taxa" => {
                i += 1;
                top_taxa = req_arg(args, i, "--top-taxa")?
                    .parse()
                    .map_err(|_| "invalid --top-taxa".to_string())?;
            }
            "--gzip" => gzip = true,
            "-t" | "--threads" => {
                i += 1;
                threads = req_arg(args, i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            other => return Err(format!("unknown rna-viz option: {other}")),
        }
        i += 1;
    }

    if title.is_empty() {
        title = ref_name.clone();
    }

    Ok(RnaVizConfig {
        counts: counts.ok_or_else(|| "--counts is required".to_string())?,
        tpm,
        output_dir: output_dir.ok_or_else(|| "--output is required".to_string())?,
        ref_name,
        title,
        mag_url,
        metadata,
        annotation,
        kegg,
        ko_names,
        bins,
        checkm2,
        gtdbtk,
        rrna_tax_dir,
        top_genes,
        top_functions,
        top_taxa,
        gzip,
        _threads: threads,
    })
}

fn req_arg<'a>(args: &'a [String], idx: usize, flag: &str) -> Result<&'a str, String> {
    args.get(idx)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("missing value for {flag}"))
}

#[derive(Clone, Debug)]
pub struct GeneRow {
    pub id: String,
    pub contig: String,
    pub length: u64,
    pub gtype: String,
    pub gene: String,
    pub product: String,
    pub ko: Option<String>,
    pub cog: Option<String>,
    pub cazy: Option<String>,
    pub counts: Vec<f64>,
    pub tpm: Vec<f64>,
}

/// Computes CDS-normalized TPM in place and returns per-sample CDS RPK sums.
///
/// Mirrors `illumina_rna/bin/summarize_expression.py`: the per-million
/// denominator sums RPK over CDS rows so rRNA/tRNA features are placed on the
/// same scale without diluting CDS TPM.
pub fn compute_cds_tpm(genes: &mut [GeneRow], n_samples: usize) -> Vec<f64> {
    let any_cds = genes.iter().any(|g| g.gtype.eq_ignore_ascii_case("cds"));
    let mut rpk_sum = vec![0.0f64; n_samples];

    for g in genes.iter_mut() {
        let kb = (g.length.max(1) as f64) / 1000.0;
        let is_norm = !any_cds || g.gtype.eq_ignore_ascii_case("cds");
        g.tpm.resize(n_samples, 0.0);
        for s in 0..n_samples {
            let rpk = g.counts[s] / kb;
            g.tpm[s] = rpk;
            if is_norm {
                rpk_sum[s] += rpk;
            }
        }
    }

    for g in genes.iter_mut() {
        for s in 0..n_samples {
            if rpk_sum[s] > 0.0 {
                g.tpm[s] = (g.tpm[s] / rpk_sum[s]) * 1_000_000.0;
            } else {
                g.tpm[s] = 0.0;
            }
        }
    }
    rpk_sum
}

/// Rolls up CDS gene counts and TPM into per-bin totals plus an `"unbinned"` row.
pub fn rollup_bins(
    genes: &[GeneRow],
    contig_to_bin: &HashMap<String, String>,
    n_samples: usize,
) -> (BTreeMap<String, (u64, Vec<f64>, Vec<f64>)>, Vec<f64>, Vec<f64>) {
    let any_cds = genes.iter().any(|g| g.gtype.eq_ignore_ascii_case("cds"));
    let mut per_bin: BTreeMap<String, (u64, Vec<f64>, Vec<f64>)> = BTreeMap::new();
    let mut unb_counts = vec![0.0f64; n_samples];
    let mut unb_tpm = vec![0.0f64; n_samples];

    for g in genes {
        let is_cds = !any_cds || g.gtype.eq_ignore_ascii_case("cds");
        if !is_cds {
            continue;
        }
        if let Some(bname) = contig_to_bin.get(&g.contig) {
            let entry = per_bin
                .entry(bname.clone())
                .or_insert_with(|| (0, vec![0.0; n_samples], vec![0.0; n_samples]));
            entry.0 += 1;
            for s in 0..n_samples {
                entry.1[s] += g.counts[s];
                entry.2[s] += g.tpm[s];
            }
        } else {
            for s in 0..n_samples {
                unb_counts[s] += g.counts[s];
                unb_tpm[s] += g.tpm[s];
            }
        }
    }
    (per_bin, unb_counts, unb_tpm)
}

fn load_counts_matrix(path: &Path) -> Result<(Vec<String>, Vec<GeneRow>), String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    let mut header_cols: Vec<String> = Vec::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        header_cols = line.split('\t').map(|s| s.to_string()).collect();
        line.clear();
        break;
    }
    if header_cols.len() < 2 {
        return Err(format!("counts matrix {} has fewer than 2 columns", path.display()));
    }

    // Detect standard 6-column featureCounts / featcount-rs header vs 2+ col matrix.
    let is_fc = header_cols.len() >= 7
        && header_cols[0].eq_ignore_ascii_case("geneid")
        && header_cols[1].eq_ignore_ascii_case("chr")
        && header_cols[5].eq_ignore_ascii_case("length");
    let sample_start = if is_fc { 6 } else { 1 };
    let samples: Vec<String> = header_cols[sample_start..]
        .iter()
        .map(|s| clean_sample_col(s))
        .collect();
    let n_samples = samples.len();

    let mut genes = Vec::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < sample_start + n_samples {
            line.clear();
            continue;
        }
        let id = cols[0].to_string();
        let contig = if is_fc {
            cols[1].split(';').next().unwrap_or(cols[1]).to_string()
        } else {
            String::new()
        };
        let length = if is_fc {
            cols[5].parse::<u64>().unwrap_or(1)
        } else {
            1000
        };
        let mut counts = Vec::with_capacity(n_samples);
        for j in 0..n_samples {
            let v = cols[sample_start + j].parse::<f64>().unwrap_or(0.0);
            counts.push(v);
        }
        genes.push(GeneRow {
            id,
            contig,
            length,
            gtype: "cds".to_string(),
            gene: String::new(),
            product: String::new(),
            ko: None,
            cog: None,
            cazy: None,
            counts,
            tpm: Vec::new(),
        });
        line.clear();
    }

    Ok((samples, genes))
}

fn clean_sample_col(raw: &str) -> String {
    let base = Path::new(raw)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(raw);
    base.strip_suffix(".sorted.bam")
        .or_else(|| base.strip_suffix(".bam"))
        .or_else(|| base.strip_suffix(".sorted"))
        .unwrap_or(base)
        .to_string()
}

fn apply_precomputed_tpm(path: &Path, samples: &[String], genes: &mut [GeneRow]) -> Result<(), String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    let mut header: Vec<String> = Vec::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        header = line.split('\t').map(|s| s.to_string()).collect();
        line.clear();
        break;
    }
    if header.len() < 2 {
        return Err(format!("TPM matrix {} is empty", path.display()));
    }
    let sample_idx: HashMap<String, usize> = samples
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), i))
        .collect();
    let col_map: Vec<Option<usize>> = header[1..]
        .iter()
        .map(|h| {
            let c = clean_sample_col(h);
            sample_idx.get(&c).or_else(|| sample_idx.get(h)).copied()
        })
        .collect();
    let gene_idx: HashMap<String, usize> = genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.id.clone(), i))
        .collect();
    for g in genes.iter_mut() {
        g.tpm.resize(samples.len(), 0.0);
    }

    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if let Some(&gi) = cols.first().and_then(|gid| gene_idx.get(*gid)) {
            for (ci, &si_opt) in col_map.iter().enumerate() {
                if let (Some(si), Some(&val_s)) = (si_opt, cols.get(ci + 1)) {
                    if let Ok(v) = val_s.parse::<f64>() {
                        genes[gi].tpm[si] = v;
                    }
                }
            }
        }
        line.clear();
    }
    Ok(())
}

fn apply_annotations(path: &Path, genes: &mut [GeneRow]) -> Result<(), String> {
    let gene_idx: HashMap<String, usize> = genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.id.clone(), i))
        .collect();
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    let mut header_mode: Option<(usize, Option<usize>, Option<usize>, Option<usize>, Option<usize>, Option<usize>, Option<usize>)> = None;

    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if header_mode.is_none() {
            if cols.iter().any(|&c| c == "gene_id" || c == "locus_tag") {
                let find = |names: &[&str]| {
                    cols.iter().position(|&c| names.contains(&c))
                };
                let i_id = find(&["gene_id", "locus_tag"]).unwrap_or(0);
                let i_ctg = find(&["contig", "Sequence Id"]);
                let i_type = find(&["type", "Type"]);
                let i_gene = find(&["gene", "Gene"]);
                let i_prod = find(&["product", "Product"]);
                let i_dbx = find(&["dbxref", "dbxrefs", "DbXrefs"]);
                let i_len = find(&["length"]);
                header_mode = Some((i_id, i_ctg, i_type, i_gene, i_prod, i_dbx, i_len));
                line.clear();
                continue;
            } else {
                // Headerless Bakta/Prokka 9-column format:
                // contig(0), type(1), start(2), stop(3), strand(4), locus_tag(5), gene(6), product(7), dbxrefs(8)
                header_mode = Some((5, Some(0), Some(1), Some(6), Some(7), Some(8), None));
            }
        }
        if let Some((i_id, i_ctg, i_type, i_gene, i_prod, i_dbx, i_len)) = header_mode {
            if let Some(&gid) = cols.get(i_id) {
                if let Some(&gi) = gene_idx.get(gid) {
                    let g = &mut genes[gi];
                    if g.contig.is_empty() {
                        if let Some(c) = i_ctg.and_then(|j| cols.get(j)) {
                            g.contig = (*c).to_string();
                        }
                    }
                    if let Some(t) = i_type.and_then(|j| cols.get(j)) {
                        if !t.is_empty() {
                            g.gtype = t.to_ascii_lowercase();
                        }
                    }
                    if let Some(gn) = i_gene.and_then(|j| cols.get(j)) {
                        g.gene = (*gn).to_string();
                    }
                    if let Some(pr) = i_prod.and_then(|j| cols.get(j)) {
                        g.product = (*pr).to_string();
                    }
                    if let Some(ls) = i_len.and_then(|j| cols.get(j)) {
                        if let Ok(lv) = ls.parse::<u64>() {
                            if lv > 0 {
                                g.length = lv;
                            }
                        }
                    }
                    if let Some(dbx) = i_dbx.and_then(|j| cols.get(j)) {
                        for tok in dbx.split(',') {
                            let tok = tok.trim();
                            if g.ko.is_none() {
                                if let Some(k) = tok.strip_prefix("KEGG:") {
                                    if !k.is_empty() {
                                        g.ko = Some(k.to_string());
                                    }
                                }
                            }
                            if g.cog.is_none() {
                                if let Some(c) = tok.strip_prefix("COG:") {
                                    if !c.is_empty() {
                                        g.cog = Some(c.to_string());
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        line.clear();
    }
    Ok(())
}

fn apply_kegg_annotations(
    path: &Path,
    genes: &mut [GeneRow],
    ko_names: &mut HashMap<String, String>,
) -> Result<(), String> {
    let gene_idx: HashMap<String, usize> = genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.id.clone(), i))
        .collect();
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    let mut first_data: Option<Vec<String>> = None;
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        first_data = Some(line.split('\t').map(|s| s.to_string()).collect());
        line.clear();
        break;
    }
    let Some(hdr) = first_data else {
        return Ok(());
    };

    if hdr.iter().any(|c| c == "protein_id" || c == "gene_id") {
        let i_id = hdr
            .iter()
            .position(|c| c == "protein_id" || c == "gene_id")
            .unwrap_or(0);
        let i_ko = hdr.iter().position(|c| c == "KO");
        let i_cog = hdr.iter().position(|c| c == "COG_category");
        let i_cazy = hdr.iter().position(|c| c == "CAZy");
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            if line.is_empty() {
                line.clear();
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            if let Some(&gi) = cols.get(i_id).and_then(|id| gene_idx.get(*id)) {
                let g = &mut genes[gi];
                if let Some(raw) = i_ko.and_then(|j| cols.get(j)) {
                    let first = raw.split(|c| c == ',' || c == ';').next().unwrap_or("").trim();
                    let cleaned = first.strip_prefix("ko:").unwrap_or(first);
                    if !cleaned.is_empty() && cleaned != "-" && cleaned != "nan" {
                        g.ko = Some(cleaned.to_string());
                    }
                }
                if let Some(raw) = i_cog.and_then(|j| cols.get(j)) {
                    let first = raw.split(|c| c == ',' || c == ';').next().unwrap_or("").trim();
                    if let Some(ch) = first.chars().next() {
                        if ch.is_ascii_alphabetic() {
                            g.cog = Some(ch.to_string());
                        }
                    }
                }
                if let Some(raw) = i_cazy.and_then(|j| cols.get(j)) {
                    if let Some(fam) = extract_cazy_family(raw) {
                        g.cazy = Some(fam);
                    }
                }
            }
            line.clear();
        }
    } else {
        // KOfamScan detail TSV: star, gene_name, KO, thrshld, score, E-value, definition
        let process_kofam = |cols: &[&str], genes: &mut [GeneRow], ko_names: &mut HashMap<String, String>| {
            if cols.len() >= 3 && cols[2].starts_with('K') {
                let ko = cols[2].trim();
                if let Some(&gi) = gene_idx.get(cols[1].trim()) {
                    if genes[gi].ko.is_none() {
                        genes[gi].ko = Some(ko.to_string());
                    }
                }
                if cols.len() >= 7 {
                    let def = cols[6].trim().trim_matches('"');
                    if !def.is_empty() {
                        ko_names.entry(ko.to_string()).or_insert_with(|| def.to_string());
                    }
                }
            }
        };
        let hdr_refs: Vec<&str> = hdr.iter().map(|s| s.as_str()).collect();
        process_kofam(&hdr_refs, genes, ko_names);
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            if !line.is_empty() && !line.starts_with('#') {
                let cols: Vec<&str> = line.split('\t').collect();
                process_kofam(&cols, genes, ko_names);
            }
            line.clear();
        }
    }
    Ok(())
}

fn extract_cazy_family(raw: &str) -> Option<String> {
    for tok in raw.split(|c: char| !c.is_ascii_alphanumeric()) {
        for pref in ["GH", "GT", "PL", "CE", "AA", "CBM"] {
            if let Some(rest) = tok.strip_prefix(pref) {
                if !rest.is_empty() && rest != "0" && rest.bytes().all(|b| b.is_ascii_digit()) {
                    return Some(tok.to_string());
                }
            }
        }
    }
    None
}

fn load_ko_names(path: &Path, ko_names: &mut HashMap<String, String>) -> Result<(), String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if let Some((k, d)) = line.split_once('\t') {
            if !k.is_empty() && !d.is_empty() {
                ko_names.insert(k.trim().to_string(), d.trim().to_string());
            }
        }
        line.clear();
    }
    Ok(())
}

fn loose_sample_key(s: &str) -> String {
    let mut x = s.trim().to_ascii_lowercase();
    for suf in [".fastq.gz", ".fq.gz", ".fastq", ".fq"] {
        if let Some(stripped) = x.strip_suffix(suf) {
            x = stripped.to_string();
            break;
        }
    }
    for suf in ["_r1", "_r2", ".r1", ".r2", "-r1", "-r2", "_1", "_2", ".1", ".2", "-1", "-2"] {
        if let Some(stripped) = x.strip_suffix(suf) {
            x = stripped.to_string();
            break;
        }
    }
    x
}

fn load_metadata(
    path: &Path,
    samples: &[String],
) -> Result<BTreeMap<String, BTreeMap<String, String>>, String> {
    let mut rdr = open_reader(path)?;
    let mut text = String::new();
    rdr.read_to_string(&mut text).map_err(|e| e.to_string())?;
    let text = text.strip_prefix('\u{feff}').unwrap_or(&text);
    let lines: Vec<&str> = text
        .lines()
        .map(|l| l.trim_end_matches('\r'))
        .filter(|l| !l.trim().is_empty())
        .collect();
    if lines.len() < 2 {
        return Ok(BTreeMap::new());
    }
    let delim = if lines[0].contains('\t') { '\t' } else { ',' };
    let header: Vec<String> = lines[0]
        .split(delim)
        .map(|s| s.trim().trim_matches('"').to_string())
        .collect();
    let id_names = [
        "sample",
        "sample_id",
        "sample_name",
        "samp_name",
        "sampleid",
        "name",
        "id",
        "library",
        "library_id",
    ];
    let idc = header
        .iter()
        .position(|h| {
            let norm = h.to_ascii_lowercase().replace(' ', "_");
            id_names.contains(&norm.as_str())
        })
        .unwrap_or(0);

    let exact: HashSet<&str> = samples.iter().map(|s| s.as_str()).collect();
    let by_loose: HashMap<String, &str> = samples
        .iter()
        .map(|s| (loose_sample_key(s), s.as_str()))
        .collect();

    let mut out: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
    for row_line in &lines[1..] {
        let cols: Vec<&str> = row_line
            .split(delim)
            .map(|s| s.trim().trim_matches('"'))
            .collect();
        let Some(&sid) = cols.get(idc) else { continue };
        if sid.is_empty() {
            continue;
        }
        let matched = if exact.contains(sid) {
            Some(sid)
        } else {
            by_loose.get(&loose_sample_key(sid)).copied()
        };
        let Some(sname) = matched else { continue };
        let entry = out.entry(sname.to_string()).or_default();
        for (j, col_name) in header.iter().enumerate() {
            if j == idc || col_name.is_empty() {
                continue;
            }
            if let Some(&val) = cols.get(j) {
                if !val.is_empty() {
                    entry.entry(col_name.clone()).or_insert_with(|| val.to_string());
                }
            }
        }
    }
    Ok(out)
}

fn load_simple_contig2bin(path: &Path) -> Result<HashMap<String, String>, String> {
    let mut rdr = open_reader(path)?;
    let mut map = HashMap::new();
    let mut line = String::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        if let Some((c, b)) = line.split_once('\t') {
            let ct = c.trim();
            let bt = b.split('\t').next().unwrap_or("").trim();
            if !matches!(ct, "contig" | "contig_id" | "scaffold") && !ct.is_empty() && !bt.is_empty() {
                map.entry(ct.to_string()).or_insert_with(|| bt.to_string());
            }
        }
        line.clear();
    }
    Ok(map)
}

fn load_checkm2_basic(path: &Path) -> Result<HashMap<String, (f64, f64)>, String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
        return Ok(HashMap::new());
    }
    trim_line_end(&mut line);
    let cols: Vec<&str> = line.split('\t').collect();
    let i_name = cols.iter().position(|&c| c == "Name").unwrap_or(0);
    let i_comp = cols.iter().position(|&c| c == "Completeness").unwrap_or(1);
    let i_cont = cols.iter().position(|&c| c == "Contamination").unwrap_or(2);
    let mut map = HashMap::new();
    line.clear();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        let p: Vec<&str> = line.split('\t').collect();
        if let (Some(&n), Some(cs), Some(ts)) = (p.get(i_name), p.get(i_comp), p.get(i_cont)) {
            if let (Ok(c), Ok(t)) = (cs.parse::<f64>(), ts.parse::<f64>()) {
                map.insert(n.to_string(), (c, t));
            }
        }
        line.clear();
    }
    Ok(map)
}

fn load_gtdbtk_basic(path: &Path) -> Result<HashMap<String, String>, String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
        return Ok(HashMap::new());
    }
    trim_line_end(&mut line);
    let cols: Vec<&str> = line.split('\t').collect();
    let i_g = cols.iter().position(|&c| c == "user_genome").unwrap_or(0);
    let Some(i_c) = cols.iter().position(|&c| c == "classification") else {
        return Ok(HashMap::new());
    };
    let mut map = HashMap::new();
    line.clear();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        let p: Vec<&str> = line.split('\t').collect();
        if let (Some(&g), Some(&c)) = (p.get(i_g), p.get(i_c)) {
            if !c.is_empty() {
                map.insert(g.to_string(), c.to_string());
            }
        }
        line.clear();
    }
    Ok(map)
}

#[derive(Default)]
struct RrnaTaxSummary {
    totals: Vec<u64>,
    ranks: BTreeMap<String, Vec<(String, Vec<u64>)>>,
}

fn load_rrna_tax(dir: &Path, samples: &[String], top_taxa: usize) -> Result<Option<RrnaTaxSummary>, String> {
    if !dir.is_dir() {
        return Ok(None);
    }
    let sample_idx: HashMap<&str, usize> = samples
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let n_s = samples.len();
    let mut totals = vec![0u64; n_s];
    let mut per_rank: HashMap<String, HashMap<String, Vec<u64>>> = HashMap::new();
    let mut found = false;

    for entry in fs::read_dir(dir).map_err(|e| e.to_string())? {
        let entry = entry.map_err(|e| e.to_string())?;
        let path = entry.path();
        let Some(fname) = path.file_name().and_then(|s| s.to_str()) else {
            continue;
        };
        let Some(smp) = fname.strip_suffix(".rrna_taxonomy.tsv") else {
            continue;
        };
        let Some(&si) = sample_idx.get(smp) else {
            continue;
        };
        found = true;
        let mut rdr = open_reader(&path)?;
        let mut line = String::new();
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            if let Some(rest) = line.strip_prefix("# reads\t") {
                if let Ok(v) = rest.trim().parse::<u64>() {
                    totals[si] = v;
                }
            } else if !line.starts_with('#') && !line.starts_with("rank\t") && !line.is_empty() {
                let mut it = line.split('\t');
                if let (Some(rk), Some(lin), Some(cs)) = (it.next(), it.next(), it.next()) {
                    if let Ok(cnt) = cs.parse::<u64>() {
                        let v = per_rank
                            .entry(rk.to_string())
                            .or_default()
                            .entry(lin.to_string())
                            .or_insert_with(|| vec![0u64; n_s]);
                        v[si] += cnt;
                    }
                }
            }
            line.clear();
        }
    }
    if !found {
        return Ok(None);
    }
    let mut ranks_out: BTreeMap<String, Vec<(String, Vec<u64>)>> = BTreeMap::new();
    for &rk in &RRNA_RANKS {
        let mut items: Vec<(String, Vec<u64>, f64)> = per_rank
            .remove(rk)
            .unwrap_or_default()
            .into_iter()
            .map(|(lin, cnts)| {
                let score: f64 = cnts
                    .iter()
                    .enumerate()
                    .map(|(j, &c)| c as f64 / totals[j].max(1) as f64)
                    .sum::<f64>()
                    / n_s.max(1) as f64;
                (lin, cnts, score)
            })
            .collect();
        items.sort_by(|a, b| {
            b.2.partial_cmp(&a.2)
                .unwrap_or(Ordering::Equal)
                .then_with(|| a.0.cmp(&b.0))
        });
        items.truncate(top_taxa);
        ranks_out.insert(
            rk.to_string(),
            items.into_iter().map(|(l, c, _)| (l, c)).collect(),
        );
    }
    Ok(Some(RrnaTaxSummary {
        totals,
        ranks: ranks_out,
    }))
}

pub fn run_rna_viz(cfg: &RnaVizConfig) -> Result<(), String> {
    let t0 = Instant::now();
    let mut in_refs: Vec<(&str, &Path)> = vec![("--counts", cfg.counts.as_path())];
    if let Some(ref p) = cfg.tpm {
        in_refs.push(("--tpm", p.as_path()));
    }
    if let Some(ref p) = cfg.metadata {
        in_refs.push(("--metadata", p.as_path()));
    }
    if let Some(ref p) = cfg.annotation {
        in_refs.push(("--annotation", p.as_path()));
    }
    if let Some(ref p) = cfg.kegg {
        in_refs.push(("--kegg", p.as_path()));
    }
    if let Some(ref p) = cfg.ko_names {
        in_refs.push(("--ko-names", p.as_path()));
    }
    if let Some(ref p) = cfg.bins {
        in_refs.push(("--bins", p.as_path()));
    }
    if let Some(ref p) = cfg.checkm2 {
        in_refs.push(("--checkm2", p.as_path()));
    }
    if let Some(ref p) = cfg.gtdbtk {
        in_refs.push(("--gtdbtk", p.as_path()));
    }
    let mut out_owned: Vec<(&str, PathBuf)> = Vec::new();
    for name in [
        "expression_summary.json",
        "samples.json",
        "bins.json",
        "top_genes.json",
        "functions.json",
        "metadata.json",
        "index.json",
    ] {
        let p = cfg.output_dir.join(name);
        if cfg.gzip {
            out_owned.push((name, PathBuf::from(format!("{}.gz", p.display()))));
        }
        out_owned.push((name, p));
    }
    let out_refs: Vec<(&str, &Path)> = out_owned.iter().map(|(l, p)| (*l, p.as_path())).collect();
    validate_non_aliasing_outputs(&in_refs, &out_refs)?;

    fs::create_dir_all(&cfg.output_dir)
        .map_err(|e| format!("failed to create output dir {}: {e}", cfg.output_dir.display()))?;

    let (samples, mut genes) = load_counts_matrix(&cfg.counts)?;
    let n_s = samples.len();

    if let Some(ref ann_path) = cfg.annotation {
        apply_annotations(ann_path, &mut genes)?;
    }

    let mut ko_names: HashMap<String, String> = HashMap::new();
    if let Some(ref kegg_path) = cfg.kegg {
        apply_kegg_annotations(kegg_path, &mut genes, &mut ko_names)?;
    }
    if let Some(ref kn_path) = cfg.ko_names {
        load_ko_names(kn_path, &mut ko_names)?;
    }

    let rpk_sum = if let Some(ref tpm_path) = cfg.tpm {
        apply_precomputed_tpm(tpm_path, &samples, &mut genes)?;
        vec![0.0f64; n_s]
    } else {
        compute_cds_tpm(&mut genes, n_s)
    };

    let c2b = match &cfg.bins {
        Some(p) => load_simple_contig2bin(p)?,
        None => HashMap::new(),
    };
    let checkm2 = match &cfg.checkm2 {
        Some(p) => load_checkm2_basic(p)?,
        None => HashMap::new(),
    };
    let gtdbtk = match &cfg.gtdbtk {
        Some(p) => load_gtdbtk_basic(p)?,
        None => HashMap::new(),
    };
    let metadata = match &cfg.metadata {
        Some(p) => load_metadata(p, &samples)?,
        None => BTreeMap::new(),
    };
    let rrna_tax = match &cfg.rrna_tax_dir {
        Some(p) => load_rrna_tax(p, &samples, cfg.top_taxa)?,
        None => None,
    };

    // Per-sample summary stats.
    let mut n_cds = 0usize;
    let mut n_rrna = 0usize;
    let mut n_trna = 0usize;
    let mut contigs_set: HashSet<&str> = HashSet::new();
    let mut total_counts = vec![0.0f64; n_s];
    let mut cds_counts = vec![0.0f64; n_s];
    let mut rrna_counts = vec![0.0f64; n_s];
    let mut genes_detected = vec![0u64; n_s];
    let mut cds_detected = vec![0u64; n_s];

    for g in &genes {
        if !g.contig.is_empty() {
            contigs_set.insert(g.contig.as_str());
        }
        let is_cds = g.gtype.eq_ignore_ascii_case("cds");
        let is_rrna = g.gtype.eq_ignore_ascii_case("rrna");
        let is_trna = g.gtype.eq_ignore_ascii_case("trna");
        if is_cds { n_cds += 1; }
        if is_rrna { n_rrna += 1; }
        if is_trna { n_trna += 1; }
        for s in 0..n_s {
            let c = g.counts[s];
            total_counts[s] += c;
            if c > 0.0 {
                genes_detected[s] += 1;
            }
            if is_cds {
                cds_counts[s] += c;
                if c > 0.0 {
                    cds_detected[s] += 1;
                }
            }
            if is_rrna {
                rrna_counts[s] += c;
            }
        }
    }

    // Per-bin rollups.
    let (per_bin, unb_counts, unb_tpm) = rollup_bins(&genes, &c2b, n_s);
    let mut bin_rows: Vec<(String, u64, Vec<f64>, Vec<f64>, f64)> = per_bin
        .into_iter()
        .map(|(b, (ng, rc, tp))| {
            let mean_t = if n_s > 0 { tp.iter().sum::<f64>() / n_s as f64 } else { 0.0 };
            (b, ng, rc, tp, mean_t)
        })
        .collect();
    bin_rows.sort_by(|a, b| {
        b.4.partial_cmp(&a.4)
            .unwrap_or(Ordering::Equal)
            .then_with(|| a.0.cmp(&b.0))
    });

    // Function rollups (KO, COG, CAZy) over CDS.
    let mut func_kinds: BTreeMap<&str, (usize, Vec<(String, Vec<f64>, f64)>)> = BTreeMap::new();
    for kind in ["ko", "cog", "cazy"] {
        let mut agg: HashMap<String, Vec<f64>> = HashMap::new();
        for g in &genes {
            if !g.gtype.eq_ignore_ascii_case("cds") {
                continue;
            }
            let lab = match kind {
                "ko" => g.ko.as_deref(),
                "cog" => g.cog.as_deref(),
                "cazy" => g.cazy.as_deref(),
                _ => None,
            };
            if let Some(l) = lab {
                if !l.is_empty() {
                    let e = agg.entry(l.to_string()).or_insert_with(|| vec![0.0; n_s]);
                    for s in 0..n_s {
                        e[s] += g.tpm[s];
                    }
                }
            }
        }
        if !agg.is_empty() {
            let n_total = agg.len();
            let mut rows: Vec<(String, Vec<f64>, f64)> = agg
                .into_iter()
                .map(|(id, tp)| {
                    let m = if n_s > 0 { tp.iter().sum::<f64>() / n_s as f64 } else { 0.0 };
                    (id, tp, m)
                })
                .collect();
            rows.sort_by(|a, b| {
                b.2.partial_cmp(&a.2)
                    .unwrap_or(Ordering::Equal)
                    .then_with(|| a.0.cmp(&b.0))
            });
            rows.truncate(cfg.top_functions);
            func_kinds.insert(kind, (n_total, rows));
        }
    }

    // Top expressed CDS genes by mean TPM.
    let mut gene_order: Vec<(usize, f64)> = genes
        .iter()
        .enumerate()
        .filter(|(_, g)| g.gtype.eq_ignore_ascii_case("cds") || n_cds == 0)
        .map(|(i, g)| {
            let m = if n_s > 0 { g.tpm.iter().sum::<f64>() / n_s as f64 } else { 0.0 };
            (i, m)
        })
        .collect();
    gene_order.sort_by(|a, b| {
        b.1.partial_cmp(&a.1)
            .unwrap_or(Ordering::Equal)
            .then_with(|| genes[a.0].id.cmp(&genes[b.0].id))
    });
    gene_order.truncate(cfg.top_genes);

    // Helper closures to serialize sections cleanly.
    let write_bins_array = |jb: &mut JsonBuf| {
        jb.push_char('[');
        let mut need = false;
        for (bname, ng, rc, tp, mean_t) in &bin_rows {
            jb.push_comma_if(&mut need);
            let cm = checkm2.get(bname);
            let gt = gtdbtk.get(bname).map(|s| s.as_str());
            jb.push_char('{');
            jb.push_key("bin");
            jb.push_str(bname);
            jb.push_raw(",\"n_genes\":");
            jb.push_u64(*ng);
            jb.push_raw(",\"completeness\":");
            jb.push_opt_f64(cm.map(|x| x.0), 2);
            jb.push_raw(",\"contamination\":");
            jb.push_opt_f64(cm.map(|x| x.1), 2);
            jb.push_raw(",\"classification\":");
            jb.push_opt_str(gt);
            jb.push_raw(",\"mean_tpm\":");
            jb.push_f64_round(*mean_t, 2);
            jb.push_raw(",\"reads\":");
            jb.push_f64_slice(rc, 2);
            jb.push_raw(",\"tpm\":");
            jb.push_f64_slice(tp, 2);
            jb.push_char('}');
        }
        // Always include unbinned row so CDS totals conserve to 100%.
        jb.push_comma_if(&mut need);
        let unb_mean = if n_s > 0 {
            unb_tpm.iter().sum::<f64>() / n_s as f64
        } else {
            0.0
        };
        jb.push_raw("{\"bin\":\"unbinned\",\"mean_tpm\":");
        jb.push_f64_round(unb_mean, 2);
        jb.push_raw(",\"reads\":");
        jb.push_f64_slice(&unb_counts, 2);
        jb.push_raw(",\"tpm\":");
        jb.push_f64_slice(&unb_tpm, 2);
        jb.push_raw("}]");
    };

    let write_top_genes_array = |jb: &mut JsonBuf| {
        jb.push_char('[');
        for (idx, &(gi, mean_t)) in gene_order.iter().enumerate() {
            if idx > 0 {
                jb.push_char(',');
            }
            let g = &genes[gi];
            let bname = c2b.get(&g.contig).map(|s| s.as_str());
            jb.push_char('{');
            jb.push_key("id");
            jb.push_str(&g.id);
            jb.push_raw(",\"contig\":");
            jb.push_str(&g.contig);
            jb.push_raw(",\"type\":");
            jb.push_str(&g.gtype);
            jb.push_raw(",\"length\":");
            jb.push_u64(g.length);
            jb.push_raw(",\"gene\":");
            jb.push_str(&g.gene);
            jb.push_raw(",\"product\":");
            jb.push_str(&g.product);
            jb.push_raw(",\"bin\":");
            jb.push_opt_str(bname);
            jb.push_raw(",\"ko\":");
            jb.push_opt_str(g.ko.as_deref());
            jb.push_raw(",\"cog\":");
            jb.push_opt_str(g.cog.as_deref());
            jb.push_raw(",\"cazy\":");
            jb.push_opt_str(g.cazy.as_deref());
            jb.push_raw(",\"mean_tpm\":");
            jb.push_f64_round(mean_t, 2);
            jb.push_raw(",\"reads\":");
            jb.push_f64_slice(&g.counts, 2);
            jb.push_raw(",\"tpm\":");
            jb.push_f64_slice(&g.tpm, 2);
            jb.push_char('}');
        }
        jb.push_char(']');
    };

    let write_functions_obj = |jb: &mut JsonBuf| {
        jb.push_raw("{\"kinds\":{");
        for (ki, (kind, (_, rows))) in func_kinds.iter().enumerate() {
            if ki > 0 {
                jb.push_char(',');
            }
            jb.push_key(kind);
            jb.push_char('[');
            for (ri, (id, tp, mean_t)) in rows.iter().enumerate() {
                if ri > 0 {
                    jb.push_char(',');
                }
                jb.push_char('{');
                jb.push_key("id");
                jb.push_str(id);
                if *kind == "ko" {
                    if let Some(name) = ko_names.get(id) {
                        jb.push_raw(",\"name\":");
                        jb.push_str(name);
                    }
                }
                jb.push_raw(",\"mean_tpm\":");
                jb.push_f64_round(*mean_t, 2);
                jb.push_raw(",\"tpm\":");
                jb.push_f64_slice(tp, 2);
                jb.push_char('}');
            }
            jb.push_char(']');
        }
        jb.push_raw("},\"n_total\":{");
        for (ki, (kind, (ntot, _))) in func_kinds.iter().enumerate() {
            if ki > 0 {
                jb.push_char(',');
            }
            jb.push_key(kind);
            jb.push_usize(*ntot);
        }
        jb.push_raw("}}");
    };

    // 1. Write expression_summary.json
    let expr_summary = {
        let mut jb = JsonBuf::with_capacity(65536);
        jb.push_raw("{\"schema_version\":\"1.0\",\"ref\":");
        jb.push_str(&cfg.ref_name);
        jb.push_raw(",\"title\":");
        jb.push_str(&cfg.title);
        jb.push_raw(",\"mag_url\":");
        jb.push_opt_str(cfg.mag_url.as_deref());
        jb.push_raw(",\"samples\":");
        jb.push_str_slice(&samples);
        jb.push_raw(",\"n_samples\":");
        jb.push_usize(n_s);
        jb.push_raw(",\"n_genes\":");
        jb.push_usize(genes.len());
        jb.push_raw(",\"n_cds\":");
        jb.push_usize(n_cds);
        jb.push_raw(",\"n_rrna\":");
        jb.push_usize(n_rrna);
        jb.push_raw(",\"n_trna\":");
        jb.push_usize(n_trna);
        jb.push_raw(",\"n_contigs\":");
        jb.push_usize(contigs_set.len());
        jb.push_raw(",\"per_sample\":[");
        for s in 0..n_s {
            if s > 0 {
                jb.push_char(',');
            }
            let binned_c = (cds_counts[s] - unb_counts[s]).max(0.0);
            let binned_tpm: f64 = bin_rows.iter().map(|b| b.3[s]).sum();
            let tot_tpm = binned_tpm + unb_tpm[s];
            let binned_tpm_pct = if tot_tpm > 0.0 {
                binned_tpm * 100.0 / tot_tpm
            } else {
                0.0
            };
            jb.push_char('{');
            jb.push_key("sample");
            jb.push_str(&samples[s]);
            jb.push_raw(",\"total_counts\":");
            jb.push_f64_round(total_counts[s], 2);
            jb.push_raw(",\"cds_counts\":");
            jb.push_f64_round(cds_counts[s], 2);
            jb.push_raw(",\"rrna_counts\":");
            jb.push_f64_round(rrna_counts[s], 2);
            jb.push_raw(",\"rpk_sum\":");
            jb.push_f64_round(rpk_sum[s], 3);
            jb.push_raw(",\"genes_detected\":");
            jb.push_u64(genes_detected[s]);
            jb.push_raw(",\"cds_detected\":");
            jb.push_u64(cds_detected[s]);
            jb.push_raw(",\"binned_counts\":");
            jb.push_f64_round(binned_c, 2);
            jb.push_raw(",\"unbinned_counts\":");
            jb.push_f64_round(unb_counts[s], 2);
            jb.push_raw(",\"binned_tpm_pct\":");
            jb.push_f64_round(binned_tpm_pct, 2);
            if let Some(m) = metadata.get(&samples[s]) {
                jb.push_raw(",\"metadata\":{");
                for (mi, (k, v)) in m.iter().enumerate() {
                    if mi > 0 {
                        jb.push_char(',');
                    }
                    jb.push_key(k);
                    jb.push_str(v);
                }
                jb.push_char('}');
            }
            jb.push_char('}');
        }
        jb.push_raw("],\"bins\":");
        write_bins_array(&mut jb);
        jb.push_raw(",\"top_genes\":");
        write_top_genes_array(&mut jb);
        jb.push_raw(",\"functions\":");
        write_functions_obj(&mut jb);
        if let Some(ref rt) = rrna_tax {
            jb.push_raw(",\"rrna_taxonomy\":{\"totals\":");
            jb.push_u64_slice(&rt.totals);
            jb.push_raw(",\"ranks\":{");
            for (ri, (rk, items)) in rt.ranks.iter().enumerate() {
                if ri > 0 {
                    jb.push_char(',');
                }
                jb.push_key(rk);
                jb.push_char('[');
                for (ti, (taxon, cnts)) in items.iter().enumerate() {
                    if ti > 0 {
                        jb.push_char(',');
                    }
                    jb.push_raw("{\"taxon\":");
                    jb.push_str(taxon);
                    jb.push_raw(",\"counts\":");
                    jb.push_u64_slice(cnts);
                    jb.push_char('}');
                }
                jb.push_char(']');
            }
            jb.push_raw("}}");
        }
        jb.push_char('}');
        jb.into_string()
    };
    write_json_file(
        cfg.output_dir.join("expression_summary.json"),
        &expr_summary,
        cfg.gzip,
    )?;

    // 2. Write danaSeq SPA-compatible individual JSON files.
    let mut jb_samples = JsonBuf::with_capacity(1024);
    jb_samples.push_char('[');
    for (i, s) in samples.iter().enumerate() {
        if i > 0 {
            jb_samples.push_char(',');
        }
        jb_samples.push_raw("{\"id\":");
        jb_samples.push_str(s);
        jb_samples.push_raw(",\"name\":");
        jb_samples.push_str(s);
        jb_samples.push_char('}');
    }
    jb_samples.push_char(']');
    write_json_file(
        cfg.output_dir.join("samples.json"),
        &jb_samples.into_string(),
        cfg.gzip,
    )?;

    let mut jb_bins = JsonBuf::with_capacity(4096);
    jb_bins.push_raw("{\"ref\":");
    jb_bins.push_str(&cfg.ref_name);
    jb_bins.push_raw(",\"samples\":");
    jb_bins.push_str_slice(&samples);
    jb_bins.push_raw(",\"bins\":");
    write_bins_array(&mut jb_bins);
    jb_bins.push_char('}');
    write_json_file(
        cfg.output_dir.join("bins.json"),
        &jb_bins.into_string(),
        cfg.gzip,
    )?;

    let mut jb_top = JsonBuf::with_capacity(16384);
    jb_top.push_raw("{\"ref\":");
    jb_top.push_str(&cfg.ref_name);
    jb_top.push_raw(",\"samples\":");
    jb_top.push_str_slice(&samples);
    jb_top.push_raw(",\"genes\":");
    write_top_genes_array(&mut jb_top);
    jb_top.push_char('}');
    write_json_file(
        cfg.output_dir.join("top_genes.json"),
        &jb_top.into_string(),
        cfg.gzip,
    )?;

    let mut jb_func = JsonBuf::with_capacity(8192);
    jb_func.push_raw("{\"ref\":");
    jb_func.push_str(&cfg.ref_name);
    jb_func.push_raw(",\"samples\":");
    jb_func.push_str_slice(&samples);
    jb_func.push_raw(",\"functions\":");
    write_functions_obj(&mut jb_func);
    jb_func.push_char('}');
    write_json_file(
        cfg.output_dir.join("functions.json"),
        &jb_func.into_string(),
        cfg.gzip,
    )?;

    if !metadata.is_empty() {
        let mut jb_meta = JsonBuf::with_capacity(2048);
        jb_meta.push_char('{');
        for (i, (sname, cols)) in metadata.iter().enumerate() {
            if i > 0 {
                jb_meta.push_char(',');
            }
            jb_meta.push_key(sname);
            jb_meta.push_char('{');
            for (j, (k, v)) in cols.iter().enumerate() {
                if j > 0 {
                    jb_meta.push_char(',');
                }
                jb_meta.push_key(k);
                jb_meta.push_str(v);
            }
            jb_meta.push_char('}');
        }
        jb_meta.push_char('}');
        write_json_file(
            cfg.output_dir.join("metadata.json"),
            &jb_meta.into_string(),
            cfg.gzip,
        )?;
    }

    let mut jb_idx = JsonBuf::with_capacity(1024);
    jb_idx.push_raw("{\"title\":");
    jb_idx.push_str(&cfg.title);
    jb_idx.push_raw(",\"mag_url\":");
    jb_idx.push_opt_str(cfg.mag_url.as_deref());
    jb_idx.push_raw(",\"references\":[{\"name\":");
    jb_idx.push_str(&cfg.ref_name);
    jb_idx.push_raw(",\"n_samples\":");
    jb_idx.push_usize(n_s);
    jb_idx.push_raw(",\"n_genes\":");
    jb_idx.push_usize(genes.len());
    jb_idx.push_raw(",\"n_contigs\":");
    jb_idx.push_usize(contigs_set.len());
    jb_idx.push_raw(",\"files\":{\"summary\":\"expression_summary.json\",\"samples\":\"samples.json\",\"bins\":\"bins.json\",\"top_genes\":\"top_genes.json\",\"functions\":\"functions.json\"}}]}");
    write_json_file(
        cfg.output_dir.join("index.json"),
        &jb_idx.into_string(),
        cfg.gzip,
    )?;

    eprintln!(
        "[vizprep-rs] rna-viz: {} genes ({} CDS), {} samples, {} bins, top {} genes ({:.3}s)",
        genes.len(),
        n_cds,
        n_s,
        bin_rows.len(),
        gene_order.len(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
