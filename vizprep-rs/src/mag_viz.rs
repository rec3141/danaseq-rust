//! `mag-viz`: parallel MAG results directory ingestion, JSON bundle generation,
//! and exact unbinned star-metric calculation (`mag_analysis/modules/viz.nf`).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::thread;
use std::time::Instant;

use crate::io::{open_reader, trim_line_end, validate_non_aliasing_outputs, write_json_file};
use crate::json::JsonBuf;

pub const TAX_RANKS: [&str; 7] = [
    "domain", "phylum", "class", "order", "family", "genus", "species",
];

const CONSENSUS_BINNERS: [&str; 3] = ["binette", "magscot", "dastool"];
const RAW_BINNERS: [&str; 7] = [
    "metabat", "semibin", "maxbin", "lorbin", "comebin", "vamb", "vamb_tax",
];

#[derive(Clone, Debug)]
pub struct MagVizConfig {
    pub results_dir: PathBuf,
    pub output_dir: PathBuf,
    pub store_dir: Option<PathBuf>,
    pub fasta_override: Option<PathBuf>,
    pub depths_override: Option<PathBuf>,
    pub checkm2_override: Option<PathBuf>,
    pub extra_bins: Vec<(String, PathBuf)>,
    pub primary_binner: Option<String>,
    pub min_star_len: u64,
    pub min_contig_len: u64,
    pub gzip: bool,
    pub threads: usize,
}

pub fn print_mag_viz_help() {
    eprintln!(
        "Usage: vizprep-rs mag-viz --results <DIR> --output <DIR> [OPTIONS]\n\
         \n\
         Ingests a danaSeq MAG results directory in parallel and writes:\n\
           summary.json, bins.json, contigs.json, taxonomy.json, star_metrics.json\n\
         \n\
         Options:\n\
           -r, --results <DIR>         MAG results directory (required)\n\
           -o, --output <DIR>          Output directory for JSON bundles (required)\n\
           -s, --store-dir <DIR>       Optional storeDir overlay (checked before --results)\n\
               --fasta <FILE>          Override assembly FASTA path\n\
               --depths <FILE>         Override depths.txt path\n\
               --checkm2 <FILE>        Override CheckM2 quality_report.tsv path\n\
               --bins <NAME=FILE>      Add/override binner contig2bin TSV (repeatable)\n\
               --primary-binner <NAME> Primary binner for star metrics [auto]\n\
               --min-star-len <N>      Minimum contig length for star metrics [1000]\n\
               --min-contig-len <N>    Minimum contig length for contigs.json [0]\n\
               --gzip                  Also write .json.gz sidecars\n\
           -t, --threads <N>           Worker threads [2]\n\
           -h, --help                  Show this help"
    );
}

pub fn parse_mag_viz_args(args: &[String]) -> Result<MagVizConfig, String> {
    let mut results_dir: Option<PathBuf> = None;
    let mut output_dir: Option<PathBuf> = None;
    let mut store_dir: Option<PathBuf> = None;
    let mut fasta_override: Option<PathBuf> = None;
    let mut depths_override: Option<PathBuf> = None;
    let mut checkm2_override: Option<PathBuf> = None;
    let mut extra_bins: Vec<(String, PathBuf)> = Vec::new();
    let mut primary_binner: Option<String> = None;
    let mut min_star_len: u64 = 1000;
    let mut min_contig_len: u64 = 0;
    let mut gzip = false;
    let mut threads: usize = 2;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_mag_viz_help();
                std::process::exit(0);
            }
            "-r" | "--results" => {
                i += 1;
                results_dir = Some(PathBuf::from(req_arg(args, i, "--results")?));
            }
            "-o" | "--output" => {
                i += 1;
                output_dir = Some(PathBuf::from(req_arg(args, i, "--output")?));
            }
            "-s" | "--store-dir" => {
                i += 1;
                store_dir = Some(PathBuf::from(req_arg(args, i, "--store-dir")?));
            }
            "--fasta" => {
                i += 1;
                fasta_override = Some(PathBuf::from(req_arg(args, i, "--fasta")?));
            }
            "--depths" => {
                i += 1;
                depths_override = Some(PathBuf::from(req_arg(args, i, "--depths")?));
            }
            "--checkm2" => {
                i += 1;
                checkm2_override = Some(PathBuf::from(req_arg(args, i, "--checkm2")?));
            }
            "--bins" => {
                i += 1;
                let spec = req_arg(args, i, "--bins")?;
                let (name, path) = spec
                    .split_once('=')
                    .ok_or_else(|| format!("--bins expects NAME=PATH, got '{spec}'"))?;
                extra_bins.push((name.to_string(), PathBuf::from(path)));
            }
            "--primary-binner" => {
                i += 1;
                primary_binner = Some(req_arg(args, i, "--primary-binner")?.to_string());
            }
            "--min-star-len" => {
                i += 1;
                min_star_len = req_arg(args, i, "--min-star-len")?
                    .parse()
                    .map_err(|_| "invalid --min-star-len".to_string())?;
            }
            "--min-contig-len" | "--min-contig-length" => {
                i += 1;
                min_contig_len = req_arg(args, i, "--min-contig-len")?
                    .parse()
                    .map_err(|_| "invalid --min-contig-len".to_string())?;
            }
            "--gzip" => gzip = true,
            "-t" | "--threads" => {
                i += 1;
                threads = req_arg(args, i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            other => return Err(format!("unknown mag-viz option: {other}")),
        }
        i += 1;
    }

    Ok(MagVizConfig {
        results_dir: results_dir.ok_or_else(|| "--results is required".to_string())?,
        output_dir: output_dir.ok_or_else(|| "--output is required".to_string())?,
        store_dir,
        fasta_override,
        depths_override,
        checkm2_override,
        extra_bins,
        primary_binner,
        min_star_len,
        min_contig_len,
        gzip,
        threads,
    })
}

fn req_arg<'a>(args: &'a [String], idx: usize, flag: &str) -> Result<&'a str, String> {
    args.get(idx)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("missing value for {flag}"))
}

fn resolve_path(results: &Path, store: Option<&Path>, parts: &[&str]) -> Option<PathBuf> {
    let mut rel = PathBuf::new();
    for p in parts {
        rel.push(p);
    }
    if let Some(sd) = store {
        let cand = sd.join(&rel);
        if cand.is_file() {
            return Some(cand);
        }
        let gz = PathBuf::from(format!("{}.gz", cand.display()));
        if gz.is_file() {
            return Some(gz);
        }
    }
    let cand = results.join(&rel);
    if cand.is_file() {
        return Some(cand);
    }
    let gz = PathBuf::from(format!("{}.gz", cand.display()));
    if gz.is_file() {
        return Some(gz);
    }
    None
}

#[derive(Clone, Debug)]
pub struct ContigInfo {
    pub id: String,
    pub length: u64,
    pub gc_pct: f64,
    pub total_depth: f64,
    pub sample_depths: Vec<f64>,
}

#[derive(Clone, Debug, Default)]
pub struct Checkm2Row {
    pub completeness: f64,
    pub contamination: f64,
    pub coding_density: Option<f64>,
    pub gc_content: Option<f64>,
}

#[derive(Clone, Debug, Default)]
struct DastoolRow {
    scg_completeness: f64,
    scg_redundancy: f64,
}

#[derive(Clone, Debug, Default)]
struct ContigGeneCounts {
    n_cds: u32,
    n_hypo: u32,
    n_trna: u32,
    n_rrna: u32,
    n_ncrna: u32,
}

#[derive(Clone, Debug, Default)]
struct AnnotationSummary {
    source: Option<String>,
    per_contig: HashMap<String, ContigGeneCounts>,
    n_cds: u64,
    n_hypo: u64,
    n_trna: u64,
    n_rrna: u64,
    n_ncrna: u64,
}

type Lineage = [String; 7];

#[derive(Clone, Debug, Default)]
struct TaxonomyData {
    gtdbtk_bins: HashMap<String, Lineage>,
    kaiju: HashMap<String, Lineage>,
    kraken2: HashMap<String, Lineage>,
    sendsketch: HashMap<String, Lineage>,
    rrna: HashMap<String, Lineage>,
}

#[derive(Clone, Debug, Default)]
struct MgeData {
    present: bool,
    virus_contigs: HashSet<String>,
    plasmid_contigs: HashSet<String>,
    defense_per_contig: HashMap<String, u32>,
    integron_contigs: HashSet<String>,
    n_virus: usize,
    n_plasmid: usize,
    n_defense: usize,
    n_integron: usize,
}

#[derive(Clone, Debug, Default)]
struct EukData {
    present: bool,
    tiara: HashMap<String, String>,
    whokaryote: HashMap<String, String>,
    tiara_counts: BTreeMap<String, u64>,
    whokaryote_counts: BTreeMap<String, u64>,
}

#[derive(Clone, Debug, Default)]
struct KeggData {
    present: bool,
    n_modules: usize,
    complete_per_bin: HashMap<String, usize>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum QualityTier {
    Hq,
    Mq,
    Lq,
    Unscored,
}

impl QualityTier {
    pub fn as_str(&self) -> &'static str {
        match self {
            QualityTier::Hq => "HQ",
            QualityTier::Mq => "MQ",
            QualityTier::Lq => "LQ",
            QualityTier::Unscored => "unscored",
        }
    }
}

/// Classifies a MAG by MIMAG/CheckM2 thresholds: HQ >=90/<=5, MQ >=50/<=10.
pub fn classify_quality(completeness: f64, contamination: f64) -> QualityTier {
    if completeness >= 90.0 && contamination <= 5.0 {
        QualityTier::Hq
    } else if completeness >= 50.0 && contamination <= 10.0 {
        QualityTier::Mq
    } else {
        QualityTier::Lq
    }
}

#[derive(Clone, Debug)]
pub struct StarMetrics {
    pub binner: String,
    pub hq: usize,
    pub mq: usize,
    pub lq: usize,
    pub mq_plus: usize,
    pub contigs_total: u64,
    pub contigs_in_hqmq: u64,
    pub contigs_out_hqmq: u64,
    pub contigs_in_pct: f64,
    pub contigs_out_pct: f64,
    pub bp_total: u64,
    pub bp_in_hqmq: u64,
    pub bp_out_hqmq: u64,
    pub bp_in_pct: f64,
    pub bp_out_pct: f64,
    pub depth_proxy_total: f64,
    pub depth_proxy_in_hqmq: f64,
    pub depth_proxy_out_hqmq: f64,
    pub depth_proxy_in_pct: f64,
    pub depth_proxy_out_pct: f64,
    pub binned_any_contigs: u64,
    pub binned_any_bp: u64,
    pub binned_any_bp_pct: f64,
}

/// Computes exact unbinned star-metrics over eligible contigs (`length >= min_star_len`).
pub fn compute_star_metrics(
    binner: &str,
    contigs: &[ContigInfo],
    contig_to_bin: &HashMap<String, String>,
    bin_tiers: &HashMap<String, QualityTier>,
    min_star_len: u64,
) -> StarMetrics {
    let mut hq = 0usize;
    let mut mq = 0usize;
    let mut lq = 0usize;
    let mut hqmq_bins: HashSet<&str> = HashSet::new();

    for (bname, tier) in bin_tiers {
        match tier {
            QualityTier::Hq => {
                hq += 1;
                hqmq_bins.insert(bname.as_str());
            }
            QualityTier::Mq => {
                mq += 1;
                hqmq_bins.insert(bname.as_str());
            }
            QualityTier::Lq => lq += 1,
            QualityTier::Unscored => {}
        }
    }

    let mut contigs_total = 0u64;
    let mut contigs_in_hqmq = 0u64;
    let mut bp_total = 0u64;
    let mut bp_in_hqmq = 0u64;
    let mut depth_proxy_total = 0.0f64;
    let mut depth_proxy_in_hqmq = 0.0f64;
    let mut binned_any_contigs = 0u64;
    let mut binned_any_bp = 0u64;

    for c in contigs {
        if c.length < min_star_len {
            continue;
        }
        contigs_total += 1;
        bp_total += c.length;
        let dp = (c.length as f64) * c.total_depth;
        depth_proxy_total += dp;

        if let Some(bin_name) = contig_to_bin.get(&c.id) {
            binned_any_contigs += 1;
            binned_any_bp += c.length;
            if hqmq_bins.contains(bin_name.as_str()) {
                contigs_in_hqmq += 1;
                bp_in_hqmq += c.length;
                depth_proxy_in_hqmq += dp;
            }
        }
    }

    let contigs_out_hqmq = contigs_total - contigs_in_hqmq;
    let bp_out_hqmq = bp_total - bp_in_hqmq;
    let depth_proxy_out_hqmq = (depth_proxy_total - depth_proxy_in_hqmq).max(0.0);

    let (contigs_in_pct, contigs_out_pct) = if contigs_total > 0 {
        let inp = (contigs_in_hqmq as f64) * 100.0 / (contigs_total as f64);
        (inp, 100.0 - inp)
    } else {
        (0.0, 0.0)
    };
    let (bp_in_pct, bp_out_pct) = if bp_total > 0 {
        let inp = (bp_in_hqmq as f64) * 100.0 / (bp_total as f64);
        (inp, 100.0 - inp)
    } else {
        (0.0, 0.0)
    };
    let (depth_proxy_in_pct, depth_proxy_out_pct) = if depth_proxy_total > 0.0 {
        let inp = depth_proxy_in_hqmq * 100.0 / depth_proxy_total;
        (inp, 100.0 - inp)
    } else {
        (0.0, 0.0)
    };
    let binned_any_bp_pct = if bp_total > 0 {
        (binned_any_bp as f64) * 100.0 / (bp_total as f64)
    } else {
        0.0
    };

    StarMetrics {
        binner: binner.to_string(),
        hq,
        mq,
        lq,
        mq_plus: hq + mq,
        contigs_total,
        contigs_in_hqmq,
        contigs_out_hqmq,
        contigs_in_pct,
        contigs_out_pct,
        bp_total,
        bp_in_hqmq,
        bp_out_hqmq,
        bp_in_pct,
        bp_out_pct,
        depth_proxy_total,
        depth_proxy_in_hqmq,
        depth_proxy_out_hqmq,
        depth_proxy_in_pct,
        depth_proxy_out_pct,
        binned_any_contigs,
        binned_any_bp,
        binned_any_bp_pct,
    }
}

fn load_assembly(
    results: &Path,
    store: Option<&Path>,
    fasta_override: Option<&Path>,
) -> Result<(Vec<(String, u64, f64)>, bool), String> {
    if let Some(fp) = fasta_override {
        return Ok((load_fasta_stats(fp)?, true));
    }

    let info_path = resolve_path(results, store, &["assembly", "assembly_info.txt"]);
    let gc_path = resolve_path(results, store, &["assembly", "gc.tsv"]);
    let fasta_path = resolve_path(results, store, &["assembly", "assembly.fasta"])
        .or_else(|| resolve_path(results, store, &["assembly.fasta"]));

    if let Some(ip) = info_path {
        let mut rows: Vec<(String, u64, f64)> = Vec::new();
        let mut rdr = open_reader(&ip)?;
        let mut line = String::new();
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            if line.is_empty() || line.starts_with('#') {
                line.clear();
                continue;
            }
            let mut it = line.split('\t');
            if let (Some(id), Some(len_s)) = (it.next(), it.next()) {
                if let Ok(len) = len_s.parse::<u64>() {
                    rows.push((id.to_string(), len, 0.0));
                }
            }
            line.clear();
        }
        if let Some(gp) = gc_path {
            let mut gc_map: HashMap<String, f64> = HashMap::with_capacity(rows.len());
            let mut gr = open_reader(&gp)?;
            line.clear();
            while gr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
                trim_line_end(&mut line);
                if line.is_empty() || line.starts_with("contig_id\t") {
                    line.clear();
                    continue;
                }
                if let Some((cid, gcs)) = line.split_once('\t') {
                    if let Ok(v) = gcs.parse::<f64>() {
                        gc_map.insert(cid.to_string(), v);
                    }
                }
                line.clear();
            }
            for r in &mut rows {
                if let Some(&gc) = gc_map.get(&r.0) {
                    r.2 = gc;
                }
            }
        } else if let Some(fp) = fasta_path {
            return Ok((load_fasta_stats(&fp)?, true));
        }
        return Ok((rows, true));
    }

    if let Some(fp) = fasta_path {
        return Ok((load_fasta_stats(&fp)?, true));
    }

    Ok((Vec::new(), false))
}

fn load_fasta_stats(path: &Path) -> Result<Vec<(String, u64, f64)>, String> {
    let mut rdr = open_reader(path)?;
    let mut out = Vec::new();
    let mut cur_id = String::new();
    let mut cur_len = 0u64;
    let mut cur_gc = 0u64;
    let mut cur_acgt = 0u64;
    let mut line = String::new();

    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if let Some(rest) = line.strip_prefix('>') {
            if !cur_id.is_empty() {
                let gc = if cur_acgt > 0 {
                    (cur_gc as f64) * 100.0 / (cur_acgt as f64)
                } else {
                    0.0
                };
                out.push((std::mem::take(&mut cur_id), cur_len, gc));
            }
            let id = rest.split_whitespace().next().unwrap_or("");
            cur_id.clear();
            cur_id.push_str(id);
            cur_len = 0;
            cur_gc = 0;
            cur_acgt = 0;
        } else {
            for &b in line.as_bytes() {
                cur_len += 1;
                match b {
                    b'G' | b'g' | b'C' | b'c' => {
                        cur_gc += 1;
                        cur_acgt += 1;
                    }
                    b'A' | b'a' | b'T' | b't' => {
                        cur_acgt += 1;
                    }
                    _ => {}
                }
            }
        }
        line.clear();
    }
    if !cur_id.is_empty() {
        let gc = if cur_acgt > 0 {
            (cur_gc as f64) * 100.0 / (cur_acgt as f64)
        } else {
            0.0
        };
        out.push((cur_id, cur_len, gc));
    }
    Ok(out)
}

#[derive(Default)]
struct DepthsData {
    present: bool,
    samples: Vec<String>,
    per_contig: HashMap<String, (u64, f64, Vec<f64>)>,
    order: Vec<String>,
}

fn load_depths(
    results: &Path,
    store: Option<&Path>,
    override_path: Option<&Path>,
) -> Result<DepthsData, String> {
    let path = if let Some(p) = override_path {
        Some(p.to_path_buf())
    } else {
        resolve_path(results, store, &["mapping", "depths.txt"])
            .or_else(|| resolve_path(results, store, &["depths.txt"]))
    };
    let Some(p) = path else {
        return Ok(DepthsData::default());
    };

    let mut rdr = open_reader(&p)?;
    let mut line = String::new();
    if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
        return Ok(DepthsData::default());
    }
    trim_line_end(&mut line);
    let headers: Vec<&str> = line.split('\t').collect();
    let mut sample_cols: Vec<(usize, String)> = Vec::new();
    for (idx, &h) in headers.iter().enumerate().skip(3) {
        if h.ends_with("-var") {
            continue;
        }
        let sname = h
            .strip_suffix(".sorted.bam")
            .or_else(|| h.strip_suffix(".bam"))
            .or_else(|| h.strip_suffix(".sorted"))
            .unwrap_or(h)
            .to_string();
        sample_cols.push((idx, sname));
    }
    let samples: Vec<String> = sample_cols.iter().map(|(_, s)| s.clone()).collect();
    let n_samples = samples.len();

    let mut per_contig: HashMap<String, (u64, f64, Vec<f64>)> = HashMap::new();
    let mut order: Vec<String> = Vec::new();

    line.clear();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() >= 3 {
            let cid = cols[0].to_string();
            let clen = cols[1].parse::<u64>().unwrap_or(0);
            let total_d = cols[2].parse::<f64>().unwrap_or(0.0);
            let mut sd = Vec::with_capacity(n_samples);
            for &(ci, _) in &sample_cols {
                let v = cols.get(ci).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
                sd.push(v);
            }
            order.push(cid.clone());
            per_contig.insert(cid, (clen, total_d, sd));
        }
        line.clear();
    }

    Ok(DepthsData {
        present: true,
        samples,
        per_contig,
        order,
    })
}

fn load_checkm2(
    results: &Path,
    store: Option<&Path>,
    override_path: Option<&Path>,
) -> Result<(HashMap<String, Checkm2Row>, bool), String> {
    let path = if let Some(p) = override_path {
        Some(p.to_path_buf())
    } else {
        resolve_path(results, store, &["binning", "checkm2", "quality_report.tsv"])
            .or_else(|| resolve_path(results, store, &["quality_report.tsv"]))
    };
    let Some(p) = path else {
        return Ok((HashMap::new(), false));
    };

    let mut rdr = open_reader(&p)?;
    let mut line = String::new();
    if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
        return Ok((HashMap::new(), false));
    }
    trim_line_end(&mut line);
    let cols: Vec<&str> = line.split('\t').collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);
    let i_name = idx("Name").unwrap_or(0);
    let i_comp = idx("Completeness").unwrap_or(1);
    let i_cont = idx("Contamination").unwrap_or(2);
    let i_cd = idx("Coding_Density");
    let i_gc = idx("GC_Content");

    let mut map = HashMap::new();
    line.clear();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() {
            line.clear();
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if let (Some(&name), Some(comp_s), Some(cont_s)) =
            (parts.get(i_name), parts.get(i_comp), parts.get(i_cont))
        {
            if let (Ok(comp), Ok(cont)) = (comp_s.parse::<f64>(), cont_s.parse::<f64>()) {
                let row = Checkm2Row {
                    completeness: comp,
                    contamination: cont,
                    coding_density: i_cd.and_then(|j| parts.get(j)?.parse::<f64>().ok()),
                    gc_content: i_gc.and_then(|j| parts.get(j)?.parse::<f64>().ok()),
                };
                map.insert(name.to_string(), row);
            }
        }
        line.clear();
    }
    Ok((map, true))
}

fn load_dastool_scg(results: &Path, store: Option<&Path>) -> Result<HashMap<String, DastoolRow>, String> {
    let mut map = HashMap::new();
    for rel in [
        &["binning", "dastool", "bin_quality.tsv"][..],
        &["binning", "dastool", "summary.tsv"][..],
    ] {
        let Some(p) = resolve_path(results, store, rel) else {
            continue;
        };
        let mut rdr = open_reader(&p)?;
        let mut line = String::new();
        if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            continue;
        }
        trim_line_end(&mut line);
        let cols: Vec<&str> = line.split('\t').collect();
        let i_bin = cols.iter().position(|&c| c == "bin").unwrap_or(0);
        let i_comp = cols.iter().position(|&c| c == "SCG_completeness");
        let i_red = cols.iter().position(|&c| c == "SCG_redundancy");
        let (Some(ic), Some(ir)) = (i_comp, i_red) else {
            continue;
        };
        line.clear();
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            if line.is_empty() {
                line.clear();
                continue;
            }
            let parts: Vec<&str> = line.split('\t').collect();
            if let (Some(&b), Some(cs), Some(rs)) =
                (parts.get(i_bin), parts.get(ic), parts.get(ir))
            {
                if let (Ok(c), Ok(r)) = (cs.parse::<f64>(), rs.parse::<f64>()) {
                    map.insert(
                        b.to_string(),
                        DastoolRow {
                            scg_completeness: c,
                            scg_redundancy: r,
                        },
                    );
                }
            }
            line.clear();
        }
    }
    Ok(map)
}

fn load_contig2bin(path: &Path) -> Result<HashMap<String, String>, String> {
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
            let c_trim = c.trim();
            let b_trim = b.split('\t').next().unwrap_or("").trim();
            if matches!(c_trim, "contig" | "contig_id" | "scaffold" | "contigName") {
                line.clear();
                continue;
            }
            if !c_trim.is_empty() && !b_trim.is_empty() {
                map.entry(c_trim.to_string())
                    .or_insert_with(|| b_trim.to_string());
            }
        }
        line.clear();
    }
    Ok(map)
}

fn load_all_binners(
    results: &Path,
    store: Option<&Path>,
    extra: &[(String, PathBuf)],
) -> Result<BTreeMap<String, HashMap<String, String>>, String> {
    let mut out: BTreeMap<String, HashMap<String, String>> = BTreeMap::new();

    for &b in &CONSENSUS_BINNERS {
        let p = if b == "dastool" {
            resolve_path(results, store, &["binning", "dastool", "contig2bin.tsv"])
                .or_else(|| resolve_path(results, store, &["dastool_bins.tsv"]))
        } else {
            let fname = format!("{b}_bins.tsv");
            resolve_path(results, store, &["binning", b, &fname])
                .or_else(|| resolve_path(results, store, &[&fname]))
        };
        if let Some(path) = p {
            let m = load_contig2bin(&path)?;
            if !m.is_empty() {
                out.insert(b.to_string(), m);
            }
        }
    }

    for &b in &RAW_BINNERS {
        let fname = format!("{b}_bins.tsv");
        let p = resolve_path(results, store, &["binning", b, &fname])
            .or_else(|| resolve_path(results, store, &[&fname]));
        if let Some(path) = p {
            let m = load_contig2bin(&path)?;
            if !m.is_empty() {
                out.insert(b.to_string(), m);
            }
        }
    }

    for (name, path) in extra {
        let m = load_contig2bin(path)?;
        out.insert(name.clone(), m);
    }

    Ok(out)
}

fn load_annotations(results: &Path, store: Option<&Path>) -> Result<AnnotationSummary, String> {
    let extra = resolve_path(results, store, &["annotation", "bakta", "extra", "annotation.tsv"]);
    let extra_ok = extra
        .as_ref()
        .and_then(|p| p.parent())
        .map(|d| d.join("locus_tag_map.tsv").is_file())
        .unwrap_or(false);

    let chosen = if extra_ok {
        extra.map(|p| ("bakta_extra".to_string(), p))
    } else {
        None
    }
    .or_else(|| {
        resolve_path(results, store, &["annotation", "bakta", "basic", "annotation.tsv"])
            .map(|p| ("bakta_basic".to_string(), p))
    })
    .or_else(|| {
        resolve_path(results, store, &["annotation", "prokka", "annotation.tsv"])
            .map(|p| ("prokka".to_string(), p))
    });

    let Some((src, path)) = chosen else {
        return Ok(AnnotationSummary::default());
    };

    let mut summary = AnnotationSummary {
        source: Some(src),
        ..Default::default()
    };
    let mut rdr = open_reader(&path)?;
    let mut line = String::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        let mut it = line.split('\t');
        let contig = match it.next() {
            Some(s) => s,
            None => {
                line.clear();
                continue;
            }
        };
        let gtype = it.next().unwrap_or("");
        // Skip start, stop, strand, locus_tag, gene -> product is col 7 (0-based)
        let product = it.nth(5).unwrap_or("");

        let entry = summary.per_contig.entry(contig.to_string()).or_default();
        if gtype.eq_ignore_ascii_case("cds") {
            entry.n_cds += 1;
            summary.n_cds += 1;
            if contains_ascii_ci(product, "hypothetical") {
                entry.n_hypo += 1;
                summary.n_hypo += 1;
            }
        } else if gtype.eq_ignore_ascii_case("trna") {
            entry.n_trna += 1;
            summary.n_trna += 1;
        } else if gtype.eq_ignore_ascii_case("rrna") {
            entry.n_rrna += 1;
            summary.n_rrna += 1;
        } else if gtype.eq_ignore_ascii_case("ncrna")
            || gtype.eq_ignore_ascii_case("tmrna")
            || gtype.eq_ignore_ascii_case("crispr")
        {
            entry.n_ncrna += 1;
            summary.n_ncrna += 1;
        }
        line.clear();
    }
    Ok(summary)
}

#[inline]
fn contains_ascii_ci(haystack: &str, needle_lower: &str) -> bool {
    let h = haystack.as_bytes();
    let n = needle_lower.as_bytes();
    if n.len() > h.len() {
        return false;
    }
    h.windows(n.len())
        .any(|w| w.iter().zip(n.iter()).all(|(&a, &b)| a.to_ascii_lowercase() == b))
}

fn strip_gtdb_prefix(s: &str) -> &str {
    let b = s.as_bytes();
    if b.len() >= 3 && b[1] == b'_' && b[2] == b'_' {
        &s[3..]
    } else {
        s
    }
}

fn parse_lineage(raw: &str, strip_prefix: bool) -> Option<Lineage> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed.eq_ignore_ascii_case("unclassified") || trimmed == "NA" {
        return None;
    }
    let mut lin: Lineage = Default::default();
    let mut any = false;
    for (i, part) in trimmed.split(';').take(7).enumerate() {
        let mut t = part.trim();
        if strip_prefix {
            t = strip_gtdb_prefix(t);
        }
        if !t.is_empty() && !t.eq_ignore_ascii_case("unclassified") {
            lin[i] = t.to_string();
            any = true;
        }
    }
    if any {
        Some(lin)
    } else {
        None
    }
}

fn load_taxonomy(results: &Path, store: Option<&Path>) -> Result<TaxonomyData, String> {
    let mut td = TaxonomyData::default();

    // GTDB-Tk bin taxonomy
    let gtdb_candidates = [
        resolve_path(results, store, &["taxonomy", "gtdbtk", "gtdbtk_taxonomy.tsv"]),
        resolve_path(results, store, &["taxonomy", "gtdbtk", "gtdbtk.bac120.summary.tsv"]),
        resolve_path(results, store, &["taxonomy", "gtdbtk", "gtdbtk.ar53.summary.tsv"]),
    ];
    for cand in gtdb_candidates.into_iter().flatten() {
        let mut rdr = open_reader(&cand)?;
        let mut line = String::new();
        if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            continue;
        }
        trim_line_end(&mut line);
        let cols: Vec<&str> = line.split('\t').collect();
        let i_genome = cols.iter().position(|&c| c == "user_genome").unwrap_or(0);
        let Some(i_cls) = cols.iter().position(|&c| c == "classification") else {
            continue;
        };
        line.clear();
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            let parts: Vec<&str> = line.split('\t').collect();
            if let (Some(&g), Some(&cls)) = (parts.get(i_genome), parts.get(i_cls)) {
                if let Some(lin) = parse_lineage(cls, true) {
                    td.gtdbtk_bins.insert(g.to_string(), lin);
                }
            }
            line.clear();
        }
    }

    // Kaiju contig taxonomy
    if let Some(p) = resolve_path(results, store, &["taxonomy", "kaiju", "kaiju_contigs.tsv"]) {
        load_contig_tax_tsv(&p, false, false, &mut td.kaiju)?;
    }
    // Kraken2 contig taxonomy (status == C, strip GTDB prefix)
    if let Some(p) = resolve_path(results, store, &["taxonomy", "kraken2", "kraken2_contigs.tsv"]) {
        load_contig_tax_tsv(&p, true, true, &mut td.kraken2)?;
    }
    // SendSketch contig taxonomy (status == C, strip GTDB prefix)
    if let Some(p) = resolve_path(results, store, &["taxonomy", "sendsketch", "sendsketch_contigs.tsv"]) {
        load_contig_tax_tsv(&p, true, true, &mut td.sendsketch)?;
    }
    // rRNA contig taxonomy
    if let Some(p) = resolve_path(results, store, &["taxonomy", "rrna", "rrna_contigs.tsv"]) {
        let mut rdr = open_reader(&p)?;
        let mut line = String::new();
        if rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            let cols: Vec<&str> = line.split('\t').collect();
            let i_cid = cols.iter().position(|&c| c == "contig_id").unwrap_or(0);
            let i_ssu = cols.iter().position(|&c| c == "best_ssu_taxonomy");
            let i_lsu = cols.iter().position(|&c| c == "best_lsu_taxonomy");
            line.clear();
            while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
                trim_line_end(&mut line);
                let parts: Vec<&str> = line.split('\t').collect();
                if let Some(&cid) = parts.get(i_cid) {
                    let ssu = i_ssu.and_then(|j| parts.get(j).copied()).unwrap_or("");
                    let lsu = i_lsu.and_then(|j| parts.get(j).copied()).unwrap_or("");
                    let raw = if !ssu.is_empty() { ssu } else { lsu };
                    if let Some(lin) = parse_lineage(raw, false) {
                        td.rrna.insert(cid.to_string(), lin);
                    }
                }
                line.clear();
            }
        }
    }

    Ok(td)
}

fn load_contig_tax_tsv(
    path: &Path,
    require_classified: bool,
    strip_prefix: bool,
    out: &mut HashMap<String, Lineage>,
) -> Result<(), String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
        return Ok(());
    }
    trim_line_end(&mut line);
    let cols: Vec<&str> = line.split('\t').collect();
    let i_cid = cols.iter().position(|&c| c == "contig_id").unwrap_or(0);
    let i_status = cols.iter().position(|&c| c == "status");
    let Some(i_lin) = cols.iter().position(|&c| c == "lineage") else {
        return Ok(());
    };
    line.clear();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        let parts: Vec<&str> = line.split('\t').collect();
        if require_classified {
            if let Some(st_i) = i_status {
                if parts.get(st_i).copied() != Some("C") {
                    line.clear();
                    continue;
                }
            }
        }
        if let (Some(&cid), Some(&raw)) = (parts.get(i_cid), parts.get(i_lin)) {
            if let Some(lin) = parse_lineage(raw, strip_prefix) {
                out.insert(cid.to_string(), lin);
            }
        }
        line.clear();
    }
    Ok(())
}

fn load_mge(results: &Path, store: Option<&Path>) -> Result<MgeData, String> {
    let mut m = MgeData::default();
    if let Some(p) = resolve_path(results, store, &["mge", "genomad", "virus_summary.tsv"]) {
        m.present = true;
        let ids = read_col_by_name(&p, "seq_name", 0)?;
        m.n_virus = ids.len();
        m.virus_contigs.extend(ids);
    }
    if let Some(p) = resolve_path(results, store, &["mge", "genomad", "plasmid_summary.tsv"]) {
        m.present = true;
        let ids = read_col_by_name(&p, "seq_name", 0)?;
        m.n_plasmid = ids.len();
        m.plasmid_contigs.extend(ids);
    }
    if let Some(p) = resolve_path(results, store, &["mge", "defensefinder", "systems.tsv"]) {
        m.present = true;
        let sids = read_col_by_name(&p, "sys_id", 0)?;
        m.n_defense = sids.len();
        for sid in sids {
            let mut it = sid.split('_');
            let contig = match (it.next(), it.next()) {
                (Some(a), Some(b)) => format!("{a}_{b}"),
                _ => sid,
            };
            *m.defense_per_contig.entry(contig).or_insert(0) += 1;
        }
    }
    if let Some(p) = resolve_path(results, store, &["mge", "integrons", "integrons.tsv"]) {
        m.present = true;
        let ids = read_col_by_name(&p, "ID_replicon", 0)?;
        m.n_integron = ids.len();
        m.integron_contigs.extend(ids);
    }
    Ok(m)
}

fn read_col_by_name(path: &Path, col_name: &str, fallback: usize) -> Result<Vec<String>, String> {
    let mut rdr = open_reader(path)?;
    let mut line = String::new();
    let mut header_idx = fallback;
    let mut saw_header = false;
    let mut out = Vec::new();
    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            line.clear();
            continue;
        }
        if !saw_header {
            saw_header = true;
            let cols: Vec<&str> = line.split('\t').collect();
            if let Some(pos) = cols.iter().position(|&c| c == col_name) {
                header_idx = pos;
                line.clear();
                continue;
            }
        }
        if let Some(val) = line.split('\t').nth(header_idx) {
            if !val.is_empty() {
                out.push(val.to_string());
            }
        }
        line.clear();
    }
    Ok(out)
}

fn load_eukaryotic(results: &Path, store: Option<&Path>) -> Result<EukData, String> {
    let mut e = EukData::default();
    if let Some(p) = resolve_path(results, store, &["eukaryotic", "tiara", "tiara_output.tsv"]) {
        e.present = true;
        let mut rdr = open_reader(&p)?;
        let mut line = String::new();
        let mut first = true;
        while rdr.read_line(&mut line).map_err(|err| err.to_string())? > 0 {
            trim_line_end(&mut line);
            if first {
                first = false;
                if line.starts_with("sequence_id\t") {
                    line.clear();
                    continue;
                }
            }
            let mut it = line.split('\t');
            if let (Some(cid), Some(cls)) = (it.next(), it.next()) {
                let cid_clean = cid.split_whitespace().next().unwrap_or(cid);
                let cls_clean = cls.trim();
                if !cid_clean.is_empty() && !cls_clean.is_empty() {
                    e.tiara.insert(cid_clean.to_string(), cls_clean.to_string());
                    *e.tiara_counts.entry(cls_clean.to_string()).or_insert(0) += 1;
                }
            }
            line.clear();
        }
    }
    if let Some(p) = resolve_path(
        results,
        store,
        &["eukaryotic", "whokaryote", "whokaryote_classifications.tsv"],
    ) {
        e.present = true;
        let mut rdr = open_reader(&p)?;
        let mut line = String::new();
        let mut first = true;
        while rdr.read_line(&mut line).map_err(|err| err.to_string())? > 0 {
            trim_line_end(&mut line);
            if first {
                first = false;
                if line.contains("prediction") || line.starts_with("contig") {
                    line.clear();
                    continue;
                }
            }
            let mut it = line.split('\t');
            if let (Some(cid), Some(cls)) = (it.next(), it.next()) {
                if !cid.is_empty() && !cls.is_empty() {
                    e.whokaryote.insert(cid.to_string(), cls.to_string());
                    *e.whokaryote_counts.entry(cls.to_string()).or_insert(0) += 1;
                }
            }
            line.clear();
        }
    }
    Ok(e)
}

fn load_kegg(results: &Path, store: Option<&Path>) -> Result<KeggData, String> {
    let Some(p) = resolve_path(
        results,
        store,
        &["metabolism", "modules", "module_completeness.tsv"],
    ) else {
        return Ok(KeggData::default());
    };
    let mut kd = KeggData {
        present: true,
        ..Default::default()
    };
    let mut rdr = open_reader(&p)?;
    let mut line = String::new();
    if rdr.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
        return Ok(kd);
    }
    trim_line_end(&mut line);
    let cols: Vec<&str> = line.split('\t').collect();
    // Format: module, name, [category,] bin1, bin2, ... OR bin, module, completeness
    if cols.len() >= 3 && cols[0] == "bin" && cols[1] == "module" {
        let mut mods = HashSet::new();
        line.clear();
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() >= 3 {
                mods.insert(parts[1].to_string());
                if parts[2].parse::<f64>().unwrap_or(0.0) >= 0.75 {
                    *kd.complete_per_bin.entry(parts[0].to_string()).or_insert(0) += 1;
                }
            }
            line.clear();
        }
        kd.n_modules = mods.len();
    } else {
        let start_col = cols
            .iter()
            .position(|&c| !matches!(c, "module" | "module_id" | "name" | "category" | "pathway"))
            .unwrap_or(cols.len());
        let bin_names: Vec<String> = cols[start_col..].iter().map(|s| s.to_string()).collect();
        line.clear();
        while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
            trim_line_end(&mut line);
            if line.is_empty() {
                line.clear();
                continue;
            }
            kd.n_modules += 1;
            let parts: Vec<&str> = line.split('\t').collect();
            for (bi, bname) in bin_names.iter().enumerate() {
                if let Some(v) = parts.get(start_col + bi).and_then(|s| s.parse::<f64>().ok()) {
                    if v >= 0.75 {
                        *kd.complete_per_bin.entry(bname.clone()).or_insert(0) += 1;
                    }
                }
            }
            line.clear();
        }
    }
    Ok(kd)
}

fn compute_n50_l50(lengths: &[u64]) -> (u64, usize, u64, usize) {
    if lengths.is_empty() {
        return (0, 0, 0, 0);
    }
    let mut sorted = lengths.to_vec();
    sorted.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = sorted.iter().sum();
    let half = (total + 1) / 2;
    let ninety = ((total as f64) * 0.9).ceil() as u64;
    let mut cum = 0u64;
    let mut n50 = 0u64;
    let mut l50 = 0usize;
    let mut n90 = 0u64;
    let mut l90 = 0usize;
    for (idx, &len) in sorted.iter().enumerate() {
        cum += len;
        if l50 == 0 && cum >= half {
            n50 = len;
            l50 = idx + 1;
        }
        if l90 == 0 && cum >= ninety {
            n90 = len;
            l90 = idx + 1;
            break;
        }
    }
    (n50, l50, n90, l90)
}

fn majority_vote_lineage(
    contig_indices: &[usize],
    contigs: &[ContigInfo],
    tax_map: &HashMap<String, Lineage>,
) -> Option<Lineage> {
    let mut weights: HashMap<&Lineage, u64> = HashMap::new();
    for &ci in contig_indices {
        let c = &contigs[ci];
        if let Some(lin) = tax_map.get(&c.id) {
            *weights.entry(lin).or_insert(0) += c.length.max(1);
        }
    }
    weights
        .into_iter()
        .max_by(|(la, wa), (lb, wb)| wa.cmp(wb).then_with(|| lb.cmp(la)))
        .map(|(l, _)| l.clone())
}

fn write_lineage_obj(jb: &mut JsonBuf, lin: &Lineage) {
    jb.push_char('{');
    let mut need = false;
    for (i, rank) in TAX_RANKS.iter().enumerate() {
        if !lin[i].is_empty() {
            jb.push_comma_if(&mut need);
            jb.push_key(rank);
            jb.push_str(&lin[i]);
        }
    }
    jb.push_char('}');
}

fn write_star_metrics_obj(jb: &mut JsonBuf, sm: &StarMetrics) {
    jb.push_char('{');
    jb.push_key("binner");
    jb.push_str(&sm.binner);
    jb.push_raw(",\"hq\":");
    jb.push_usize(sm.hq);
    jb.push_raw(",\"mq\":");
    jb.push_usize(sm.mq);
    jb.push_raw(",\"lq\":");
    jb.push_usize(sm.lq);
    jb.push_raw(",\"mq_plus\":");
    jb.push_usize(sm.mq_plus);
    jb.push_raw(",\"contigs_total\":");
    jb.push_u64(sm.contigs_total);
    jb.push_raw(",\"contigs_in_hqmq\":");
    jb.push_u64(sm.contigs_in_hqmq);
    jb.push_raw(",\"contigs_out_hqmq\":");
    jb.push_u64(sm.contigs_out_hqmq);
    jb.push_raw(",\"contigs_in_pct\":");
    jb.push_f64_round(sm.contigs_in_pct, 4);
    jb.push_raw(",\"contigs_out_pct\":");
    jb.push_f64_round(sm.contigs_out_pct, 4);
    jb.push_raw(",\"bp_total\":");
    jb.push_u64(sm.bp_total);
    jb.push_raw(",\"bp_in_hqmq\":");
    jb.push_u64(sm.bp_in_hqmq);
    jb.push_raw(",\"bp_out_hqmq\":");
    jb.push_u64(sm.bp_out_hqmq);
    jb.push_raw(",\"bp_in_pct\":");
    jb.push_f64_round(sm.bp_in_pct, 4);
    jb.push_raw(",\"bp_out_pct\":");
    jb.push_f64_round(sm.bp_out_pct, 4);
    jb.push_raw(",\"depth_proxy_total\":");
    jb.push_f64_round(sm.depth_proxy_total, 2);
    jb.push_raw(",\"depth_proxy_in_hqmq\":");
    jb.push_f64_round(sm.depth_proxy_in_hqmq, 2);
    jb.push_raw(",\"depth_proxy_out_hqmq\":");
    jb.push_f64_round(sm.depth_proxy_out_hqmq, 2);
    jb.push_raw(",\"depth_proxy_in_pct\":");
    jb.push_f64_round(sm.depth_proxy_in_pct, 4);
    jb.push_raw(",\"depth_proxy_out_pct\":");
    jb.push_f64_round(sm.depth_proxy_out_pct, 4);
    jb.push_raw(",\"binned_any_contigs\":");
    jb.push_u64(sm.binned_any_contigs);
    jb.push_raw(",\"binned_any_bp\":");
    jb.push_u64(sm.binned_any_bp);
    jb.push_raw(",\"binned_any_bp_pct\":");
    jb.push_f64_round(sm.binned_any_bp_pct, 4);
    jb.push_char('}');
}

#[derive(Default)]
struct SunburstNode {
    bp: u64,
    count: u64,
    children: BTreeMap<String, SunburstNode>,
}

impl SunburstNode {
    fn insert(&mut self, lin: &Lineage, bp: u64) {
        self.bp += bp;
        self.count += 1;
        let mut cur = self;
        for taxon in lin.iter().take(6) {
            if taxon.is_empty() {
                break;
            }
            cur = cur.children.entry(taxon.clone()).or_default();
            cur.bp += bp;
            cur.count += 1;
        }
    }

    fn write_json(&self, name: &str, jb: &mut JsonBuf) {
        jb.push_char('{');
        jb.push_key("name");
        jb.push_str(name);
        jb.push_raw(",\"bp\":");
        jb.push_u64(self.bp);
        jb.push_raw(",\"count\":");
        jb.push_u64(self.count);
        if !self.children.is_empty() {
            jb.push_raw(",\"children\":[");
            let mut kids: Vec<(&String, &SunburstNode)> = self.children.iter().collect();
            kids.sort_by(|a, b| b.1.bp.cmp(&a.1.bp).then_with(|| a.0.cmp(b.0)));
            for (i, (k, v)) in kids.into_iter().enumerate() {
                if i > 0 {
                    jb.push_char(',');
                }
                v.write_json(k, jb);
            }
            jb.push_char(']');
        }
        jb.push_char('}');
    }
}

pub fn run_mag_viz(cfg: &MagVizConfig) -> Result<(), String> {
    let t0 = Instant::now();
    let mut in_refs: Vec<(&str, &Path)> = Vec::new();
    if let Some(ref p) = cfg.fasta_override {
        in_refs.push(("--fasta", p.as_path()));
    }
    if let Some(ref p) = cfg.depths_override {
        in_refs.push(("--depths", p.as_path()));
    }
    if let Some(ref p) = cfg.checkm2_override {
        in_refs.push(("--checkm2", p.as_path()));
    }
    for (_, p) in &cfg.extra_bins {
        in_refs.push(("--bins", p.as_path()));
    }
    let mut out_owned: Vec<(&str, PathBuf)> = Vec::new();
    for name in ["star_metrics.json", "summary.json", "bins.json", "taxonomy.json", "contigs.json"] {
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

    let results = cfg.results_dir.as_path();
    let store = cfg.store_dir.as_deref();

    // Parallel ingestion across up to cfg.threads worker threads.
    let (asm_res, dep_res, ann_res, cm_res, ds_res, bin_res, tax_res, mge_res, euk_res, kegg_res) =
        if cfg.threads >= 2 {
            thread::scope(|s| {
                let h_group1 = s.spawn(|| {
                    let asm = load_assembly(results, store, cfg.fasta_override.as_deref());
                    let ann = load_annotations(results, store);
                    (asm, ann)
                });
                let h_group2 = s.spawn(|| {
                    let dep = load_depths(results, store, cfg.depths_override.as_deref());
                    let cm = load_checkm2(results, store, cfg.checkm2_override.as_deref());
                    let ds = load_dastool_scg(results, store);
                    let bins = load_all_binners(results, store, &cfg.extra_bins);
                    let tax = load_taxonomy(results, store);
                    let mge = load_mge(results, store);
                    let euk = load_eukaryotic(results, store);
                    let kegg = load_kegg(results, store);
                    (dep, cm, ds, bins, tax, mge, euk, kegg)
                });
                let (asm, ann) = h_group1.join().unwrap();
                let (dep, cm, ds, bins, tax, mge, euk, kegg) = h_group2.join().unwrap();
                (asm, dep, ann, cm, ds, bins, tax, mge, euk, kegg)
            })
        } else {
            (
                load_assembly(results, store, cfg.fasta_override.as_deref()),
                load_depths(results, store, cfg.depths_override.as_deref()),
                load_annotations(results, store),
                load_checkm2(results, store, cfg.checkm2_override.as_deref()),
                load_dastool_scg(results, store),
                load_all_binners(results, store, &cfg.extra_bins),
                load_taxonomy(results, store),
                load_mge(results, store),
                load_eukaryotic(results, store),
                load_kegg(results, store),
            )
        };

    let (asm_rows, has_assembly) = asm_res?;
    let depths = dep_res?;
    let ann = ann_res?;
    let (checkm2, has_checkm2) = cm_res?;
    let dastool_scg = ds_res?;
    let binners = bin_res?;
    let tax = tax_res?;
    let mge = mge_res?;
    let euk = euk_res?;
    let kegg = kegg_res?;

    // Assemble unified contig vector.
    let n_samples = depths.samples.len();
    let mut contigs: Vec<ContigInfo> = if !asm_rows.is_empty() {
        asm_rows
            .into_iter()
            .map(|(id, length, gc_pct)| {
                let (total_depth, sample_depths) = match depths.per_contig.get(&id) {
                    Some(&(_, td, ref sd)) => (td, sd.clone()),
                    None => (0.0, vec![0.0; n_samples]),
                };
                ContigInfo {
                    id,
                    length,
                    gc_pct,
                    total_depth,
                    sample_depths,
                }
            })
            .collect()
    } else {
        depths
            .order
            .iter()
            .filter_map(|cid| {
                depths.per_contig.get(cid).map(|&(len, td, ref sd)| ContigInfo {
                    id: cid.clone(),
                    length: len,
                    gc_pct: 0.0,
                    total_depth: td,
                    sample_depths: sd.clone(),
                })
            })
            .collect()
    };

    let contig_idx: HashMap<String, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.id.clone(), i))
        .collect();

    // Assembly summary statistics.
    let lengths: Vec<u64> = contigs.iter().map(|c| c.length).collect();
    let total_bp: u64 = lengths.iter().sum();
    let (n50, l50, n90, l90) = compute_n50_l50(&lengths);
    let max_len = lengths.iter().copied().max().unwrap_or(0);
    let min_len = lengths.iter().copied().min().unwrap_or(0);
    let mean_len = if !lengths.is_empty() {
        total_bp as f64 / lengths.len() as f64
    } else {
        0.0
    };
    let weighted_gc = if total_bp > 0 {
        contigs
            .iter()
            .map(|c| c.gc_pct * c.length as f64)
            .sum::<f64>()
            / total_bp as f64
    } else {
        0.0
    };
    let mut n_ge_1k = 0u64;
    let mut bp_ge_1k = 0u64;
    let mut n_ge_2500 = 0u64;
    let mut bp_ge_2500 = 0u64;
    let mut total_dp = 0.0f64;
    let mut elig_dp = 0.0f64;
    let mut depth_sum = 0.0f64;
    for c in &contigs {
        let dp = c.length as f64 * c.total_depth;
        total_dp += dp;
        depth_sum += c.total_depth;
        if c.length >= cfg.min_star_len {
            n_ge_1k += 1;
            bp_ge_1k += c.length;
            elig_dp += dp;
        }
        if c.length >= 2500 {
            n_ge_2500 += 1;
            bp_ge_2500 += c.length;
        }
    }
    let mean_contig_depth = if !contigs.is_empty() {
        depth_sum / contigs.len() as f64
    } else {
        0.0
    };

    // Determine primary binner.
    let primary_binner: Option<String> = if let Some(ref pb) = cfg.primary_binner {
        Some(pb.clone())
    } else {
        let priority = [
            "binette", "magscot", "dastool", "metabat", "semibin", "comebin", "vamb", "vamb_tax",
            "lorbin", "maxbin",
        ];
        priority
            .iter()
            .find(|&&p| binners.contains_key(p))
            .map(|&s| s.to_string())
            .or_else(|| binners.keys().next().cloned())
    };

    // Per-binner bin stats and star metrics.
    struct BinRecord {
        name: String,
        binner: String,
        is_consensus: bool,
        quality: QualityTier,
        quality_source: &'static str,
        completeness: Option<f64>,
        contamination: Option<f64>,
        coding_density: Option<f64>,
        gc_pct: f64,
        size_bp: u64,
        n_contigs: usize,
        n50: u64,
        max_contig_len: u64,
        mean_depth: f64,
        depth_proxy: f64,
        sample_depths: Vec<f64>,
        gtdbtk: Option<Lineage>,
        kaiju: Option<Lineage>,
        kraken2: Option<Lineage>,
        sendsketch: Option<Lineage>,
        rrna: Option<Lineage>,
        n_cds: u32,
        n_hypo: u32,
        n_trna: u32,
        n_rrna: u32,
        n_ncrna: u32,
        n_virus: u32,
        n_plasmid: u32,
        n_defense: u32,
        n_integron: u32,
        kegg_complete: Option<usize>,
    }

    let mut all_bins: Vec<BinRecord> = Vec::new();
    let mut star_by_binner: BTreeMap<String, StarMetrics> = BTreeMap::new();
    let mut binner_overview: BTreeMap<String, (usize, usize, usize, usize, u64, u64)> =
        BTreeMap::new();

    for (binner_name, c2b) in &binners {
        let is_consensus = CONSENSUS_BINNERS.contains(&binner_name.as_str());
        let mut by_bin: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        for (cid, bname) in c2b {
            if let Some(&ci) = contig_idx.get(cid) {
                by_bin.entry(bname.clone()).or_default().push(ci);
            }
        }

        let mut bin_tiers: HashMap<String, QualityTier> = HashMap::with_capacity(by_bin.len());
        let mut binned_contigs = 0u64;
        let mut binned_bp = 0u64;
        let mut hq_c = 0usize;
        let mut mq_c = 0usize;
        let mut lq_c = 0usize;

        for (bname, indices) in &by_bin {
            let short = bname.strip_prefix("dastool-").unwrap_or(bname);
            let cm_row = checkm2.get(bname).or_else(|| checkm2.get(short));
            let (quality, q_src, comp, cont, cd, cm_gc) = if let Some(r) = cm_row {
                (
                    classify_quality(r.completeness, r.contamination),
                    "checkm2",
                    Some(r.completeness),
                    Some(r.contamination),
                    r.coding_density,
                    r.gc_content.map(|g| if g <= 1.0 { g * 100.0 } else { g }),
                )
            } else if let Some(ds) = dastool_scg.get(bname).or_else(|| dastool_scg.get(short)) {
                (
                    classify_quality(ds.scg_completeness, ds.scg_redundancy),
                    "dastool_scg",
                    Some(ds.scg_completeness),
                    Some(ds.scg_redundancy),
                    None,
                    None,
                )
            } else {
                (QualityTier::Unscored, "none", None, None, None, None)
            };

            match quality {
                QualityTier::Hq => hq_c += 1,
                QualityTier::Mq => mq_c += 1,
                QualityTier::Lq => lq_c += 1,
                QualityTier::Unscored => {}
            }
            bin_tiers.insert(bname.clone(), quality.clone());

            let mut blens: Vec<u64> = Vec::with_capacity(indices.len());
            let mut size_bp = 0u64;
            let mut gc_w = 0.0f64;
            let mut dp = 0.0f64;
            let mut s_dp = vec![0.0f64; n_samples];
            let mut n_cds = 0u32;
            let mut n_hypo = 0u32;
            let mut n_trna = 0u32;
            let mut n_rrna = 0u32;
            let mut n_ncrna = 0u32;
            let mut n_virus = 0u32;
            let mut n_plasmid = 0u32;
            let mut n_defense = 0u32;
            let mut n_integron = 0u32;

            for &ci in indices {
                let c = &contigs[ci];
                blens.push(c.length);
                size_bp += c.length;
                gc_w += c.gc_pct * c.length as f64;
                dp += c.total_depth * c.length as f64;
                for (si, &sd) in c.sample_depths.iter().enumerate() {
                    s_dp[si] += sd * c.length as f64;
                }
                if let Some(g) = ann.per_contig.get(&c.id) {
                    n_cds += g.n_cds;
                    n_hypo += g.n_hypo;
                    n_trna += g.n_trna;
                    n_rrna += g.n_rrna;
                    n_ncrna += g.n_ncrna;
                }
                if mge.virus_contigs.contains(&c.id) {
                    n_virus += 1;
                }
                if mge.plasmid_contigs.contains(&c.id) {
                    n_plasmid += 1;
                }
                if let Some(&dc) = mge.defense_per_contig.get(&c.id) {
                    n_defense += dc;
                }
                if mge.integron_contigs.contains(&c.id) {
                    n_integron += 1;
                }
            }

            binned_contigs += indices.len() as u64;
            binned_bp += size_bp;
            let (bn50, _, _, _) = compute_n50_l50(&blens);
            let bmax = blens.iter().copied().max().unwrap_or(0);
            let mean_depth = if size_bp > 0 { dp / size_bp as f64 } else { 0.0 };
            let sample_depths = if size_bp > 0 {
                s_dp.into_iter().map(|v| v / size_bp as f64).collect()
            } else {
                s_dp
            };
            let gc_pct = if size_bp > 0 && gc_w > 0.0 {
                gc_w / size_bp as f64
            } else {
                cm_gc.unwrap_or(0.0)
            };

            let gtdbtk = tax
                .gtdbtk_bins
                .get(bname)
                .or_else(|| tax.gtdbtk_bins.get(short))
                .cloned();
            let kaiju = majority_vote_lineage(indices, &contigs, &tax.kaiju);
            let kraken2 = majority_vote_lineage(indices, &contigs, &tax.kraken2);
            let sendsketch = majority_vote_lineage(indices, &contigs, &tax.sendsketch);
            let rrna = majority_vote_lineage(indices, &contigs, &tax.rrna);
            let kegg_complete = if kegg.present {
                Some(
                    kegg.complete_per_bin
                        .get(bname)
                        .or_else(|| kegg.complete_per_bin.get(short))
                        .copied()
                        .unwrap_or(0),
                )
            } else {
                None
            };

            all_bins.push(BinRecord {
                name: bname.clone(),
                binner: binner_name.clone(),
                is_consensus,
                quality,
                quality_source: q_src,
                completeness: comp,
                contamination: cont,
                coding_density: cd,
                gc_pct,
                size_bp,
                n_contigs: indices.len(),
                n50: bn50,
                max_contig_len: bmax,
                mean_depth,
                depth_proxy: dp,
                sample_depths,
                gtdbtk,
                kaiju,
                kraken2,
                sendsketch,
                rrna,
                n_cds,
                n_hypo,
                n_trna,
                n_rrna,
                n_ncrna,
                n_virus,
                n_plasmid,
                n_defense,
                n_integron,
                kegg_complete,
            });
        }

        binner_overview.insert(
            binner_name.clone(),
            (by_bin.len(), hq_c, mq_c, lq_c, binned_contigs, binned_bp),
        );
        let sm = compute_star_metrics(binner_name, &contigs, c2b, &bin_tiers, cfg.min_star_len);
        star_by_binner.insert(binner_name.clone(), sm);
    }

    // Sort bins deterministically: binner asc, completeness desc, name asc.
    all_bins.sort_by(|a, b| {
        a.binner
            .cmp(&b.binner)
            .then_with(|| {
                b.completeness
                    .unwrap_or(-1.0)
                    .partial_cmp(&a.completeness.unwrap_or(-1.0))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| a.name.cmp(&b.name))
    });

    // Taxonomy sources list.
    let mut tax_sources: Vec<String> = Vec::new();
    if !tax.gtdbtk_bins.is_empty() {
        tax_sources.push("gtdbtk".to_string());
    }
    if !tax.kaiju.is_empty() {
        tax_sources.push("kaiju".to_string());
    }
    if !tax.kraken2.is_empty() {
        tax_sources.push("kraken2".to_string());
    }
    if !tax.sendsketch.is_empty() {
        tax_sources.push("sendsketch".to_string());
    }
    if !tax.rrna.is_empty() {
        tax_sources.push("rrna".to_string());
    }

    // 1. Write star_metrics.json
    let star_json = {
        let mut jb = JsonBuf::with_capacity(4096);
        jb.push_char('{');
        jb.push_raw("\"schema_version\":\"1.0\",\"min_contig_len\":");
        jb.push_u64(cfg.min_star_len);
        jb.push_raw(",\"hq_criteria\":\"completeness >= 90.0 && contamination <= 5.0\"");
        jb.push_raw(",\"mq_criteria\":\"completeness >= 50.0 && contamination <= 10.0\"");
        jb.push_raw(",\"primary_binner\":");
        jb.push_opt_str(primary_binner.as_deref());
        jb.push_raw(",\"eligible_totals\":{\"contigs\":");
        jb.push_u64(n_ge_1k);
        jb.push_raw(",\"bp\":");
        jb.push_u64(bp_ge_1k);
        jb.push_raw(",\"depth_proxy\":");
        jb.push_f64_round(elig_dp, 2);
        jb.push_char('}');
        if let Some(ref pb) = primary_binner {
            if let Some(sm) = star_by_binner.get(pb) {
                jb.push_raw(",\"primary\":");
                write_star_metrics_obj(&mut jb, sm);
            }
        }
        jb.push_raw(",\"by_binner\":{");
        for (i, (k, sm)) in star_by_binner.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_key(k);
            write_star_metrics_obj(&mut jb, sm);
        }
        jb.push_raw("}}");
        jb.into_string()
    };
    write_json_file(cfg.output_dir.join("star_metrics.json"), &star_json, cfg.gzip)?;

    // 2. Write summary.json
    let summary_json = {
        let mut jb = JsonBuf::with_capacity(8192);
        jb.push_char('{');
        jb.push_raw("\"schema_version\":\"1.0\",\"results_dir\":");
        jb.push_str(&cfg.results_dir.display().to_string());
        jb.push_raw(",\"assembly\":{\"n_contigs\":");
        jb.push_usize(contigs.len());
        jb.push_raw(",\"total_bp\":");
        jb.push_u64(total_bp);
        jb.push_raw(",\"n50\":");
        jb.push_u64(n50);
        jb.push_raw(",\"l50\":");
        jb.push_usize(l50);
        jb.push_raw(",\"n90\":");
        jb.push_u64(n90);
        jb.push_raw(",\"l90\":");
        jb.push_usize(l90);
        jb.push_raw(",\"max_len\":");
        jb.push_u64(max_len);
        jb.push_raw(",\"min_len\":");
        jb.push_u64(min_len);
        jb.push_raw(",\"mean_len\":");
        jb.push_f64_round(mean_len, 2);
        jb.push_raw(",\"gc_pct\":");
        jb.push_f64_round(weighted_gc, 3);
        jb.push_raw(",\"n_contigs_ge_1kb\":");
        jb.push_u64(n_ge_1k);
        jb.push_raw(",\"bp_ge_1kb\":");
        jb.push_u64(bp_ge_1k);
        jb.push_raw(",\"n_contigs_ge_2500\":");
        jb.push_u64(n_ge_2500);
        jb.push_raw(",\"bp_ge_2500\":");
        jb.push_u64(bp_ge_2500);
        jb.push_raw("},\"samples\":");
        jb.push_str_slice(&depths.samples);
        jb.push_raw(",\"depth\":{\"total_bp_x_depth\":");
        jb.push_f64_round(total_dp, 2);
        jb.push_raw(",\"eligible_1kb_bp_x_depth\":");
        jb.push_f64_round(elig_dp, 2);
        jb.push_raw(",\"mean_contig_depth\":");
        jb.push_f64_round(mean_contig_depth, 4);
        jb.push_raw("},\"primary_binner\":");
        jb.push_opt_str(primary_binner.as_deref());
        jb.push_raw(",\"bins_overview\":{\"n_bins_total\":");
        jb.push_usize(all_bins.len());
        jb.push_raw(",\"by_binner\":{");
        for (i, (bname, &(nb, hq, mq, lq, bc, bbp))) in binner_overview.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_key(bname);
            jb.push_raw("{\"n_bins\":");
            jb.push_usize(nb);
            jb.push_raw(",\"hq\":");
            jb.push_usize(hq);
            jb.push_raw(",\"mq\":");
            jb.push_usize(mq);
            jb.push_raw(",\"lq\":");
            jb.push_usize(lq);
            jb.push_raw(",\"binned_contigs\":");
            jb.push_u64(bc);
            jb.push_raw(",\"binned_bp\":");
            jb.push_u64(bbp);
            jb.push_char('}');
        }
        jb.push_raw("}},\"star_metrics_primary\":");
        if let Some(sm) = primary_binner.as_deref().and_then(|p| star_by_binner.get(p)) {
            write_star_metrics_obj(&mut jb, sm);
        } else {
            jb.push_null();
        }
        jb.push_raw(",\"annotations\":{\"present\":");
        jb.push_bool(ann.source.is_some());
        jb.push_raw(",\"source\":");
        jb.push_opt_str(ann.source.as_deref());
        jb.push_raw(",\"n_cds\":");
        jb.push_u64(ann.n_cds);
        jb.push_raw(",\"n_hypo\":");
        jb.push_u64(ann.n_hypo);
        let hypo_pct = if ann.n_cds > 0 {
            ann.n_hypo as f64 * 100.0 / ann.n_cds as f64
        } else {
            0.0
        };
        jb.push_raw(",\"hypo_pct\":");
        jb.push_f64_round(hypo_pct, 2);
        jb.push_raw(",\"n_trna\":");
        jb.push_u64(ann.n_trna);
        jb.push_raw(",\"n_rrna\":");
        jb.push_u64(ann.n_rrna);
        jb.push_raw(",\"n_ncrna\":");
        jb.push_u64(ann.n_ncrna);
        jb.push_raw("},\"kegg\":{\"present\":");
        jb.push_bool(kegg.present);
        jb.push_raw(",\"n_modules\":");
        jb.push_usize(kegg.n_modules);
        jb.push_raw(",\"n_bins_with_modules\":");
        jb.push_usize(kegg.complete_per_bin.len());
        jb.push_raw("},\"mge\":{\"present\":");
        jb.push_bool(mge.present);
        jb.push_raw(",\"n_virus\":");
        jb.push_usize(mge.n_virus);
        jb.push_raw(",\"n_plasmid\":");
        jb.push_usize(mge.n_plasmid);
        jb.push_raw(",\"n_defense\":");
        jb.push_usize(mge.n_defense);
        jb.push_raw(",\"n_integron\":");
        jb.push_usize(mge.n_integron);
        jb.push_raw("},\"eukaryotic\":{\"present\":");
        jb.push_bool(euk.present);
        jb.push_raw(",\"tiara_counts\":{");
        for (i, (k, &v)) in euk.tiara_counts.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_key(k);
            jb.push_u64(v);
        }
        jb.push_raw("},\"whokaryote_counts\":{");
        for (i, (k, &v)) in euk.whokaryote_counts.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_key(k);
            jb.push_u64(v);
        }
        jb.push_raw("}},\"taxonomy_sources\":");
        jb.push_str_slice(&tax_sources);
        jb.push_raw(",\"modules_present\":{\"assembly\":");
        jb.push_bool(has_assembly);
        jb.push_raw(",\"depths\":");
        jb.push_bool(depths.present);
        jb.push_raw(",\"checkm2\":");
        jb.push_bool(has_checkm2);
        jb.push_raw(",\"annotation\":");
        jb.push_bool(ann.source.is_some());
        jb.push_raw(",\"gtdbtk\":");
        jb.push_bool(!tax.gtdbtk_bins.is_empty());
        jb.push_raw(",\"kaiju\":");
        jb.push_bool(!tax.kaiju.is_empty());
        jb.push_raw(",\"kraken2\":");
        jb.push_bool(!tax.kraken2.is_empty());
        jb.push_raw(",\"sendsketch\":");
        jb.push_bool(!tax.sendsketch.is_empty());
        jb.push_raw(",\"rrna\":");
        jb.push_bool(!tax.rrna.is_empty());
        jb.push_raw(",\"kegg\":");
        jb.push_bool(kegg.present);
        jb.push_raw(",\"mge\":");
        jb.push_bool(mge.present);
        jb.push_raw(",\"tiara\":");
        jb.push_bool(!euk.tiara.is_empty());
        jb.push_raw(",\"whokaryote\":");
        jb.push_bool(!euk.whokaryote.is_empty());
        jb.push_raw("}}");
        jb.into_string()
    };
    write_json_file(cfg.output_dir.join("summary.json"), &summary_json, cfg.gzip)?;

    // 3. Write bins.json
    let bins_json = {
        let mut jb = JsonBuf::with_capacity(all_bins.len() * 320 + 256);
        jb.push_raw("{\"schema_version\":\"1.0\",\"primary_binner\":");
        jb.push_opt_str(primary_binner.as_deref());
        jb.push_raw(",\"samples\":");
        jb.push_str_slice(&depths.samples);
        jb.push_raw(",\"bins\":[");
        for (i, b) in all_bins.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_char('{');
            jb.push_key("name");
            jb.push_str(&b.name);
            jb.push_raw(",\"binner\":");
            jb.push_str(&b.binner);
            jb.push_raw(",\"is_consensus\":");
            jb.push_bool(b.is_consensus);
            jb.push_raw(",\"quality\":");
            jb.push_str(b.quality.as_str());
            jb.push_raw(",\"quality_source\":");
            jb.push_str(b.quality_source);
            jb.push_raw(",\"completeness\":");
            jb.push_opt_f64(b.completeness, 2);
            jb.push_raw(",\"contamination\":");
            jb.push_opt_f64(b.contamination, 2);
            jb.push_raw(",\"coding_density\":");
            jb.push_opt_f64(b.coding_density, 4);
            jb.push_raw(",\"gc_pct\":");
            jb.push_f64_round(b.gc_pct, 3);
            jb.push_raw(",\"size_bp\":");
            jb.push_u64(b.size_bp);
            jb.push_raw(",\"n_contigs\":");
            jb.push_usize(b.n_contigs);
            jb.push_raw(",\"n50\":");
            jb.push_u64(b.n50);
            jb.push_raw(",\"max_contig_len\":");
            jb.push_u64(b.max_contig_len);
            jb.push_raw(",\"mean_depth\":");
            jb.push_f64_round(b.mean_depth, 4);
            jb.push_raw(",\"depth_proxy\":");
            jb.push_f64_round(b.depth_proxy, 2);
            jb.push_raw(",\"sample_depths\":{");
            for (si, sname) in depths.samples.iter().enumerate() {
                if si > 0 {
                    jb.push_char(',');
                }
                jb.push_key(sname);
                jb.push_f64_round(b.sample_depths[si], 4);
            }
            jb.push_raw("},\"taxonomy\":{");
            let mut tneed = false;
            for (src, lin_opt) in [
                ("gtdbtk", &b.gtdbtk),
                ("kaiju", &b.kaiju),
                ("kraken2", &b.kraken2),
                ("sendsketch", &b.sendsketch),
                ("rrna", &b.rrna),
            ] {
                if let Some(lin) = lin_opt {
                    jb.push_comma_if(&mut tneed);
                    jb.push_key(src);
                    write_lineage_obj(&mut jb, lin);
                }
            }
            let b_hypo_pct = if b.n_cds > 0 {
                b.n_hypo as f64 * 100.0 / b.n_cds as f64
            } else {
                0.0
            };
            jb.push_raw("},\"genes\":{\"n_cds\":");
            jb.push_u64(b.n_cds as u64);
            jb.push_raw(",\"n_hypo\":");
            jb.push_u64(b.n_hypo as u64);
            jb.push_raw(",\"hypo_pct\":");
            jb.push_f64_round(b_hypo_pct, 2);
            jb.push_raw(",\"n_trna\":");
            jb.push_u64(b.n_trna as u64);
            jb.push_raw(",\"n_rrna\":");
            jb.push_u64(b.n_rrna as u64);
            jb.push_raw(",\"n_ncrna\":");
            jb.push_u64(b.n_ncrna as u64);
            jb.push_raw("},\"mge\":{\"n_virus\":");
            jb.push_u64(b.n_virus as u64);
            jb.push_raw(",\"n_plasmid\":");
            jb.push_u64(b.n_plasmid as u64);
            jb.push_raw(",\"n_defense\":");
            jb.push_u64(b.n_defense as u64);
            jb.push_raw(",\"n_integron\":");
            jb.push_u64(b.n_integron as u64);
            jb.push_char('}');
            if let Some(kc) = b.kegg_complete {
                jb.push_raw(",\"kegg_modules_complete\":");
                jb.push_usize(kc);
            }
            jb.push_char('}');
        }
        jb.push_raw("]}");
        jb.into_string()
    };
    write_json_file(cfg.output_dir.join("bins.json"), &bins_json, cfg.gzip)?;

    // 4. Write taxonomy.json
    let tax_json = {
        let mut jb = JsonBuf::with_capacity(16384);
        jb.push_raw("{\"schema_version\":\"1.0\",\"ranks\":[");
        for (i, r) in TAX_RANKS.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_str(r);
        }
        jb.push_raw("],\"sources\":{");
        let mut sneed = false;

        // Bin-level GTDB-Tk taxonomy
        if !tax.gtdbtk_bins.is_empty() {
            jb.push_comma_if(&mut sneed);
            jb.push_key("gtdbtk");
            let mut rank_agg: [HashMap<String, (u64, u64, f64)>; 7] = Default::default();
            let mut root = SunburstNode::default();
            let mut n_cls = 0u64;
            let mut cls_bp = 0u64;
            let mut seen_bins: HashSet<&str> = HashSet::new();
            for b in &all_bins {
                if !seen_bins.insert(b.name.as_str()) {
                    continue;
                }
                if let Some(ref lin) = b.gtdbtk {
                    n_cls += 1;
                    cls_bp += b.size_bp;
                    root.insert(lin, b.size_bp);
                    for r in 0..7 {
                        if !lin[r].is_empty() {
                            let e = rank_agg[r].entry(lin[r].clone()).or_insert((0, 0, 0.0));
                            e.0 += 1;
                            e.1 += b.size_bp;
                            e.2 += b.depth_proxy;
                        }
                    }
                }
            }
            write_tax_source_json(&mut jb, "bins", n_cls, cls_bp, &rank_agg, &root);
        }

        // Contig-level taxonomy sources
        for (src_name, tmap) in [
            ("kaiju", &tax.kaiju),
            ("kraken2", &tax.kraken2),
            ("sendsketch", &tax.sendsketch),
            ("rrna", &tax.rrna),
        ] {
            if tmap.is_empty() {
                continue;
            }
            jb.push_comma_if(&mut sneed);
            jb.push_key(src_name);
            let mut rank_agg: [HashMap<String, (u64, u64, f64)>; 7] = Default::default();
            let mut root = SunburstNode::default();
            let mut n_cls = 0u64;
            let mut cls_bp = 0u64;
            for c in &contigs {
                if let Some(lin) = tmap.get(&c.id) {
                    n_cls += 1;
                    cls_bp += c.length;
                    let dp = c.length as f64 * c.total_depth;
                    root.insert(lin, c.length);
                    for r in 0..7 {
                        if !lin[r].is_empty() {
                            let e = rank_agg[r].entry(lin[r].clone()).or_insert((0, 0, 0.0));
                            e.0 += 1;
                            e.1 += c.length;
                            e.2 += dp;
                        }
                    }
                }
            }
            write_tax_source_json(&mut jb, "contigs", n_cls, cls_bp, &rank_agg, &root);
        }

        jb.push_raw("}}");
        jb.into_string()
    };
    write_json_file(cfg.output_dir.join("taxonomy.json"), &tax_json, cfg.gzip)?;

    // 5. Write compact columnar contigs.json
    let contigs_json = {
        let kept: Vec<&ContigInfo> = contigs
            .iter()
            .filter(|c| c.length >= cfg.min_contig_len)
            .collect();
        let n_kept = kept.len();
        let binner_names: Vec<String> = binners.keys().cloned().collect();

        // Build per-binner vocabularies (0 = "unbinned", 1.. = sorted bin names).
        let mut bin_vocabs: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut bin_cols: BTreeMap<String, Vec<u32>> = BTreeMap::new();
        for (bname, c2b) in &binners {
            let mut uniq: Vec<String> = c2b.values().cloned().collect::<HashSet<_>>().into_iter().collect();
            uniq.sort();
            let mut vocab = Vec::with_capacity(uniq.len() + 1);
            vocab.push("unbinned".to_string());
            let mut lookup: HashMap<String, u32> = HashMap::with_capacity(uniq.len());
            for (idx, u) in uniq.into_iter().enumerate() {
                lookup.insert(u.clone(), (idx + 1) as u32);
                vocab.push(u);
            }
            let col: Vec<u32> = kept
                .iter()
                .map(|c| {
                    c2b.get(&c.id)
                        .and_then(|bn| lookup.get(bn).copied())
                        .unwrap_or(0)
                })
                .collect();
            bin_vocabs.insert(bname.clone(), vocab);
            bin_cols.insert(bname.clone(), col);
        }

        let mut jb = JsonBuf::with_capacity(n_kept * 48 + 1024);
        jb.push_raw("{\"schema_version\":\"1.0\",\"min_contig_len\":");
        jb.push_u64(cfg.min_contig_len);
        jb.push_raw(",\"n_contigs_total\":");
        jb.push_usize(contigs.len());
        jb.push_raw(",\"n_contigs\":");
        jb.push_usize(n_kept);
        jb.push_raw(",\"samples\":");
        jb.push_str_slice(&depths.samples);
        jb.push_raw(",\"binners\":");
        jb.push_str_slice(&binner_names);
        jb.push_raw(",\"bin_vocab\":{");
        for (i, (bname, vocab)) in bin_vocabs.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_key(bname);
            jb.push_str_slice(vocab);
        }
        jb.push_raw("},\"columns\":{\"id\":[");
        for (i, c) in kept.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_str(&c.id);
        }
        jb.push_raw("],\"length\":[");
        for (i, c) in kept.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_u64(c.length);
        }
        jb.push_raw("],\"gc_pct\":[");
        for (i, c) in kept.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_f64_round(c.gc_pct, 2);
        }
        jb.push_raw("],\"depth\":[");
        for (i, c) in kept.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_f64_round(c.total_depth, 3);
        }
        jb.push_raw("],\"bins\":{");
        for (i, (bname, col)) in bin_cols.iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_key(bname);
            jb.push_u32_slice(col);
        }
        jb.push_char('}');

        if ann.source.is_some() {
            jb.push_raw(",\"n_cds\":[");
            for (i, c) in kept.iter().enumerate() {
                if i > 0 {
                    jb.push_char(',');
                }
                let n = ann.per_contig.get(&c.id).map(|g| g.n_cds).unwrap_or(0);
                jb.push_u64(n as u64);
            }
            jb.push_char(']');
        }
        if mge.present {
            jb.push_raw(",\"is_virus\":[");
            for (i, c) in kept.iter().enumerate() {
                if i > 0 {
                    jb.push_char(',');
                }
                jb.push_char(if mge.virus_contigs.contains(&c.id) { '1' } else { '0' });
            }
            jb.push_raw("],\"is_plasmid\":[");
            for (i, c) in kept.iter().enumerate() {
                if i > 0 {
                    jb.push_char(',');
                }
                jb.push_char(if mge.plasmid_contigs.contains(&c.id) { '1' } else { '0' });
            }
            jb.push_char(']');
        }
        if !euk.tiara.is_empty() {
            let mut tvocab: Vec<String> = vec!["".to_string()];
            let mut tmap_idx: HashMap<String, u32> = HashMap::new();
            for cls in euk.tiara_counts.keys() {
                tmap_idx.insert(cls.clone(), tvocab.len() as u32);
                tvocab.push(cls.clone());
            }
            jb.push_raw(",\"tiara_vocab\":");
            jb.push_str_slice(&tvocab);
            jb.push_raw(",\"tiara\":[");
            for (i, c) in kept.iter().enumerate() {
                if i > 0 {
                    jb.push_char(',');
                }
                let code = euk
                    .tiara
                    .get(&c.id)
                    .and_then(|s| tmap_idx.get(s).copied())
                    .unwrap_or(0);
                jb.push_u64(code as u64);
            }
            jb.push_char(']');
        }

        jb.push_raw("}}");
        jb.into_string()
    };
    write_json_file(cfg.output_dir.join("contigs.json"), &contigs_json, cfg.gzip)?;

    // Drop large temporary buffers cleanly after reporting summary.
    let elapsed = t0.elapsed().as_secs_f64();
    let pinfo = primary_binner
        .as_deref()
        .and_then(|p| star_by_binner.get(p))
        .map(|sm| {
            format!(
                "primary={} HQ={} MQ+={} out_contigs={}/{} ({:.2}%) out_bp={:.2}% out_dp={:.2}%",
                sm.binner,
                sm.hq,
                sm.mq_plus,
                sm.contigs_out_hqmq,
                sm.contigs_total,
                sm.contigs_out_pct,
                sm.bp_out_pct,
                sm.depth_proxy_out_pct
            )
        })
        .unwrap_or_else(|| "no bins".to_string());
    eprintln!(
        "[vizprep-rs] mag-viz: {} contigs ({:.2} Mb), {} bins across {} binners | {} ({:.3}s)",
        contigs.len(),
        total_bp as f64 / 1e6,
        all_bins.len(),
        binners.len(),
        pinfo,
        elapsed
    );
    // Avoid unused warning on mutability.
    let _ = &mut contigs;
    Ok(())
}

fn write_tax_source_json(
    jb: &mut JsonBuf,
    unit: &str,
    n_classified: u64,
    classified_bp: u64,
    rank_agg: &[HashMap<String, (u64, u64, f64)>; 7],
    root: &SunburstNode,
) {
    jb.push_raw("{\"unit\":");
    jb.push_str(unit);
    jb.push_raw(",\"n_classified\":");
    jb.push_u64(n_classified);
    jb.push_raw(",\"classified_bp\":");
    jb.push_u64(classified_bp);
    jb.push_raw(",\"by_rank\":{");
    for (r, rname) in TAX_RANKS.iter().enumerate() {
        if r > 0 {
            jb.push_char(',');
        }
        jb.push_key(rname);
        jb.push_char('[');
        let mut entries: Vec<(&String, &(u64, u64, f64))> = rank_agg[r].iter().collect();
        entries.sort_by(|a, b| b.1 .1.cmp(&a.1 .1).then_with(|| a.0.cmp(b.0)));
        for (i, (taxon, &(cnt, bp, dp))) in entries.into_iter().enumerate() {
            if i > 0 {
                jb.push_char(',');
            }
            jb.push_raw("{\"taxon\":");
            jb.push_str(taxon);
            jb.push_raw(",\"count\":");
            jb.push_u64(cnt);
            jb.push_raw(",\"bp\":");
            jb.push_u64(bp);
            jb.push_raw(",\"depth_proxy\":");
            jb.push_f64_round(dp, 2);
            jb.push_char('}');
        }
        jb.push_char(']');
    }
    jb.push_raw("},\"sunburst\":");
    root.write_json("root", jb);
    jb.push_char('}');
}
