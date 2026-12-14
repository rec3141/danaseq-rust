//! Loaders for host MAG bin assignments, candidate MGE lists/tables/FASTAs,
//! JGI or plain multi-sample depth tables, and Bakta/minced GFF3 annotations.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io;
use std::path::Path;

use crate::fasta::{encode_seq, load_fasta_filtered, Contig};
use crate::gzip::open_maybe_gz;

/// Metadata for a candidate MGE contig (plasmid or phage).
#[derive(Clone, Debug)]
pub struct MgeMeta {
    pub id: String,
    pub mge_type: String,
    pub topology: String,
}

/// A CRISPR repeat_region interval parsed from GFF3 (`0`-based half-open `[start, end)`).
#[derive(Clone, Debug)]
pub struct GffCrisprRegion {
    pub contig_id: String,
    pub start: usize,
    pub end: usize,
    pub repeat_unit: Option<Vec<u8>>,
}

/// A tRNA feature interval parsed from GFF3 (`0`-based half-open `[start, end)`).
#[derive(Clone, Debug)]
pub struct GffTrnaRegion {
    pub contig_id: String,
    pub start: usize,
    pub end: usize,
    pub product: String,
}

/// Loaded depth matrix across `n_samples` samples.
#[derive(Clone, Debug)]
pub struct DepthMatrix {
    pub sample_names: Vec<String>,
    /// Map from contig ID to per-sample depth vector (length == `sample_names.len()`).
    pub depths: HashMap<String, Vec<f32>>,
}

impl DepthMatrix {
    pub fn n_samples(&self) -> usize {
        self.sample_names.len()
    }
}

/// Loads host MAG assignments from either a 2-column TSV (`contig_id\tmag_id`)
/// or a directory of per-MAG FASTA files (`.fa`, `.fna`, `.fasta`, optionally `.gz`).
/// Returns `(contig_to_mag_idx, mag_names, extra_contigs_from_dir)`.
pub fn load_bins(
    path: &Path,
) -> io::Result<(HashMap<String, usize>, Vec<String>, Vec<Contig>)> {
    if path.is_dir() {
        let mut entries: Vec<_> = fs::read_dir(path)?
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| {
                if !p.is_file() {
                    return false;
                }
                let s = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
                let sl = s.to_ascii_lowercase();
                sl.ends_with(".fa")
                    || sl.ends_with(".fna")
                    || sl.ends_with(".fasta")
                    || sl.ends_with(".fa.gz")
                    || sl.ends_with(".fna.gz")
                    || sl.ends_with(".fasta.gz")
            })
            .collect();
        entries.sort();

        let mut mag_names = Vec::new();
        let mut contig_to_mag = HashMap::new();
        let mut loaded_contigs = Vec::new();

        for file in entries {
            let fname = file
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("mag")
                .to_string();
            let mag_name = strip_fasta_ext(&fname);
            let mag_idx = mag_names.len();
            mag_names.push(mag_name);
            let (contigs, _) = load_fasta_filtered(&file, None, 1)?;
            for c in contigs {
                contig_to_mag.insert(c.id.clone(), mag_idx);
                loaded_contigs.push(c);
            }
        }
        return Ok((contig_to_mag, mag_names, loaded_contigs));
    }

    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut mag_to_idx: HashMap<String, usize> = HashMap::new();
    let mut mag_names: Vec<String> = Vec::new();
    let mut contig_to_mag: HashMap<String, usize> = HashMap::new();

    let mut first = true;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with('@') {
            continue;
        }
        let mut cols = s.split('\t');
        let c1 = match cols.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let c2 = match cols.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        if first {
            first = false;
            let l1 = c1.to_ascii_lowercase();
            let l2 = c2.to_ascii_lowercase();
            if (l1.contains("contig") || l1 == "sequenceid" || l1 == "seq_name" || l1 == "id")
                && (l2.contains("bin") || l2.contains("mag") || l2.contains("cluster"))
            {
                continue;
            }
        }
        if c1.is_empty() || c2.is_empty() {
            continue;
        }
        let mag_idx = if let Some(&idx) = mag_to_idx.get(c2) {
            idx
        } else {
            let idx = mag_names.len();
            mag_names.push(c2.to_string());
            mag_to_idx.insert(c2.to_string(), idx);
            idx
        };
        contig_to_mag.insert(c1.to_string(), mag_idx);
    }

    Ok((contig_to_mag, mag_names, Vec::new()))
}

fn strip_fasta_ext(name: &str) -> String {
    let lower = name.to_ascii_lowercase();
    for ext in &[
        ".fasta.gz",
        ".fna.gz",
        ".fa.gz",
        ".fasta",
        ".fna",
        ".fa",
    ] {
        if lower.ends_with(ext) {
            return name[..name.len() - ext.len()].to_string();
        }
    }
    name.to_string()
}

/// Loads candidate MGE definitions from an `mge-scan-rs` TSV, a 1/2-column contig list,
/// or a FASTA/FASTA.gz file. Returns `(mge_meta_list, optional_loaded_contigs)`.
pub fn load_mge_candidates(
    path: &Path,
    dtr_only: bool,
    allowed_classes: &HashSet<String>,
    min_len: usize,
) -> io::Result<(Vec<MgeMeta>, Vec<Contig>)> {
    // Peek first non-empty line to detect FASTA vs TSV.
    let is_fasta = {
        let mut r = open_maybe_gz(path)?;
        let mut buf = String::new();
        let mut fasta = false;
        loop {
            buf.clear();
            if r.read_line(&mut buf)? == 0 {
                break;
            }
            let t = buf.trim();
            if t.is_empty() {
                continue;
            }
            fasta = t.starts_with('>');
            break;
        }
        fasta
    };

    if is_fasta {
        let (contigs, _) = load_fasta_filtered(path, None, min_len)?;
        let metas: Vec<MgeMeta> = contigs
            .iter()
            .map(|c| MgeMeta {
                id: c.id.clone(),
                mge_type: "mge".to_string(),
                topology: "unknown".to_string(),
            })
            .collect();
        return Ok((metas, contigs));
    }

    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut metas = Vec::new();
    let mut seen = HashSet::new();

    let mut is_mge_scan_tsv = false;
    let mut col_seq = 0usize;
    let mut col_len: Option<usize> = None;
    let mut col_topo: Option<usize> = None;
    let mut col_class: Option<usize> = None;
    let mut first = true;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with('@') {
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if first {
            first = false;
            let lower: Vec<String> = cols.iter().map(|c| c.trim().to_ascii_lowercase()).collect();
            if lower.iter().any(|c| c == "classification" || c == "topology" || c == "plasmid_score")
            {
                is_mge_scan_tsv = true;
                for (i, h) in lower.iter().enumerate() {
                    if h == "seq_name" || h == "contig" || h == "contig_id" || h == "id" {
                        col_seq = i;
                    } else if h == "length" || h == "contiglen" || h == "len" {
                        col_len = Some(i);
                    } else if h == "topology" {
                        col_topo = Some(i);
                    } else if h == "classification" || h == "class" || h == "type" || h == "mge_type"
                    {
                        col_class = Some(i);
                    }
                }
                continue;
            }
            if lower[0] == "contig"
                || lower[0] == "contig_id"
                || lower[0] == "seq_name"
                || lower[0] == "mge_id"
                || lower[0] == "id"
            {
                continue;
            }
        }

        if is_mge_scan_tsv {
            let id = match cols.get(col_seq) {
                Some(v) => v.trim(),
                None => continue,
            };
            if let Some(li) = col_len {
                if let Some(lv) = cols.get(li).and_then(|v| v.trim().parse::<usize>().ok()) {
                    if lv < min_len {
                        continue;
                    }
                }
            }
            let topo = col_topo
                .and_then(|ti| cols.get(ti))
                .map(|v| v.trim().to_string())
                .unwrap_or_else(|| "unknown".to_string());
            let cls = col_class
                .and_then(|ci| cols.get(ci))
                .map(|v| v.trim().to_ascii_lowercase())
                .unwrap_or_else(|| "mge".to_string());

            let is_dtr = topo.eq_ignore_ascii_case("dtr");
            if dtr_only && !is_dtr {
                continue;
            }
            if !dtr_only && !allowed_classes.is_empty() && !allowed_classes.contains(&cls) && !is_dtr
            {
                continue;
            }
            if seen.insert(id.to_string()) {
                metas.push(MgeMeta {
                    id: id.to_string(),
                    mge_type: cls,
                    topology: topo,
                });
            }
        } else {
            let id = cols[0].trim();
            if id.is_empty() {
                continue;
            }
            let mtype = cols
                .get(1)
                .map(|v| v.trim().to_string())
                .filter(|v| !v.is_empty())
                .unwrap_or_else(|| "mge".to_string());
            let topo = cols
                .get(2)
                .map(|v| v.trim().to_string())
                .filter(|v| !v.is_empty())
                .unwrap_or_else(|| "unknown".to_string());
            if seen.insert(id.to_string()) {
                metas.push(MgeMeta {
                    id: id.to_string(),
                    mge_type: mtype,
                    topology: topo,
                });
            }
        }
    }

    Ok((metas, Vec::new()))
}

/// Loads a JGI `jgi_summarize_bam_contig_depths` file or a plain `contig\tsample1\tsample2...` TSV.
/// Retains only contigs present in `keep_ids` (if provided) to minimize memory footprint.
pub fn load_depths(
    path: &Path,
    keep_ids: Option<&HashSet<String>>,
) -> io::Result<DepthMatrix> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();

    // Read header line.
    let header_cols: Vec<String>;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            return Ok(DepthMatrix {
                sample_names: Vec::new(),
                depths: HashMap::new(),
            });
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        header_cols = s.split('\t').map(|c| c.trim().to_string()).collect();
        break;
    }

    let is_jgi = header_cols.len() >= 4
        && header_cols[0].eq_ignore_ascii_case("contigName")
        && header_cols[1].eq_ignore_ascii_case("contigLen")
        && header_cols[2].eq_ignore_ascii_case("totalAvgDepth");

    let mut sample_cols: Vec<usize> = Vec::new();
    let mut sample_names: Vec<String> = Vec::new();
    if is_jgi {
        for (i, h) in header_cols.iter().enumerate().skip(3) {
            if !h.ends_with("-var") {
                sample_cols.push(i);
                sample_names.push(h.clone());
            }
        }
        if sample_cols.is_empty() {
            sample_cols.push(2);
            sample_names.push("totalAvgDepth".to_string());
        }
    } else {
        for (i, h) in header_cols.iter().enumerate().skip(1) {
            if !h.ends_with("-var") {
                sample_cols.push(i);
                sample_names.push(h.clone());
            }
        }
    }

    let mut depths: HashMap<String, Vec<f32>> = HashMap::new();
    let n_samples = sample_cols.len();

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim_end_matches(&['\n', '\r'][..]);
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let first_tab = match s.find('\t') {
            Some(p) => p,
            None => continue,
        };
        let cid = &s[..first_tab];
        if let Some(keep) = keep_ids {
            if !keep.contains(cid) {
                continue;
            }
        }
        let cols: Vec<&str> = s.split('\t').collect();
        let mut vals = Vec::with_capacity(n_samples);
        for &ci in &sample_cols {
            let v = cols
                .get(ci)
                .and_then(|x| x.parse::<f32>().ok())
                .unwrap_or(0.0);
            vals.push(if v.is_finite() && v >= 0.0 { v } else { 0.0 });
        }
        depths.insert(cid.to_string(), vals);
    }

    Ok(DepthMatrix {
        sample_names,
        depths,
    })
}

/// Parses CRISPR `repeat_region` and `tRNA` annotations from a GFF3 file
/// (compatible with `bakta-annot-rs`, Bakta, minced, and PILER-CR GFF3).
pub fn load_gff3_features(
    path: &Path,
) -> io::Result<(Vec<GffCrisprRegion>, Vec<GffTrnaRegion>)> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut crisprs = Vec::new();
    let mut trnas = Vec::new();

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim_end_matches(&['\n', '\r'][..]);
        if s.is_empty() {
            continue;
        }
        if s == "##FASTA" {
            break;
        }
        if s.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let contig_id = cols[0];
        let ftype = cols[2];
        let start_1: usize = match cols[3].parse() {
            Ok(v) if v >= 1 => v,
            _ => continue,
        };
        let end_1: usize = match cols[4].parse() {
            Ok(v) if v >= start_1 => v,
            _ => continue,
        };
        let attrs = cols[8];

        let is_crispr = ftype.eq_ignore_ascii_case("crispr")
            || ftype.eq_ignore_ascii_case("crispr_array")
            || (ftype.eq_ignore_ascii_case("repeat_region")
                && (attrs.contains("rpt_family=CRISPR")
                    || attrs.contains("CRISPR")
                    || attrs.contains("crispr")));

        if is_crispr {
            let mut rpt_seq = None;
            for kv in attrs.split(';') {
                if let Some(val) = kv.strip_prefix("rpt_unit_seq=") {
                    let clean: Vec<u8> = val
                        .trim()
                        .bytes()
                        .filter(|b| b.is_ascii_alphabetic())
                        .collect();
                    if clean.len() >= 18 {
                        rpt_seq = Some(encode_seq(&clean));
                    }
                }
            }
            crisprs.push(GffCrisprRegion {
                contig_id: contig_id.to_string(),
                start: start_1 - 1,
                end: end_1,
                repeat_unit: rpt_seq,
            });
        } else if ftype.eq_ignore_ascii_case("tRNA") {
            let mut prod = "tRNA".to_string();
            for kv in attrs.split(';') {
                if let Some(val) = kv.strip_prefix("product=") {
                    prod = val.trim().to_string();
                    break;
                }
            }
            trnas.push(GffTrnaRegion {
                contig_id: contig_id.to_string(),
                start: start_1 - 1,
                end: end_1,
                product: prod,
            });
        }
    }

    Ok((crisprs, trnas))
}
