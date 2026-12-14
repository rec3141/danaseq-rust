//! Embedded CheckM1 207-marker collocated sets and HMMER3 `--tblout` to `markers.json` conversion.

use crate::json::escape_str;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

pub const EMBEDDED_MARKER_SETS_JSON: &str = include_str!("../data/marker_sets.json");

/// Writes the embedded CheckM1 207-marker collocated sets JSON to `dest`.
pub fn write_embedded_marker_sets(dest: &Path) -> Result<(), String> {
    if let Some(parent) = dest.parent() {
        fs::create_dir_all(parent)
            .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
    }
    fs::write(dest, EMBEDDED_MARKER_SETS_JSON)
        .map_err(|e| format!("failed to write {}: {}", dest.display(), e))
}

/// Extracts all canonical CheckM1 marker accessions (PF/TIGR IDs) from the embedded marker sets JSON.
pub fn embedded_marker_id_set() -> HashSet<String> {
    let mut set = HashSet::new();
    let bytes = EMBEDDED_MARKER_SETS_JSON.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            let start = i + 1;
            let mut j = start;
            while j < bytes.len() && bytes[j] != b'"' {
                j += 1;
            }
            if j < bytes.len() {
                let tok = &EMBEDDED_MARKER_SETS_JSON[start..j];
                if tok.starts_with("PF") || tok.starts_with("TIGR") {
                    set.insert(tok.to_string());
                }
                i = j + 1;
                continue;
            }
        }
        i += 1;
    }
    set
}

/// Strips the trailing `_<gene_idx>` Prodigal/orfcall protein suffix to recover the contig ID.
pub fn protein_id_to_contig(protein_id: &str) -> &str {
    if let Some(pos) = protein_id.rfind('_') {
        let suffix = &protein_id[pos + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return &protein_id[..pos];
        }
    }
    protein_id
}

#[derive(Debug, Clone)]
pub struct TbloutConversionStats {
    pub total_rows: usize,
    pub matched_proteins: usize,
    pub contigs_with_markers: usize,
    pub total_marker_entries: usize,
}

/// Converts an HMMER3 `--tblout` table into a CheckM1 per-contig `markers.json` file
/// using best-bitscore-per-protein assignment against the 207 CheckM1 domain markers.
pub fn tblout_to_markers_json(
    tblout_path: &Path,
    out_json_path: &Path,
    max_evalue: f64,
) -> Result<TbloutConversionStats, String> {
    let valid_markers = embedded_marker_id_set();
    let file = File::open(tblout_path)
        .map_err(|e| format!("failed to open {}: {}", tblout_path.display(), e))?;
    let reader = BufReader::new(file);

    // Track best-scoring CheckM1 marker per protein target ID.
    let mut best_per_protein: HashMap<String, (f64, String)> = HashMap::new();
    let mut total_rows = 0usize;

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("read error in {}: {}", tblout_path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split_whitespace().collect();
        if cols.len() < 6 {
            continue;
        }
        total_rows += 1;

        let target_protein = cols[0];
        let query_name = cols[2];
        let query_acc = cols[3];
        let evalue: f64 = match cols[4].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let score: f64 = match cols[5].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if evalue > max_evalue {
            continue;
        }

        // Resolve canonical marker ID (accession stripped of .version, or query name).
        let acc_base = query_acc.split('.').next().unwrap_or(query_acc);
        let qname_base = query_name.split('.').next().unwrap_or(query_name);
        let marker = if query_acc != "-" && valid_markers.contains(acc_base) {
            acc_base
        } else if valid_markers.contains(query_name) {
            query_name
        } else if valid_markers.contains(qname_base) {
            qname_base
        } else {
            continue;
        };

        let entry = best_per_protein
            .entry(target_protein.to_string())
            .or_insert_with(|| (f64::NEG_INFINITY, String::new()));
        if score > entry.0 || (score == entry.0 && marker < entry.1.as_str()) {
            entry.0 = score;
            entry.1 = marker.to_string();
        }
    }

    let mut per_contig: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (prot, (_score, marker)) in &best_per_protein {
        let contig = protein_id_to_contig(prot);
        per_contig
            .entry(contig.to_string())
            .or_default()
            .push(marker.clone());
    }

    let mut total_marker_entries = 0usize;
    for markers in per_contig.values_mut() {
        markers.sort();
        total_marker_entries += markers.len();
    }

    if let Some(parent) = out_json_path.parent() {
        fs::create_dir_all(parent)
            .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
    }
    let out_file = File::create(out_json_path)
        .map_err(|e| format!("failed to create {}: {}", out_json_path.display(), e))?;
    let mut w = BufWriter::new(out_file);
    writeln!(w, "{{").map_err(|e| e.to_string())?;
    let n_contigs = per_contig.len();
    for (idx, (contig, markers)) in per_contig.iter().enumerate() {
        write!(w, "  {}: [", escape_str(contig)).map_err(|e| e.to_string())?;
        for (j, m) in markers.iter().enumerate() {
            if j > 0 {
                write!(w, ", ").map_err(|e| e.to_string())?;
            }
            write!(w, "{}", escape_str(m)).map_err(|e| e.to_string())?;
        }
        if idx + 1 < n_contigs {
            writeln!(w, "],").map_err(|e| e.to_string())?;
        } else {
            writeln!(w, "]").map_err(|e| e.to_string())?;
        }
    }
    writeln!(w, "}}").map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())?;

    Ok(TbloutConversionStats {
        total_rows,
        matched_proteins: best_per_protein.len(),
        contigs_with_markers: n_contigs,
        total_marker_entries,
    })
}
