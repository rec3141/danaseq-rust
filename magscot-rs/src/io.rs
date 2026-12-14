use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::json::{parse_marker_sets_json, stream_contig_markers_json};
use crate::markers::{normalize_marker_name, ContigMarkers, MarkerModel};

/// Default E-value cutoff for HMMER tblout and 3-column hit files.
pub const DEFAULT_MAX_EVALUE: f64 = 1e-5;

/// Embedded CheckM1 Bacteria and Archaea collocated marker sets JSON fallback.
pub const DEFAULT_MARKER_SETS_JSON: &str = include_str!("default_marker_sets.json");

/// Dense contig index mapping contig names to compact `u32` IDs and lengths.
#[derive(Debug)]
pub struct ContigIndex {
    pub names: Vec<String>,
    pub lengths: Vec<u32>,
    pub name_to_id: HashMap<String, u32>,
    pub is_fasta: bool,
}

/// One bin loaded from a single binner file.
#[derive(Debug, Clone)]
pub struct InputBin {
    pub binner_idx: u16,
    pub name: String,
    /// Sorted, deduplicated dense contig IDs.
    pub contigs: Vec<u32>,
    pub total_bp: u64,
}

/// Summary row for one selected consensus bin.
#[derive(Debug, Clone)]
pub struct SummaryRow {
    pub bin_id: String,
    pub domain: String,
    pub completeness_pct: f64,
    pub contamination_pct: f64,
    pub score_pct: f64,
    pub q5_pct: f64,
    pub n_contigs: usize,
    pub total_bp: u64,
    pub unique_markers: u16,
    pub total_markers: u16,
    pub source_kind: String,
    pub source_label: String,
    pub refined_dropped: usize,
}

/// Loads contig IDs and lengths from either a FASTA file or a `contig_id\tlength` TSV.
pub fn load_contigs_meta(path: &Path) -> Result<ContigIndex, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open contigs file {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    let mut first_line = String::new();
    loop {
        first_line.clear();
        let n = reader
            .read_line(&mut first_line)
            .map_err(|e| format!("Read error in {}: {}", path.display(), e))?;
        if n == 0 {
            return Ok(ContigIndex {
                names: Vec::new(),
                lengths: Vec::new(),
                name_to_id: HashMap::new(),
                is_fasta: false,
            });
        }
        if !first_line.trim().is_empty() {
            break;
        }
    }

    if first_line.trim_start().starts_with('>') {
        load_contigs_fasta(first_line, reader)
    } else {
        load_contigs_tsv(first_line, reader)
    }
}

fn load_contigs_fasta<R: BufRead>(
    first_line: String,
    mut reader: R,
) -> Result<ContigIndex, String> {
    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut name_to_id = HashMap::new();

    let mut cur_name: Option<String> = None;
    let mut cur_len: u64 = 0;

    let flush_header = |line: &str,
                        cur_name: &mut Option<String>,
                        cur_len: &mut u64,
                        names: &mut Vec<String>,
                        lengths: &mut Vec<u32>,
                        name_to_id: &mut HashMap<String, u32>| {
        if let Some(prev) = cur_name.take() {
            if !name_to_id.contains_key(&prev) {
                let id = names.len() as u32;
                name_to_id.insert(prev.clone(), id);
                names.push(prev);
                lengths.push((*cur_len).min(u32::MAX as u64) as u32);
            }
        }
        let header = line.trim_start_matches('>').trim();
        let cid = header.split_whitespace().next().unwrap_or("").to_owned();
        *cur_name = Some(cid);
        *cur_len = 0;
    };

    flush_header(
        &first_line,
        &mut cur_name,
        &mut cur_len,
        &mut names,
        &mut lengths,
        &mut name_to_id,
    );

    let mut buf = Vec::with_capacity(4096);
    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("FASTA read error: {}", e))?;
        if n == 0 {
            break;
        }
        if buf[0] == b'>' {
            let line = String::from_utf8_lossy(&buf);
            flush_header(
                &line,
                &mut cur_name,
                &mut cur_len,
                &mut names,
                &mut lengths,
                &mut name_to_id,
            );
        } else {
            let mut end = buf.len();
            while end > 0 && matches!(buf[end - 1], b'\n' | b'\r' | b' ' | b'\t') {
                end -= 1;
            }
            cur_len += end as u64;
        }
    }

    if let Some(prev) = cur_name.take() {
        if !name_to_id.contains_key(&prev) {
            let id = names.len() as u32;
            name_to_id.insert(prev.clone(), id);
            names.push(prev);
            lengths.push(cur_len.min(u32::MAX as u64) as u32);
        }
    }

    Ok(ContigIndex {
        names,
        lengths,
        name_to_id,
        is_fasta: true,
    })
}

fn load_contigs_tsv<R: BufRead>(first_line: String, mut reader: R) -> Result<ContigIndex, String> {
    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut name_to_id = HashMap::new();

    let mut parse_row = |line: &str| {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            return;
        }
        let mut parts = s.split('\t');
        let cid = match parts.next() {
            Some(c) if !c.is_empty() => c,
            _ => return,
        };
        let len_str = match parts.next() {
            Some(l) => l.trim(),
            None => return,
        };
        if let Ok(len) = len_str.parse::<u64>() {
            if !name_to_id.contains_key(cid) {
                let id = names.len() as u32;
                name_to_id.insert(cid.to_owned(), id);
                names.push(cid.to_owned());
                lengths.push(len.min(u32::MAX as u64) as u32);
            }
        }
    };

    parse_row(&first_line);
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("TSV read error: {}", e))?;
        if n == 0 {
            break;
        }
        parse_row(&line);
    }

    Ok(ContigIndex {
        names,
        lengths,
        name_to_id,
        is_fasta: false,
    })
}

/// Loads marker sets from either `marker_sets.json` or a MAGScoT profile TSV (`marker\tset`).
pub fn load_marker_sets(path: &Path) -> Result<MarkerModel, String> {
    let mut bytes = Vec::new();
    File::open(path)
        .map_err(|e| format!("Failed to open marker-sets {}: {}", path.display(), e))?
        .read_to_end(&mut bytes)
        .map_err(|e| format!("Failed to read marker-sets {}: {}", path.display(), e))?;

    let first_non_ws = bytes
        .iter()
        .copied()
        .find(|b| !matches!(b, b' ' | b'\t' | b'\n' | b'\r'));

    if first_non_ws == Some(b'{') {
        let sets = parse_marker_sets_json(&bytes)?;
        Ok(MarkerModel::from_marker_sets(&sets))
    } else {
        let text = std::str::from_utf8(&bytes)
            .map_err(|e| format!("Invalid UTF-8 in marker-sets {}: {}", path.display(), e))?;
        let mut by_dom: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
        for line in text.lines() {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let parts: Vec<&str> = s.split('\t').collect();
            if parts.len() < 2 {
                continue;
            }
            if parts[0].eq_ignore_ascii_case("marker") && parts[1].eq_ignore_ascii_case("set") {
                continue;
            }
            let marker = normalize_marker_name(parts[0]);
            let dom = match parts[1].trim() {
                "bac120" | "bac" | "Bacteria" => "Bacteria".to_string(),
                "ar53" | "ar" | "Archaea" => "Archaea".to_string(),
                other => other.to_string(),
            };
            by_dom.entry(dom).or_default().push(vec![marker]);
        }
        Ok(MarkerModel::from_marker_sets(&by_dom))
    }
}

/// Loads the embedded default CheckM1 Bacteria and Archaea marker sets.
pub fn load_default_marker_sets() -> Result<MarkerModel, String> {
    let sets = parse_marker_sets_json(DEFAULT_MARKER_SETS_JSON.as_bytes())
        .map_err(|e| format!("Failed to parse embedded default marker sets: {}", e))?;
    Ok(MarkerModel::from_marker_sets(&sets))
}

/// Loads contig markers from one or more files (JSON, 2-col TSV, 3-col MAGScoT HMM TSV, or HMMER tblout).
/// Filters HMMER tblout and 3-col TSV hits to finite `evalue <= max_evalue`.
/// If `explicit_model` is `None`, falls back to the embedded CheckM1 Bacteria/Archaea marker sets
/// and returns an error if observed markers do not match any built-in marker accession.
pub fn load_contig_markers(
    paths: &[&Path],
    contigs: &ContigIndex,
    explicit_model: Option<MarkerModel>,
    max_evalue: f64,
) -> Result<(MarkerModel, ContigMarkers), String> {
    // Collect raw (contig_id, marker_name) hits across all marker files.
    // For HMMER tblout / 3-col gene-marker-evalue TSV, keep the best e-value hit per gene.
    let mut best_gene_hit: HashMap<String, (f64, String)> = HashMap::new();
    let mut direct_contig_hits: Vec<(u32, String)> = Vec::new();

    for &path in paths {
        let mut bytes = Vec::new();
        File::open(path)
            .map_err(|e| format!("Failed to open markers {}: {}", path.display(), e))?
            .read_to_end(&mut bytes)
            .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;

        let first_non_ws = bytes
            .iter()
            .copied()
            .find(|b| !matches!(b, b' ' | b'\t' | b'\n' | b'\r'));

        if first_non_ws == Some(b'{') {
            stream_contig_markers_json(&bytes, |cid, ms| {
                if let Some(&idx) = contigs.name_to_id.get(cid) {
                    for m in ms {
                        direct_contig_hits.push((idx, normalize_marker_name(m)));
                    }
                }
            })?;
        } else {
            let text = std::str::from_utf8(&bytes)
                .map_err(|e| format!("Invalid UTF-8 in markers {}: {}", path.display(), e))?;
            parse_text_markers(
                text,
                contigs,
                max_evalue,
                &mut best_gene_hit,
                &mut direct_contig_hits,
            );
        }
    }

    // Resolve gene-level best hits to contigs by stripping trailing `_<digits>` (Prodigal convention).
    for (gene_id, (_evalue, marker)) in best_gene_hit {
        let cid = if contigs.name_to_id.contains_key(&gene_id) {
            gene_id.as_str()
        } else {
            strip_prodigal_gene_suffix(&gene_id)
        };
        if let Some(&idx) = contigs.name_to_id.get(cid) {
            direct_contig_hits.push((idx, marker));
        }
    }

    let model = match explicit_model {
        Some(m) => m,
        None => {
            let default_model = load_default_marker_sets()?;
            let matched = direct_contig_hits
                .iter()
                .filter(|(_, m)| default_model.lookup_marker(m).is_some())
                .count();
            if !direct_contig_hits.is_empty() && matched == 0 {
                eprintln!(
                    "[magscot-rs consensus] ERROR: 0/{} observed marker hits matched the embedded CheckM1 Bacteria/Archaea marker sets",
                    direct_contig_hits.len()
                );
                return Err(
                    "No observed markers matched the embedded CheckM1 Bacteria/Archaea marker sets; provide --marker-sets <PATH> for custom marker sets".to_string()
                );
            }
            eprintln!(
                "[magscot-rs consensus] --marker-sets not provided; using embedded CheckM1 Bacteria/Archaea marker sets ({} matched hits)",
                matched
            );
            default_model
        }
    };

    let mut per_contig: Vec<Vec<u16>> = vec![Vec::new(); contigs.names.len()];
    for (cid, m) in direct_contig_hits {
        if let Some(mid) = model.lookup_marker(&m) {
            per_contig[cid as usize].push(mid);
        }
    }

    Ok((
        model,
        ContigMarkers::from_per_contig(contigs.names.len(), per_contig),
    ))
}

fn parse_text_markers(
    text: &str,
    contigs: &ContigIndex,
    max_evalue: f64,
    best_gene_hit: &mut HashMap<String, (f64, String)>,
    direct_contig_hits: &mut Vec<(u32, String)>,
) {
    for line in text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        // Check for HMMER tblout (>= 6 whitespace-delimited columns with numeric e-value in col 4).
        let ws_cols: Vec<&str> = s.split_whitespace().collect();
        if ws_cols.len() >= 6 {
            if let Ok(evalue) = ws_cols[4].parse::<f64>() {
                if !evalue.is_finite() || evalue > max_evalue {
                    continue;
                }
                let gene_id = ws_cols[0];
                // Use Pfam/TIGR accession (col 3) if present and not '-', else query name (col 2).
                let raw_marker = if ws_cols[3] != "-" {
                    ws_cols[3]
                } else {
                    ws_cols[2]
                };
                let marker = normalize_marker_name(raw_marker);
                match best_gene_hit.get_mut(gene_id) {
                    Some(entry) if evalue < entry.0 => {
                        *entry = (evalue, marker);
                    }
                    None => {
                        best_gene_hit.insert(gene_id.to_owned(), (evalue, marker));
                    }
                    _ => {}
                }
                continue;
            }
        }

        // Check for 3-column MAGScoT HMM TSV (`gene_id\tmarker\tevalue`).
        let tab_cols: Vec<&str> = s.split('\t').collect();
        if tab_cols.len() == 3 {
            if let Ok(evalue) = tab_cols[2].trim().parse::<f64>() {
                if !evalue.is_finite() || evalue > max_evalue {
                    continue;
                }
                let gene_id = tab_cols[0].trim();
                let marker = normalize_marker_name(tab_cols[1]);
                match best_gene_hit.get_mut(gene_id) {
                    Some(entry) if evalue < entry.0 => {
                        *entry = (evalue, marker);
                    }
                    None => {
                        best_gene_hit.insert(gene_id.to_owned(), (evalue, marker));
                    }
                    _ => {}
                }
                continue;
            }
        }

        // Fallback: 2-column TSV (`contig_id\tM1,M2,...`).
        if tab_cols.len() >= 2 {
            let cid = tab_cols[0].trim();
            if let Some(&idx) = contigs.name_to_id.get(cid) {
                for m in tab_cols[1].split(',').map(str::trim).filter(|x| !x.is_empty()) {
                    direct_contig_hits.push((idx, normalize_marker_name(m)));
                }
            }
        }
    }
}

fn strip_prodigal_gene_suffix(gene_id: &str) -> &str {
    if let Some(pos) = gene_id.rfind('_') {
        let suffix = &gene_id[pos + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return &gene_id[..pos];
        }
    }
    gene_id
}

/// Loads one binner's `contig\tbin` TSV (or CAMI `.binning` file) and filters bins below `min_input_bp`.
pub fn load_binner_tsv(
    path: &Path,
    binner_idx: u16,
    binner_label: &str,
    contigs: &ContigIndex,
    min_input_bp: u64,
) -> Result<(Vec<InputBin>, usize), String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open binner file {}: {}", path.display(), e))?;
    let reader = BufReader::with_capacity(256 * 1024, file);

    let mut raw_bins: HashMap<String, Vec<u32>> = HashMap::new();
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("Read error in {}: {}", path.display(), e))?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with('@') {
            continue;
        }
        let mut parts = s.split('\t');
        let cid = match parts.next() {
            Some(c) => c.trim(),
            None => continue,
        };
        let bid = match parts.next() {
            Some(b) if !b.trim().is_empty() => b.trim(),
            _ => continue,
        };
        if matches!(cid, "contig_id" | "contig" | "sequence_id" | "SEQUENCEID") {
            continue;
        }
        if let Some(&idx) = contigs.name_to_id.get(cid) {
            raw_bins.entry(bid.to_owned()).or_default().push(idx);
        }
    }

    let total_bins = raw_bins.len();
    let mut keys: Vec<String> = raw_bins.keys().cloned().collect();
    keys.sort();

    let mut out = Vec::new();
    for bin_name in keys {
        let mut idxs = raw_bins.remove(&bin_name).unwrap();
        idxs.sort_unstable();
        idxs.dedup();
        let total_bp: u64 = idxs.iter().map(|&c| contigs.lengths[c as usize] as u64).sum();
        if total_bp >= min_input_bp {
            out.push(InputBin {
                binner_idx,
                name: format!("{}:{}", binner_label, bin_name),
                contigs: idxs,
                total_bp,
            });
        }
    }

    Ok((out, total_bins))
}

/// Writes `contig_id\tbin_id` sorted deterministically by contig name.
pub fn write_contig2bin_tsv(
    path: &Path,
    assignments: &[(u32, String)],
    contigs: &ContigIndex,
) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create dir {}: {}", parent.display(), e))?;
        }
    }
    let mut rows: Vec<(&str, &str)> = assignments
        .iter()
        .map(|(cid, bid)| (contigs.names[*cid as usize].as_str(), bid.as_str()))
        .collect();
    rows.sort_unstable_by(|a, b| a.0.cmp(b.0));

    let file = File::create(path)
        .map_err(|e| format!("Failed to create output {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    for (cid, bid) in rows {
        writeln!(writer, "{}\t{}", cid, bid)
            .map_err(|e| format!("Write error in {}: {}", path.display(), e))?;
    }
    writer
        .flush()
        .map_err(|e| format!("Flush error in {}: {}", path.display(), e))
}

/// Writes per-bin quality and provenance summary TSV.
pub fn write_summary_tsv(path: &Path, rows: &[SummaryRow]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create dir {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create summary {}: {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "bin_id\tcompleteness\tcontamination\tscore\tq5\tdomain\tn_contigs\ttotal_bp\tunique_markers\ttotal_markers\tsource_kind\tsource_label\trefined_dropped"
    )
    .map_err(|e| format!("Write error: {}", e))?;
    for r in rows {
        writeln!(
            w,
            "{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.bin_id,
            r.completeness_pct,
            r.contamination_pct,
            r.score_pct,
            r.q5_pct,
            r.domain,
            r.n_contigs,
            r.total_bp,
            r.unique_markers,
            r.total_markers,
            r.source_kind,
            r.source_label,
            r.refined_dropped
        )
        .map_err(|e| format!("Write error: {}", e))?;
    }
    w.flush().map_err(|e| format!("Flush error: {}", e))
}

/// Extracts per-bin FASTA files into `bins_dir` from `fasta_path` in bounded-FD streaming passes.
pub fn write_bins_fasta(
    fasta_path: &Path,
    bins_dir: &Path,
    bin_names: &[String],
    assignments: &[(u32, usize)],
    contigs: &ContigIndex,
) -> Result<(), String> {
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("Failed to create bins dir {}: {}", bins_dir.display(), e))?;
    if bin_names.is_empty() {
        return Ok(());
    }

    // Dense contig -> bin_slot lookup table (u32::MAX means unassigned).
    let mut contig_to_slot = vec![u32::MAX; contigs.names.len()];
    for &(cid, slot) in assignments {
        contig_to_slot[cid as usize] = slot as u32;
    }

    // Stream in chunks of at most 200 open files to stay safely under OS file descriptor limits.
    const CHUNK_SIZE: usize = 200;
    for chunk_start in (0..bin_names.len()).step_by(CHUNK_SIZE) {
        let chunk_end = (chunk_start + CHUNK_SIZE).min(bin_names.len());
        let mut writers: Vec<BufWriter<File>> = Vec::with_capacity(chunk_end - chunk_start);
        for name in &bin_names[chunk_start..chunk_end] {
            let out_path = bins_dir.join(format!("{}.fa", name));
            let f = File::create(&out_path)
                .map_err(|e| format!("Failed to create {}: {}", out_path.display(), e))?;
            writers.push(BufWriter::with_capacity(64 * 1024, f));
        }

        let f = File::open(fasta_path)
            .map_err(|e| format!("Failed to reopen FASTA {}: {}", fasta_path.display(), e))?;
        let mut reader = BufReader::with_capacity(256 * 1024, f);
        let mut buf = Vec::with_capacity(4096);
        let mut active_writer: Option<usize> = None;

        loop {
            buf.clear();
            let n = reader
                .read_until(b'\n', &mut buf)
                .map_err(|e| format!("FASTA stream error: {}", e))?;
            if n == 0 {
                break;
            }
            if buf[0] == b'>' {
                let line = String::from_utf8_lossy(&buf);
                let cid = line
                    .trim_start_matches('>')
                    .trim()
                    .split_whitespace()
                    .next()
                    .unwrap_or("");
                active_writer = contigs.name_to_id.get(cid).and_then(|&id| {
                    let slot = contig_to_slot[id as usize] as usize;
                    if slot >= chunk_start && slot < chunk_end {
                        Some(slot - chunk_start)
                    } else {
                        None
                    }
                });
            }
            if let Some(w_idx) = active_writer {
                writers[w_idx]
                    .write_all(&buf)
                    .map_err(|e| format!("FASTA write error: {}", e))?;
            }
        }

        for w in &mut writers {
            w.flush().map_err(|e| format!("FASTA flush error: {}", e))?;
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_strip_prodigal_gene_suffix() {
        assert_eq!(strip_prodigal_gene_suffix("contig_12_3"), "contig_12");
        assert_eq!(strip_prodigal_gene_suffix("PC12345_17"), "PC12345");
        assert_eq!(strip_prodigal_gene_suffix("contig_alpha"), "contig_alpha");
    }

    #[test]
    fn test_parse_hmmer_tblout_and_tsv() {
        let mut name_to_id = HashMap::new();
        name_to_id.insert("ctg1".to_string(), 0);
        name_to_id.insert("ctg2".to_string(), 1);
        let contigs = ContigIndex {
            names: vec!["ctg1".to_string(), "ctg2".to_string()],
            lengths: vec![5000, 4000],
            name_to_id,
            is_fasta: false,
        };

        let tblout = "\
# comment header
ctg1_1 - Ribosomal_L2 PF00181.18 1.2e-30 120.0 1.0 1.2e-30 120.0 1.0
ctg1_1 - Other_Low    PF99999.1  1.0e-5  30.0  0.1 1.0e-5  30.0  0.1
ctg2_4 - TIGR01080    -          2.0e-40 150.0 0.2 2.0e-40 150.0 0.2
";
        let mut best_gene = HashMap::new();
        let mut direct = Vec::new();
        parse_text_markers(tblout, &contigs, DEFAULT_MAX_EVALUE, &mut best_gene, &mut direct);
        assert_eq!(best_gene.len(), 2);
        assert_eq!(best_gene["ctg1_1"].1, "PF00181");
        assert_eq!(best_gene["ctg2_4"].1, "TIGR01080");
    }

    #[test]
    fn test_parse_text_markers_enforces_max_evalue() {
        let mut name_to_id = HashMap::new();
        name_to_id.insert("ctg1".to_string(), 0);
        name_to_id.insert("ctg2".to_string(), 1);
        let contigs = ContigIndex {
            names: vec!["ctg1".to_string(), "ctg2".to_string()],
            lengths: vec![5000, 4000],
            name_to_id,
            is_fasta: false,
        };

        let mixed = "\
# tblout strong and weak hits
ctg1_1 - Strong_Hit   PF00181.18 1.2e-30 120.0 1.0 1.2e-30 120.0 1.0
ctg1_2 - Boundary_Hit PF00189.10 1.0e-5  40.0  0.1 1.0e-5  40.0  0.1
ctg1_3 - Weak_Noise   PF00380.1  5.0     10.0  0.1 5.0     10.0  0.1
ctg1_4 - NaN_Hit      PF00572.1  NaN     10.0  0.1 NaN     10.0  0.1
# 3-col MAGScoT TSV strong and weak hits
ctg2_1\tTIGR01080\t2.0e-20
ctg2_2\tPF00900\t1.0e-4
ctg2_3\tPF00312\tinf
";
        let mut best_gene = HashMap::new();
        let mut direct = Vec::new();
        parse_text_markers(mixed, &contigs, DEFAULT_MAX_EVALUE, &mut best_gene, &mut direct);
        assert!(direct.is_empty(), "Weak tblout/3-col rows must not fall through to 2-col parser");
        assert_eq!(best_gene.len(), 3);
        assert_eq!(best_gene["ctg1_1"].1, "PF00181");
        assert_eq!(best_gene["ctg1_2"].1, "PF00189");
        assert_eq!(best_gene["ctg2_1"].1, "TIGR01080");
        assert!(!best_gene.contains_key("ctg1_3"));
        assert!(!best_gene.contains_key("ctg1_4"));
        assert!(!best_gene.contains_key("ctg2_2"));
        assert!(!best_gene.contains_key("ctg2_3"));

        // Relaxing max_evalue to 1e-3 admits ctg2_2 (1e-4) while still rejecting E=5.0 and NaN/inf.
        let mut relaxed = HashMap::new();
        let mut direct2 = Vec::new();
        parse_text_markers(mixed, &contigs, 1e-3, &mut relaxed, &mut direct2);
        assert!(relaxed.contains_key("ctg2_2"));
        assert!(!relaxed.contains_key("ctg1_3"));
        assert!(!relaxed.contains_key("ctg1_4"));
        assert!(!relaxed.contains_key("ctg2_3"));
    }

    #[test]
    fn test_default_marker_sets_fallback_and_unknown_marker_error() {
        let mut name_to_id = HashMap::new();
        name_to_id.insert("bac_ctg".to_string(), 0);
        name_to_id.insert("arc_ctg".to_string(), 1);
        let contigs = ContigIndex {
            names: vec!["bac_ctg".to_string(), "arc_ctg".to_string()],
            lengths: vec![5000, 5000],
            name_to_id,
            is_fasta: false,
        };

        let dir = std::env::temp_dir().join("magscot_rs_test_default_ms");
        let _ = fs::create_dir_all(&dir);

        // Mixed Bacteria + Archaea markers loaded without explicit --marker-sets should use
        // the embedded CheckM1 Bacteria/Archaea model (keeping domains separate).
        let mixed_path = dir.join("mixed_markers.tsv");
        fs::write(
            &mixed_path,
            "bac_ctg_1\tPF00411\t1e-25\n\
             bac_ctg_2\tPF00238\t1e-25\n\
             arc_ctg_1\tPF00900\t1e-25\n\
             arc_ctg_2\tTIGR01080\t1e-25\n",
        )
        .unwrap();

        let (model, cm) = load_contig_markers(
            &[mixed_path.as_path()],
            &contigs,
            None,
            DEFAULT_MAX_EVALUE,
        )
        .expect("embedded CheckM1 marker sets fallback should load cleanly");
        assert!(model.domain_names.iter().any(|d| d == "Bacteria"));
        assert!(model.domain_names.iter().any(|d| d == "Archaea"));
        assert!(
            model.domain_names.len() >= 2,
            "Bacteria and Archaea must not be pooled into a single domain"
        );
        assert_eq!(cm.markers_of(0).len(), 2);
        assert_eq!(cm.markers_of(1).len(), 2);

        // Unknown custom marker names without --marker-sets must error instead of silently pooling.
        let unknown_path = dir.join("unknown_markers.tsv");
        fs::write(
            &unknown_path,
            "bac_ctg_1\tCUSTOM_MARKER_A\t1e-25\n\
             arc_ctg_1\tCUSTOM_MARKER_B\t1e-25\n",
        )
        .unwrap();
        let err = load_contig_markers(
            &[unknown_path.as_path()],
            &contigs,
            None,
            DEFAULT_MAX_EVALUE,
        );
        assert!(
            err.is_err(),
            "Unknown marker names without --marker-sets must return an error"
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
