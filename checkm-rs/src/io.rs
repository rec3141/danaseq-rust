//! File I/O with native `libz` gzip streaming, FASTA/TSV readers, and marker hit loaders
//! (`markers.json`, HMMER3 `--tblout`/`--domtblout`, and DIAMOND BLASTP TSV).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::ffi::{c_char, c_int, c_uint, c_void, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use crate::json::{parse_marker_sets_json, stream_contig_markers_json};
use crate::markers::{MarkerHit, MarkerModel};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
}

/// Streaming gzip reader backed by system `libz`.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let c_path = CString::new(path.to_string_lossy().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("gzopen failed for {}", path.display()),
            ));
        }
        unsafe {
            gzbuffer(handle, 256 * 1024);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, len) };
        if n < 0 {
            Err(io::Error::new(io::ErrorKind::Other, "gzread error"))
        } else {
            Ok(n as usize)
        }
    }
}

impl Drop for GzReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

/// Opens a plain or `.gz`-compressed file as a buffered reader.
pub fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>, String> {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    if is_gz {
        let gz = GzReader::open(path)
            .map_err(|e| format!("failed to open gzip file {}: {}", path.display(), e))?;
        Ok(Box::new(BufReader::with_capacity(512 * 1024, gz)))
    } else {
        let file =
            File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
        Ok(Box::new(BufReader::with_capacity(512 * 1024, file)))
    }
}

/// One contig record with its header ID and uppercase ASCII sequence.
#[derive(Debug, Clone)]
pub struct ContigRecord {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Reads all contigs from a FASTA or `.fa.gz` file.
pub fn read_fasta_all(path: &Path) -> Result<Vec<ContigRecord>, String> {
    read_fasta_filtered(path, None)
}

/// Reads contigs from a FASTA or `.fa.gz` file, optionally retaining only IDs in `allowed`.
pub fn read_fasta_filtered(
    path: &Path,
    allowed: Option<&HashSet<String>>,
) -> Result<Vec<ContigRecord>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut contigs = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_keep = false;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(8192);
    let mut line = Vec::with_capacity(4096);

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("FASTA read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(id) = cur_id.take() {
                if cur_keep {
                    contigs.push(ContigRecord {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            let id = String::from_utf8_lossy(&header[..end]).into_owned();
            cur_keep = allowed.map(|set| set.contains(&id)).unwrap_or(true);
            cur_id = Some(id);
            cur_seq.clear();
        } else if cur_keep {
            cur_seq.reserve(line.len());
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(id) = cur_id.take() {
        if cur_keep {
            contigs.push(ContigRecord { id, seq: cur_seq });
        }
    }
    Ok(contigs)
}

/// Loads `contig_id -> length` from a 2-column TSV (optionally with header).
pub fn load_contigs_meta_tsv(path: &Path) -> Result<HashMap<String, u64>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut out = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let mut parts = s.split('\t');
        let cid = match parts.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let len_s = match parts.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        if let Ok(len) = len_s.parse::<u64>() {
            out.insert(cid.to_owned(), len);
        }
    }
    Ok(out)
}

/// Loads a `contig_id\tbin_id` mapping TSV into `bin_id -> Vec<contig_id>`.
pub fn load_bins_tsv(path: &Path) -> Result<BTreeMap<String, Vec<String>>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut bins: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut line = String::new();
    let mut first_data = true;
    let mut swapped = false;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with('@') {
            continue;
        }
        let parts: Vec<&str> = s.split('\t').collect();
        if parts.len() < 2 {
            continue;
        }
        let c0 = parts[0].trim();
        let c1 = parts[1].trim();
        if first_data {
            first_data = false;
            let l0 = c0.to_ascii_lowercase();
            let l1 = c1.to_ascii_lowercase();
            if l0 == "contig" || l0 == "contig_id" || l0 == "sequence_id" {
                continue;
            }
            if (l0 == "bin" || l0 == "bin_id") && (l1 == "contig" || l1 == "contig_id") {
                swapped = true;
                continue;
            }
        }
        let (contig_id, bin_id) = if swapped { (c1, c0) } else { (c0, c1) };
        if bin_id.is_empty() || bin_id.eq_ignore_ascii_case("unbinned") || bin_id == "NA" {
            continue;
        }
        bins.entry(bin_id.to_owned())
            .or_default()
            .push(contig_id.to_owned());
    }
    Ok(bins)
}

/// Collects sorted FASTA bin paths from a directory.
pub fn collect_bin_fastas(dir: &Path) -> Result<Vec<(String, PathBuf)>, String> {
    let entries = fs::read_dir(dir)
        .map_err(|e| format!("failed to list bins directory {}: {}", dir.display(), e))?;
    let mut out = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|e| format!("dir entry error: {}", e))?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        if is_fasta_path(&path) {
            let name = bin_name_from_path(&path);
            out.push((name, path));
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(out)
}

pub fn is_fasta_path(path: &Path) -> bool {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let base = name.strip_suffix(".gz").unwrap_or(&name);
    base.ends_with(".fa") || base.ends_with(".fna") || base.ends_with(".fasta")
}

pub fn bin_name_from_path(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("bin");
    let no_gz = name
        .strip_suffix(".gz")
        .or_else(|| name.strip_suffix(".GZ"))
        .unwrap_or(name);
    for ext in [".fasta", ".FASTA", ".fna", ".FNA", ".fa", ".FA"] {
        if let Some(stem) = no_gz.strip_suffix(ext) {
            return stem.to_owned();
        }
    }
    no_gz.to_owned()
}

/// Loads custom marker sets from either JSON (CheckM1 collocated or flat GTDB-Tk/KO) or TSV.
pub fn load_custom_marker_sets(path: &Path) -> Result<MarkerModel, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut text = String::new();
    reader
        .read_to_string(&mut text)
        .map_err(|e| format!("failed to read marker sets {}: {}", path.display(), e))?;
    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        let sets = parse_marker_sets_json(trimmed)?;
        let label = format!("Custom Marker Sets ({})", path.file_name().and_then(|s| s.to_str()).unwrap_or("json"));
        return Ok(MarkerModel::from_marker_sets(&sets, &label));
    }

    // Parse 2-column (`domain\tmarker`) or 3-column (`domain\tset_id\tmarker`) TSV.
    let mut grouped: BTreeMap<String, BTreeMap<String, Vec<String>>> = BTreeMap::new();
    for (idx, line) in text.lines().enumerate() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = s.split('\t').collect();
        if parts.len() == 2 {
            if idx == 0 && parts[0].eq_ignore_ascii_case("domain") {
                continue;
            }
            grouped
                .entry(parts[0].trim().to_owned())
                .or_default()
                .entry(parts[1].trim().to_owned())
                .or_default()
                .push(parts[1].trim().to_owned());
        } else if parts.len() >= 3 {
            if idx == 0 && parts[0].eq_ignore_ascii_case("domain") {
                continue;
            }
            grouped
                .entry(parts[0].trim().to_owned())
                .or_default()
                .entry(parts[1].trim().to_owned())
                .or_default()
                .push(parts[2].trim().to_owned());
        }
    }
    let mut sets_by_domain: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    for (dom, set_map) in grouped {
        sets_by_domain.insert(dom, set_map.into_values().collect());
    }
    let label = format!("Custom TSV Markers ({})", path.file_name().and_then(|s| s.to_str()).unwrap_or("tsv"));
    Ok(MarkerModel::from_marker_sets(&sets_by_domain, &label))
}

/// Loads per-contig markers from `markers.json` (`{"contig_id": ["PF00181", ...]}`).
pub fn load_markers_json(
    path: &Path,
    model: &MarkerModel,
) -> Result<HashMap<String, Vec<MarkerHit>>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut bytes = Vec::new();
    reader
        .read_to_end(&mut bytes)
        .map_err(|e| format!("failed to read {}: {}", path.display(), e))?;

    let mut out: HashMap<String, Vec<MarkerHit>> = HashMap::new();
    stream_contig_markers_json(&bytes, |contig, markers| {
        let mut hits = Vec::new();
        for m in markers {
            if let Some(mid) = model.lookup_marker(m) {
                hits.push(MarkerHit {
                    marker_id: mid,
                    bitscore: 0.0,
                    pident: 0.0,
                });
            }
        }
        if !hits.is_empty() {
            out.entry(contig.to_owned()).or_default().extend(hits);
        }
    })?;
    Ok(out)
}

/// Extracts the parent contig ID from a Prodigal protein ID (`contig_123` -> `contig`).
pub fn protein_id_to_contig(prot_id: &str) -> &str {
    // Handle CheckM2 `binΩcontig_orf` prefix when present.
    let base = prot_id.rsplit('Ω').next().unwrap_or(prot_id);
    if let Some(idx) = base.rfind('_') {
        let suffix = &base[idx + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return &base[..idx];
        }
    }
    base
}

/// Loads HMMER3 `--tblout` (or `--domtblout`) hits into `contig_id -> Vec<MarkerHit>`.
/// Deduplicates multiple hits on the same `(protein_id, marker_id)` by retaining the best bit-score.
pub fn load_hmmer_tblout(
    path: &Path,
    model: &MarkerModel,
    max_evalue: f64,
    min_score: f64,
) -> Result<HashMap<String, Vec<MarkerHit>>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut best_per_prot: HashMap<(String, u16), f32> = HashMap::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("HMMER read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = s.split_whitespace().collect();
        if cols.len() < 7 {
            continue;
        }
        let target_prot = cols[0];
        let query_name = cols[2];
        let query_acc = cols[3];

        // Resolve marker from either query accession (col 3) or query name (col 2).
        let mid = match model
            .lookup_marker(query_acc)
            .or_else(|| model.lookup_marker(query_name))
        {
            Some(id) => id,
            None => continue,
        };

        // Standard tblout has full-seq E-value at col 4 and score at col 5.
        // domtblout has target len at col 2, query name at col 3, query acc at col 4, E-value at col 6, score at col 7.
        let (evalue, score) = if let (Ok(ev), Ok(sc)) = (cols[4].parse::<f64>(), cols[5].parse::<f64>()) {
            (ev, sc)
        } else if cols.len() >= 8 {
            if let (Ok(ev), Ok(sc)) = (cols[6].parse::<f64>(), cols[7].parse::<f64>()) {
                (ev, sc)
            } else {
                continue;
            }
        } else {
            continue;
        };

        if evalue > max_evalue || score < min_score {
            continue;
        }

        let key = (target_prot.to_owned(), mid);
        let sc32 = score as f32;
        best_per_prot
            .entry(key)
            .and_modify(|v| {
                if sc32 > *v {
                    *v = sc32;
                }
            })
            .or_insert(sc32);
    }

    let mut out: HashMap<String, Vec<MarkerHit>> = HashMap::new();
    for ((prot_id, mid), bitscore) in best_per_prot {
        let contig = protein_id_to_contig(&prot_id).to_owned();
        out.entry(contig).or_default().push(MarkerHit {
            marker_id: mid,
            bitscore,
            pident: 0.0,
        });
    }
    Ok(out)
}

/// Loads DIAMOND BLASTP outfmt 6 hits into `contig_id -> Vec<MarkerHit>`.
/// Supports CheckM2 `UniRef100_...~K00001&K00002` targets and direct marker accessions.
pub fn load_diamond_tsv(
    path: &Path,
    model: &MarkerModel,
    max_evalue: f64,
    min_score: f64,
) -> Result<HashMap<String, Vec<MarkerHit>>, String> {
    let mut reader = open_maybe_gz(path)?;
    // Retain best hit per (protein_id, marker_id).
    let mut best_per_prot: HashMap<(String, u16), (f32, f32)> = HashMap::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("DIAMOND read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 12 {
            continue;
        }
        let qseqid = cols[0];
        let sseqid = cols[1];
        let pident = cols[2].parse::<f32>().unwrap_or(0.0);
        let evalue = cols[10].parse::<f64>().unwrap_or(1.0);
        let bitscore = cols[11].parse::<f64>().unwrap_or(0.0);
        if evalue > max_evalue || bitscore < min_score {
            continue;
        }

        // Extract candidate marker accessions from `UniRef~K1&K2` or raw target ID.
        let suffix = sseqid.split('~').nth(1).unwrap_or(sseqid);
        for token in suffix.split('&') {
            if let Some(mid) = model.lookup_marker(token) {
                let key = (qseqid.to_owned(), mid);
                let sc32 = bitscore as f32;
                best_per_prot
                    .entry(key)
                    .and_modify(|v| {
                        if sc32 > v.0 {
                            *v = (sc32, pident);
                        }
                    })
                    .or_insert((sc32, pident));
            }
        }
    }

    let mut out: HashMap<String, Vec<MarkerHit>> = HashMap::new();
    for ((prot_id, mid), (bitscore, pident)) in best_per_prot {
        let contig = protein_id_to_contig(&prot_id).to_owned();
        out.entry(contig).or_default().push(MarkerHit {
            marker_id: mid,
            bitscore,
            pident,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_protein_id_to_contig_and_bin_name() {
        assert_eq!(protein_id_to_contig("contig_643_145"), "contig_643");
        assert_eq!(
            protein_id_to_contig("binette_rs_0001ΩNODE_3_length_131880_cov_2.75_117"),
            "NODE_3_length_131880_cov_2.75"
        );
        assert_eq!(protein_id_to_contig("plain_contig"), "plain_contig");
        assert_eq!(bin_name_from_path(Path::new("/tmp/bin_001.fa.gz")), "bin_001");
        assert_eq!(bin_name_from_path(Path::new("/tmp/mag_A.fna")), "mag_A");
    }

    #[test]
    fn test_custom_flat_marker_sets_json() {
        let flat_json = r#"{"bac120": ["PF00181", "PF00189"], "ar53": ["TIGR00336"]}"#;
        let sets = parse_marker_sets_json(flat_json).unwrap();
        let model = MarkerModel::from_marker_sets(&sets, "GTDB-Tk");
        assert_eq!(model.num_markers, 3);
        assert!(model.bacteria_idx.is_some());
        assert!(model.archaea_idx.is_some());
    }
}
