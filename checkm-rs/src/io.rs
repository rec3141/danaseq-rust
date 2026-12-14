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

/// Loads HMMER3 `--tblout` or `--domtblout` hits into `contig_id -> Vec<MarkerHit>`.
/// Detects `--domtblout` vs `--tblout` per row, applies CheckM1 `vetHit` per-model cutoffs
/// (or generic `max_evalue`/`min_score` when `use_model_cutoffs` is false), and retains the
/// highest bit-score per `(protein_id, marker_id)`.
pub fn load_hmmer_tblout(
    path: &Path,
    model: &MarkerModel,
    max_evalue: f64,
    min_score: f64,
    use_model_cutoffs: bool,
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

        // Distinguish HMMER3 --domtblout (tlen at col 2, qlen at col 5, dom#/of at cols 9-10)
        // from --tblout (query name at col 2, query acc at col 3, E-value at col 4, score at col 5).
        let is_domtbl = cols.len() >= 22
            && cols[2].parse::<usize>().is_ok()
            && cols[5].parse::<usize>().is_ok()
            && cols[9].parse::<usize>().is_ok()
            && cols[10].parse::<usize>().is_ok();

        let (query_name, query_acc, evalue, full_score, dom_score, ali_cov) = if is_domtbl {
            let (Ok(qlen), Ok(ev), Ok(sc), Ok(dsc), Ok(ali_from), Ok(ali_to)) = (
                cols[5].parse::<usize>(),
                cols[6].parse::<f64>(),
                cols[7].parse::<f64>(),
                cols[13].parse::<f64>(),
                cols[17].parse::<usize>(),
                cols[18].parse::<usize>(),
            ) else {
                continue;
            };
            let cov = if qlen > 0 {
                Some((ali_to.saturating_sub(ali_from)) as f64 / (qlen as f64))
            } else {
                None
            };
            (cols[3], cols[4], ev, sc, dsc, cov)
        } else {
            let (Ok(ev), Ok(sc)) = (cols[4].parse::<f64>(), cols[5].parse::<f64>()) else {
                continue;
            };
            let dsc = cols
                .get(8)
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(sc);
            (cols[2], cols[3], ev, sc, dsc, None)
        };

        // Resolve marker from either query accession or query name.
        let mid = match model
            .lookup_marker(query_acc)
            .or_else(|| model.lookup_marker(query_name))
        {
            Some(id) => id,
            None => continue,
        };

        if !model.vet_hmmer_hit(
            mid,
            evalue,
            full_score,
            dom_score,
            ali_cov,
            use_model_cutoffs,
            max_evalue,
            min_score,
        ) {
            continue;
        }

        let key = (target_prot.to_owned(), mid);
        let sc32 = full_score as f32;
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

    #[test]
    fn test_load_hmmer_domtblout_parses_pfam_and_tigrfam_accurately() {
        let model = MarkerModel::embedded_checkm1();
        let tmp = std::env::temp_dir().join(format!(
            "checkm_rs_domtbl_{}.domtblout",
            std::process::id()
        ));
        // Real HMMER3 --domtblout layout (23 columns):
        // col 2=tlen, col 3=qname, col 4=qacc, col 5=qlen, col 6=E-val, col 7=full_score,
        // col 13=dom_score, col 17=ali_from, col 18=ali_to.
        let content = "\
#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord
# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target
contig1_1            -             55 Ribosomal_L39        PF00832.15    43   1.2e-12   46.5   0.3   1   1   1.4e-12   1.5e-12   46.1   0.3     2    42     5    45     4    46 0.96 ribosomal protein L39
contig1_2            -            430 TIGR00967            TIGR00967    414   1.0e-120 410.0   0.0   1   1   1.1e-120  1.1e-120 409.2   0.0     1   410    10   420     9   421 0.99 secY translocase
contig2_1            -             60 Ribosomal_L39        PF00832.15    43   2.0e-06   25.0   0.1   1   1   2.2e-06   2.2e-06   24.8   0.1     1    10     5    14     4    15 0.92 short pseudogene fragment
";
        fs::write(&tmp, content).unwrap();

        let hits = load_hmmer_tblout(&tmp, &model, 1e-5, 30.0, true).unwrap();
        let _ = fs::remove_file(&tmp);

        let pf_id = model.lookup_marker("PF00832").unwrap();
        let tigr_id = model.lookup_marker("TIGR00967").unwrap();

        let c1 = hits.get("contig1").expect("contig1 must have Pfam and TIGRFAM hits");
        assert_eq!(c1.len(), 2);
        assert!(c1.iter().any(|h| h.marker_id == pf_id && (h.bitscore - 46.5).abs() < 0.01));
        assert!(c1.iter().any(|h| h.marker_id == tigr_id && (h.bitscore - 410.0).abs() < 0.01));
        // contig2_1 has ali_len/qlen = (14-5)/43 = 0.209 < 0.30 pseudogene threshold -> rejected.
        assert!(
            !hits.contains_key("contig2"),
            "domtblout pseudogene fragment (<30% model length) must be rejected"
        );
    }

    #[test]
    fn test_checkm1_vethit_rejects_weak_hits_and_respects_override() {
        let model = MarkerModel::embedded_checkm1();
        let tmp = std::env::temp_dir().join(format!(
            "checkm_rs_vethit_{}.tblout",
            std::process::id()
        ));
        // Unfiltered hmmsearch --tblout containing:
        // - contigA_1: TIGR00967 (NC = 233.3) with strong 300.0 bits -> PASSES vetHit
        // - contigA_2: TIGR00967 (NC = 233.3) weak paralog with 80.0 bits, E=1e-20 -> REJECTED by vetHit
        // - contigB_1: PF00832 (GA = 21.6) real hit with 24.5 bits, E=1e-6 -> PASSES vetHit
        // - contigB_2: PF00832 (GA = 21.6) weak hit with 18.0 bits, E=1e-6 -> REJECTED by vetHit
        // - contigC_1: PF00181 (GA = 27.1) seq=28.0 but dom=19.0 (< 27.1) -> REJECTED by vetHit
        let content = "\
contigA_1  -  TIGR00967      TIGR00967   1.0e-90  300.0  0.0  1.1e-90  299.0  0.0  1.0  1  0  0  1  1  1  1  strong_tigr
contigA_2  -  TIGR00967      TIGR00967   1.0e-20   80.0  0.0  1.2e-20   79.0  0.0  1.0  1  0  0  1  1  1  1  weak_paralog
contigB_1  -  Ribosomal_L39  PF00832.15  1.0e-06   24.5  0.1  1.1e-06   24.2  0.1  1.0  1  0  0  1  1  1  1  real_pfam
contigB_2  -  Ribosomal_L39  PF00832.15  1.0e-06   18.0  0.1  1.1e-06   17.8  0.1  1.0  1  0  0  1  1  1  1  below_ga
contigC_1  -  Ribosomal_L2   PF00181.18  1.0e-07   28.0  0.2  2.0e-04   19.0  0.1  1.5  2  0  0  2  2  2  1  below_dom_ga
";
        fs::write(&tmp, content).unwrap();

        // Default CheckM1 vetHit mode (use_model_cutoffs = true):
        let vetted = load_hmmer_tblout(&tmp, &model, 1e-5, 30.0, true).unwrap();
        let c_a = vetted.get("contigA").expect("contigA must retain strong TIGR00967");
        assert_eq!(c_a.len(), 1, "weak TIGR00967 paralog (80 bits < NC 233.3) must be rejected");
        assert!((c_a[0].bitscore - 300.0).abs() < 0.01);

        let c_b = vetted.get("contigB").expect("contigB must retain real PF00832 (24.5 >= GA 21.6)");
        assert_eq!(c_b.len(), 1, "below-GA PF00832 (18.0 < 21.6) must be rejected");
        assert!((c_b[0].bitscore - 24.5).abs() < 0.01);

        assert!(
            !vetted.contains_key("contigC"),
            "hit with dom_score below model GA domain cutoff must be rejected"
        );

        // Explicit CLI override (use_model_cutoffs = false, min_score = 30.0, max_evalue = 1e-5):
        let overridden = load_hmmer_tblout(&tmp, &model, 1e-5, 30.0, false).unwrap();
        assert_eq!(
            overridden.get("contigA").unwrap().len(),
            2,
            "generic override must accept both >=30-bit TIGR00967 hits"
        );
        assert!(
            !overridden.contains_key("contigB"),
            "generic override min_score=30 must reject 24.5-bit hit"
        );

        let _ = fs::remove_file(&tmp);
    }
}
