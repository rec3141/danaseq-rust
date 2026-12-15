//! File I/O with native `libz` gzip streaming, FASTA/TSV readers, and marker hit loaders
//! (`markers.json`, HMMER3 `--tblout`/`--domtblout`, and DIAMOND BLASTP TSV).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::ffi::{c_char, c_int, c_uint, c_void, CStr, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use crate::clans::checkm1_clan_competitor;
use crate::json::{parse_marker_sets_json, stream_contig_markers_json};
use crate::markers::{normalize_marker_name, MarkerHit, MarkerModel};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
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

    fn last_gz_error(&self) -> io::Error {
        let mut errnum: c_int = 0;
        let msg = unsafe {
            let ptr = gzerror(self.handle, &mut errnum);
            if ptr.is_null() {
                "unknown zlib error".to_string()
            } else {
                CStr::from_ptr(ptr).to_string_lossy().into_owned()
            }
        };
        io::Error::new(io::ErrorKind::Other, format!("zlib error ({errnum}): {msg}"))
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
            Err(self.last_gz_error())
        } else if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    "truncated gzip stream".to_string()
                } else {
                    unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
                };
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("zlib EOF error ({errnum}): {msg}"),
                ));
            }
            Ok(0)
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

/// Collects sorted FASTA bin paths from a directory, rejecting duplicate bin IDs.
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
    out.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    for pair in out.windows(2) {
        if pair[0].0 == pair[1].0 {
            return Err(format!(
                "duplicate bin ID '{}' in {}: '{}' collides with '{}'",
                pair[0].0,
                dir.display(),
                pair[0].1.display(),
                pair[1].1.display()
            ));
        }
    }
    Ok(out)
}

fn strip_suffix_ci<'a>(s: &'a str, suffix: &str) -> Option<&'a str> {
    if s.len() >= suffix.len() {
        let split = s.len() - suffix.len();
        if s.is_char_boundary(split) && s[split..].eq_ignore_ascii_case(suffix) {
            return Some(&s[..split]);
        }
    }
    None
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
    let no_gz = strip_suffix_ci(name, ".gz").unwrap_or(name);
    for ext in [".fasta", ".fna", ".fa"] {
        if let Some(stem) = strip_suffix_ci(no_gz, ext) {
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

/// Splits a Prodigal / CheckM2 protein ID (`[binΩ]<contig>_<orf_num>`) into
/// `(contig_id, Some(orf_num))`, or `(contig_id, None)` when no numeric ORF suffix is present.
pub fn parse_protein_contig_and_orf(prot_id: &str) -> (&str, Option<u64>) {
    // Handle CheckM2 `binΩcontig_orf` prefix when present.
    let base = prot_id.rsplit('Ω').next().unwrap_or(prot_id);
    if let Some(idx) = base.rfind('_') {
        let suffix = &base[idx + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            if let Ok(num) = suffix.parse::<u64>() {
                return (&base[..idx], Some(num));
            }
        }
    }
    (base, None)
}

/// Extracts the parent contig ID from a Prodigal protein ID (`contig_123` -> `contig`).
#[cfg(test)]
pub fn protein_id_to_contig(prot_id: &str) -> &str {
    parse_protein_contig_and_orf(prot_id).0
}

#[derive(Debug, Clone, Copy)]
struct HmmerProtHit {
    /// `Some(mid)` for target markers in the active model; `None` for non-marker Pfam clan competitors.
    marker_id: Option<u16>,
    /// Pfam clan ID when the hit is a Pfam model belonging to a known CheckM1 clan.
    clan: Option<&'static str>,
    bitscore: f32,
    dom_score: f32,
    evalue: f64,
    i_evalue: f64,
    /// Alignment coordinates `(ali_from, ali_to)` on the protein when parsed from `--domtblout`.
    ali_range: Option<(usize, usize)>,
}

/// Returns true when two hits on the same protein overlap in alignment coordinates,
/// or when either hit lacks alignment coordinates (`--tblout` mode).
#[inline]
fn regions_overlap(a: Option<(usize, usize)>, b: Option<(usize, usize)>) -> bool {
    match (a, b) {
        (Some((sa, ea)), Some((sb, eb))) => sa < eb && sb < ea,
        _ => true,
    }
}

/// Resolves Pfam clan overlaps per protein across all vetted alignment intervals (including
/// non-marker CheckM1 clan competitors), keeping the lowest-E-value hit for each overlapping
/// region within a Pfam clan (CheckM1 `pfam.filterHitsFromSameClan`), then collapsing retained
/// target-marker intervals to one hit per `(protein, marker)`.
fn filter_pfam_clans_per_protein(
    by_prot: HashMap<String, Vec<HmmerProtHit>>,
) -> Vec<(String, u16, f32)> {
    let mut kept_all = Vec::new();
    for (prot_id, mut hits) in by_prot {
        if hits.len() == 1 {
            let h = hits[0];
            if let Some(mid) = h.marker_id {
                kept_all.push((prot_id, mid, h.bitscore));
            }
            continue;
        }
        // Lowest full-sequence E-value (then domain i-Evalue) wins, matching CheckM1 `pfam.py`.
        hits.sort_by(|a, b| {
            a.evalue
                .total_cmp(&b.evalue)
                .then_with(|| a.i_evalue.total_cmp(&b.i_evalue))
                .then_with(|| b.bitscore.total_cmp(&a.bitscore))
                .then_with(|| b.dom_score.total_cmp(&a.dom_score))
                .then_with(|| a.marker_id.cmp(&b.marker_id))
                .then_with(|| a.ali_range.cmp(&b.ali_range))
        });

        let mut kept: Vec<HmmerProtHit> = Vec::with_capacity(hits.len());
        for hit in hits {
            let shadowed = if let Some(cl) = hit.clan {
                kept.iter().any(|k_hit| {
                    k_hit.clan == Some(cl)
                        && (k_hit.marker_id != hit.marker_id || hit.marker_id.is_none())
                        && regions_overlap(hit.ali_range, k_hit.ali_range)
                })
            } else {
                false
            };
            if !shadowed {
                kept.push(hit);
            }
        }

        // Collapse multiple retained intervals of the same target marker on one protein to its top score.
        let mut best_by_marker: HashMap<u16, f32> = HashMap::new();
        for h in kept {
            let Some(mid) = h.marker_id else {
                continue;
            };
            best_by_marker
                .entry(mid)
                .and_modify(|sc| {
                    if h.bitscore > *sc {
                        *sc = h.bitscore;
                    }
                })
                .or_insert(h.bitscore);
        }
        for (mid, sc) in best_by_marker {
            kept_all.push((prot_id.clone(), mid, sc));
        }
    }
    kept_all
}

/// Collapses contiguous adjacent split-ORF runs (`orf[k] == orf[k - 1] + 1`) hitting the same
/// marker on the same contig into a single `MarkerHit` keeping the highest bitscore
/// (CheckM1 `identifyAdjacentMarkerGenes`).
fn merge_adjacent_orf_hits(
    prot_hits: impl IntoIterator<Item = (String, u16, f32, f32)>,
) -> HashMap<String, Vec<MarkerHit>> {
    let mut by_contig_marker: HashMap<(String, u16), (Vec<(u64, f32, f32)>, Vec<(f32, f32)>)> =
        HashMap::new();

    for (prot_id, mid, bitscore, pident) in prot_hits {
        let (contig, orf_opt) = parse_protein_contig_and_orf(&prot_id);
        let entry = by_contig_marker
            .entry((contig.to_owned(), mid))
            .or_default();
        if let Some(orf_num) = orf_opt {
            entry.0.push((orf_num, bitscore, pident));
        } else {
            entry.1.push((bitscore, pident));
        }
    }

    let mut out: HashMap<String, Vec<MarkerHit>> = HashMap::new();
    for ((contig, mid), (mut numbered, unnumbered)) in by_contig_marker {
        let dest = out.entry(contig).or_default();

        if !numbered.is_empty() {
            numbered.sort_unstable_by(|a, b| a.0.cmp(&b.0));
            let mut prev_orf = numbered[0].0;
            let mut best_sc = numbered[0].1;
            let mut best_pid = numbered[0].2;

            for &(orf, sc, pid) in &numbered[1..] {
                if orf <= prev_orf.saturating_add(1) {
                    if sc > best_sc {
                        best_sc = sc;
                        best_pid = pid;
                    }
                    prev_orf = orf;
                } else {
                    dest.push(MarkerHit {
                        marker_id: mid,
                        bitscore: best_sc,
                        pident: best_pid,
                    });
                    prev_orf = orf;
                    best_sc = sc;
                    best_pid = pid;
                }
            }
            dest.push(MarkerHit {
                marker_id: mid,
                bitscore: best_sc,
                pident: best_pid,
            });
        }

        for (bitscore, pident) in unnumbered {
            dest.push(MarkerHit {
                marker_id: mid,
                bitscore,
                pident,
            });
        }
    }
    out
}

/// Loads HMMER3 `--tblout` or `--domtblout` hits into `contig_id -> Vec<MarkerHit>`.
/// Detects `--domtblout` vs `--tblout` per row, applies CheckM1 `vetHit` per-model cutoffs
/// (or generic `max_evalue`/`min_score` when `use_model_cutoffs` is false), resolves Pfam
/// clan overlaps per protein, and merges adjacent split-ORF hits on the same contig.
pub fn load_hmmer_tblout(
    path: &Path,
    model: &MarkerModel,
    max_evalue: f64,
    min_score: f64,
    use_model_cutoffs: bool,
) -> Result<HashMap<String, Vec<MarkerHit>>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut hits_by_prot: HashMap<String, Vec<HmmerProtHit>> = HashMap::new();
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

        let (query_name, query_acc, evalue, i_evalue, full_score, dom_score, ali_cov, ali_range) =
            if is_domtbl {
                let (Ok(qlen), Ok(ev), Ok(sc), Ok(iev), Ok(dsc), Ok(ali_from), Ok(ali_to)) = (
                    cols[5].parse::<usize>(),
                    cols[6].parse::<f64>(),
                    cols[7].parse::<f64>(),
                    cols[12].parse::<f64>(),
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
                (
                    cols[3],
                    cols[4],
                    ev,
                    iev,
                    sc,
                    dsc,
                    cov,
                    Some((ali_from, ali_to)),
                )
            } else {
                let (Ok(ev), Ok(sc)) = (cols[4].parse::<f64>(), cols[5].parse::<f64>()) else {
                    continue;
                };
                let dsc = cols
                    .get(8)
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(sc);
                (cols[2], cols[3], ev, ev, sc, dsc, None, None)
            };

        // Resolve marker from either query accession or query name; otherwise retain vetted
        // CheckM1 same-clan Pfam competitors so they shadow weaker overlapping marker hits.
        let cand = if let Some(mid) = model
            .lookup_marker(query_acc)
            .or_else(|| model.lookup_marker(query_name))
        {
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
            HmmerProtHit {
                marker_id: Some(mid),
                clan: model.pfam_clan(mid),
                bitscore: full_score as f32,
                dom_score: dom_score as f32,
                evalue,
                i_evalue,
                ali_range,
            }
        } else if use_model_cutoffs {
            let norm_acc = if query_acc != "-" {
                normalize_marker_name(query_acc)
            } else {
                normalize_marker_name(query_name)
            };
            let Some((clan, seq_min, dom_min)) = checkm1_clan_competitor(&norm_acc) else {
                continue;
            };
            if let Some(cov) = ali_cov {
                if cov < 0.3 {
                    continue;
                }
            }
            if full_score < seq_min || dom_score < dom_min {
                continue;
            }
            HmmerProtHit {
                marker_id: None,
                clan: Some(clan),
                bitscore: full_score as f32,
                dom_score: dom_score as f32,
                evalue,
                i_evalue,
                ali_range,
            }
        } else {
            continue;
        };

        hits_by_prot
            .entry(target_prot.to_owned())
            .or_default()
            .push(cand);
    }

    let clan_filtered = filter_pfam_clans_per_protein(hits_by_prot);
    Ok(merge_adjacent_orf_hits(
        clan_filtered
            .into_iter()
            .map(|(prot_id, mid, sc)| (prot_id, mid, sc, 0.0)),
    ))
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

    Ok(merge_adjacent_orf_hits(
        best_per_prot
            .into_iter()
            .map(|((prot_id, mid), (bitscore, pident))| (prot_id, mid, bitscore, pident)),
    ))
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
contigA_5  -  TIGR00967      TIGR00967   1.0e-20   80.0  0.0  1.2e-20   79.0  0.0  1.0  1  0  0  1  1  1  1  weak_paralog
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

    #[test]
    fn test_adjacent_split_orf_merging_prevents_false_contamination() {
        let model = MarkerModel::embedded_checkm1();
        let tmp = std::env::temp_dir().join(format!(
            "checkm_rs_split_orf_{}.tblout",
            std::process::id()
        ));
        // contigS has a marker split across 3 adjacent ORFs (10, 11, 12) -> must merge to 1 hit.
        // contigD has two non-adjacent copies of the same marker (10 and 12) -> must stay 2 hits.
        let content = "\
contigS_10  -  TIGR00967  TIGR00967  1.0e-80  260.0  0.0  1.0e-80  259.0  0.0  1.0  1  0  0  1  1  1  1  frag_a
contigS_11  -  TIGR00967  TIGR00967  1.0e-95  310.0  0.0  1.0e-95  309.0  0.0  1.0  1  0  0  1  1  1  1  frag_b
contigS_12  -  TIGR00967  TIGR00967  1.0e-75  250.0  0.0  1.0e-75  249.0  0.0  1.0  1  0  0  1  1  1  1  frag_c
contigD_10  -  TIGR00967  TIGR00967  1.0e-90  300.0  0.0  1.0e-90  299.0  0.0  1.0  1  0  0  1  1  1  1  copy_1
contigD_12  -  TIGR00967  TIGR00967  1.0e-85  280.0  0.0  1.0e-85  279.0  0.0  1.0  1  0  0  1  1  1  1  copy_2
";
        fs::write(&tmp, content).unwrap();

        let hits = load_hmmer_tblout(&tmp, &model, 1e-5, 30.0, true).unwrap();
        let _ = fs::remove_file(&tmp);

        let split_hits = hits.get("contigS").expect("contigS present");
        assert_eq!(split_hits.len(), 1, "3 adjacent split ORFs must collapse into 1 marker hit");
        assert!((split_hits[0].bitscore - 310.0).abs() < 0.01, "merged hit keeps max bitscore");

        let split_scored = model.score_hits(
            &split_hits.iter().map(|&h| (h, 0.50f32)).collect::<Vec<_>>(),
        );
        assert_eq!(split_scored.contamination, 0.0, "merged split ORF must produce 0% contamination");

        let dup_hits = hits.get("contigD").expect("contigD present");
        assert_eq!(dup_hits.len(), 2, "non-adjacent ORFs (10, 12) must remain 2 distinct hits");
        let dup_scored = model.score_hits(
            &dup_hits.iter().map(|&h| (h, 0.50f32)).collect::<Vec<_>>(),
        );
        assert!(dup_scored.contamination > 0.0, "non-adjacent duplicate must count as contamination");
    }

    #[test]
    fn test_pfam_clan_overlap_resolution_tblout_and_domtblout() {
        let model = MarkerModel::embedded_checkm1();
        let pf164 = model.lookup_marker("PF00164").unwrap();
        let pf181 = model.lookup_marker("PF00181").unwrap();
        let pf366 = model.lookup_marker("PF00366").unwrap();
        assert_eq!(model.pfam_clan(pf164), Some("CL0021"));
        assert_eq!(model.pfam_clan(pf181), Some("CL0021"));
        assert_eq!(model.pfam_clan(pf366), Some("CL0021"));

        // 1. --tblout: single protein hitting two CL0021 members keeps only the higher-bitscore hit.
        let tmp_tbl = std::env::temp_dir().join(format!(
            "checkm_rs_clan_{}.tblout",
            std::process::id()
        ));
        let tbl_content = "\
ctg1_1  -  Ribosom_S12_S23  PF00164.20  1.0e-40  140.0  0.1  1.1e-40  139.0  0.1  1.0  1  0  0  1  1  1  1  winner
ctg1_1  -  Ribosomal_L2     PF00181.18  1.0e-12   55.0  0.1  1.2e-12   54.0  0.1  1.0  1  0  0  1  1  1  1  clan_mate
ctg1_1  -  TIGR00967        TIGR00967   1.0e-90  300.0  0.0  1.0e-90  299.0  0.0  1.0  1  0  0  1  1  1  1  non_pfam
";
        fs::write(&tmp_tbl, tbl_content).unwrap();
        let hits_tbl = load_hmmer_tblout(&tmp_tbl, &model, 1e-5, 30.0, true).unwrap();
        let _ = fs::remove_file(&tmp_tbl);

        let c1 = hits_tbl.get("ctg1").expect("ctg1 hits");
        assert_eq!(c1.len(), 2, "weaker CL0021 clan-mate must be filtered while TIGR is kept");
        assert!(c1.iter().any(|h| h.marker_id == pf164 && (h.bitscore - 140.0).abs() < 0.01));
        assert!(!c1.iter().any(|h| h.marker_id == pf181));

        // 2. --domtblout: overlapping CL0021 hits on ctg2_1 keep highest bitscore only,
        //    while non-overlapping CL0021 hits on fusion protein ctg3_1 are both retained.
        let tmp_dom = std::env::temp_dir().join(format!(
            "checkm_rs_clan_{}.domtblout",
            std::process::id()
        ));
        let dom_content = "\
ctg2_1  -  250  Ribosom_S12_S23  PF00164.20  122  1.0e-40  140.0  0.1  1  1  1.0e-40  1.0e-40  139.0  0.1  1  120  10  130  10  130  0.98  overlap_winner
ctg2_1  -  250  Ribosomal_L2     PF00181.18   77  1.0e-15   62.0  0.1  1  1  1.0e-15  1.0e-15   61.0  0.1  1   75  50  125  48  127  0.95  overlap_loser
ctg3_1  -  400  Ribosom_S12_S23  PF00164.20  122  1.0e-40  140.0  0.1  1  1  1.0e-40  1.0e-40  139.0  0.1  1  120  10  130  10  130  0.98  fusion_domain1
ctg3_1  -  400  Ribosomal_L2     PF00181.18   77  1.0e-18   72.0  0.1  1  1  1.0e-18  1.0e-18   71.0  0.1  1   75  220 295  218 298  0.97  fusion_domain2
";
        fs::write(&tmp_dom, dom_content).unwrap();
        let hits_dom = load_hmmer_tblout(&tmp_dom, &model, 1e-5, 30.0, true).unwrap();
        let _ = fs::remove_file(&tmp_dom);

        let c2 = hits_dom.get("ctg2").expect("ctg2 hits");
        assert_eq!(c2.len(), 1, "overlapping CL0021 region must keep only the winning PF00164");
        assert_eq!(c2[0].marker_id, pf164);

        let c3 = hits_dom.get("ctg3").expect("ctg3 hits");
        assert_eq!(c3.len(), 2, "non-overlapping domains on a fusion protein must both be retained");
        assert!(c3.iter().any(|h| h.marker_id == pf164));
        assert!(c3.iter().any(|h| h.marker_id == pf181));
    }

    #[test]
    fn test_load_diamond_tsv_parses_12_col_and_merges_adjacent_orfs() {
        let model = MarkerModel::embedded_checkm1();
        let tmp = std::env::temp_dir().join(format!(
            "checkm_rs_dmnd_{}.tsv",
            std::process::id()
        ));
        // Standard 12-column DIAMOND outfmt 6 TSV with:
        // - contigX_3 and contigX_4 hitting PF00181 (adjacent split ORF -> merge to 1 hit, max bitscore)
        // - contigX_9 hitting UniRef100~PF00181&TIGR00967 (non-adjacent PF00181 + multi-marker TIGR00967)
        // - contigY_1 below min_score (rejected)
        let content = "\
contigX_3\tUniRef100_A~PF00181\t92.5\t75\t5\t0\t1\t75\t1\t75\t1.0e-30\t120.0
contigX_4\tUniRef100_B~PF00181\t95.0\t76\t3\t0\t1\t76\t1\t76\t1.0e-40\t150.0
contigX_9\tUniRef100_C~PF00181&TIGR00967\t88.0\t70\t8\t0\t1\t70\t1\t70\t1.0e-25\t110.0
contigY_1\tUniRef100_D~PF00181\t50.0\t40\t20\t0\t1\t40\t1\t40\t1.0e-06\t25.0
";
        fs::write(&tmp, content).unwrap();
        let hits = load_diamond_tsv(&tmp, &model, 1e-5, 30.0).unwrap();
        let _ = fs::remove_file(&tmp);

        let pf181 = model.lookup_marker("PF00181").unwrap();
        let tigr = model.lookup_marker("TIGR00967").unwrap();

        let cx = hits.get("contigX").expect("contigX hits");
        let pf181_hits: Vec<&MarkerHit> = cx.iter().filter(|h| h.marker_id == pf181).collect();
        let tigr_hits: Vec<&MarkerHit> = cx.iter().filter(|h| h.marker_id == tigr).collect();
        assert_eq!(pf181_hits.len(), 2, "ORFs 3+4 merge to 1, ORF 9 stays separate -> 2 hits");
        assert!(pf181_hits.iter().any(|h| (h.bitscore - 150.0).abs() < 0.01 && (h.pident - 95.0).abs() < 0.01));
        assert!(pf181_hits.iter().any(|h| (h.bitscore - 110.0).abs() < 0.01));
        assert_eq!(tigr_hits.len(), 1);
        assert!(!hits.contains_key("contigY"), "below min_score DIAMOND hit must be filtered");
    }

    #[test]
    fn test_gzip_reader_valid_truncated_missing_footer_and_bad_trailer() {
        use std::io::Write;
        use std::process::{Command, Stdio};

        let dir = std::env::temp_dir().join(format!(
            "checkm_rs_gz_test_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let mut payload = String::new();
        for i in 0..20_000u32 {
            payload.push_str(&format!("line_{:05}_ACGTACGT\n", i));
        }
        let payload_bytes = payload.as_bytes();

        let mut child = Command::new("gzip")
            .arg("-c")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.as_mut().unwrap().write_all(payload_bytes).unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success());
        let gz_bytes = output.stdout;
        assert!(gz_bytes.len() > 64);

        // 1. Intact single-member gzip succeeds with full payload.
        let valid_path = dir.join("valid.txt.gz");
        fs::write(&valid_path, &gz_bytes).unwrap();
        let mut out = Vec::new();
        open_maybe_gz(&valid_path).unwrap().read_to_end(&mut out).unwrap();
        assert_eq!(out, payload_bytes);

        // 2. Truncated payload returns an error.
        let half_path = dir.join("half.txt.gz");
        fs::write(&half_path, &gz_bytes[..gz_bytes.len() / 2]).unwrap();
        let mut buf = Vec::new();
        assert!(
            open_maybe_gz(&half_path).unwrap().read_to_end(&mut buf).is_err(),
            "truncated gzip payload must return error"
        );

        // 3. Missing 8-byte gzip footer returns an error.
        let no_footer_path = dir.join("no_footer.txt.gz");
        fs::write(&no_footer_path, &gz_bytes[..gz_bytes.len() - 8]).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&no_footer_path).unwrap().read_to_end(&mut buf).is_err(),
            "gzip stream missing footer must return error"
        );

        // 4. Corrupted trailer CRC byte returns an error.
        let mut bad_crc = gz_bytes.clone();
        let crc_idx = bad_crc.len() - 6;
        bad_crc[crc_idx] ^= 0xff;
        let bad_crc_path = dir.join("bad_crc.txt.gz");
        fs::write(&bad_crc_path, &bad_crc).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&bad_crc_path).unwrap().read_to_end(&mut buf).is_err(),
            "gzip stream with corrupted trailer must return error"
        );

        // 5. Concatenated multi-member gzip succeeds and truncated second member fails.
        let mut pair = gz_bytes.clone();
        pair.extend_from_slice(&gz_bytes);
        let pair_path = dir.join("pair.txt.gz");
        fs::write(&pair_path, &pair).unwrap();
        buf.clear();
        open_maybe_gz(&pair_path).unwrap().read_to_end(&mut buf).unwrap();
        assert_eq!(buf.len(), payload_bytes.len() * 2);

        let mut pair_trunc = gz_bytes.clone();
        pair_trunc.extend_from_slice(&gz_bytes[..gz_bytes.len() / 2]);
        let pair_trunc_path = dir.join("pair_trunc.txt.gz");
        fs::write(&pair_trunc_path, &pair_trunc).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&pair_trunc_path).unwrap().read_to_end(&mut buf).is_err(),
            "multi-member gzip with truncated second member must return error"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_collect_bin_fastas_rejects_duplicate_ids() {
        let dir = std::env::temp_dir().join(format!(
            "checkm_rs_dup_dir_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let plain = dir.join("sample.fna");
        let gz = dir.join("sample.fna.gz");
        fs::write(&plain, ">c1\nACGT\n").unwrap();
        fs::write(&gz, b"dummy").unwrap();

        let err = collect_bin_fastas(&dir).unwrap_err();
        assert!(err.contains("sample"), "error should mention colliding ID: {err}");
        assert!(
            err.contains(&plain.display().to_string()),
            "error should identify first path: {err}"
        );
        assert!(
            err.contains(&gz.display().to_string()),
            "error should identify second path: {err}"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_pfam_clan_domtblout_order_independent_multi_interval() {
        let model = MarkerModel::embedded_checkm1();
        let pf164 = model.lookup_marker("PF00164").unwrap();
        let pf181 = model.lookup_marker("PF00181").unwrap();

        let row_first = "ctgM_1  -  400  Ribosom_S12_S23  PF00164.20  122  1.0e-40  140.0  0.1  1  2  1.0e-40  1.0e-40  139.0  0.1  1  120  10  130  10  130  0.98  dom1\n";
        let row_second = "ctgM_1  -  400  Ribosom_S12_S23  PF00164.20  122  1.0e-40  140.0  0.1  2  2  1.0e-40  1.0e-40  139.0  0.1  1  120  220 340  218 342  0.98  dom2\n";
        let row_conflict = "ctgM_1  -  400  Ribosomal_L2     PF00181.18   77  1.0e-18   72.0  0.1  1  1  1.0e-18  1.0e-18   71.0  0.1  1   75  220 295  218 298  0.97  conflict\n";
        let row_ctrl_a = "ctgC_1  -  400  Ribosom_S12_S23  PF00164.20  122  1.0e-40  140.0  0.1  1  1  1.0e-40  1.0e-40  139.0  0.1  1  120  10  130  10  130  0.98  ctrl1\n";
        let row_ctrl_b = "ctgC_1  -  400  Ribosomal_L2     PF00181.18   77  1.0e-18   72.0  0.1  1  1  1.0e-18  1.0e-18   71.0  0.1  1   75  220 295  218 298  0.97  ctrl2\n";

        let tmp1 = std::env::temp_dir().join(format!(
            "checkm_rs_clan_perm1_{}.domtblout",
            std::process::id()
        ));
        let tmp2 = std::env::temp_dir().join(format!(
            "checkm_rs_clan_perm2_{}.domtblout",
            std::process::id()
        ));

        let perm1 = format!("{row_first}{row_second}{row_conflict}{row_ctrl_a}{row_ctrl_b}");
        let perm2 = format!("{row_second}{row_first}{row_conflict}{row_ctrl_a}{row_ctrl_b}");
        fs::write(&tmp1, perm1).unwrap();
        fs::write(&tmp2, perm2).unwrap();

        let hits1 = load_hmmer_tblout(&tmp1, &model, 1e-5, 30.0, true).unwrap();
        let hits2 = load_hmmer_tblout(&tmp2, &model, 1e-5, 30.0, true).unwrap();
        let _ = fs::remove_file(&tmp1);
        let _ = fs::remove_file(&tmp2);

        for (label, hits) in [("order 1", &hits1), ("order 2", &hits2)] {
            let cm = hits.get("ctgM").expect("ctgM hits");
            assert_eq!(
                cm.len(),
                1,
                "{label}: weaker overlapping CL0021 hit must be filtered regardless of equal-score row order"
            );
            assert_eq!(cm[0].marker_id, pf164);

            let cc = hits.get("ctgC").expect("ctgC non-overlapping control hits");
            assert_eq!(
                cc.len(),
                2,
                "{label}: non-overlapping CL0021 control must retain both markers"
            );
            assert!(cc.iter().any(|h| h.marker_id == pf164));
            assert!(cc.iter().any(|h| h.marker_id == pf181));
        }
    }

    #[test]
    fn test_non_marker_clan_competitor_shadows_marker_hit() {
        let model = MarkerModel::embedded_checkm1();
        let pf13603 = model.lookup_marker("PF13603").unwrap();
        assert_eq!(model.pfam_clan(pf13603), Some("CL0039"));
        assert!(checkm1_clan_competitor("PF00133").is_some());

        let tmp = std::env::temp_dir().join(format!(
            "checkm_rs_clan_comp_{}.domtblout",
            std::process::id()
        ));
        // PF00133 (non-marker CL0039 competitor) strongly overlaps PF13603 on ctgX_1 -> PF13603 shadowed.
        // On ctgY_1, PF13603 has no overlapping CL0039 competitor -> PF13603 retained.
        let content = "\
ctgX_1  -  700  tRNA-synt_1   PF00133.17  601  1.1e-200  665.4  0.0  1  1  1.1e-200  1.1e-200  661.6  0.0  1  600   50  668   48  670  0.99  competitor
ctgX_1  -  700  tRNA-synt_1g  PF13603.1   185  1.0e-10    39.0  0.0  1  1  1.0e-10   1.0e-10    34.3  0.0  1   60  286  343  280  348  0.90  shadowed_marker
ctgY_1  -  250  tRNA-synt_1g  PF13603.1   185  1.5e-62   208.0  0.0  1  1  1.5e-62   1.5e-62   207.5  0.0  1  185   10  200    8  202  0.98  genuine_marker
";
        fs::write(&tmp, content).unwrap();
        let hits = load_hmmer_tblout(&tmp, &model, 1e-5, 30.0, true).unwrap();
        let _ = fs::remove_file(&tmp);

        assert!(
            !hits.contains_key("ctgX"),
            "overlapping stronger CL0039 competitor PF00133 must shadow PF13603"
        );
        let cy = hits.get("ctgY").expect("ctgY genuine PF13603 must be kept");
        assert_eq!(cy.len(), 1);
        assert_eq!(cy[0].marker_id, pf13603);
    }
}
