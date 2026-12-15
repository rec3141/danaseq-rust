//! I/O routines for plain and gzip-compressed FASTA assemblies, JGI depth tables,
//! VAMB abundance TSVs, precomputed feature tables, and bin outputs.

use std::collections::{HashMap, HashSet};
use std::ffi::{c_char, c_int, c_uint, c_void, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::unix::ffi::OsStrExt;
use std::path::Path;

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
}

/// Streaming gzip reader backed by system libz.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let c_path = CString::new(path.as_os_str().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains interior NUL"))?;
        let mode = b"rb\0";
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr() as *const c_char) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, 1 << 18);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(c_int::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, max_len) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "zlib gzread failed".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            Err(io::Error::new(io::ErrorKind::Other, msg))
        } else if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { std::ffi::CStr::from_ptr(ptr) }
                        .to_string_lossy()
                        .into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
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

/// Transparent reader for plain and gzip-compressed files.
pub enum AnyReader {
    Plain(File),
    Gzip(GzReader),
}

impl AnyReader {
    /// Open a file, detecting gzip compression from its two-byte magic header.
    pub fn open(path: &Path) -> io::Result<Self> {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        drop(f);
        if n == 2 && magic == [0x1f, 0x8b] {
            Ok(AnyReader::Gzip(GzReader::open(path)?))
        } else {
            Ok(AnyReader::Plain(File::open(path)?))
        }
    }
}

impl Read for AnyReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            AnyReader::Plain(f) => f.read(buf),
            AnyReader::Gzip(g) => g.read(buf),
        }
    }
}

pub fn open_buf_reader(path: &Path) -> Result<BufReader<AnyReader>, String> {
    let raw = AnyReader::open(path)
        .map_err(|e| format!("Failed to open {}: {}", path.display(), e))?;
    Ok(BufReader::with_capacity(1 << 20, raw))
}

pub struct ContigRecord {
    pub name: String,
    pub seq: Vec<u8>,
}

pub struct DepthTable {
    pub n_samples: usize,
    #[allow(dead_code)]
    pub sample_names: Vec<String>,
    pub depths: HashMap<String, Vec<f32>>,
}

pub struct PrecomputedTable {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub n_samples: usize,
    /// Row-major `(n_contigs, n_samples)` raw depths.
    pub depths: Vec<f32>,
    /// Row-major `(n_contigs, tnf_dim)` TNF values (either 136 raw freqs or 136 CLR).
    pub tnf: Vec<f32>,
    pub tnf_dim: usize,
    pub tnf_is_raw_freq: bool,
}

/// Read plain or gzipped FASTA sequences with length >= `min_len`.
pub fn read_fasta(path: &Path, min_len: usize) -> Result<Vec<ContigRecord>, String> {
    let mut reader = open_buf_reader(path)?;
    let mut records = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(8192);
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                if cur_seq.len() >= min_len {
                    records.push(ContigRecord {
                        name,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let id = header.split_whitespace().next().unwrap_or("").to_string();
            cur_name = Some(id);
        } else if !trimmed.is_empty() {
            cur_seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    if let Some(name) = cur_name.take() {
        if cur_seq.len() >= min_len {
            records.push(ContigRecord { name, seq: cur_seq });
        }
    }
    Ok(records)
}

fn parse_depth_value(
    tok: &str,
    path: &Path,
    line_no: usize,
    col_idx: usize,
    col_name: &str,
) -> Result<f32, String> {
    let trimmed = tok.trim();
    let v = trimmed.parse::<f32>().map_err(|_| {
        format!(
            "Malformed numeric depth '{}' at {}:{} column {} ('{}')",
            trimmed,
            path.display(),
            line_no,
            col_idx + 1,
            col_name
        )
    })?;
    if !v.is_finite() || v < 0.0 {
        return Err(format!(
            "Invalid depth value '{}' at {}:{} column {} ('{}'): expected finite non-negative number",
            trimmed,
            path.display(),
            line_no,
            col_idx + 1,
            col_name
        ));
    }
    Ok(v)
}

/// Read a MetaBAT2 JGI depth table (`contigName contigLen totalAvgDepth s1 s1-var ...`)
/// or a generic tab-separated depth/abundance table (`contig d1 d2 ...`), dropping
/// all-zero sample columns automatically.
pub fn read_depths_jgi(path: &Path) -> Result<DepthTable, String> {
    let mut reader = open_buf_reader(path)?;
    let mut header_line = String::new();
    let n = reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Error reading depths header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Empty depth file: {}", path.display()));
    }
    let cols: Vec<&str> = header_line
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();
    if cols.len() < 2 {
        return Err(format!("Depth file {} has fewer than 2 columns", path.display()));
    }
    let expected_cols = cols.len();

    let is_jgi = cols.len() >= 3
        && cols[0].eq_ignore_ascii_case("contigName")
        && cols[1].eq_ignore_ascii_case("contigLen")
        && cols[2].eq_ignore_ascii_case("totalAvgDepth");

    let mut sample_col_indices = Vec::new();
    let mut sample_names = Vec::new();
    let mut init_depths = HashMap::new();

    if is_jgi {
        for (idx, &col) in cols.iter().enumerate().skip(3) {
            if !col.ends_with("-var") && !col.ends_with(".var") {
                sample_col_indices.push(idx);
                sample_names.push(col.to_string());
            }
        }
        if sample_col_indices.is_empty() {
            sample_col_indices.push(2);
            sample_names.push(cols[2].to_string());
        }
    } else {
        let first_is_data = cols[1].trim().parse::<f32>().is_ok_and(|v| v.is_finite());
        if first_is_data {
            if cols[0].trim().is_empty() {
                return Err(format!("Missing contig ID at {}:1 column 1", path.display()));
            }
            for idx in 1..cols.len() {
                sample_col_indices.push(idx);
                sample_names.push(format!("s{}", idx - 1));
            }
            let mut vals = Vec::with_capacity(sample_col_indices.len());
            for (j, &idx) in sample_col_indices.iter().enumerate() {
                vals.push(parse_depth_value(cols[idx], path, 1, idx, &sample_names[j])?);
            }
            init_depths.insert(cols[0].to_string(), vals);
        } else {
            for (idx, &col) in cols.iter().enumerate().skip(1) {
                sample_col_indices.push(idx);
                sample_names.push(col.to_string());
            }
        }
    }

    read_depth_rows(
        path,
        &mut reader,
        expected_cols,
        &sample_col_indices,
        sample_names,
        init_depths,
    )
}

/// Read a VAMB abundance TSV (`contigname\ts1\ts2...`).
pub fn read_abundance_tsv(path: &Path) -> Result<DepthTable, String> {
    let mut reader = open_buf_reader(path)?;
    let mut header_line = String::new();
    let n = reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Error reading abundance header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Empty abundance file: {}", path.display()));
    }
    let cols: Vec<&str> = header_line
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();
    if cols.len() < 2 {
        return Err(format!("Abundance file {} has fewer than 2 columns", path.display()));
    }
    let expected_cols = cols.len();
    let first_is_data = cols[1].trim().parse::<f32>().is_ok_and(|v| v.is_finite());
    let mut sample_col_indices = Vec::new();
    let mut sample_names = Vec::new();
    let mut depths = HashMap::new();
    if first_is_data {
        if cols[0].trim().is_empty() {
            return Err(format!("Missing contig ID at {}:1 column 1", path.display()));
        }
        for idx in 1..cols.len() {
            sample_col_indices.push(idx);
            sample_names.push(format!("s{}", idx - 1));
        }
        let mut vals = Vec::with_capacity(sample_col_indices.len());
        for (j, &idx) in sample_col_indices.iter().enumerate() {
            vals.push(parse_depth_value(cols[idx], path, 1, idx, &sample_names[j])?);
        }
        depths.insert(cols[0].to_string(), vals);
    } else {
        for (idx, &col) in cols.iter().enumerate().skip(1) {
            sample_col_indices.push(idx);
            sample_names.push(col.to_string());
        }
    }
    read_depth_rows(
        path,
        &mut reader,
        expected_cols,
        &sample_col_indices,
        sample_names,
        depths,
    )
}

fn read_depth_rows<R: BufRead>(
    path: &Path,
    reader: &mut R,
    expected_cols: usize,
    sample_col_indices: &[usize],
    sample_names: Vec<String>,
    mut depths: HashMap<String, Vec<f32>>,
) -> Result<DepthTable, String> {
    let n_samples = sample_col_indices.len();
    let mut col_sums = vec![0.0f64; n_samples];
    for vals in depths.values() {
        for (j, &v) in vals.iter().enumerate() {
            col_sums[j] += v as f64;
        }
    }

    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading depth row at {}:{}: {}", path.display(), line_no + 1, e))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() != expected_cols {
            return Err(format!(
                "Malformed depth row at {}:{} (expected {} columns, got {})",
                path.display(),
                line_no,
                expected_cols,
                cols.len()
            ));
        }
        if cols[0].trim().is_empty() {
            return Err(format!(
                "Missing contig ID at {}:{} column 1",
                path.display(),
                line_no
            ));
        }
        let mut vals = Vec::with_capacity(n_samples);
        for (j, &idx) in sample_col_indices.iter().enumerate() {
            let vc = parse_depth_value(cols[idx], path, line_no, idx, &sample_names[j])?;
            col_sums[j] += vc as f64;
            vals.push(vc);
        }
        depths.insert(cols[0].to_string(), vals);
    }

    // Drop zero-depth sample columns when at least one non-zero sample exists.
    let keep: Vec<usize> = (0..n_samples).filter(|&j| col_sums[j] > 0.0).collect();
    if !keep.is_empty() && keep.len() < n_samples {
        let kept_names: Vec<String> = keep.iter().map(|&j| sample_names[j].clone()).collect();
        for vals in depths.values_mut() {
            let filtered: Vec<f32> = keep.iter().map(|&j| vals[j]).collect();
            *vals = filtered;
        }
        return Ok(DepthTable {
            n_samples: keep.len(),
            sample_names: kept_names,
            depths,
        });
    }

    Ok(DepthTable {
        n_samples,
        sample_names,
        depths,
    })
}

/// Read precomputed features TSV:
/// `contig \t length \t d_0 ... d_{S-1} \t tnf_0 ... tnf_{K-1}`
pub fn read_features_tsv(path: &Path, min_len: usize) -> Result<PrecomputedTable, String> {
    let mut reader = open_buf_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Error reading features header: {}", e))?;
    if n == 0 {
        return Err(format!("Empty features file: {}", path.display()));
    }
    let cols: Vec<&str> = header
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();
    if cols.len() < 4 {
        return Err(format!("Invalid features TSV header in {}", path.display()));
    }
    let mut depth_cols = Vec::new();
    let mut tnf_cols = Vec::new();
    for (idx, &col) in cols.iter().enumerate().skip(2) {
        if col.starts_with("tnf_") || col.starts_with("TNF_") {
            tnf_cols.push(idx);
        } else {
            depth_cols.push(idx);
        }
    }
    if depth_cols.is_empty() || tnf_cols.is_empty() {
        return Err(format!(
            "Features TSV {} must have depth columns and tnf_* columns",
            path.display()
        ));
    }
    let n_samples = depth_cols.len();
    let tnf_dim = tnf_cols.len();

    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut depths = Vec::new();
    let mut tnf = Vec::new();
    let mut any_negative_tnf = false;
    let mut first_row_sum = 0.0f64;

    let expected_cols = cols.len();
    let col_names: Vec<String> = cols.iter().map(|s| s.to_string()).collect();
    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        let bytes = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading features TSV at {}:{}: {}", path.display(), line_no + 1, e))?;
        if bytes == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let row_cols: Vec<&str> = trimmed.split('\t').collect();
        if row_cols.len() != expected_cols {
            return Err(format!(
                "Malformed features row at {}:{} (expected {} columns, got {})",
                path.display(),
                line_no,
                expected_cols,
                row_cols.len()
            ));
        }
        let cname = row_cols[0];
        if cname.trim().is_empty() {
            return Err(format!(
                "Missing contig ID at {}:{} column 1",
                path.display(),
                line_no
            ));
        }
        let clen: usize = row_cols[1].trim().parse().map_err(|_| {
            format!(
                "Malformed contig length '{}' at {}:{} column 2",
                row_cols[1],
                path.display(),
                line_no
            )
        })?;
        if clen < min_len {
            continue;
        }
        let mut row_d = Vec::with_capacity(n_samples);
        let mut row_t = Vec::with_capacity(tnf_dim);
        for &idx in &depth_cols {
            row_d.push(parse_depth_value(row_cols[idx], path, line_no, idx, &col_names[idx])?);
        }
        for &idx in &tnf_cols {
            let tok = row_cols[idx].trim();
            let vc = tok.parse::<f32>().map_err(|_| {
                format!(
                    "Malformed numeric TNF value '{}' at {}:{} column {} ('{}')",
                    tok,
                    path.display(),
                    line_no,
                    idx + 1,
                    col_names[idx]
                )
            })?;
            if !vc.is_finite() {
                return Err(format!(
                    "Non-finite TNF value '{}' at {}:{} column {} ('{}')",
                    tok,
                    path.display(),
                    line_no,
                    idx + 1,
                    col_names[idx]
                ));
            }
            if vc < -1e-6 {
                any_negative_tnf = true;
            }
            if names.is_empty() {
                first_row_sum += vc as f64;
            }
            row_t.push(vc);
        }
        names.push(cname.to_string());
        lengths.push(clen);
        depths.extend_from_slice(&row_d);
        tnf.extend_from_slice(&row_t);
    }

    let tnf_is_raw_freq = !any_negative_tnf && (first_row_sum - 1.0).abs() < 0.05;
    Ok(PrecomputedTable {
        names,
        lengths,
        n_samples,
        depths,
        tnf,
        tnf_dim,
        tnf_is_raw_freq,
    })
}

/// Write headerless `contig\tbin` TSV matching `BIN_VAMB_TAX` / DAS_Tool format.
pub fn write_contig2bin(path: &Path, pairs: &[(String, String)]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create output directory {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create output TSV {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(1 << 18, file);
    for (contig, bin) in pairs {
        writeln!(writer, "{}\t{}", contig, bin)
            .map_err(|e| format!("Error writing {}: {}", path.display(), e))?;
    }
    writer
        .flush()
        .map_err(|e| format!("Error flushing {}: {}", path.display(), e))?;
    Ok(())
}

fn is_fasta_filename(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    let stripped = lower.strip_suffix(".gz").unwrap_or(&lower);
    stripped.ends_with(".fa") || stripped.ends_with(".fna") || stripped.ends_with(".fasta")
}

/// Reject an existing `--bins-dir` that already contains FASTA files so a new
/// (possibly smaller or empty) bin mapping is never paired with stale FASTAs.
pub fn ensure_clean_bins_dir(bins_dir: &Path) -> Result<(), String> {
    if !bins_dir.exists() {
        return Ok(());
    }
    if !bins_dir.is_dir() {
        return Err(format!(
            "--bins-dir {} exists and is not a directory",
            bins_dir.display()
        ));
    }
    let mut existing = Vec::new();
    let entries = fs::read_dir(bins_dir)
        .map_err(|e| format!("Failed to inspect bins dir {}: {}", bins_dir.display(), e))?;
    for entry in entries {
        let entry = entry
            .map_err(|e| format!("Failed to inspect bins dir {}: {}", bins_dir.display(), e))?;
        if let Some(name) = entry.file_name().to_str() {
            if is_fasta_filename(name) {
                existing.push(name.to_string());
            }
        }
    }
    if !existing.is_empty() {
        existing.sort();
        let preview = existing
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>()
            .join(", ");
        let extra = if existing.len() > 5 {
            format!(" (and {} more)", existing.len() - 5)
        } else {
            String::new()
        };
        return Err(format!(
            "Refusing to write into --bins-dir {}: directory already contains {} FASTA file(s) ({preview}{extra}); use a fresh directory or remove stale FASTAs first",
            bins_dir.display(),
            existing.len()
        ));
    }
    Ok(())
}

/// Stream sequences from `fasta_path` into `<bins_dir>/<bin_id>.fa` FASTA files.
pub fn write_bin_fastas(
    fasta_path: &Path,
    bins_dir: &Path,
    contig_to_bin: &HashMap<String, String>,
) -> Result<usize, String> {
    ensure_clean_bins_dir(bins_dir)?;
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("Failed to create bins dir {}: {}", bins_dir.display(), e))?;
    if contig_to_bin.is_empty() {
        return Ok(0);
    }

    let mut writers: HashMap<String, BufWriter<File>> = HashMap::new();
    let unique_bins: HashSet<&String> = contig_to_bin.values().collect();
    for bin_id in unique_bins {
        let fpath = bins_dir.join(format!("{}.fa", bin_id));
        let f = File::create(&fpath)
            .map_err(|e| format!("Failed to create bin FASTA {}: {}", fpath.display(), e))?;
        writers.insert(bin_id.clone(), BufWriter::with_capacity(1 << 16, f));
    }

    let mut reader = open_buf_reader(fasta_path)?;
    let mut active_bin: Option<String> = None;
    let mut line = String::new();
    let mut written = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        if let Some(header) = line.strip_prefix('>') {
            let id = header
                .trim_end_matches(&['\r', '\n'][..])
                .split_whitespace()
                .next()
                .unwrap_or("");
            active_bin = contig_to_bin.get(id).cloned();
            if let Some(ref bid) = active_bin {
                if let Some(w) = writers.get_mut(bid) {
                    w.write_all(line.as_bytes())
                        .map_err(|e| format!("Error writing bin FASTA: {}", e))?;
                    written += 1;
                }
            }
        } else if let Some(ref bid) = active_bin {
            if let Some(w) = writers.get_mut(bid) {
                w.write_all(line.as_bytes())
                    .map_err(|e| format!("Error writing bin FASTA: {}", e))?;
            }
        }
    }

    for (_, mut w) in writers {
        w.flush()
            .map_err(|e| format!("Error flushing bin FASTA: {}", e))?;
    }
    Ok(written)
}
