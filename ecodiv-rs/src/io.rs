//! Transparent plain-text and gzip streaming I/O (`libz`), table/Kraken/distance/metadata parsers, and JSON helpers.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::ffi::{CStr, CString};
use std::fs::{self, File};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::{Path, PathBuf};

/// Fast non-cryptographic FxHasher for taxon and sample string tables.
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}

const FX_SEED: u64 = 0x517cc1b727220a95;

impl FxHasher {
    #[inline]
    fn add_to_hash(&mut self, i: u64) {
        self.hash = (self.hash.rotate_left(5) ^ i).wrapping_mul(FX_SEED);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }

    #[inline]
    fn write(&mut self, mut bytes: &[u8]) {
        while bytes.len() >= 8 {
            let chunk = u64::from_ne_bytes(bytes[..8].try_into().unwrap());
            self.add_to_hash(chunk);
            bytes = &bytes[8..];
        }
        if bytes.len() >= 4 {
            let chunk = u32::from_ne_bytes(bytes[..4].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[4..];
        }
        if bytes.len() >= 2 {
            let chunk = u16::from_ne_bytes(bytes[..2].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[2..];
        }
        if let Some(&b) = bytes.first() {
            self.add_to_hash(b as u64);
        }
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add_to_hash(i);
    }
}

pub type FxBuildHasher = BuildHasherDefault<FxHasher>;
pub type FxHashMap<K, V> = HashMap<K, V, FxBuildHasher>;
pub type FxHashSet<K> = HashSet<K, FxBuildHasher>;

#[inline]
pub fn fx_hashmap_with_capacity<K, V>(cap: usize) -> FxHashMap<K, V> {
    HashMap::with_capacity_and_hasher(cap, FxBuildHasher::default())
}

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzflush(file: *mut c_void, flush: c_int) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

const IO_BUF_SIZE: usize = 256 * 1024;
const GZ_BUF_SIZE: u32 = 256 * 1024;

fn path_to_cstring(path: &Path) -> io::Result<CString> {
    let s = path
        .to_str()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF8 path"))?;
    CString::new(s).map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL byte in path"))
}

/// Streaming gzip reader backed by system `libz`.
pub struct GzReader {
    handle: *mut c_void,
}

unsafe impl Send for GzReader {}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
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
        io::Error::other(format!("zlib error ({errnum}): {msg}"))
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let chunk_len = buf.len().min(i32::MAX as usize) as c_uint;
        let ret = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, chunk_len) };
        if ret < 0 {
            Err(self.last_gz_error())
        } else if ret == 0 {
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
            Ok(ret as usize)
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

/// Streaming gzip writer backed by system `libz`.
pub struct GzWriter {
    handle: *mut c_void,
}

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mode = CString::new("wb6").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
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
        io::Error::other(format!("zlib error ({errnum}): {msg}"))
    }

    /// Explicitly close the gzip stream and propagate any flush or close error.
    pub fn finish(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let h = self.handle;
            self.handle = std::ptr::null_mut();
            let rc = unsafe { gzclose(h) };
            if rc != 0 {
                return Err(io::Error::other(format!("gzclose failed with status {rc}")));
            }
        }
        Ok(())
    }
}

impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "gzip writer is already closed",
            ));
        }
        let chunk_len = buf.len().min(c_uint::MAX as usize) as c_uint;
        let ret = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, chunk_len) };
        if ret <= 0 {
            Err(self.last_gz_error())
        } else {
            Ok(ret as usize)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.handle.is_null() {
            return Ok(());
        }
        // Z_SYNC_FLUSH (2) pushes pending compressed output to the OS descriptor so errors surface on flush.
        let rc = unsafe { gzflush(self.handle, 2) };
        if rc != 0 {
            Err(self.last_gz_error())
        } else {
            Ok(())
        }
    }
}

impl Drop for GzWriter {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

fn is_gzip_magic(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

/// Open a buffered reader supporting plain text and gzip-compressed files.
pub fn open_reader<P: AsRef<Path>>(path: P) -> io::Result<Box<dyn BufRead>> {
    let p = path.as_ref();
    if is_gzip_magic(p)? {
        let gz = GzReader::open(p)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::open(p)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Open a buffered writer supporting plain text and `.gz` outputs.
pub fn open_writer<P: AsRef<Path>>(path: P) -> io::Result<Box<dyn Write>> {
    let p = path.as_ref();
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let is_gz = p
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    if is_gz {
        let gz = GzWriter::create(p)?;
        Ok(Box::new(BufWriter::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::create(p)?;
        Ok(Box::new(BufWriter::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Sample-major taxon abundance/count matrix (`data[sample * n_taxa + taxon]`).
#[derive(Clone, Debug)]
pub struct CountTable {
    pub taxa: Vec<String>,
    pub samples: Vec<String>,
    pub data: Vec<f64>,
}

/// Options for parsing delimited abundance/count tables.
#[derive(Clone, Debug, Default)]
pub struct TableLoadOptions {
    pub separator: Option<char>,
    pub transpose: bool,
    pub coverm_metric: Option<String>,
    pub drop_unmapped: bool,
}

/// Count extraction mode for Kraken2 / `taxkmer-rs` report files.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KrakenCountMode {
    Clade,
    Direct,
}

impl CountTable {
    #[inline]
    pub fn n_taxa(&self) -> usize {
        self.taxa.len()
    }

    #[inline]
    pub fn n_samples(&self) -> usize {
        self.samples.len()
    }

    /// Contiguous abundance slice for sample `s` across all taxa.
    #[inline]
    pub fn sample_slice(&self, s: usize) -> &[f64] {
        let nt = self.taxa.len();
        &self.data[s * nt..(s + 1) * nt]
    }

    /// Mutable contiguous abundance slice for sample `s` across all taxa.
    #[inline]
    pub fn sample_slice_mut(&mut self, s: usize) -> &mut [f64] {
        let nt = self.taxa.len();
        &mut self.data[s * nt..(s + 1) * nt]
    }

    /// Extract values for taxon `t` across all samples.
    pub fn taxon_across_samples(&self, t: usize) -> Vec<f64> {
        let nt = self.taxa.len();
        let ns = self.samples.len();
        let mut out = Vec::with_capacity(ns);
        for s in 0..ns {
            out.push(self.data[s * nt + t]);
        }
        out
    }

    /// Load a generic taxon x sample (or transposed sample x taxon) TSV/CSV table.
    pub fn from_delimited<P: AsRef<Path>>(
        path: P,
        opts: &TableLoadOptions,
    ) -> io::Result<Self> {
        let path_ref = path.as_ref();
        let mut reader = open_reader(path_ref)?;

        let mut header_line = String::new();
        loop {
            header_line.clear();
            let n = reader.read_line(&mut header_line)?;
            if n == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "empty abundance table",
                ));
            }
            let trimmed = header_line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() {
                continue;
            }
            // Skip BIOM preamble comments like `# Constructed from biom file`, keeping `#OTU ID\ts1...`
            if trimmed.starts_with('#') && !trimmed.contains('\t') && !trimmed.contains(',') {
                continue;
            }
            break;
        }

        let header_trimmed = header_line.trim_end_matches(&['\r', '\n'][..]);
        let sep = opts.separator.unwrap_or_else(|| {
            let name = path_ref.to_string_lossy().to_ascii_lowercase();
            if name.ends_with(".csv") || name.ends_with(".csv.gz") {
                ','
            } else if header_trimmed.contains('\t') {
                '\t'
            } else if header_trimmed.contains(',') {
                ','
            } else {
                '\t'
            }
        });

        let header_cols: Vec<&str> = header_trimmed.split(sep).collect();
        if header_cols.len() < 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "table header requires an ID column and at least one data column",
            ));
        }

        // Select value column indices, optionally filtering CoverM metric suffix.
        let mut selected_cols: Vec<(usize, String)> = Vec::new();
        for (idx, raw) in header_cols.iter().enumerate().skip(1) {
            let col_name = raw.trim().trim_matches('"');
            if let Some(ref metric) = opts.coverm_metric {
                if let Some(prefix) = col_name.strip_suffix(metric.as_str()) {
                    let clean = prefix.trim().to_string();
                    selected_cols.push((idx, if clean.is_empty() { col_name.to_string() } else { clean }));
                }
            } else {
                selected_cols.push((idx, col_name.to_string()));
            }
        }
        if selected_cols.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "no sample columns matched header filter",
            ));
        }

        let mut row_names: Vec<String> = Vec::new();
        let mut row_values: Vec<Vec<f64>> = Vec::new();
        let mut line = String::new();
        let n_sel = selected_cols.len();
        let mut coerced_missing: usize = 0;

        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = trimmed.split(sep).collect();
            if fields.is_empty() {
                continue;
            }
            let row_id = fields[0].trim().trim_matches('"');
            let is_unmapped = row_id.eq_ignore_ascii_case("unmapped");
            if opts.drop_unmapped && is_unmapped {
                continue;
            }
            let mut vals = Vec::with_capacity(n_sel);
            let mut any_numeric = false;
            for &(col_idx, _) in &selected_cols {
                let raw = fields.get(col_idx).map(|s| s.trim().trim_matches('"')).unwrap_or("");
                let v = if raw.is_empty()
                    || raw.eq_ignore_ascii_case("na")
                    || raw.eq_ignore_ascii_case("nan")
                {
                    if !is_unmapped {
                        coerced_missing += 1;
                    }
                    0.0
                } else {
                    match raw.parse::<f64>() {
                        Ok(x) if x.is_finite() => {
                            if x < 0.0 {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!(
                                        "negative abundance '{raw}' at row '{row_id}' column {col_idx}"
                                    ),
                                ));
                            }
                            any_numeric = true;
                            x
                        }
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("non-numeric cell '{raw}' at row '{row_id}' column {col_idx}"),
                            ));
                        }
                    }
                };
                vals.push(v);
            }
            if is_unmapped && !any_numeric {
                continue;
            }
            row_names.push(row_id.to_string());
            row_values.push(vals);
        }
        if coerced_missing > 0 {
            eprintln!(
                "[ecodiv-rs] warning: coerced {coerced_missing} missing/NA abundance cell(s) to 0.0"
            );
        }

        let col_names: Vec<String> = selected_cols.into_iter().map(|(_, s)| s).collect();

        if opts.transpose {
            // Rows are samples, columns are taxa.
            let n_samples = row_names.len();
            let n_taxa = col_names.len();
            let mut data = vec![0.0_f64; n_samples * n_taxa];
            for s in 0..n_samples {
                data[s * n_taxa..(s + 1) * n_taxa].copy_from_slice(&row_values[s]);
            }
            Ok(Self {
                taxa: col_names,
                samples: row_names,
                data,
            })
        } else {
            // Rows are taxa, columns are samples.
            let n_taxa = row_names.len();
            let n_samples = col_names.len();
            let mut data = vec![0.0_f64; n_samples * n_taxa];
            for t in 0..n_taxa {
                let rv = &row_values[t];
                for s in 0..n_samples {
                    data[s * n_taxa + t] = rv[s];
                }
            }
            Ok(Self {
                taxa: row_names,
                samples: col_names,
                data,
            })
        }
    }

    /// Build a taxon x sample matrix directly from a directory of Kraken2 / `taxkmer-rs` `.report` files.
    ///
    /// Supports both flat report directories (`sample.report`) and nested per-sample directories
    /// (such as `nanopore_live` runs with `<barcode>/kraken/*.report`, aggregating chunk reports per sample).
    pub fn from_kraken_dir<P: AsRef<Path>>(
        dir: P,
        rank: &str,
        count_mode: KrakenCountMode,
    ) -> io::Result<Self> {
        Self::from_kraken_dir_parallel(dir, rank, count_mode, 1)
    }

    /// Parallel version of `from_kraken_dir` distributing sample report parsing across `threads`.
    pub fn from_kraken_dir_parallel<P: AsRef<Path>>(
        dir: P,
        rank: &str,
        count_mode: KrakenCountMode,
        threads: usize,
    ) -> io::Result<Self> {
        let root = dir.as_ref();
        if !root.is_dir() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("kraken directory not found: {}", root.display()),
            ));
        }

        let mut direct_reports: Vec<(String, Vec<PathBuf>)> = Vec::new();
        let mut subdirs: Vec<(String, PathBuf)> = Vec::new();

        for entry in fs::read_dir(root)? {
            let entry = entry?;
            let path = entry.path();
            if path.is_file() && is_kraken_report_path(&path) {
                let sample = strip_report_stem(&path);
                direct_reports.push((sample, vec![path]));
            } else if path.is_dir() {
                if let Some(name) = path.file_name().and_then(|s| s.to_str()) {
                    if !name.starts_with('.') {
                        subdirs.push((name.to_string(), path));
                    }
                }
            }
        }

        let mut sample_files: Vec<(String, Vec<PathBuf>)> = if !direct_reports.is_empty() {
            direct_reports
        } else {
            subdirs.sort_by(|a, b| a.0.cmp(&b.0));
            let mut grouped = Vec::new();
            for (sample_name, sub) in subdirs {
                let mut files = Vec::new();
                collect_reports_recursive(&sub, &mut files)?;
                files.sort();
                if !files.is_empty() {
                    grouped.push((sample_name, files));
                }
            }
            grouped
        };

        sample_files.sort_by(|a, b| a.0.cmp(&b.0));
        if sample_files.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("no Kraken .report files found under {}", root.display()),
            ));
        }

        let rank_upper = rank.trim().to_ascii_uppercase();
        let match_all = rank_upper == "ALL";
        let n_samples = sample_files.len();
        let n_threads = threads.max(1).min(n_samples);

        let samples: Vec<String> = sample_files.iter().map(|(s, _)| s.clone()).collect();
        let sample_maps: Vec<FxHashMap<String, f64>> = if n_threads <= 1 || n_samples <= 1 {
            let mut maps = Vec::with_capacity(n_samples);
            for (_, paths) in &sample_files {
                let mut counts: FxHashMap<String, f64> = fx_hashmap_with_capacity(256);
                for rp in paths {
                    parse_kraken_report_into(rp, &rank_upper, match_all, count_mode, &mut counts)?;
                }
                maps.push(counts);
            }
            maps
        } else {
            let mut slots: Vec<Option<FxHashMap<String, f64>>> = vec![None; n_samples];
            let files_ref = &sample_files;
            let rank_ref = rank_upper.as_str();
            let results: Vec<io::Result<Vec<(usize, FxHashMap<String, f64>)>>> =
                std::thread::scope(|scope| {
                    let mut handles = Vec::with_capacity(n_threads);
                    for tid in 0..n_threads {
                        handles.push(scope.spawn(move || {
                            let mut local = Vec::new();
                            let mut idx = tid;
                            while idx < n_samples {
                                let mut counts: FxHashMap<String, f64> =
                                    fx_hashmap_with_capacity(256);
                                for rp in &files_ref[idx].1 {
                                    parse_kraken_report_into(
                                        rp,
                                        rank_ref,
                                        match_all,
                                        count_mode,
                                        &mut counts,
                                    )?;
                                }
                                local.push((idx, counts));
                                idx += n_threads;
                            }
                            Ok(local)
                        }));
                    }
                    handles
                        .into_iter()
                        .map(|h| h.join().expect("kraken parser worker panicked"))
                        .collect()
                });
            for res in results {
                for (idx, map) in res? {
                    slots[idx] = Some(map);
                }
            }
            slots.into_iter().map(|m| m.unwrap()).collect()
        };

        let mut all_taxa_set: BTreeMap<String, ()> = BTreeMap::new();
        for map in &sample_maps {
            for taxon in map.keys() {
                all_taxa_set.insert(taxon.clone(), ());
            }
        }

        let taxa: Vec<String> = all_taxa_set.into_keys().collect();
        let n_taxa = taxa.len();
        let mut taxon_idx: FxHashMap<&str, usize> = fx_hashmap_with_capacity(n_taxa);
        for (i, t) in taxa.iter().enumerate() {
            taxon_idx.insert(t.as_str(), i);
        }

        let mut data = vec![0.0_f64; n_samples * n_taxa];
        for (s, map) in sample_maps.iter().enumerate() {
            let base = s * n_taxa;
            for (taxon, &val) in map {
                if let Some(&t) = taxon_idx.get(taxon.as_str()) {
                    data[base + t] = val;
                }
            }
        }

        Ok(Self {
            taxa,
            samples,
            data,
        })
    }

    /// Write taxon x sample matrix as TSV (plain or `.gz`).
    pub fn write_tsv<P: AsRef<Path>>(&self, path: P, integer_mode: bool) -> io::Result<()> {
        let mut w = open_writer(path)?;
        write!(w, "taxon")?;
        for s in &self.samples {
            write!(w, "\t{s}")?;
        }
        writeln!(w)?;
        let nt = self.taxa.len();
        let ns = self.samples.len();
        for t in 0..nt {
            write!(w, "{}", self.taxa[t])?;
            for s in 0..ns {
                let v = self.data[s * nt + t];
                if integer_mode {
                    write!(w, "\t{}", v.round() as u64)?;
                } else if (v - v.round()).abs() < 1e-12 {
                    write!(w, "\t{}", v.round() as i64)?;
                } else {
                    write!(w, "\t{:.6}", v)?;
                }
            }
            writeln!(w)?;
        }
        w.flush()
    }
}

fn is_kraken_report_path(path: &Path) -> bool {
    let name = match path.file_name().and_then(|s| s.to_str()) {
        Some(n) => n.to_ascii_lowercase(),
        None => return false,
    };
    name.ends_with(".report")
        || name.ends_with(".kreport")
        || name.ends_with(".report.gz")
        || name.ends_with(".kreport.gz")
}

fn strip_report_stem(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    for suffix in &[".report.gz", ".kreport.gz", ".report", ".kreport"] {
        if let Some(stem) = name.strip_suffix(suffix) {
            return stem.to_string();
        }
    }
    name.to_string()
}

fn collect_reports_recursive(dir: &Path, out: &mut Vec<PathBuf>) -> io::Result<()> {
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let path = entry.path();
        if path.is_file() && is_kraken_report_path(&path) {
            out.push(path);
        } else if path.is_dir() {
            if let Some(name) = path.file_name().and_then(|s| s.to_str()) {
                if !name.starts_with('.') {
                    collect_reports_recursive(&path, out)?;
                }
            }
        }
    }
    Ok(())
}

fn parse_kraken_report_into(
    path: &Path,
    rank_upper: &str,
    match_all: bool,
    count_mode: KrakenCountMode,
    counts: &mut FxHashMap<String, f64>,
) -> io::Result<()> {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    let mut reader: Box<dyn BufRead> = if is_gz {
        open_reader(path)?
    } else {
        Box::new(BufReader::with_capacity(32 * 1024, File::open(path)?))
    };
    let mut line = String::with_capacity(256);
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let mut it = trimmed.split('\t');
        let _pct = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let clade_s = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let direct_s = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let rank_code = match it.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let _taxid = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let sci_name = match it.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let rank_ok = if match_all {
            !rank_code.eq_ignore_ascii_case("U") && !rank_code.eq_ignore_ascii_case("R")
        } else {
            rank_code.eq_ignore_ascii_case(rank_upper)
        };
        if !rank_ok || sci_name.is_empty() {
            continue;
        }
        let count_str = match count_mode {
            KrakenCountMode::Clade => clade_s.trim(),
            KrakenCountMode::Direct => direct_s.trim(),
        };
        let count = count_str.parse::<f64>().unwrap_or(0.0);
        if count <= 0.0 {
            continue;
        }
        if let Some(existing) = counts.get_mut(sci_name) {
            *existing += count;
        } else {
            counts.insert(sci_name.to_string(), count);
        }
    }
    Ok(())
}

/// Square symmetric pairwise distance matrix.
#[derive(Clone, Debug)]
pub struct DistanceMatrix {
    pub samples: Vec<String>,
    pub values: Vec<f64>,
}

impl DistanceMatrix {
    #[inline]
    pub fn n(&self) -> usize {
        self.samples.len()
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.values[i * self.samples.len() + j]
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        let n = self.samples.len();
        self.values[i * n + j] = v;
        self.values[j * n + i] = v;
    }

    /// Read a square distance matrix from TSV (plain or `.gz`), aligning rows to header sample names.
    pub fn from_tsv<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let mut reader = open_reader(path)?;
        let mut raw_lines: Vec<String> = Vec::new();
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if !trimmed.is_empty() {
                raw_lines.push(trimmed.to_string());
            }
        }
        if raw_lines.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty distance matrix",
            ));
        }

        let header_fields: Vec<String> = raw_lines[0]
            .split('\t')
            .map(|s| s.trim().trim_matches('"').to_string())
            .collect();
        let data_lines = &raw_lines[1..];
        let n_rows = data_lines.len();
        if n_rows == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "distance matrix has no data rows",
            ));
        }

        // Support standard `sample\tS1\t...` (n+1 header fields) and cornerless `S1\t...` (n header fields).
        let cols: Vec<String> = if header_fields.len() == n_rows + 1 {
            header_fields[1..].to_vec()
        } else if header_fields.len() == n_rows {
            header_fields
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "non-square distance matrix: header has {} column(s), found {} data row(s)",
                    header_fields.len(),
                    n_rows
                ),
            ));
        };
        let n = cols.len();
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "distance matrix header has no sample columns",
            ));
        }

        let mut col_idx: HashMap<&str, usize> = HashMap::with_capacity(n);
        for (j, name) in cols.iter().enumerate() {
            if col_idx.insert(name.as_str(), j).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate column label '{name}' in distance matrix header"),
                ));
            }
        }

        let mut values = vec![0.0_f64; n * n];
        let mut seen_row = vec![false; n];
        for (row_num, row_line) in data_lines.iter().enumerate() {
            let fields: Vec<&str> = row_line.split('\t').collect();
            if fields.len() < n + 1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("row {row_num} in distance matrix has fewer than {n} values"),
                ));
            }
            let row_label = fields[0].trim().trim_matches('"');
            let r = *col_idx.get(row_label).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "distance matrix row label '{row_label}' at row {} is not present in header",
                        row_num + 1
                    ),
                )
            })?;
            if seen_row[r] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate row label '{row_label}' in distance matrix"),
                ));
            }
            seen_row[r] = true;
            for j in 0..n {
                let v = fields[j + 1]
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("invalid float '{}' in distance matrix", fields[j + 1]),
                        )
                    })?;
                if !v.is_finite() || v < 0.0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "non-finite or negative distance '{}' at row '{}' column '{}'",
                            fields[j + 1].trim(),
                            row_label,
                            cols[j]
                        ),
                    ));
                }
                values[r * n + j] = v;
            }
        }

        // Enforce exact symmetry and zero diagonal.
        for i in 0..n {
            values[i * n + i] = 0.0;
            for j in (i + 1)..n {
                let sym = 0.5 * (values[i * n + j] + values[j * n + i]);
                values[i * n + j] = sym;
                values[j * n + i] = sym;
            }
        }
        Ok(Self {
            samples: cols,
            values,
        })
    }

    /// Write square symmetric TSV distance matrix.
    pub fn write_square_tsv<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let mut w = open_writer(path)?;
        write!(w, "sample")?;
        for s in &self.samples {
            write!(w, "\t{s}")?;
        }
        writeln!(w)?;
        let n = self.samples.len();
        for i in 0..n {
            write!(w, "{}", self.samples[i])?;
            let row = &self.values[i * n..(i + 1) * n];
            for &v in row {
                write!(w, "\t{:.8}", v)?;
            }
            writeln!(w)?;
        }
        w.flush()
    }

    /// Write long upper-triangle pairwise TSV (`sample_1\tsample_2\tdistance`).
    pub fn write_long_tsv<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let mut w = open_writer(path)?;
        writeln!(w, "sample_1\tsample_2\tdistance")?;
        let n = self.samples.len();
        for i in 0..n {
            for j in (i + 1)..n {
                writeln!(
                    w,
                    "{}\t{}\t{:.8}",
                    self.samples[i],
                    self.samples[j],
                    self.values[i * n + j]
                )?;
            }
        }
        w.flush()
    }
}

/// Sample metadata table keyed by sample ID.
#[derive(Clone, Debug)]
pub struct MetadataTable {
    pub columns: Vec<String>,
    pub rows: FxHashMap<String, Vec<String>>,
}

impl MetadataTable {
    /// Load sample metadata TSV/CSV (`.gz` supported). First column (or `sample_col`) is the sample ID.
    pub fn from_file<P: AsRef<Path>>(path: P, sample_col: Option<&str>) -> io::Result<Self> {
        let p = path.as_ref();
        let mut reader = open_reader(p)?;
        let mut header = String::new();
        loop {
            header.clear();
            if reader.read_line(&mut header)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "empty metadata file",
                ));
            }
            if !header.trim().is_empty() {
                break;
            }
        }
        let trimmed = header.trim_end_matches(&['\r', '\n'][..]);
        let sep = if trimmed.contains('\t') { '\t' } else { ',' };
        let columns: Vec<String> = trimmed
            .split(sep)
            .map(|s| s.trim().trim_matches('"').to_string())
            .collect();
        if columns.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty metadata header",
            ));
        }

        let id_col_idx = match sample_col {
            Some(name) => columns
                .iter()
                .position(|c| c == name)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("sample column '{name}' not found in metadata"),
                    )
                })?,
            None => 0,
        };

        let mut rows: FxHashMap<String, Vec<String>> = fx_hashmap_with_capacity(128);
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let t = line.trim_end_matches(&['\r', '\n'][..]);
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            let fields: Vec<String> = t
                .split(sep)
                .map(|s| s.trim().trim_matches('"').to_string())
                .collect();
            if let Some(id) = fields.get(id_col_idx) {
                if !id.is_empty() {
                    rows.insert(id.clone(), fields);
                }
            }
        }
        Ok(Self { columns, rows })
    }

    /// Retrieve column values aligned to `samples`. Returns an error if any sample or column is missing.
    pub fn column_for_samples(&self, col_name: &str, samples: &[String]) -> io::Result<Vec<String>> {
        let col_idx = self
            .columns
            .iter()
            .position(|c| c == col_name)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "metadata column '{col_name}' not found (available: {})",
                        self.columns.join(", ")
                    ),
                )
            })?;
        let mut out = Vec::with_capacity(samples.len());
        for s in samples {
            let row = self.rows.get(s).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("sample '{s}' not found in metadata"),
                )
            })?;
            let val = row.get(col_idx).cloned().unwrap_or_default();
            out.push(val);
        }
        Ok(out)
    }
}

/// Escape a string for RFC 8259 JSON output.
pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Format an `f64` for JSON (`null` when non-finite).
pub fn json_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{:.8}", v)
    } else {
        "null".to_string()
    }
}

/// Format an `Option<f64>` for TSV (`NA` when `None` or non-finite).
pub fn tsv_opt_f64(v: Option<f64>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{:.6}", x),
        _ => "NA".to_string(),
    }
}
