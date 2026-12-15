//! Transparent plain-text and gzip streaming I/O backed by system `libz`, plus fast recursive file discovery.

use std::collections::HashSet;
use std::ffi::{CStr, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read};
#[cfg(test)]
use std::io::Write;
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::{Path, PathBuf};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    #[cfg(test)]
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

const IO_BUF_SIZE: usize = 128 * 1024;
const GZ_BUF_SIZE: u32 = 128 * 1024;

/// Maximum uncompressed bytes read when loading a candidate report file (64 MiB).
pub const MAX_REPORT_READ_BYTES: usize = 64 * 1024 * 1024;

/// Maximum on-disk file size considered during auto-discovery (128 MiB).
pub const MAX_CANDIDATE_FILE_BYTES: u64 = 128 * 1024 * 1024;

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
        io::Error::new(
            io::ErrorKind::Other,
            format!("zlib error ({errnum}): {msg}"),
        )
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, max_len) };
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

/// Streaming gzip writer backed by system `libz`.
#[cfg(test)]
pub struct GzWriter {
    handle: *mut c_void,
}

#[cfg(test)]
unsafe impl Send for GzWriter {}

#[cfg(test)]
impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P, level: u8) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mode_str = format!("wb{}", level.min(9));
        let mode = CString::new(mode_str).unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
        }
        Ok(Self { handle })
    }
}

#[cfg(test)]
impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, max_len) };
        if n <= 0 {
            Err(io::Error::new(io::ErrorKind::Other, "gzwrite failed"))
        } else {
            Ok(n as usize)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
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

fn path_to_cstring(path: &Path) -> io::Result<CString> {
    use std::os::unix::ffi::OsStrExt;
    CString::new(path.as_os_str().as_bytes())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))
}

/// Returns true when the file begins with the gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n >= 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

/// Opens a plain-text or gzipped file as a buffered reader.
pub fn open_text_reader(path: &Path) -> io::Result<Box<dyn BufRead>> {
    if is_gzip_file(path)? {
        let gz = GzReader::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Reads up to `max_bytes` of UTF-8 text from a plain or gzipped file.
pub fn read_text_bounded(path: &Path, max_bytes: usize) -> io::Result<String> {
    let mut reader = open_text_reader(path)?;
    let mut buf = Vec::new();
    let mut chunk = [0u8; 32 * 1024];
    loop {
        let remaining = max_bytes.saturating_sub(buf.len());
        if remaining == 0 {
            break;
        }
        let to_read = remaining.min(chunk.len());
        let n = reader.read(&mut chunk[..to_read])?;
        if n == 0 {
            break;
        }
        buf.extend_from_slice(&chunk[..n]);
    }
    Ok(String::from_utf8_lossy(&buf).into_owned())
}

/// Reads the first `max_lines` lines (up to `max_bytes`) to sniff file format cheaply.
pub fn peek_head_lines(path: &Path, max_lines: usize, max_bytes: usize) -> io::Result<Vec<String>> {
    let mut reader = open_text_reader(path)?;
    let mut lines = Vec::with_capacity(max_lines.min(32));
    let mut total = 0usize;
    let mut raw = Vec::with_capacity(1024);
    while lines.len() < max_lines && total < max_bytes {
        raw.clear();
        let n = reader.read_until(b'\n', &mut raw)?;
        if n == 0 {
            break;
        }
        // Reject files containing NUL bytes in header lines (binary files).
        if raw.contains(&0u8) {
            return Ok(Vec::new());
        }
        total += n;
        let line = String::from_utf8_lossy(&raw)
            .trim_end_matches(&['\r', '\n'][..])
            .to_string();
        lines.push(line);
    }
    Ok(lines)
}

/// Returns true if the filename has an extension that is never a QC summary report.
fn is_ignored_filename(name_lower: &str) -> bool {
    let stripped = name_lower.strip_suffix(".gz").unwrap_or(name_lower);
    let ignored_exts = [
        ".fa", ".fna", ".faa", ".fasta", ".fq", ".fastq", ".bam", ".sam", ".cram", ".bai", ".csi",
        ".fai", ".gff", ".gff3", ".gtf", ".gbk", ".gbff", ".bed", ".vcf", ".bcf", ".hmm", ".h3f",
        ".h3i", ".h3m", ".h3p", ".dmnd", ".db", ".kdb", ".idx", ".bin", ".tar", ".zip", ".bz2",
        ".xz", ".zst", ".png", ".jpg", ".jpeg", ".gif", ".pdf", ".svg", ".html", ".htm", ".css",
        ".js", ".wasm", ".pyc", ".so", ".a", ".o", ".rlib", ".rmeta", ".log", ".err", ".sh", ".py",
        ".nf", ".rs", ".toml", ".lock", ".md", ".yaml", ".yml",
    ];
    for ext in ignored_exts {
        if stripped.ends_with(ext) {
            return true;
        }
    }
    // Skip known huge alignment/annotation detail tables that are not QC summaries.
    if stripped == "diamond_results.tsv"
        || stripped == "depths.txt"
        || stripped == "contig2bin.tsv"
        || stripped == "refined_contig2bin.tsv"
        || stripped == "contigs.json"
        || stripped == "bins.json"
        || stripped == "taxonomy.json"
        || stripped == "multiqc_data.json"
        || stripped == "trace.txt"
        || stripped == "gene_depths.tsv"
        || stripped == "khist.txt"
        || stripped == "covhist.txt"
    {
        return true;
    }
    if stripped.ends_with(".depths.txt")
        || stripped.ends_with(".khist.txt")
        || stripped.ends_with(".covhist.txt")
        || stripped.ends_with("_bins.tsv")
    {
        return true;
    }
    false
}

/// Recursively discovers candidate QC files across input paths up to `max_depth`.
///
/// Input entries may be directories or individual files. Results are deduplicated by canonical path
/// and sorted deterministically for reproducible reports across thread counts.
pub fn discover_candidate_files(inputs: &[PathBuf], max_depth: usize) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut seen_dirs: HashSet<PathBuf> = HashSet::new();
    let mut seen_files: HashSet<PathBuf> = HashSet::new();

    for input in inputs {
        if !input.exists() {
            continue;
        }
        if input.is_file() {
            let canon = fs::canonicalize(input).unwrap_or_else(|_| input.clone());
            if seen_files.insert(canon) {
                out.push(input.clone());
            }
            continue;
        }
        if input.is_dir() {
            walk_dir(input, 0, max_depth, &mut seen_dirs, &mut seen_files, &mut out);
        }
    }

    out.sort();
    out
}

fn walk_dir(
    dir: &Path,
    depth: usize,
    max_depth: usize,
    seen_dirs: &mut HashSet<PathBuf>,
    seen_files: &mut HashSet<PathBuf>,
    out: &mut Vec<PathBuf>,
) {
    if depth > max_depth {
        return;
    }
    let canon_dir = match fs::canonicalize(dir) {
        Ok(p) => p,
        Err(_) => return,
    };
    if !seen_dirs.insert(canon_dir) {
        return;
    }

    let entries = match fs::read_dir(dir) {
        Ok(e) => e,
        Err(_) => return,
    };

    let mut subdirs = Vec::new();
    let mut files = Vec::new();

    for entry in entries.flatten() {
        let path = entry.path();
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        // Skip hidden directories and known non-result directories.
        if name_str.starts_with('.') || name_str == "target" || name_str == "protein_files" || name_str == "diamond_output" {
            continue;
        }
        let meta = match fs::metadata(&path) {
            Ok(m) => m,
            Err(_) => continue,
        };
        if meta.is_dir() {
            subdirs.push(path);
        } else if meta.is_file() {
            if meta.len() == 0 || meta.len() > MAX_CANDIDATE_FILE_BYTES {
                continue;
            }
            let lower = name_str.to_ascii_lowercase();
            if is_ignored_filename(&lower) {
                continue;
            }
            files.push(path);
        }
    }

    files.sort();
    for f in files {
        let canon = fs::canonicalize(&f).unwrap_or_else(|_| f.clone());
        if seen_files.insert(canon) {
            out.push(f);
        }
    }

    subdirs.sort();
    for sd in subdirs {
        walk_dir(&sd, depth + 1, max_depth, seen_dirs, seen_files, out);
    }
}
