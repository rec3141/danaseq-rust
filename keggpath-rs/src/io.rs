//! Transparent plain-text and gzip streaming I/O backed by system `libz`.

use std::collections::{HashMap, HashSet};
use std::ffi::{CStr, CString};
use std::fs::File;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::Path;

/// Fast non-cryptographic FxHasher for internal gene/contig/KO hash tables.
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
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

const IO_BUF_SIZE: usize = 256 * 1024;
const GZ_BUF_SIZE: u32 = 256 * 1024;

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
pub struct GzWriter {
    handle: *mut c_void,
}

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mode = CString::new("wb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
        }
        Ok(Self { handle })
    }

    /// Closes the gzip stream and propagates any flush, trailer, or close error.
    pub fn finish(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let h = self.handle;
            self.handle = std::ptr::null_mut();
            let rc = unsafe { gzclose(h) };
            if rc != 0 {
                if rc == -1 {
                    let os_err = io::Error::last_os_error();
                    if os_err.raw_os_error().unwrap_or(0) != 0 {
                        return Err(os_err);
                    }
                }
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("gzclose failed with status {rc}"),
                ));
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
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, max_len) };
        if n <= 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "gzwrite failed".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib write error ({errnum}): {msg}"),
            ))
        } else {
            Ok(n as usize)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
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

/// Buffered output writer supporting stdout, plain files, and gzip files with checked finalization.
pub enum OutputWriter {
    Stdout(BufWriter<io::Stdout>),
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzWriter>),
}

impl OutputWriter {
    /// Flushes buffered data and finalizes the underlying stream, propagating close errors.
    pub fn finish(self) -> io::Result<()> {
        match self {
            OutputWriter::Stdout(mut w) => w.flush(),
            OutputWriter::Plain(mut w) => w.flush(),
            OutputWriter::Gzip(w) => {
                let gz = w.into_inner().map_err(|e| e.into_error())?;
                gz.finish()
            }
        }
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OutputWriter::Stdout(w) => w.write(buf),
            OutputWriter::Plain(w) => w.write(buf),
            OutputWriter::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutputWriter::Stdout(w) => w.flush(),
            OutputWriter::Plain(w) => w.flush(),
            OutputWriter::Gzip(w) => w.flush(),
        }
    }
}

fn path_to_cstring(path: &Path) -> io::Result<CString> {
    use std::os::unix::ffi::OsStrExt;
    CString::new(path.as_os_str().as_bytes())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))
}

/// Checks whether a file starts with the gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a plain-text or gzip-compressed file as a buffered line reader.
pub fn open_reader<P: AsRef<Path>>(path: P) -> Result<Box<dyn BufRead>, String> {
    let p = path.as_ref();
    let gz = is_gzip_file(p)
        .map_err(|e| format!("Failed to inspect {}: {e}", p.display()))?;
    if gz {
        let reader = GzReader::open(p)
            .map_err(|e| format!("Failed to open gzip {}: {e}", p.display()))?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, reader)))
    } else {
        let file = File::open(p)
            .map_err(|e| format!("Failed to open {}: {e}", p.display()))?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, file)))
    }
}

/// Opens a buffered writer to stdout (`-`), a `.gz` file, or a plain file.
pub fn open_writer(path: &str) -> Result<OutputWriter, String> {
    if path == "-" {
        let stdout = io::stdout();
        return Ok(OutputWriter::Stdout(BufWriter::with_capacity(
            IO_BUF_SIZE,
            stdout,
        )));
    }
    let p = Path::new(path);
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                format!("Failed to create directory {}: {e}", parent.display())
            })?;
        }
    }
    if path.ends_with(".gz") {
        let w = GzWriter::create(p)
            .map_err(|e| format!("Failed to create gzip {}: {e}", p.display()))?;
        Ok(OutputWriter::Gzip(BufWriter::with_capacity(IO_BUF_SIZE, w)))
    } else {
        let f = File::create(p)
            .map_err(|e| format!("Failed to create {}: {e}", p.display()))?;
        Ok(OutputWriter::Plain(BufWriter::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Strips trailing `\n` and `\r` in place from a line buffer.
#[inline]
pub fn trim_line_end(s: &mut String) {
    while s.ends_with('\n') || s.ends_with('\r') {
        s.pop();
    }
}

/// Extracts contig ID from Prokka/Bakta-style protein IDs (`contig_00001_1` -> `contig_00001`).
#[inline]
pub fn extract_contig_id(protein_id: &str) -> &str {
    if let Some(idx) = protein_id.rfind('_') {
        let suffix = &protein_id[idx + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return &protein_id[..idx];
        }
    }
    protein_id
}

/// Normalizes a KO token (`ko:K00001` or `K00001`) and checks for `K` + 5 digits.
#[inline]
pub fn normalize_ko(raw: &str) -> Option<&str> {
    let s = raw.trim();
    let s = s.strip_prefix("ko:").unwrap_or(s);
    let s = s.strip_prefix("KEGG:").unwrap_or(s);
    let s = s.strip_prefix("KO:").unwrap_or(s);
    let bytes = s.as_bytes();
    if bytes.len() == 6 && bytes[0] == b'K' && bytes[1..].iter().all(|b| b.is_ascii_digit()) {
        Some(s)
    } else {
        None
    }
}

/// Invokes `f` for each valid 6-char KO ID in a comma/semicolon/whitespace-separated field.
#[inline]
pub fn for_each_ko<'a, F: FnMut(&'a str)>(field: &'a str, mut f: F) {
    for part in field.split(|c| c == ',' || c == ';' || c == ' ' || c == '\t') {
        if let Some(ko) = normalize_ko(part) {
            f(ko);
        }
    }
}

/// Deduplicates comma-separated string tokens into a target list while preserving order.
pub fn push_unique(list: &mut Vec<String>, item: &str) {
    let trimmed = item.trim();
    if trimmed.is_empty() || trimmed == "-" {
        return;
    }
    if !list.iter().any(|x| x == trimmed) {
        list.push(trimmed.to_owned());
    }
}
