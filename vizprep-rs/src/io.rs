//! Transparent plain-text and gzip streaming I/O backed by system `libz`.

use std::ffi::{CStr, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::os::unix::fs::MetadataExt;
use std::path::{Component, Path, PathBuf};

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

const Z_SYNC_FLUSH: c_int = 2;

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

    /// Explicitly close the gzip stream and propagate any flush or close error.
    pub fn finish(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let h = self.handle;
            self.handle = std::ptr::null_mut();
            let rc = unsafe { gzclose(h) };
            if rc != 0 {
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
        if self.handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "write to closed GzWriter",
            ));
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
        if self.handle.is_null() {
            return Ok(());
        }
        let rc = unsafe { gzflush(self.handle, Z_SYNC_FLUSH) };
        if rc != 0 {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("gzflush failed with status {rc}"),
            ));
        }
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

fn path_to_cstring(path: &Path) -> io::Result<CString> {
    use std::os::unix::ffi::OsStrExt;
    CString::new(path.as_os_str().as_bytes())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))
}

/// Checks whether a file starts with the gzip magic bytes (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a plain-text or gzip-compressed file as a buffered line reader.
pub fn open_reader<P: AsRef<Path>>(path: P) -> Result<Box<dyn BufRead>, String> {
    let p = path.as_ref();
    let gz = is_gzip_file(p).map_err(|e| format!("failed to inspect {}: {e}", p.display()))?;
    if gz {
        let reader =
            GzReader::open(p).map_err(|e| format!("failed to open gzip {}: {e}", p.display()))?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, reader)))
    } else {
        let file = File::open(p).map_err(|e| format!("failed to open {}: {e}", p.display()))?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, file)))
    }
}

/// Plain-text or gzip buffered writer supporting explicit stream finalization.
pub enum OutputWriter {
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzWriter>),
}

impl OutputWriter {
    /// Flushes buffered data and explicitly finalizes compressed streams, propagating errors.
    pub fn finish(self) -> io::Result<()> {
        match self {
            OutputWriter::Plain(mut w) => w.flush(),
            OutputWriter::Gzip(mut w) => {
                w.flush()?;
                let gz = w.into_inner().map_err(|e| e.into_error())?;
                gz.finish()
            }
        }
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OutputWriter::Plain(w) => w.write(buf),
            OutputWriter::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutputWriter::Plain(w) => w.flush(),
            OutputWriter::Gzip(w) => w.flush(),
        }
    }
}

/// Opens a plain-text or `.gz` buffered writer based on the file extension.
pub fn open_writer<P: AsRef<Path>>(path: P) -> Result<OutputWriter, String> {
    let p = path.as_ref();
    let is_gz = p
        .to_str()
        .map(|s| s.ends_with(".gz"))
        .unwrap_or(false);
    if is_gz {
        let gz = GzWriter::create(p, 6)
            .map_err(|e| format!("failed to create gzip {}: {e}", p.display()))?;
        Ok(OutputWriter::Gzip(BufWriter::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::create(p).map_err(|e| format!("failed to create {}: {e}", p.display()))?;
        Ok(OutputWriter::Plain(BufWriter::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Writes UTF-8 JSON text to `path`, and optionally writes a `.gz` sidecar.
pub fn write_json_file<P: AsRef<Path>>(path: P, content: &str, also_gz: bool) -> Result<(), String> {
    let p = path.as_ref();
    {
        let f = File::create(p).map_err(|e| format!("failed to create {}: {e}", p.display()))?;
        let mut w = BufWriter::with_capacity(IO_BUF_SIZE, f);
        w.write_all(content.as_bytes())
            .map_err(|e| format!("failed to write {}: {e}", p.display()))?;
        w.write_all(b"\n")
            .map_err(|e| format!("failed to write newline to {}: {e}", p.display()))?;
        w.flush()
            .map_err(|e| format!("failed to flush {}: {e}", p.display()))?;
    }
    if also_gz {
        let gz_path = format!("{}.gz", p.display());
        let mut gz = GzWriter::create(&gz_path, 6)
            .map_err(|e| format!("failed to create {}: {e}", gz_path))?;
        gz.write_all(content.as_bytes())
            .map_err(|e| format!("failed to write {}: {e}", gz_path))?;
        gz.write_all(b"\n")
            .map_err(|e| format!("failed to write newline to {}: {e}", gz_path))?;
        gz.finish()
            .map_err(|e| format!("failed to finish {}: {e}", gz_path))?;
    }
    Ok(())
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn resolve_path_follow(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let norm = normalize_lexical(&abs);
    let mut cur = norm.as_path();
    let mut tail = Vec::new();
    while !cur.exists() {
        if let Some(name) = cur.file_name() {
            tail.push(name.to_os_string());
        }
        match cur.parent() {
            Some(parent) if parent != cur => cur = parent,
            _ => break,
        }
    }
    let mut base = fs::canonicalize(cur).unwrap_or_else(|_| cur.to_path_buf());
    for seg in tail.into_iter().rev() {
        base.push(seg);
    }
    normalize_lexical(&base)
}

fn canonical_entry_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    match (abs.parent(), abs.file_name()) {
        (Some(parent), Some(name)) => resolve_path_follow(parent).join(name),
        _ => resolve_path_follow(&abs),
    }
}

fn file_dev_ino(path: &Path) -> Option<(u64, u64)> {
    fs::metadata(path).ok().map(|m| (m.dev(), m.ino()))
}

fn lstat_dev_ino(path: &Path) -> Option<(u64, u64)> {
    fs::symlink_metadata(path).ok().map(|m| (m.dev(), m.ino()))
}

/// Returns `true` when `a` and `b` refer to the same file directly or via symlink/hardlink.
pub fn paths_refer_to_same_file(a: &Path, b: &Path) -> bool {
    let a_entry = canonical_entry_path(a);
    let a_canon = resolve_path_follow(a);
    let b_entry = canonical_entry_path(b);
    let b_canon = resolve_path_follow(b);
    if a_entry == b_entry || a_entry == b_canon || a_canon == b_canon || a_canon == b_entry {
        return true;
    }
    let a_meta = file_dev_ino(a);
    let b_meta = file_dev_ino(b);
    if a_meta.is_some() && a_meta == b_meta {
        return true;
    }
    let a_lmeta = lstat_dev_ino(a);
    let b_lmeta = lstat_dev_ino(b);
    if a_lmeta.is_some() && (a_lmeta == b_lmeta || a_lmeta == b_meta) {
        return true;
    }
    if b_lmeta.is_some() && b_lmeta == a_meta {
        return true;
    }
    false
}

/// Rejects any planned output path that aliases a declared input or another planned output
/// before any writer truncates or creates destination files.
pub fn validate_non_aliasing_outputs(
    inputs: &[(&str, &Path)],
    outputs: &[(&str, &Path)],
) -> Result<(), String> {
    for (out_label, out_path) in outputs {
        for (in_label, in_path) in inputs {
            if paths_refer_to_same_file(in_path, out_path) {
                return Err(format!(
                    "output {out_label} ({}) aliases input {in_label} ({}); refusing to overwrite input",
                    out_path.display(),
                    in_path.display()
                ));
            }
        }
    }
    for i in 0..outputs.len() {
        for j in (i + 1)..outputs.len() {
            if paths_refer_to_same_file(outputs[i].1, outputs[j].1) {
                return Err(format!(
                    "output {} ({}) aliases output {} ({}); specify distinct output paths",
                    outputs[i].0,
                    outputs[i].1.display(),
                    outputs[j].0,
                    outputs[j].1.display()
                ));
            }
        }
    }
    Ok(())
}

/// Trims trailing `\r` and `\n` bytes in place.
#[inline]
pub fn trim_line_end(s: &mut String) {
    while s.ends_with('\n') || s.ends_with('\r') {
        s.pop();
    }
}
