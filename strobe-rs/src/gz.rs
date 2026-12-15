//! Streaming gzip and plain-text file I/O backed by system `libz`.

use std::collections::HashMap;
use std::env;
use std::ffi::{CStr, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
#[cfg(unix)]
use std::os::unix::fs::MetadataExt;
use std::path::{Component, Path, PathBuf};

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

/// Streaming gzip reader wrapping a `libz` `gzFile` handle.
pub struct GzReader {
    handle: *mut c_void,
}

unsafe impl Send for GzReader {}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p_str = path.as_ref().to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path")
        })?;
        let c_path = CString::new(p_str).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte")
        })?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, IO_BUF_SIZE as c_uint);
        }
        Ok(Self { handle })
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
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "zlib read error".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            return Err(io::Error::new(io::ErrorKind::Other, msg));
        }
        if n == 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    String::new()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            if errnum != 0 {
                let err_msg = if msg.is_empty() {
                    format!("truncated or corrupt gzip stream (zlib err {})", errnum)
                } else {
                    msg
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, err_msg));
            }
        }
        Ok(n as usize)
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

/// Streaming gzip writer wrapping a `libz` `gzFile` handle.
pub struct GzWriter {
    handle: *mut c_void,
    closed: bool,
}

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P, level: u8) -> io::Result<Self> {
        let p_str = path.as_ref().to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path")
        })?;
        let c_path = CString::new(p_str).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte")
        })?;
        let mode_str = format!("wb{}", level.clamp(1, 9));
        let c_mode = CString::new(mode_str).unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, IO_BUF_SIZE as c_uint);
        }
        Ok(Self {
            handle,
            closed: false,
        })
    }

    pub fn finish(&mut self) -> io::Result<()> {
        if !self.closed && !self.handle.is_null() {
            let rc = unsafe { gzclose(self.handle) };
            self.handle = std::ptr::null_mut();
            self.closed = true;
            if rc != 0 {
                if rc == -1 {
                    let os_err = io::Error::last_os_error();
                    return Err(io::Error::new(
                        os_err.kind(),
                        format!("gzclose failed: {}", os_err),
                    ));
                }
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("gzclose failed with code {}", rc),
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
                    "zlib write error".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            return Err(io::Error::new(io::ErrorKind::Other, msg));
        }
        Ok(n as usize)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for GzWriter {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}

/// Checks whether a file starts with the two-byte gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a file (auto-detecting gzip via magic bytes) or stdin (`-`) as a buffered reader.
pub fn open_reader(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    if path == "-" {
        let stdin = io::stdin();
        return Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, stdin)));
    }
    if is_gzip_file(path)? {
        let gz = GzReader::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Buffered output stream supporting stdout (`-`), plain files, and `.gz` files
/// with explicit checked completion.
pub enum OutputWriter {
    Stdout(BufWriter<io::Stdout>),
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzWriter>),
}

impl OutputWriter {
    /// Flushes buffered data and explicitly finalizes any gzip stream, propagating I/O errors.
    pub fn finish(self) -> io::Result<()> {
        match self {
            OutputWriter::Stdout(mut w) => w.flush(),
            OutputWriter::Plain(mut w) => w.flush(),
            OutputWriter::Gzip(mut w) => {
                w.flush()?;
                let mut gz = w.into_inner().map_err(|e| e.into_error())?;
                gz.finish()
            }
        }
    }
}

impl Write for OutputWriter {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OutputWriter::Stdout(w) => w.write(buf),
            OutputWriter::Plain(w) => w.write(buf),
            OutputWriter::Gzip(w) => w.write(buf),
        }
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            OutputWriter::Stdout(w) => w.write_all(buf),
            OutputWriter::Plain(w) => w.write_all(buf),
            OutputWriter::Gzip(w) => w.write_all(buf),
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

/// Opens an output path for writing, using gzip when ending with `.gz` or stdout for `-`.
pub fn open_writer(path: &str) -> io::Result<OutputWriter> {
    if path == "-" {
        let stdout = io::stdout();
        return Ok(OutputWriter::Stdout(BufWriter::with_capacity(
            IO_BUF_SIZE,
            stdout,
        )));
    }
    if path.ends_with(".gz") {
        let gz = GzWriter::create(path, 3)?;
        Ok(OutputWriter::Gzip(BufWriter::with_capacity(
            IO_BUF_SIZE,
            gz,
        )))
    } else {
        let f = File::create(path)?;
        Ok(OutputWriter::Plain(BufWriter::with_capacity(
            IO_BUF_SIZE,
            f,
        )))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
enum PathIdentity {
    #[cfg(unix)]
    Inode(u64, u64),
    Canonical(PathBuf),
}

fn is_special_stream(path: &Path) -> bool {
    path == Path::new("-") || path == Path::new("/dev/null")
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp);
                }
            }
            other => out.push(other),
        }
    }
    out
}

fn canonicalize_path_allowing_missing(path: &Path) -> io::Result<PathBuf> {
    let mut current = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir()?.join(path)
    };
    for _ in 0..32 {
        match fs::symlink_metadata(&current) {
            Ok(meta) if meta.file_type().is_symlink() => {
                let target = fs::read_link(&current)?;
                current = if target.is_absolute() {
                    target
                } else {
                    current
                        .parent()
                        .unwrap_or_else(|| Path::new("/"))
                        .join(target)
                };
            }
            _ => break,
        }
    }
    let normalized = normalize_lexical(&current);
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    let mut ancestor = normalized.as_path();
    loop {
        if let Ok(canon) = fs::canonicalize(ancestor) {
            let mut full = canon;
            for part in tail.into_iter().rev() {
                full.push(part);
            }
            return Ok(full);
        }
        match ancestor.file_name() {
            Some(name) => {
                tail.push(name.to_os_string());
                match ancestor.parent() {
                    Some(parent) => ancestor = parent,
                    None => return Ok(normalized),
                }
            }
            None => return Ok(normalized),
        }
    }
}

fn path_identity(path: &Path) -> io::Result<PathIdentity> {
    #[cfg(unix)]
    if let Ok(meta) = fs::metadata(path) {
        return Ok(PathIdentity::Inode(meta.dev(), meta.ino()));
    }
    Ok(PathIdentity::Canonical(canonicalize_path_allowing_missing(
        path,
    )?))
}

/// Rejects output paths that alias any input path or duplicate another output path
/// across symlinks, hard links, and relative path spellings.
pub fn validate_no_path_collisions<I, O>(inputs: &[I], outputs: &[O]) -> io::Result<()>
where
    I: AsRef<Path>,
    O: AsRef<Path>,
{
    let mut input_ids: HashMap<PathIdentity, PathBuf> = HashMap::new();
    for inp in inputs {
        let p = inp.as_ref();
        if is_special_stream(p) {
            continue;
        }
        let id = path_identity(p)?;
        input_ids.entry(id).or_insert_with(|| p.to_path_buf());
    }

    let mut seen_outputs: HashMap<PathIdentity, PathBuf> = HashMap::new();
    for out in outputs {
        let p = out.as_ref();
        if is_special_stream(p) {
            continue;
        }
        let id = path_identity(p)?;
        if let Some(inp) = input_ids.get(&id) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "output path '{}' collides with input path '{}'",
                    p.display(),
                    inp.display()
                ),
            ));
        }
        if let Some(prev) = seen_outputs.insert(id, p.to_path_buf()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "duplicate output destination '{}' collides with '{}'",
                    p.display(),
                    prev.display()
                ),
            ));
        }
    }
    Ok(())
}
