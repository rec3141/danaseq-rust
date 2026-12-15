//! Streaming gzip and plain-text file I/O backed by system `libz`.

use std::ffi::{CStr, CString};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::Path;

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
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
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
        if self.closed || self.handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "gzip writer already closed",
            ));
        }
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

/// Checks whether a file begins with the two-byte gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a file (auto-detecting gzip by magic bytes) or stdin (`-` / `stdin`) as a buffered reader.
pub fn open_reader(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    if path == "-" || path.eq_ignore_ascii_case("stdin") {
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

/// Output writer supporting stdout, plain files, and gzip files with explicit finalization.
pub enum OutputWriter {
    Plain(BufWriter<File>),
    Stdout(BufWriter<io::Stdout>),
    Gzip(BufWriter<GzWriter>),
}

impl OutputWriter {
    /// Flushes buffered bytes and closes gzip streams, propagating any I/O or `gzclose` error.
    pub fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Stdout(w) => w.flush(),
            Self::Gzip(w) => {
                w.flush()?;
                w.get_mut().finish()
            }
        }
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Stdout(w) => w.write(buf),
            Self::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Stdout(w) => w.flush(),
            Self::Gzip(w) => w.flush(),
        }
    }
}

/// Returns `AlreadyExists` when `overwrite` is false and `path` already exists on disk.
pub fn check_overwrite(path: &str, overwrite: bool) -> io::Result<()> {
    if overwrite
        || path == "-"
        || path.eq_ignore_ascii_case("stdout")
        || path.eq_ignore_ascii_case("stdout.sam")
        || path.eq_ignore_ascii_case("null")
        || path.eq_ignore_ascii_case("none")
    {
        return Ok(());
    }
    let p = Path::new(path);
    if p.exists() || p.symlink_metadata().is_ok() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!("output file '{}' already exists (use ow=t to overwrite)", path),
        ));
    }
    Ok(())
}

/// Opens an output path for writing, using gzip compression when the path ends with `.gz`.
/// Supports `-`, `stdout`, and `stdout.sam` to write to standard output.
pub fn open_writer(path: &str) -> io::Result<OutputWriter> {
    open_writer_with_overwrite(path, true)
}

/// Opens an output path for writing, refusing to overwrite existing files when `overwrite` is false.
pub fn open_writer_with_overwrite(path: &str, overwrite: bool) -> io::Result<OutputWriter> {
    if path == "-"
        || path.eq_ignore_ascii_case("stdout")
        || path.eq_ignore_ascii_case("stdout.sam")
    {
        let stdout = io::stdout();
        return Ok(OutputWriter::Stdout(BufWriter::with_capacity(
            IO_BUF_SIZE,
            stdout,
        )));
    }
    if path.to_ascii_lowercase().ends_with(".bam") {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "binary BAM output ({}) is not supported directly; write SAM (e.g. out=stdout.sam) and pipe to `samtools view -bS`",
                path
            ),
        ));
    }
    check_overwrite(path, overwrite)?;
    if path.to_ascii_lowercase().ends_with(".gz") {
        let gz = GzWriter::create(path, 3)?;
        Ok(OutputWriter::Gzip(BufWriter::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::create(path)?;
        Ok(OutputWriter::Plain(BufWriter::with_capacity(IO_BUF_SIZE, f)))
    }
}
