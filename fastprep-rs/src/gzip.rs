//! Native zlib FFI reader/writer with transparent plain-text and gzip auto-detection.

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
const GZ_BUF_SIZE: u32 = 256 * 1024;

/// Streaming gzip reader backed by system `libz` (`gzopen`/`gzread`).
/// Handles concatenated multi-member gzip streams natively.
pub struct GzReader {
    handle: *mut c_void,
}

unsafe impl Send for GzReader {}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p = path.as_ref();
        let c_path = path_to_cstring(p)?;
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
        io::Error::new(io::ErrorKind::Other, format!("zlib error ({errnum}): {msg}"))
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

/// Streaming gzip writer backed by system `libz` (`gzopen`/`gzwrite`).
pub struct GzWriter {
    handle: *mut c_void,
}

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P, level: u8) -> io::Result<Self> {
        let p = path.as_ref();
        let c_path = path_to_cstring(p)?;
        let lvl = level.clamp(1, 9);
        let mode = CString::new(format!("wb{lvl}")).unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
        }
        Ok(Self { handle })
    }

    /// Explicitly close the gzip stream and propagate any flush/close error.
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

fn path_to_cstring(p: &Path) -> io::Result<CString> {
    let s = p
        .to_str()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))?;
    CString::new(s).map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in path"))
}

/// Detect whether a file starts with the 2-byte gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

/// Buffered reader supporting both plain text and gzip-compressed files.
pub enum AutoReader {
    Plain(BufReader<File>),
    Gzip(BufReader<GzReader>),
}

impl AutoReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p = path.as_ref();
        if is_gzip_file(p)? {
            Ok(AutoReader::Gzip(BufReader::with_capacity(
                IO_BUF_SIZE,
                GzReader::open(p)?,
            )))
        } else {
            Ok(AutoReader::Plain(BufReader::with_capacity(
                IO_BUF_SIZE,
                File::open(p)?,
            )))
        }
    }

    #[inline]
    pub fn read_line_bytes(&mut self, buf: &mut Vec<u8>) -> io::Result<usize> {
        buf.clear();
        let n = match self {
            AutoReader::Plain(r) => r.read_until(b'\n', buf)?,
            AutoReader::Gzip(r) => r.read_until(b'\n', buf)?,
        };
        while buf.last() == Some(&b'\n') || buf.last() == Some(&b'\r') {
            buf.pop();
        }
        Ok(n)
    }
}

/// Output writer supporting plain text or gzip compression (selected by `.gz` suffix).
pub enum AutoWriter {
    Plain(BufWriter<File>),
    Gzip(GzWriter),
}

impl AutoWriter {
    pub fn create<P: AsRef<Path>>(path: P, gzip_level: u8) -> io::Result<Self> {
        let p = path.as_ref();
        let is_gz = p
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("gz"))
            .unwrap_or(false);
        if is_gz {
            Ok(AutoWriter::Gzip(GzWriter::create(p, gzip_level)?))
        } else {
            Ok(AutoWriter::Plain(BufWriter::with_capacity(
                IO_BUF_SIZE,
                File::create(p)?,
            )))
        }
    }

    #[inline]
    pub fn write_all(&mut self, data: &[u8]) -> io::Result<()> {
        match self {
            AutoWriter::Plain(w) => w.write_all(data),
            AutoWriter::Gzip(w) => w.write_all(data),
        }
    }

    pub fn finish(self) -> io::Result<()> {
        match self {
            AutoWriter::Plain(mut w) => w.flush(),
            AutoWriter::Gzip(w) => w.finish(),
        }
    }
}

/// Read all sequences from a FASTA file (plain or gzipped), uppercasing ACGTN characters.
pub fn read_fasta_sequences<P: AsRef<Path>>(path: P) -> io::Result<Vec<Vec<u8>>> {
    let mut reader = AutoReader::open(path)?;
    let mut line = Vec::with_capacity(256);
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    let mut cur: Vec<u8> = Vec::new();
    loop {
        let n = reader.read_line_bytes(&mut line)?;
        if n == 0 {
            break;
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if !cur.is_empty() {
                seqs.push(std::mem::take(&mut cur));
            }
        } else {
            cur.extend(line.iter().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
        }
    }
    if !cur.is_empty() {
        seqs.push(cur);
    }
    Ok(seqs)
}
