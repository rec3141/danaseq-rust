//! Fast buffered plain and gzip file I/O using system `libz`.

use std::ffi::CString;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::Path;

#[repr(C)]
struct GzFileRaw {
    _private: [u8; 0],
}

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut GzFileRaw;
    fn gzbuffer(file: *mut GzFileRaw, size: c_uint) -> c_int;
    fn gzread(file: *mut GzFileRaw, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut GzFileRaw) -> c_int;
    fn gzerror(file: *mut GzFileRaw, errnum: *mut c_int) -> *const c_char;
}

pub struct GzReader {
    raw: *mut GzFileRaw,
}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let cpath = CString::new(path.as_ref().to_string_lossy().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL in path"))?;
        let mode = CString::new("rb").unwrap();
        let raw = unsafe { gzopen(cpath.as_ptr(), mode.as_ptr()) };
        if raw.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("gzopen failed: {:?}", path.as_ref()),
            ));
        }
        unsafe {
            gzbuffer(raw, 256 * 1024);
        }
        Ok(Self { raw })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.raw, buf.as_mut_ptr() as *mut c_void, max_len) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.raw, &mut errnum) };
            let msg = if ptr.is_null() {
                "gzread failed".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            Err(io::Error::new(io::ErrorKind::InvalidData, msg))
        } else if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.raw, &mut errnum) };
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
        if !self.raw.is_null() {
            unsafe {
                gzclose(self.raw);
            }
            self.raw = std::ptr::null_mut();
        }
    }
}

pub enum AnyReader {
    Plain(BufReader<File>),
    Gzip(BufReader<GzReader>),
}

impl AnyReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p = path.as_ref();
        let is_gz = p
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("gz"))
            .unwrap_or(false);
        if is_gz {
            Ok(Self::Gzip(BufReader::with_capacity(256 * 1024, GzReader::open(p)?)))
        } else {
            Ok(Self::Plain(BufReader::with_capacity(256 * 1024, File::open(p)?)))
        }
    }

    pub fn read_line_lossy(&mut self, buf: &mut Vec<u8>) -> io::Result<Option<String>> {
        buf.clear();
        let n = match self {
            Self::Plain(r) => r.read_until(b'\n', buf)?,
            Self::Gzip(r) => r.read_until(b'\n', buf)?,
        };
        if n == 0 {
            return Ok(None);
        }
        while buf.last() == Some(&b'\n') || buf.last() == Some(&b'\r') {
            buf.pop();
        }
        Ok(Some(match std::str::from_utf8(buf) {
            Ok(s) => s.to_string(),
            Err(_) => String::from_utf8_lossy(buf).into_owned(),
        }))
    }
}

pub fn write_string_file<P: AsRef<Path>>(path: P, content: &str) -> io::Result<()> {
    if let Some(parent) = path.as_ref().parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);
    w.write_all(content.as_bytes())?;
    w.flush()
}
