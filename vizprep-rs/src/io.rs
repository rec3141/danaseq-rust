//! Transparent plain-text and gzip streaming I/O backed by system `libz`.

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
}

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

/// Opens a plain-text or `.gz` buffered writer based on the file extension.
pub fn open_writer<P: AsRef<Path>>(path: P) -> Result<Box<dyn Write>, String> {
    let p = path.as_ref();
    let is_gz = p
        .to_str()
        .map(|s| s.ends_with(".gz"))
        .unwrap_or(false);
    if is_gz {
        let gz = GzWriter::create(p, 6)
            .map_err(|e| format!("failed to create gzip {}: {e}", p.display()))?;
        Ok(Box::new(BufWriter::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::create(p).map_err(|e| format!("failed to create {}: {e}", p.display()))?;
        Ok(Box::new(BufWriter::with_capacity(IO_BUF_SIZE, f)))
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
