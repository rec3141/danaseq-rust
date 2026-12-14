//! Streaming plain-text, gzip, and BGZF reader backed by system `libz`.

use std::ffi::CString;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::Path;

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
}

/// Streaming reader wrapping a zlib `gzFile` handle (supports multi-member gzip and BGZF).
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let path_str = path.to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path for gzip open")
        })?;
        let c_path = CString::new(path_str)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in path"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, 256 * 1024);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let len = buf.len().min(c_uint::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, len) };
        if n < 0 {
            Err(io::Error::new(io::ErrorKind::Other, "zlib gzread failed"))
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

/// Opens a plain or gzip-compressed file (detected by magic bytes `0x1f 0x8b`).
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    drop(file);
    if n == 2 && magic == [0x1f, 0x8b] {
        let gz = GzReader::open(path)?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, gz)))
    } else {
        let file = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, file)))
    }
}
