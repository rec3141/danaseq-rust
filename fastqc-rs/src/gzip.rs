//! System zlib FFI bindings for streaming gzip input, CRC-32, and raw DEFLATE.

use std::ffi::{CStr, CString};
use std::fs::File;
use std::io::{self, Read};
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
    fn crc32(crc: c_ulong, buf: *const u8, len: c_uint) -> c_ulong;
    fn compressBound(source_len: c_ulong) -> c_ulong;
    fn compress2(
        dest: *mut u8,
        dest_len: *mut c_ulong,
        source: *const u8,
        source_len: c_ulong,
        level: c_int,
    ) -> c_int;
}

const GZ_BUF_SIZE: c_uint = 512 * 1024;
const Z_OK: c_int = 0;

/// Streaming gzip reader backed by system `libz`.
/// Handles concatenated multi-member gzip streams natively.
pub struct GzReader {
    handle: *mut c_void,
}

unsafe impl Send for GzReader {}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p = path.as_ref();
        let s = p
            .to_str()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))?;
        let c_path = CString::new(s)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in path"))?;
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

    fn last_error(&self) -> io::Error {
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
            Err(self.last_error())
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

/// Detect whether a file starts with the 2-byte gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

/// Transparent input stream supporting plain files, gzip files, and stdin (`-`).
pub enum AutoSource {
    Plain(File),
    Gzip(GzReader),
    Stdin(io::Stdin),
}

impl AutoSource {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p = path.as_ref();
        if p == Path::new("-") {
            return Ok(AutoSource::Stdin(io::stdin()));
        }
        if is_gzip_file(p)? {
            Ok(AutoSource::Gzip(GzReader::open(p)?))
        } else {
            Ok(AutoSource::Plain(File::open(p)?))
        }
    }
}

impl Read for AutoSource {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            AutoSource::Plain(f) => f.read(buf),
            AutoSource::Gzip(g) => g.read(buf),
            AutoSource::Stdin(s) => s.read(buf),
        }
    }
}

/// Compute IEEE 802.3 CRC-32 checksum using `libz`.
pub fn crc32_bytes(data: &[u8]) -> u32 {
    let mut crc: c_ulong = 0;
    for chunk in data.chunks(u32::MAX as usize / 2) {
        crc = unsafe { crc32(crc, chunk.as_ptr(), chunk.len() as c_uint) };
    }
    crc as u32
}

/// Compress bytes into an RFC 1951 raw DEFLATE stream via `libz::compress2`.
/// Strips the 2-byte RFC 1950 zlib header (`FDICT=0`) and 4-byte Adler-32 trailer.
pub fn raw_deflate(data: &[u8], level: i32) -> io::Result<Vec<u8>> {
    let bound = unsafe { compressBound(data.len() as c_ulong) } as usize;
    let mut out = vec![0u8; bound.max(16)];
    let mut dest_len = out.len() as c_ulong;
    let rc = unsafe {
        compress2(
            out.as_mut_ptr(),
            &mut dest_len,
            data.as_ptr(),
            data.len() as c_ulong,
            level.clamp(1, 9) as c_int,
        )
    };
    if rc != Z_OK {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib compress2 failed with code {rc}"),
        ));
    }
    let total = dest_len as usize;
    if total < 6 {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            "zlib compress2 produced truncated stream",
        ));
    }
    Ok(out[2..total - 4].to_vec())
}
