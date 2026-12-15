//! Transparent plain-text and gzip reader backed by system `libz`.

use std::ffi::{CStr, CString};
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
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

const IO_BUF_SIZE: usize = 512 * 1024;
const GZ_BUF_SIZE: u32 = 256 * 1024;

fn path_to_cstring(path: &Path) -> io::Result<CString> {
    use std::os::unix::ffi::OsStrExt;
    CString::new(path.as_os_str().as_bytes())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))
}

/// Streaming gzip reader backed by system `libz` (`gzopen`/`gzread`).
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

/// Checks gzip magic header (`0x1f 0x8b`) and opens either a `GzReader` or plain `File`.
pub fn open_maybe_gz<P: AsRef<Path>>(path: P) -> io::Result<Box<dyn BufRead>> {
    let p = path.as_ref();
    let mut f = File::open(p)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        drop(f);
        let gz = GzReader::open(p)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        drop(f);
        let f2 = File::open(p)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f2)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    extern "C" {
        fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    }

    fn write_gzip_bytes(path: &Path, payload: &[u8]) {
        let c_path = path_to_cstring(path).unwrap();
        let mode = CString::new("wb").unwrap();
        let h = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        assert!(!h.is_null());
        let mut offset = 0usize;
        while offset < payload.len() {
            let chunk = (payload.len() - offset).min(i32::MAX as usize) as c_uint;
            let n = unsafe { gzwrite(h, payload[offset..].as_ptr() as *const c_void, chunk) };
            assert!(n > 0);
            offset += n as usize;
        }
        assert_eq!(unsafe { gzclose(h) }, 0);
    }

    #[test]
    fn test_gzip_reader_rejects_truncated_payload_missing_trailer_and_partial_second_member() {
        let dir = std::env::temp_dir().join(format!(
            "lorbin_gzip_test_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();

        let payload = b">c1\nACGTACGTACGT\n>c2\nTGCATGCATGCA\n>c3\nGGGGCCCCAAAA\n".repeat(1200);
        let intact_path = dir.join("intact.fa.gz");
        write_gzip_bytes(&intact_path, &payload);
        let raw_gz = std::fs::read(&intact_path).unwrap();
        assert!(raw_gz.len() > 20);

        // Intact control reads cleanly and matches payload.
        let mut got = Vec::new();
        open_maybe_gz(&intact_path).unwrap().read_to_end(&mut got).unwrap();
        assert_eq!(got, payload);

        // Missing gzip trailer (drop final 4 bytes) must error instead of clean EOF.
        let no_trailer = dir.join("no_trailer.fa.gz");
        std::fs::File::create(&no_trailer)
            .unwrap()
            .write_all(&raw_gz[..raw_gz.len() - 4])
            .unwrap();
        let mut buf = Vec::new();
        let err = open_maybe_gz(&no_trailer).unwrap().read_to_end(&mut buf);
        assert!(err.is_err(), "missing trailer should fail");

        // Truncated payload (half the compressed bytes) must error.
        let half_path = dir.join("half.fa.gz");
        std::fs::File::create(&half_path)
            .unwrap()
            .write_all(&raw_gz[..raw_gz.len() / 2])
            .unwrap();
        buf.clear();
        let err = open_maybe_gz(&half_path).unwrap().read_to_end(&mut buf);
        assert!(err.is_err(), "truncated payload should fail");
        assert!(
            crate::io::read_fasta(&half_path, 1).is_err(),
            "read_fasta must propagate truncated gzip error"
        );

        // Valid concatenated two-member gzip succeeds, while truncating the second member fails.
        let mut pair = Vec::with_capacity(raw_gz.len() * 2);
        pair.extend_from_slice(&raw_gz);
        pair.extend_from_slice(&raw_gz);
        let valid_pair = dir.join("valid_pair.fa.gz");
        std::fs::write(&valid_pair, &pair).unwrap();
        buf.clear();
        open_maybe_gz(&valid_pair).unwrap().read_to_end(&mut buf).unwrap();
        assert_eq!(buf.len(), payload.len() * 2);

        let broken_pair = dir.join("broken_pair.fa.gz");
        std::fs::write(&broken_pair, &pair[..raw_gz.len() + raw_gz.len() / 2]).unwrap();
        buf.clear();
        let err = open_maybe_gz(&broken_pair).unwrap().read_to_end(&mut buf);
        assert!(err.is_err(), "truncated second gzip member should fail");

        let _ = std::fs::remove_dir_all(&dir);
    }
}
