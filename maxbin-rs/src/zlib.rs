//! Streaming gzip decompression backed by system `libz` (`#[link(name = "z")]`).
//! Supports transparent reading of both plain text and concatenated multi-member `.gz` files.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;

/// Window bits = 15 (max LZ77 window) + 16 (gzip framing).
const GZIP_WINDOW_BITS: c_int = 31;
const IO_BUF_SIZE: usize = 256 * 1024;

#[repr(C)]
struct ZStream {
    next_in: *const u8,
    avail_in: c_uint,
    total_in: c_ulong,
    next_out: *mut u8,
    avail_out: c_uint,
    total_out: c_ulong,
    msg: *const c_char,
    state: *mut c_void,
    zalloc: *mut c_void,
    zfree: *mut c_void,
    opaque: *mut c_void,
    data_type: c_int,
    adler: c_ulong,
    reserved: c_ulong,
}

#[link(name = "z")]
extern "C" {
    fn zlibVersion() -> *const c_char;
    fn inflateInit2_(
        strm: *mut ZStream,
        window_bits: c_int,
        version: *const c_char,
        stream_size: c_int,
    ) -> c_int;
    fn inflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn inflateReset(strm: *mut ZStream) -> c_int;
    fn inflateEnd(strm: *mut ZStream) -> c_int;
}

/// Streaming gzip reader supporting concatenated multi-member gzip streams.
/// `ZStream` is heap-boxed so its memory address remains fixed after `inflateInit2_`.
pub struct GzReader<R: Read> {
    inner: R,
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
    eof: bool,
}

impl<R: Read> GzReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut strm: Box<ZStream> =
            Box::new(unsafe { MaybeUninit::<ZStream>::zeroed().assume_init() });
        let ret = unsafe {
            inflateInit2_(
                &mut *strm as *mut ZStream,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if ret != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2_ failed with code {}", ret),
            ));
        }
        Ok(Self {
            inner,
            strm,
            in_buf: vec![0u8; IO_BUF_SIZE],
            in_pos: 0,
            in_len: 0,
            eof: false,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        if self.in_pos < self.in_len {
            return Ok(true);
        }
        self.in_pos = 0;
        self.in_len = self.inner.read(&mut self.in_buf)?;
        Ok(self.in_len > 0)
    }
}

impl<R: Read> Drop for GzReader<R> {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

impl<R: Read> Read for GzReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() || self.eof {
            return Ok(0);
        }
        loop {
            if !self.refill()? {
                self.eof = true;
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated gzip stream: unexpected EOF before stream end",
                ));
            }
            let avail_in = (self.in_len - self.in_pos) as c_uint;
            let avail_out = out.len().min(c_uint::MAX as usize) as c_uint;
            self.strm.next_in = unsafe { self.in_buf.as_ptr().add(self.in_pos) };
            self.strm.avail_in = avail_in;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = avail_out;

            let ret = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let consumed = (avail_in - self.strm.avail_in) as usize;
            let produced = (avail_out - self.strm.avail_out) as usize;
            self.in_pos += consumed;

            match ret {
                Z_OK => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                Z_STREAM_END => {
                    if self.refill()? && self.in_buf[self.in_pos] == 0x1f {
                        let r = unsafe { inflateReset(&mut *self.strm) };
                        if r != Z_OK {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("zlib inflateReset failed with code {}", r),
                            ));
                        }
                        if produced > 0 {
                            return Ok(produced);
                        }
                    } else {
                        self.eof = true;
                        return Ok(produced);
                    }
                }
                Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                code => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("zlib inflate error code {}", code),
                    ));
                }
            }
        }
    }
}

/// Opens a file and transparently wraps it in `GzReader` when the magic bytes match gzip (`0x1f 0x8b`).
pub fn open_maybe_gzip(path: &Path) -> io::Result<Box<dyn Read>> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    let f2 = File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            GzReader::new(f2)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f2)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CString;

    extern "C" {
        fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
        fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
        fn gzclose(file: *mut c_void) -> c_int;
    }

    fn write_gzip_bytes(path: &Path, payload: &[u8]) {
        use std::os::unix::ffi::OsStrExt;
        let c_path = CString::new(path.as_os_str().as_bytes()).unwrap();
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
    fn test_gz_reader_rejects_truncated_and_missing_trailer() {
        let dir = std::env::temp_dir().join(format!(
            "maxbin_zlib_test_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();

        let payload = b">c1\nACGTACGTACGT\n>c2\nTGCATGCATGCA\n".repeat(2048);
        let intact = dir.join("intact.fa.gz");
        write_gzip_bytes(&intact, &payload);
        let raw_gz = std::fs::read(&intact).unwrap();
        assert!(raw_gz.len() > 20);

        // 1. Valid single-member gzip succeeds.
        let mut out = Vec::new();
        open_maybe_gzip(&intact).unwrap().read_to_end(&mut out).unwrap();
        assert_eq!(out, payload);

        // 2. Missing trailer (last 4 bytes removed) must return error.
        let no_trailer = dir.join("no_trailer.fa.gz");
        std::fs::write(&no_trailer, &raw_gz[..raw_gz.len() - 4]).unwrap();
        out.clear();
        assert!(open_maybe_gzip(&no_trailer).unwrap().read_to_end(&mut out).is_err());

        // 3. Truncated payload (half bytes) must return error.
        let half = dir.join("half.fa.gz");
        std::fs::write(&half, &raw_gz[..raw_gz.len() / 2]).unwrap();
        out.clear();
        assert!(open_maybe_gzip(&half).unwrap().read_to_end(&mut out).is_err());

        // 4. Valid two-member concatenated gzip succeeds; truncated second member fails.
        let mut pair = Vec::with_capacity(raw_gz.len() * 2);
        pair.extend_from_slice(&raw_gz);
        pair.extend_from_slice(&raw_gz);
        let valid_pair = dir.join("valid_pair.fa.gz");
        std::fs::write(&valid_pair, &pair).unwrap();
        out.clear();
        open_maybe_gzip(&valid_pair).unwrap().read_to_end(&mut out).unwrap();
        assert_eq!(out.len(), payload.len() * 2);

        let broken_pair = dir.join("broken_pair.fa.gz");
        std::fs::write(&broken_pair, &pair[..raw_gz.len() + raw_gz.len() / 2]).unwrap();
        out.clear();
        assert!(open_maybe_gzip(&broken_pair).unwrap().read_to_end(&mut out).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
