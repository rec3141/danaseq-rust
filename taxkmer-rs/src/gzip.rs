//! Streaming gzip decompression via system `libz` FFI (`#[link(name = "z")]`).
//! Automatically handles both plain and `.gz` (single or multi-member) files.

use std::ffi::CStr;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;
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

/// Streaming gzip reader backed by `libz` `inflateInit2_(windowBits=31)`.
/// Supports concatenated multi-member `.gz` files (including BGZF).
pub struct GzReader<R: Read> {
    inner: R,
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_member: bool,
    finished: bool,
}

unsafe impl<R: Read + Send> Send for GzReader<R> {}

impl<R: Read> GzReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut strm: Box<ZStream> = Box::new(unsafe { MaybeUninit::zeroed().assume_init() });
        let rc = unsafe {
            inflateInit2_(
                &mut *strm,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2 failed with code {rc}"),
            ));
        }
        Ok(Self {
            inner,
            strm,
            in_buf: vec![0u8; IO_BUF_SIZE],
            in_member: false,
            finished: false,
        })
    }

    fn z_error(&self, rc: c_int) -> io::Error {
        let msg = if self.strm.msg.is_null() {
            "gzip inflate error".to_string()
        } else {
            unsafe { CStr::from_ptr(self.strm.msg) }
                .to_string_lossy()
                .into_owned()
        };
        io::Error::new(io::ErrorKind::InvalidData, format!("gzip error ({rc}): {msg}"))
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
        if self.finished || out.is_empty() {
            return Ok(0);
        }

        loop {
            if self.strm.avail_in == 0 {
                let n = self.inner.read(&mut self.in_buf)?;
                if n == 0 {
                    if self.in_member {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "truncated gzip stream",
                        ));
                    }
                    self.finished = true;
                    return Ok(0);
                }
                self.strm.next_in = self.in_buf.as_ptr();
                self.strm.avail_in = n as c_uint;
                self.in_member = true;
            }

            let out_len = out.len().min(c_uint::MAX as usize);
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = out_len as c_uint;

            let rc = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let produced = out_len - (self.strm.avail_out as usize);

            match rc {
                Z_OK | Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                Z_STREAM_END => {
                    self.in_member = false;
                    let reset_rc = unsafe { inflateReset(&mut *self.strm) };
                    if reset_rc != Z_OK {
                        return Err(self.z_error(reset_rc));
                    }
                    if self.strm.avail_in > 0 {
                        self.in_member = true;
                    }
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                other => return Err(self.z_error(other)),
            }
        }
    }
}

/// Open a file as a buffered reader, automatically inflating gzip streams when
/// the file starts with the gzip magic bytes `0x1f 0x8b`.
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    let file = File::open(path)?;
    let mut reader = BufReader::with_capacity(IO_BUF_SIZE, file);
    let magic = reader.fill_buf()?;
    let is_gz = magic.len() >= 2 && magic[0] == 0x1f && magic[1] == 0x8b;
    if is_gz {
        let gz = GzReader::new(reader)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        Ok(Box::new(reader))
    }
}
