//! Buffered file I/O and system `libz` FFI for gzip and BGZF streams.

use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void, CStr, CString};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::ptr;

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

const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_FINISH: c_int = 4;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;

#[link(name = "z")]
extern "C" {
    fn zlibVersion() -> *const c_char;
    fn crc32(crc: c_ulong, buf: *const u8, len: c_uint) -> c_ulong;
    fn inflateInit2_(
        strm: *mut ZStream,
        window_bits: c_int,
        version: *const c_char,
        stream_size: c_int,
    ) -> c_int;
    fn inflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn inflateReset(strm: *mut ZStream) -> c_int;
    fn inflateEnd(strm: *mut ZStream) -> c_int;

    fn deflateInit2_(
        strm: *mut ZStream,
        level: c_int,
        method: c_int,
        window_bits: c_int,
        mem_level: c_int,
        strategy: c_int,
        version: *const c_char,
        stream_size: c_int,
    ) -> c_int;
    fn deflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn deflateEnd(strm: *mut ZStream) -> c_int;

    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

/// Computes IEEE CRC32 via system libz.
pub fn zlib_crc32(data: &[u8]) -> u32 {
    unsafe {
        let mut crc = crc32(0, ptr::null(), 0);
        for chunk in data.chunks(1 << 20) {
            crc = crc32(crc, chunk.as_ptr(), chunk.len() as c_uint);
        }
        crc as u32
    }
}

/// Reusable raw-DEFLATE decompressor for BGZF blocks.
/// Holds `ZStream` in a `Box` so zlib's internal `state->strm` pointer stays valid across moves.
pub struct RawInflater {
    strm: Box<ZStream>,
}

impl RawInflater {
    pub fn new() -> io::Result<Self> {
        let mut strm = Box::new(ZStream {
            next_in: ptr::null(),
            avail_in: 0,
            total_in: 0,
            next_out: ptr::null_mut(),
            avail_out: 0,
            total_out: 0,
            msg: ptr::null(),
            state: ptr::null_mut(),
            zalloc: ptr::null_mut(),
            zfree: ptr::null_mut(),
            opaque: ptr::null_mut(),
            data_type: 0,
            adler: 0,
            reserved: 0,
        });
        let ret = unsafe {
            inflateInit2_(
                &mut *strm,
                -15,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if ret != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2 failed with code {ret}"),
            ));
        }
        Ok(Self { strm })
    }

    /// Inflates a raw DEFLATE payload into `dst`, verifying both `expected_len` and `expected_crc`.
    pub fn inflate_block(
        &mut self,
        src: &[u8],
        dst: &mut Vec<u8>,
        expected_len: usize,
        expected_crc: u32,
    ) -> io::Result<()> {
        dst.clear();
        let cap = expected_len.max(1);
        dst.resize(cap, 0);
        unsafe {
            let ret = inflateReset(&mut *self.strm);
            if ret != Z_OK {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("zlib inflateReset failed with code {ret}"),
                ));
            }
            self.strm.next_in = src.as_ptr();
            self.strm.avail_in = src.len() as c_uint;
            self.strm.next_out = dst.as_mut_ptr();
            self.strm.avail_out = cap as c_uint;
            let ret = inflate(&mut *self.strm, Z_FINISH);
            if ret != Z_STREAM_END {
                dst.clear();
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("BGZF raw inflate failed with code {ret}"),
                ));
            }
            let produced = cap - self.strm.avail_out as usize;
            dst.truncate(produced);
        }
        if dst.len() != expected_len {
            let got = dst.len();
            dst.clear();
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF inflated size mismatch: expected {expected_len}, got {got}"),
            ));
        }
        let actual_crc = zlib_crc32(dst);
        if actual_crc != expected_crc {
            dst.clear();
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF CRC32 mismatch: expected {expected_crc:#010x}, got {actual_crc:#010x}"
                ),
            ));
        }
        Ok(())
    }
}

impl Drop for RawInflater {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

/// Compresses `src` using raw DEFLATE (for BGZF block creation in tests).
pub fn deflate_raw(src: &[u8], level: i32) -> io::Result<Vec<u8>> {
    let mut strm = ZStream {
        next_in: ptr::null(),
        avail_in: 0,
        total_in: 0,
        next_out: ptr::null_mut(),
        avail_out: 0,
        total_out: 0,
        msg: ptr::null(),
        state: ptr::null_mut(),
        zalloc: ptr::null_mut(),
        zfree: ptr::null_mut(),
        opaque: ptr::null_mut(),
        data_type: 0,
        adler: 0,
        reserved: 0,
    };
    let ret = unsafe {
        deflateInit2_(
            &mut strm,
            level as c_int,
            Z_DEFLATED,
            -15,
            8,
            Z_DEFAULT_STRATEGY,
            zlibVersion(),
            std::mem::size_of::<ZStream>() as c_int,
        )
    };
    if ret != Z_OK {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflateInit2 failed with code {ret}"),
        ));
    }
    let mut out = vec![0u8; src.len() + (src.len() >> 3) + 64];
    unsafe {
        strm.next_in = src.as_ptr();
        strm.avail_in = src.len() as c_uint;
        strm.next_out = out.as_mut_ptr();
        strm.avail_out = out.len() as c_uint;
        let ret = deflate(&mut strm, Z_FINISH);
        let produced = out.len() - strm.avail_out as usize;
        deflateEnd(&mut strm);
        if ret != Z_STREAM_END {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib deflate failed with code {ret}"),
            ));
        }
        out.truncate(produced);
    }
    Ok(out)
}

struct GzFileReader {
    handle: *mut c_void,
}

impl GzFileReader {
    fn open(path: &str) -> io::Result<Self> {
        let c_path = CString::new(path)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL in path"))?;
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

impl Read for GzFileReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let to_read = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, to_read) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "gzread failed".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("zlib error ({errnum}): {msg}"),
            ));
        }
        if n == 0 {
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
        }
        Ok(n as usize)
    }
}

impl Drop for GzFileReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = ptr::null_mut();
        }
    }
}

struct GzFileWriter {
    handle: *mut c_void,
}

impl GzFileWriter {
    fn create(path: &str) -> io::Result<Self> {
        let c_path = CString::new(path)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL in path"))?;
        let c_mode = CString::new("wb").unwrap();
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

impl Write for GzFileWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let to_write = buf.len().min(c_uint::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, to_write) };
        if n <= 0 {
            return Err(io::Error::new(io::ErrorKind::WriteZero, "gzwrite failed"));
        }
        Ok(n as usize)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for GzFileWriter {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = ptr::null_mut();
        }
    }
}

/// Checks whether a file starts with the gzip magic header (0x1f 0x8b).
pub fn is_gzip_file(path: &str) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a plain text or gzipped file (or stdin when `path` is "-" or "stdin").
pub fn open_input(path: &str) -> io::Result<Box<dyn BufRead>> {
    if path == "-" || path == "stdin" {
        return Ok(Box::new(BufReader::with_capacity(256 * 1024, io::stdin())));
    }
    if is_gzip_file(path)? {
        let gz = GzFileReader::open(path)?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, gz)))
    } else {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, f)))
    }
}

/// Opens a plain text or `.gz` output file (or stdout when `path` is None, "-", or "stdout").
pub fn open_output(path: Option<&str>) -> io::Result<Box<dyn Write>> {
    match path {
        None | Some("-") | Some("stdout") => Ok(Box::new(BufWriter::with_capacity(
            256 * 1024,
            io::stdout().lock(),
        ))),
        Some(p) if p.ends_with(".gz") => {
            let gz = GzFileWriter::create(p)?;
            Ok(Box::new(BufWriter::with_capacity(256 * 1024, gz)))
        }
        Some(p) => {
            let f = File::create(p)?;
            Ok(Box::new(BufWriter::with_capacity(256 * 1024, f)))
        }
    }
}

/// Returns true if `path` is a BAM file by extension or BGZF+BAM magic bytes.
pub fn is_bam_path(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    if lower.ends_with(".bam") {
        return true;
    }
    if path == "-" || path == "stdin" {
        return false;
    }
    let Ok(mut f) = File::open(path) else {
        return false;
    };
    let mut hdr = [0u8; 18];
    if f.read_exact(&mut hdr).is_err() {
        return false;
    }
    // Check BGZF header signature: ID1=31, ID2=139, CM=8, FLG&4!=0, SI1='B', SI2='C'.
    if hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8 || (hdr[3] & 4) == 0 {
        return false;
    }
    if hdr[12] != b'B' || hdr[13] != b'C' {
        return false;
    }
    let bsize = u16::from_le_bytes([hdr[16], hdr[17]]) as usize + 1;
    if bsize < 26 {
        return false;
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let payload_off = 12 + xlen;
    if bsize < payload_off + 8 {
        return false;
    }
    let mut rest = vec![0u8; bsize - 18];
    if f.read_exact(&mut rest).is_err() {
        return false;
    }
    let mut full = Vec::with_capacity(bsize);
    full.extend_from_slice(&hdr);
    full.extend_from_slice(&rest);
    let crc32_val = u32::from_le_bytes([
        full[bsize - 8],
        full[bsize - 7],
        full[bsize - 6],
        full[bsize - 5],
    ]);
    let isize_val = u32::from_le_bytes([
        full[bsize - 4],
        full[bsize - 3],
        full[bsize - 2],
        full[bsize - 1],
    ]) as usize;
    if isize_val < 4 {
        return false;
    }
    let cdata = &full[payload_off..bsize - 8];
    let Ok(mut inf) = RawInflater::new() else {
        return false;
    };
    let mut out = Vec::new();
    if inf.inflate_block(cdata, &mut out, isize_val, crc32_val).is_err() {
        return false;
    }
    out.starts_with(b"BAM\x01")
}
