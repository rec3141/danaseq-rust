//! Streaming gzip decompression and compression backed by system `libz` (`#[link(name = "z")]`).
//! Supports transparent reading of plain text and multi-member `.gz` files.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_FINISH: c_int = 4;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;
const Z_DEFAULT_COMPRESSION: c_int = -1;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;

/// Window bits = 15 (max LZ77 window) + 16 (gzip header/trailer framing).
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
        loop {
            match self.inner.read(&mut self.in_buf) {
                Ok(n) => {
                    self.in_len = n;
                    return Ok(n > 0);
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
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
            let has_input = self.refill()?;
            let avail_in = (self.in_len - self.in_pos) as c_uint;
            let avail_out = out.len().min(c_uint::MAX as usize) as c_uint;
            self.strm.next_in = if avail_in > 0 {
                unsafe { self.in_buf.as_ptr().add(self.in_pos) }
            } else {
                std::ptr::null()
            };
            self.strm.avail_in = avail_in;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = avail_out;

            let ret = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let consumed = (avail_in - self.strm.avail_in) as usize;
            let produced = (avail_out - self.strm.avail_out) as usize;
            self.in_pos += consumed;

            if ret == Z_STREAM_END {
                if self.in_pos < self.in_len || self.refill()? {
                    let r = unsafe { inflateReset(&mut *self.strm) };
                    if r != Z_OK {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("zlib inflateReset failed with code {}", r),
                        ));
                    }
                } else {
                    self.eof = true;
                }
                if produced > 0 {
                    return Ok(produced);
                }
                if self.eof {
                    return Ok(0);
                }
                continue;
            }
            if ret == Z_OK || ret == Z_BUF_ERROR {
                if produced > 0 {
                    return Ok(produced);
                }
                if !has_input {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated gzip stream before end-of-member trailer",
                    ));
                }
                if consumed == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("zlib inflate stalled with code {}", ret),
                    ));
                }
                continue;
            }
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("zlib inflate failed with code {}", ret),
            ));
        }
    }
}

/// Checks gzip magic bytes (`0x1f 0x8b`) at the start of a file.
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a plain text or gzip-compressed file as a buffered reader.
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn BufRead>> {
    if is_gzip_file(path)? {
        let f = File::open(path)?;
        let gz = GzReader::new(f)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Reads an entire plain or gzip-compressed file into a UTF-8 lossy String.
pub fn read_to_string_maybe_gz(path: &Path) -> io::Result<String> {
    let mut reader = open_maybe_gz(path)?;
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes)?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// Compresses `data` into a valid gzip stream using system `libz`.
pub fn gzip_compress(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut strm: Box<ZStream> =
        Box::new(unsafe { MaybeUninit::<ZStream>::zeroed().assume_init() });
    let ret = unsafe {
        deflateInit2_(
            &mut *strm as *mut ZStream,
            Z_DEFAULT_COMPRESSION,
            Z_DEFLATED,
            GZIP_WINDOW_BITS,
            8,
            Z_DEFAULT_STRATEGY,
            zlibVersion(),
            std::mem::size_of::<ZStream>() as c_int,
        )
    };
    if ret != Z_OK {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflateInit2_ failed with code {}", ret),
        ));
    }

    let mut out = Vec::with_capacity(data.len() / 2 + 64);
    let mut chunk = vec![0u8; 64 * 1024];
    strm.next_in = data.as_ptr();
    strm.avail_in = data.len() as c_uint;

    let res = loop {
        strm.next_out = chunk.as_mut_ptr();
        strm.avail_out = chunk.len() as c_uint;
        let r = unsafe { deflate(&mut *strm, Z_FINISH) };
        let produced = chunk.len() - strm.avail_out as usize;
        out.extend_from_slice(&chunk[..produced]);
        if r == Z_STREAM_END {
            break Ok(());
        }
        if r != Z_OK && r != Z_BUF_ERROR {
            break Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib deflate failed with code {}", r),
            ));
        }
    };
    unsafe {
        deflateEnd(&mut *strm);
    }
    res?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn sample_payload() -> Vec<u8> {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut out = Vec::with_capacity(65_536);
        for _ in 0..65_536 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            out.push((x >> 56) as u8);
        }
        out
    }

    #[test]
    fn accepts_valid_single_and_concatenated_gzip_streams() {
        let payload = sample_payload();
        let gz = gzip_compress(&payload).unwrap();

        let mut single = Vec::new();
        GzReader::new(Cursor::new(&gz))
            .unwrap()
            .read_to_end(&mut single)
            .unwrap();
        assert_eq!(single, payload);

        let mut pair = gz.clone();
        pair.extend_from_slice(&gz);
        let mut decoded_pair = Vec::new();
        GzReader::new(Cursor::new(&pair))
            .unwrap()
            .read_to_end(&mut decoded_pair)
            .unwrap();
        let mut expected_pair = payload.clone();
        expected_pair.extend_from_slice(&payload);
        assert_eq!(decoded_pair, expected_pair);
    }

    #[test]
    fn rejects_truncated_and_corrupted_gzip_streams() {
        let payload = sample_payload();
        let gz = gzip_compress(&payload).unwrap();
        assert!(gz.len() > 16);

        // Missing 8-byte CRC32 + ISIZE trailer.
        let no_trailer = &gz[..gz.len() - 8];
        let mut out = Vec::new();
        let err = GzReader::new(Cursor::new(no_trailer))
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Truncated half stream.
        let half = &gz[..gz.len() / 2];
        out.clear();
        let err = GzReader::new(Cursor::new(half))
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Valid first member followed by truncated second member.
        let mut pair_trunc = gz.clone();
        pair_trunc.extend_from_slice(&gz[..gz.len() / 2]);
        out.clear();
        let err = GzReader::new(Cursor::new(&pair_trunc))
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Corrupted CRC32 trailer byte.
        let mut bad_crc = gz.clone();
        let crc_idx = bad_crc.len() - 6;
        bad_crc[crc_idx] ^= 0xff;
        out.clear();
        let err = GzReader::new(Cursor::new(&bad_crc))
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);

        // Empty stream has no gzip member.
        out.clear();
        let err = GzReader::new(Cursor::new(&[] as &[u8]))
            .unwrap()
            .read_to_end(&mut out)
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Valid member followed by trailing garbage bytes.
        let mut trailing_junk = gz.clone();
        trailing_junk.extend_from_slice(b"junk");
        out.clear();
        assert!(GzReader::new(Cursor::new(&trailing_junk))
            .unwrap()
            .read_to_end(&mut out)
            .is_err());
    }
}
