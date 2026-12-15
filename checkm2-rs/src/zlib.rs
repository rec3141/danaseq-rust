//! Native zlib bindings for gzip streaming and ZIP archive reading.

use std::collections::HashMap;
use std::ffi::{c_char, c_int, c_uchar, c_uint, c_ulong, c_void, CStr, CString};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

#[repr(C)]
struct ZStream {
    next_in: *const c_uchar,
    avail_in: c_uint,
    total_in: c_ulong,
    next_out: *mut c_uchar,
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
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
    fn inflateInit2_(
        strm: *mut ZStream,
        window_bits: c_int,
        version: *const c_char,
        stream_size: c_int,
    ) -> c_int;
    fn inflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn inflateEnd(strm: *mut ZStream) -> c_int;
}

const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_NO_FLUSH: c_int = 0;
const Z_FINISH: c_int = 4;

/// Streaming reader backed by zlib `gzFile`, supporting both plain and gzipped files.
pub struct GzFileReader {
    handle: *mut c_void,
}

impl GzFileReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let path_str = path.to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "Non-UTF-8 path for gzopen")
        })?;
        let c_path = CString::new(path_str)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "Interior NUL in path"))?;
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

impl Read for GzFileReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let len = buf.len().min(c_int::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, len) };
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

impl Drop for GzFileReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

/// Opens a plain or `.gz`-compressed file as a buffered reader.
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            64 * 1024,
            GzFileReader::open(path)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(
            64 * 1024,
            File::open(path)?,
        )))
    }
}

/// Decompresses a raw DEFLATE stream (windowBits = -15) into a byte buffer.
pub fn inflate_raw(input: &[u8], expected_size: Option<usize>) -> Result<Vec<u8>, String> {
    let mut strm = ZStream {
        next_in: input.as_ptr(),
        avail_in: 0,
        total_in: 0,
        next_out: std::ptr::null_mut(),
        avail_out: 0,
        total_out: 0,
        msg: std::ptr::null(),
        state: std::ptr::null_mut(),
        zalloc: std::ptr::null_mut(),
        zfree: std::ptr::null_mut(),
        opaque: std::ptr::null_mut(),
        data_type: 0,
        adler: 0,
        reserved: 0,
    };

    let version = b"1.2.11\0";
    let rc = unsafe {
        inflateInit2_(
            &mut strm,
            -15,
            version.as_ptr() as *const c_char,
            std::mem::size_of::<ZStream>() as c_int,
        )
    };
    if rc != Z_OK {
        return Err(format!("zlib inflateInit2_ failed with code {}", rc));
    }

    let mut out = Vec::with_capacity(expected_size.unwrap_or(input.len() * 4).max(4096));
    let mut chunk = vec![0u8; 64 * 1024];
    let mut in_pos: usize = 0;

    let result = loop {
        if strm.avail_in == 0 && in_pos < input.len() {
            let take = (input.len() - in_pos).min(u32::MAX as usize);
            strm.next_in = unsafe { input.as_ptr().add(in_pos) };
            strm.avail_in = take as c_uint;
            in_pos += take;
        }
        strm.next_out = chunk.as_mut_ptr();
        strm.avail_out = chunk.len() as c_uint;
        let flush = if in_pos >= input.len() {
            Z_FINISH
        } else {
            Z_NO_FLUSH
        };
        let ret = unsafe { inflate(&mut strm, flush) };
        let produced = chunk.len() - strm.avail_out as usize;
        if produced > 0 {
            out.extend_from_slice(&chunk[..produced]);
        }
        if ret == Z_STREAM_END {
            break Ok(());
        }
        if ret != Z_OK && !(ret == -5 && produced > 0) {
            break Err(format!("zlib inflate failed with code {}", ret));
        }
        if produced == 0 && strm.avail_in == 0 && in_pos >= input.len() {
            break Err("zlib inflate truncated stream".to_string());
        }
    };

    unsafe {
        inflateEnd(&mut strm);
    }
    result?;
    Ok(out)
}

#[derive(Clone, Debug)]
struct ZipEntryMeta {
    method: u16,
    comp_size: u64,
    uncomp_size: u64,
    local_header_offset: u64,
}

/// Minimal in-memory ZIP archive reader supporting Stored (0) and Deflate (8) entries.
pub struct ZipArchive {
    bytes: Vec<u8>,
    entries: HashMap<String, ZipEntryMeta>,
}

impl ZipArchive {
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let bytes = std::fs::read(path)
            .map_err(|e| format!("Failed to read ZIP '{}': {}", path.display(), e))?;
        Self::from_bytes(bytes)
    }

    pub fn from_bytes(bytes: Vec<u8>) -> Result<Self, String> {
        if bytes.len() < 22 {
            return Err("ZIP file too small".to_string());
        }
        // Locate End of Central Directory (EOCD) signature 0x06054b50 from the tail.
        let search_start = bytes.len().saturating_sub(65557);
        let mut eocd_pos = None;
        let mut pos = bytes.len() - 22;
        loop {
            if u32_le(&bytes, pos) == 0x0605_4b50 {
                let comment_len = u16_le(&bytes, pos + 20) as usize;
                if pos + 22 + comment_len == bytes.len() {
                    eocd_pos = Some(pos);
                    break;
                }
            }
            if pos == search_start {
                break;
            }
            pos -= 1;
        }
        let eocd = eocd_pos.ok_or_else(|| "ZIP EOCD signature not found".to_string())?;
        let mut num_entries = u16_le(&bytes, eocd + 10) as u64;
        let mut cd_offset = u32_le(&bytes, eocd + 16) as u64;

        // Check ZIP64 EOCD locator (20 bytes before EOCD).
        if eocd >= 20 && u32_le(&bytes, eocd - 20) == 0x0706_4b50 {
            let z64_eocd = u64_le(&bytes, eocd - 12) as usize;
            if z64_eocd + 56 <= bytes.len() && u32_le(&bytes, z64_eocd) == 0x0606_4b50 {
                num_entries = u64_le(&bytes, z64_eocd + 32);
                cd_offset = u64_le(&bytes, z64_eocd + 48);
            }
        }

        let mut entries = HashMap::with_capacity(num_entries as usize);
        let mut cursor = cd_offset as usize;
        for _ in 0..num_entries {
            if cursor + 46 > bytes.len() || u32_le(&bytes, cursor) != 0x0201_4b50 {
                return Err("Invalid ZIP central directory header".to_string());
            }
            let method = u16_le(&bytes, cursor + 10);
            let mut comp_size = u32_le(&bytes, cursor + 20) as u64;
            let mut uncomp_size = u32_le(&bytes, cursor + 24) as u64;
            let name_len = u16_le(&bytes, cursor + 28) as usize;
            let extra_len = u16_le(&bytes, cursor + 30) as usize;
            let comment_len = u16_le(&bytes, cursor + 32) as usize;
            let mut local_off = u32_le(&bytes, cursor + 42) as u64;

            let name_start = cursor + 46;
            let name_end = name_start + name_len;
            let extra_end = name_end + extra_len;
            if extra_end + comment_len > bytes.len() {
                return Err("Truncated ZIP central directory entry".to_string());
            }
            let name = String::from_utf8_lossy(&bytes[name_start..name_end]).into_owned();

            // Parse ZIP64 extra field (0x0001) if any field overflows u32.
            if comp_size == 0xFFFF_FFFF || uncomp_size == 0xFFFF_FFFF || local_off == 0xFFFF_FFFF {
                let mut ex = name_end;
                while ex + 4 <= extra_end {
                    let tag = u16_le(&bytes, ex);
                    let sz = u16_le(&bytes, ex + 2) as usize;
                    ex += 4;
                    if ex + sz > extra_end {
                        break;
                    }
                    if tag == 0x0001 {
                        let mut p = ex;
                        if uncomp_size == 0xFFFF_FFFF && p + 8 <= ex + sz {
                            uncomp_size = u64_le(&bytes, p);
                            p += 8;
                        }
                        if comp_size == 0xFFFF_FFFF && p + 8 <= ex + sz {
                            comp_size = u64_le(&bytes, p);
                            p += 8;
                        }
                        if local_off == 0xFFFF_FFFF && p + 8 <= ex + sz {
                            local_off = u64_le(&bytes, p);
                        }
                    }
                    ex += sz;
                }
            }

            entries.insert(
                name,
                ZipEntryMeta {
                    method,
                    comp_size,
                    uncomp_size,
                    local_header_offset: local_off,
                },
            );
            cursor = extra_end + comment_len;
        }

        Ok(Self { bytes, entries })
    }

    pub fn read_entry(&self, name: &str) -> Result<Vec<u8>, String> {
        let meta = self
            .entries
            .get(name)
            .ok_or_else(|| format!("ZIP entry '{}' not found", name))?;
        let lh = meta.local_header_offset as usize;
        if lh + 30 > self.bytes.len() || u32_le(&self.bytes, lh) != 0x0403_4b50 {
            return Err(format!("Invalid ZIP local header for '{}'", name));
        }
        let name_len = u16_le(&self.bytes, lh + 26) as usize;
        let extra_len = u16_le(&self.bytes, lh + 28) as usize;
        let data_start = lh + 30 + name_len + extra_len;
        let data_end = data_start + meta.comp_size as usize;
        if data_end > self.bytes.len() {
            return Err(format!("ZIP entry '{}' payload exceeds archive size", name));
        }
        let raw = &self.bytes[data_start..data_end];
        match meta.method {
            0 => Ok(raw.to_vec()),
            8 => inflate_raw(raw, Some(meta.uncomp_size as usize)),
            m => Err(format!(
                "Unsupported ZIP compression method {} for '{}'",
                m, name
            )),
        }
    }
}

#[inline]
fn u16_le(b: &[u8], off: usize) -> u16 {
    u16::from_le_bytes([b[off], b[off + 1]])
}

#[inline]
fn u32_le(b: &[u8], off: usize) -> u32 {
    u32::from_le_bytes([b[off], b[off + 1], b[off + 2], b[off + 3]])
}

#[inline]
fn u64_le(b: &[u8], off: usize) -> u64 {
    u64::from_le_bytes([
        b[off],
        b[off + 1],
        b[off + 2],
        b[off + 3],
        b[off + 4],
        b[off + 5],
        b[off + 6],
        b[off + 7],
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gzip_reader_valid_truncated_missing_footer_and_bad_trailer() {
        use std::io::Write;
        use std::process::{Command, Stdio};

        let dir = std::env::temp_dir().join(format!(
            "checkm2_rs_gz_test_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let mut payload = String::new();
        for i in 0..20_000u32 {
            payload.push_str(&format!("line_{:05}_ACGTACGT\n", i));
        }
        let payload_bytes = payload.as_bytes();

        let mut child = Command::new("gzip")
            .arg("-c")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.as_mut().unwrap().write_all(payload_bytes).unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success());
        let gz_bytes = output.stdout;
        assert!(gz_bytes.len() > 64);

        // 1. Intact control succeeds with full uncompressed payload.
        let valid_path = dir.join("valid.txt.gz");
        std::fs::write(&valid_path, &gz_bytes).unwrap();
        let mut out = Vec::new();
        open_maybe_gz(&valid_path).unwrap().read_to_end(&mut out).unwrap();
        assert_eq!(out, payload_bytes);

        // 2. Truncated payload returns an error.
        let half_path = dir.join("half.txt.gz");
        std::fs::write(&half_path, &gz_bytes[..gz_bytes.len() / 2]).unwrap();
        let mut buf = Vec::new();
        assert!(
            open_maybe_gz(&half_path).unwrap().read_to_end(&mut buf).is_err(),
            "truncated gzip payload must return error"
        );

        // 3. Missing 8-byte footer returns an error.
        let no_footer_path = dir.join("no_footer.txt.gz");
        std::fs::write(&no_footer_path, &gz_bytes[..gz_bytes.len() - 8]).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&no_footer_path).unwrap().read_to_end(&mut buf).is_err(),
            "gzip stream missing footer must return error"
        );

        // 4. Corrupted trailer CRC byte returns an error.
        let mut bad_crc = gz_bytes.clone();
        let crc_idx = bad_crc.len() - 6;
        bad_crc[crc_idx] ^= 0xff;
        let bad_crc_path = dir.join("bad_crc.txt.gz");
        std::fs::write(&bad_crc_path, &bad_crc).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&bad_crc_path).unwrap().read_to_end(&mut buf).is_err(),
            "gzip stream with corrupted trailer must return error"
        );

        // 5. Concatenated multi-member gzip succeeds and truncated second member fails.
        let mut pair = gz_bytes.clone();
        pair.extend_from_slice(&gz_bytes);
        let pair_path = dir.join("pair.txt.gz");
        std::fs::write(&pair_path, &pair).unwrap();
        buf.clear();
        open_maybe_gz(&pair_path).unwrap().read_to_end(&mut buf).unwrap();
        assert_eq!(buf.len(), payload_bytes.len() * 2);

        let mut pair_trunc = gz_bytes.clone();
        pair_trunc.extend_from_slice(&gz_bytes[..gz_bytes.len() / 2]);
        let pair_trunc_path = dir.join("pair_trunc.txt.gz");
        std::fs::write(&pair_trunc_path, &pair_trunc).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&pair_trunc_path).unwrap().read_to_end(&mut buf).is_err(),
            "multi-member gzip with truncated second member must return error"
        );

        // 6. Incompressible 64 KiB payload missing its 8-byte footer must also return an error.
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut rand_payload = vec![0u8; 65536];
        for b in &mut rand_payload {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            *b = x as u8;
        }
        let mut child2 = Command::new("gzip")
            .arg("-c")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child2.stdin.as_mut().unwrap().write_all(&rand_payload).unwrap();
        let output2 = child2.wait_with_output().unwrap();
        assert!(output2.status.success());
        let gz_rand = output2.stdout;
        let rand_no_footer = dir.join("rand64k_no_footer.bin.gz");
        std::fs::write(&rand_no_footer, &gz_rand[..gz_rand.len() - 8]).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&rand_no_footer).unwrap().read_to_end(&mut buf).is_err(),
            "64 KiB incompressible gzip stream missing footer must return error"
        );

        let _ = std::fs::remove_dir_all(&dir);
    }
}
