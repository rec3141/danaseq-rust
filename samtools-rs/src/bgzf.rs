use std::ffi::{c_int, c_void};
use std::fs::File;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::ptr;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

pub const BGZF_MAX_BLOCK_SIZE: usize = 65280;
pub const BGZF_MAX_COMPRESSED_SIZE: usize = 65536;

/// Standard 28-byte empty BGZF block marking EOF in BAM/BGZF files.
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

const LIBDEFLATE_SUCCESS: c_int = 0;

/// Number of BGZF blocks processed per parallel batch for reading and writing.
const READ_BATCH_BLOCKS: usize = 128;
const WRITE_BATCH_BLOCKS: usize = 96;

#[repr(C)]
struct LibdeflateCompressor {
    _private: [u8; 0],
}

#[repr(C)]
struct LibdeflateDecompressor {
    _private: [u8; 0],
}

#[link(name = "deflate")]
extern "C" {
    fn libdeflate_alloc_decompressor() -> *mut LibdeflateDecompressor;
    fn libdeflate_free_decompressor(decompressor: *mut LibdeflateDecompressor);
    fn libdeflate_deflate_decompress(
        decompressor: *mut LibdeflateDecompressor,
        in_buf: *const c_void,
        in_nbytes: usize,
        out_buf: *mut c_void,
        out_nbytes_avail: usize,
        actual_out_nbytes_ret: *mut usize,
    ) -> c_int;

    fn libdeflate_alloc_compressor(compression_level: c_int) -> *mut LibdeflateCompressor;
    fn libdeflate_free_compressor(compressor: *mut LibdeflateCompressor);
    fn libdeflate_deflate_compress(
        compressor: *mut LibdeflateCompressor,
        in_buf: *const c_void,
        in_nbytes: usize,
        out_buf: *mut c_void,
        out_nbytes_avail: usize,
    ) -> usize;
    fn libdeflate_deflate_compress_bound(
        compressor: *mut LibdeflateCompressor,
        in_nbytes: usize,
    ) -> usize;

    fn libdeflate_crc32(crc: u32, buffer: *const c_void, len: usize) -> u32;
}

/// Computes the IEEE CRC32 checksum of `data` using system `libdeflate`.
#[inline]
pub fn crc32_checksum(data: &[u8]) -> u32 {
    unsafe { libdeflate_crc32(0, data.as_ptr().cast(), data.len()) }
}

/// Returns libdeflate's worst-case compressed size upper bound for `in_nbytes` of raw DEFLATE.
#[inline]
pub fn deflate_compress_bound(in_nbytes: usize) -> usize {
    unsafe { libdeflate_deflate_compress_bound(ptr::null_mut(), in_nbytes) }
}

/// Reusable raw-DEFLATE decompressor wrapping a system `libdeflate_decompressor`.
/// Each worker thread owns its own instance; no per-block heap allocation occurs.
pub struct RawInflater {
    ptr: *mut LibdeflateDecompressor,
}

// libdeflate allows distinct threads to own and move independent decompressor handles.
unsafe impl Send for RawInflater {}

impl RawInflater {
    pub fn new() -> io::Result<Self> {
        let ptr = unsafe { libdeflate_alloc_decompressor() };
        if ptr.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::OutOfMemory,
                "libdeflate_alloc_decompressor returned NULL",
            ));
        }
        Ok(Self { ptr })
    }

    /// Inflates a complete raw BGZF block (`raw` includes header + DEFLATE stream + 8-byte trailer)
    /// directly into `dst[..isize]`, verifying `ISIZE` and `CRC32`.
    #[inline]
    pub fn inflate_bgzf_block_into(&mut self, raw: &[u8], dst: &mut [u8]) -> io::Result<usize> {
        if raw.len() < 26 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF block shorter than minimum 26 bytes",
            ));
        }
        if raw[0] != 0x1f || raw[1] != 0x8b || raw[2] != 0x08 || (raw[3] & 0x04) == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF header signature",
            ));
        }
        let xlen = u16::from_le_bytes([raw[10], raw[11]]) as usize;
        let data_start = 12 + xlen;
        if data_start + 8 > raw.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF extra header exceeds block length",
            ));
        }
        let trailer_pos = raw.len() - 8;
        let expected_crc = u32::from_le_bytes([
            raw[trailer_pos],
            raw[trailer_pos + 1],
            raw[trailer_pos + 2],
            raw[trailer_pos + 3],
        ]);
        let isize = u32::from_le_bytes([
            raw[trailer_pos + 4],
            raw[trailer_pos + 5],
            raw[trailer_pos + 6],
            raw[trailer_pos + 7],
        ]) as usize;

        if isize > BGZF_MAX_COMPRESSED_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF ISIZE {} exceeds 65536", isize),
            ));
        }
        if dst.len() < isize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "destination buffer smaller than BGZF ISIZE",
            ));
        }

        let compressed = &raw[data_start..trailer_pos];
        if isize == 0 {
            if expected_crc != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "empty BGZF block has non-zero CRC32",
                ));
            }
            // Verify non-standard empty payloads still contain a valid empty DEFLATE stream.
            if compressed != [0x03, 0x00] {
                let mut dummy = [0u8; 1];
                let mut actual_out = 0usize;
                let ret = unsafe {
                    libdeflate_deflate_decompress(
                        self.ptr,
                        compressed.as_ptr().cast(),
                        compressed.len(),
                        dummy.as_mut_ptr().cast(),
                        0,
                        &mut actual_out,
                    )
                };
                if ret != LIBDEFLATE_SUCCESS || actual_out != 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid empty BGZF DEFLATE stream (code {})", ret),
                    ));
                }
            }
            return Ok(0);
        }

        let ret = unsafe {
            libdeflate_deflate_decompress(
                self.ptr,
                compressed.as_ptr().cast(),
                compressed.len(),
                dst.as_mut_ptr().cast(),
                isize,
                ptr::null_mut(),
            )
        };
        if ret != LIBDEFLATE_SUCCESS {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("libdeflate_deflate_decompress failed with code {}", ret),
            ));
        }
        let actual_crc = unsafe { libdeflate_crc32(0, dst.as_ptr().cast(), isize) };
        if actual_crc != expected_crc {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF CRC32 mismatch: expected {:08x}, got {:08x}",
                    expected_crc, actual_crc
                ),
            ));
        }
        Ok(isize)
    }

    /// Inflates a complete raw BGZF block into `out`, resizing `out` to the exact uncompressed length.
    pub fn inflate_bgzf_block(&mut self, raw: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
        if raw.len() < 26 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF block shorter than minimum 26 bytes",
            ));
        }
        let trailer_pos = raw.len() - 8;
        let isize = u32::from_le_bytes([
            raw[trailer_pos + 4],
            raw[trailer_pos + 5],
            raw[trailer_pos + 6],
            raw[trailer_pos + 7],
        ]) as usize;
        if isize > BGZF_MAX_COMPRESSED_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF ISIZE {} exceeds 65536", isize),
            ));
        }
        if out.len() < isize {
            out.resize(isize, 0);
        }
        let n = self.inflate_bgzf_block_into(raw, &mut out[..isize])?;
        out.truncate(n);
        Ok(())
    }
}

impl Drop for RawInflater {
    fn drop(&mut self) {
        unsafe {
            libdeflate_free_decompressor(self.ptr);
        }
    }
}

/// Reusable raw-DEFLATE compressor wrapping a system `libdeflate_compressor`.
pub struct RawDeflater {
    ptr: *mut LibdeflateCompressor,
}

// libdeflate allows distinct threads to own and move independent compressor handles.
unsafe impl Send for RawDeflater {}

impl RawDeflater {
    pub fn new(level: i32) -> io::Result<Self> {
        let clamped = level.clamp(0, 12);
        let ptr = unsafe { libdeflate_alloc_compressor(clamped as c_int) };
        if ptr.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::OutOfMemory,
                format!("libdeflate_alloc_compressor({}) returned NULL", clamped),
            ));
        }
        Ok(Self { ptr })
    }

    /// Compresses up to `BGZF_MAX_BLOCK_SIZE` uncompressed bytes into a complete BGZF block
    /// inside `dst` (which must have length `>= BGZF_MAX_COMPRESSED_SIZE`), returning total bytes written.
    #[inline]
    pub fn deflate_bgzf_block_into(&mut self, input: &[u8], dst: &mut [u8]) -> io::Result<usize> {
        if input.len() > BGZF_MAX_BLOCK_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BGZF block input exceeds BGZF_MAX_BLOCK_SIZE",
            ));
        }
        if dst.len() < BGZF_MAX_COMPRESSED_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BGZF output buffer smaller than BGZF_MAX_COMPRESSED_SIZE",
            ));
        }
        if input.is_empty() {
            dst[..28].copy_from_slice(&BGZF_EOF_BLOCK);
            return Ok(28);
        }

        // Standard 18-byte RFC 1952 + BGZF BC subfield header.
        dst[0] = 0x1f;
        dst[1] = 0x8b;
        dst[2] = 0x08;
        dst[3] = 0x04;
        dst[4..8].fill(0);
        dst[8] = 0x00;
        dst[9] = 0xff;
        dst[10] = 0x06;
        dst[11] = 0x00;
        dst[12] = b'B';
        dst[13] = b'C';
        dst[14] = 0x02;
        dst[15] = 0x00;
        // Bytes 16..18 receive BSIZE = total_len - 1 after compression.

        let max_comp = BGZF_MAX_COMPRESSED_SIZE - 18 - 8;
        let comp_len = unsafe {
            libdeflate_deflate_compress(
                self.ptr,
                input.as_ptr().cast(),
                input.len(),
                dst.as_mut_ptr().add(18).cast(),
                max_comp,
            )
        };
        if comp_len == 0 {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                "libdeflate_deflate_compress exceeded BGZF compressed block limit",
            ));
        }

        let total_len = 18 + comp_len + 8;
        let bsize = (total_len - 1) as u16;
        let bsize_bytes = bsize.to_le_bytes();
        dst[16] = bsize_bytes[0];
        dst[17] = bsize_bytes[1];

        let crc = unsafe { libdeflate_crc32(0, input.as_ptr().cast(), input.len()) };
        let trailer = 18 + comp_len;
        dst[trailer..trailer + 4].copy_from_slice(&crc.to_le_bytes());
        dst[trailer + 4..trailer + 8].copy_from_slice(&(input.len() as u32).to_le_bytes());
        Ok(total_len)
    }

    /// Compresses up to `BGZF_MAX_BLOCK_SIZE` uncompressed bytes into `out`.
    pub fn deflate_bgzf_block(&mut self, input: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
        if out.len() < BGZF_MAX_COMPRESSED_SIZE {
            out.resize(BGZF_MAX_COMPRESSED_SIZE, 0);
        }
        let total = self.deflate_bgzf_block_into(input, out)?;
        out.truncate(total);
        Ok(())
    }
}

impl Drop for RawDeflater {
    fn drop(&mut self) {
        unsafe {
            libdeflate_free_compressor(self.ptr);
        }
    }
}

/// Parses the BGZF `BC` subfield from a 12-byte header + `xlen`-byte extra field to obtain `BSIZE + 1`.
#[inline]
fn parse_bgzf_block_size(header12: &[u8], extra: &[u8]) -> io::Result<usize> {
    if header12[0] != 0x1f
        || header12[1] != 0x8b
        || header12[2] != 0x08
        || (header12[3] & 0x04) == 0
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a valid BGZF block header",
        ));
    }
    // Fast path for the canonical 6-byte BC subfield.
    if extra.len() == 6 && extra[0] == b'B' && extra[1] == b'C' && extra[2] == 2 && extra[3] == 0 {
        let bsize = u16::from_le_bytes([extra[4], extra[5]]) as usize;
        return Ok(bsize + 1);
    }
    let mut i = 0;
    while i + 4 <= extra.len() {
        let si1 = extra[i];
        let si2 = extra[i + 1];
        let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
        if i + 4 + slen > extra.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated BGZF extra subfield",
            ));
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize;
            return Ok(bsize + 1);
        }
        i += 4 + slen;
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        "BGZF header missing BC subfield",
    ))
}

/// Checks whether a BGZF file ends with a valid empty BGZF EOF block.
pub fn check_bgzf_eof(file: &mut File) -> io::Result<bool> {
    let len = file.seek(SeekFrom::End(0))?;
    if len < 28 {
        return Ok(false);
    }
    file.seek(SeekFrom::End(-28))?;
    let mut tail = [0u8; 28];
    file.read_exact(&mut tail)?;
    if tail == BGZF_EOF_BLOCK {
        return Ok(true);
    }
    // Accept any valid empty BGZF block at EOF even if header timestamps differ.
    if tail[0] == 0x1f
        && tail[1] == 0x8b
        && tail[2] == 0x08
        && (tail[3] & 0x04) != 0
        && u16::from_le_bytes([tail[10], tail[11]]) == 6
        && tail[12] == b'B'
        && tail[13] == b'C'
        && u16::from_le_bytes([tail[14], tail[15]]) == 2
        && u16::from_le_bytes([tail[16], tail[17]]) == 27
    {
        let mut inf = RawInflater::new()?;
        let mut out = Vec::new();
        if inf.inflate_bgzf_block(&tail, &mut out).is_ok() && out.is_empty() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Descriptor for one raw BGZF block scanned into a flat contiguous batch buffer.
#[derive(Copy, Clone)]
struct RawBlockDesc {
    coffset: u64,
    raw_start: usize,
    raw_end: usize,
    out_start: usize,
    isize: usize,
}

/// Virtual-offset mapping for one non-empty decompressed block inside `batch_data`.
#[derive(Copy, Clone)]
struct BlockSpan {
    coffset: u64,
    out_start: usize,
    out_end: usize,
}

/// Send+Sync wrapper for writing into strictly disjoint per-block output slices during
/// work-stealing batch inflation inside `std::thread::scope`.
#[derive(Copy, Clone)]
struct DisjointOutPtr(*mut u8);
unsafe impl Send for DisjointOutPtr {}
unsafe impl Sync for DisjointOutPtr {}
impl DisjointOutPtr {
    #[inline]
    fn as_ptr(self) -> *mut u8 {
        self.0
    }
}

/// Buffered raw BGZF block scanner that fills caller-owned batch buffers with complete BGZF
/// blocks while retaining only the trailing partial block (< 64 KiB) between batches.
struct RawBlockScanner {
    reader: Box<dyn Read + Send>,
    carry: Vec<u8>,
    carry_pos: usize,
    next_coffset: u64,
    eof: bool,
}

impl RawBlockScanner {
    fn new(reader: Box<dyn Read + Send>) -> Self {
        Self {
            reader,
            carry: Vec::with_capacity(BGZF_MAX_COMPRESSED_SIZE * 2),
            carry_pos: 0,
            next_coffset: 0,
            eof: false,
        }
    }

    /// Reads up to `target_bytes` directly into `raw_buf` and scans up to `max_blocks` complete
    /// BGZF blocks into `descs`. Trailing unread bytes are moved to `self.carry` for the next batch.
    fn fill_batch(
        &mut self,
        max_blocks: usize,
        target_bytes: usize,
        raw_buf: &mut Vec<u8>,
        descs: &mut Vec<RawBlockDesc>,
    ) -> io::Result<(usize, u64)> {
        raw_buf.clear();
        descs.clear();

        let carry_rem = self.carry.len() - self.carry_pos;
        if carry_rem > 0 {
            raw_buf.extend_from_slice(&self.carry[self.carry_pos..]);
            self.carry.clear();
            self.carry_pos = 0;
        }

        let want = target_bytes.max(BGZF_MAX_COMPRESSED_SIZE * 2);
        if !self.eof && raw_buf.len() < want {
            let mut filled = raw_buf.len();
            raw_buf.resize(want, 0);
            while filled < want {
                let n = self.reader.read(&mut raw_buf[filled..])?;
                if n == 0 {
                    self.eof = true;
                    break;
                }
                filled += n;
            }
            raw_buf.truncate(filled);
        }

        let mut pos = 0usize;
        let mut total_uncomp = 0usize;

        while descs.len() < max_blocks {
            let avail = raw_buf.len() - pos;
            if avail < 18 {
                if !self.eof {
                    if descs.is_empty() {
                        // Top up to get at least one full block header.
                        let cur_len = raw_buf.len();
                        raw_buf.resize(cur_len + BGZF_MAX_COMPRESSED_SIZE, 0);
                        let mut filled = cur_len;
                        while filled - pos < 18 {
                            let n = self.reader.read(&mut raw_buf[filled..])?;
                            if n == 0 {
                                self.eof = true;
                                break;
                            }
                            filled += n;
                        }
                        raw_buf.truncate(filled);
                        continue;
                    }
                    break;
                }
                if avail == 0 {
                    break;
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BGZF block header",
                ));
            }

            let h = &raw_buf[pos..pos + 18];
            let total_size = if h[0] == 0x1f
                && h[1] == 0x8b
                && h[2] == 0x08
                && (h[3] & 0x04) != 0
                && h[10] == 6
                && h[11] == 0
                && h[12] == b'B'
                && h[13] == b'C'
                && h[14] == 2
                && h[15] == 0
            {
                u16::from_le_bytes([h[16], h[17]]) as usize + 1
            } else {
                let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
                let hdr_len = 12 + xlen;
                if avail < hdr_len {
                    if !self.eof && descs.is_empty() {
                        let cur_len = raw_buf.len();
                        let need_more = hdr_len - avail;
                        raw_buf.resize(cur_len + need_more.max(BGZF_MAX_COMPRESSED_SIZE), 0);
                        let mut filled = cur_len;
                        while filled - pos < hdr_len {
                            let n = self.reader.read(&mut raw_buf[filled..])?;
                            if n == 0 {
                                self.eof = true;
                                break;
                            }
                            filled += n;
                        }
                        raw_buf.truncate(filled);
                        continue;
                    }
                    if !descs.is_empty() {
                        break;
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BGZF extra header",
                    ));
                }
                let sz = parse_bgzf_block_size(
                    &raw_buf[pos..pos + 12],
                    &raw_buf[pos + 12..pos + hdr_len],
                )?;
                if sz < hdr_len + 8 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid BGZF block size {}", sz),
                    ));
                }
                sz
            };

            if total_size < 26 || total_size > BGZF_MAX_COMPRESSED_SIZE {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BGZF block size {}", total_size),
                ));
            }
            if avail < total_size {
                if !self.eof {
                    if descs.is_empty() {
                        let cur_len = raw_buf.len();
                        let need_more = total_size - avail;
                        raw_buf.resize(cur_len + need_more.max(BGZF_MAX_COMPRESSED_SIZE), 0);
                        let mut filled = cur_len;
                        while filled - pos < total_size {
                            let n = self.reader.read(&mut raw_buf[filled..])?;
                            if n == 0 {
                                self.eof = true;
                                break;
                            }
                            filled += n;
                        }
                        raw_buf.truncate(filled);
                        continue;
                    }
                    break;
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BGZF block payload",
                ));
            }

            let raw_start = pos;
            let raw_end = pos + total_size;
            let isize = u32::from_le_bytes([
                raw_buf[raw_end - 4],
                raw_buf[raw_end - 3],
                raw_buf[raw_end - 2],
                raw_buf[raw_end - 1],
            ]) as usize;
            if isize > BGZF_MAX_COMPRESSED_SIZE {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("BGZF ISIZE {} exceeds 65536", isize),
                ));
            }

            descs.push(RawBlockDesc {
                coffset: self.next_coffset,
                raw_start,
                raw_end,
                out_start: total_uncomp,
                isize,
            });
            total_uncomp += isize;
            pos = raw_end;
            self.next_coffset += total_size as u64;
        }

        if pos < raw_buf.len() {
            self.carry.clear();
            self.carry.extend_from_slice(&raw_buf[pos..]);
            self.carry_pos = 0;
        }

        Ok((total_uncomp, self.next_coffset))
    }
}

/// Reads one raw compressed BGZF block from a seekable `File`. Returns `Ok(None)` on clean EOF.
fn read_raw_bgzf_block_file(file: &mut File, dst: &mut Vec<u8>) -> io::Result<Option<usize>> {
    let mut header12 = [0u8; 12];
    let mut n_read = 0;
    while n_read < 12 {
        let k = file.read(&mut header12[n_read..])?;
        if k == 0 {
            if n_read == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF block header",
            ));
        }
        n_read += k;
    }
    let xlen = u16::from_le_bytes([header12[10], header12[11]]) as usize;
    let hdr_len = 12 + xlen;
    dst.clear();
    dst.reserve(hdr_len + 64);
    dst.extend_from_slice(&header12);
    dst.resize(hdr_len, 0);
    file.read_exact(&mut dst[12..hdr_len])?;
    let total_size = parse_bgzf_block_size(&header12, &dst[12..hdr_len])?;
    if total_size < hdr_len + 8 || total_size > BGZF_MAX_COMPRESSED_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF block size {}", total_size),
        ));
    }
    dst.resize(total_size, 0);
    file.read_exact(&mut dst[hdr_len..total_size])?;
    Ok(Some(total_size))
}

enum BgzfSource {
    Stream {
        scanner: RawBlockScanner,
        inflaters: Vec<RawInflater>,
        raw_cur: Vec<u8>,
        descs_cur: Vec<RawBlockDesc>,
        raw_next: Vec<u8>,
        descs_next: Vec<RawBlockDesc>,
        prefetched: Option<(usize, u64)>,
        eof: bool,
    },
    Seekable {
        file: File,
        inflater: RawInflater,
        raw_buf: Vec<u8>,
        next_coffset: u64,
        eof: bool,
    },
}

/// Streaming BGZF reader supporting single-threaded, seekable, and batched parallel modes
/// using system `libdeflate`, while preserving exact virtual offsets `(coffset << 16) | uoffset`.
pub struct BgzfReader {
    source: BgzfSource,
    batch_data: Vec<u8>,
    batch_len: usize,
    cur_pos: usize,
    spans: Vec<BlockSpan>,
    cur_span_idx: usize,
    next_batch_coffset: u64,
}

impl BgzfReader {
    /// Creates a BGZF reader from any `Read + Send + 'static` stream.
    /// Uses `threads` worker inflaters in parallel via `std::thread::scope` when `threads >= 2`.
    pub fn new<R: Read + Send + 'static>(reader: R, threads: usize) -> io::Result<Self> {
        let n_workers = threads.max(1);
        let mut inflaters = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            inflaters.push(RawInflater::new()?);
        }
        let raw_cap = if n_workers > 1 {
            3 * 1024 * 1024
        } else {
            256 * 1024
        };
        let boxed: Box<dyn Read + Send> = Box::new(reader);
        Ok(Self {
            source: BgzfSource::Stream {
                scanner: RawBlockScanner::new(boxed),
                inflaters,
                raw_cur: Vec::with_capacity(raw_cap),
                descs_cur: Vec::with_capacity(READ_BATCH_BLOCKS),
                raw_next: Vec::with_capacity(if n_workers > 1 { raw_cap } else { 0 }),
                descs_next: Vec::with_capacity(if n_workers > 1 { READ_BATCH_BLOCKS } else { 0 }),
                prefetched: None,
                eof: false,
            },
            batch_data: Vec::new(),
            batch_len: 0,
            cur_pos: 0,
            spans: Vec::with_capacity(READ_BATCH_BLOCKS),
            cur_span_idx: 0,
            next_batch_coffset: 0,
        })
    }

    /// Creates a seekable single-threaded BGZF reader for indexed region queries.
    pub fn from_seekable_file(file: File) -> io::Result<Self> {
        Ok(Self {
            source: BgzfSource::Seekable {
                file,
                inflater: RawInflater::new()?,
                raw_buf: Vec::with_capacity(BGZF_MAX_COMPRESSED_SIZE),
                next_coffset: 0,
                eof: false,
            },
            batch_data: vec![0u8; BGZF_MAX_COMPRESSED_SIZE],
            batch_len: 0,
            cur_pos: 0,
            spans: Vec::with_capacity(1),
            cur_span_idx: 0,
            next_batch_coffset: 0,
        })
    }

    /// Seeks to an exact BGZF virtual offset `(coffset << 16) | uoffset` (seekable mode only).
    pub fn seek_virtual(&mut self, voff: u64) -> io::Result<()> {
        let coffset = voff >> 16;
        let uoffset = (voff & 0xffff) as usize;
        match &mut self.source {
            BgzfSource::Seekable {
                file,
                inflater,
                raw_buf,
                next_coffset,
                eof,
            } => {
                file.seek(SeekFrom::Start(coffset))?;
                *eof = false;
                self.spans.clear();
                self.cur_span_idx = 0;
                if let Some(csize) = read_raw_bgzf_block_file(file, raw_buf)? {
                    if self.batch_data.len() < BGZF_MAX_COMPRESSED_SIZE {
                        self.batch_data.resize(BGZF_MAX_COMPRESSED_SIZE, 0);
                    }
                    let ulen = inflater.inflate_bgzf_block_into(raw_buf, &mut self.batch_data)?;
                    self.batch_len = ulen;
                    *next_coffset = coffset + csize as u64;
                    self.next_batch_coffset = *next_coffset;
                    if uoffset > ulen {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!(
                                "virtual offset uoffset {} exceeds block length {}",
                                uoffset, ulen
                            ),
                        ));
                    }
                    if ulen > 0 {
                        self.spans.push(BlockSpan {
                            coffset,
                            out_start: 0,
                            out_end: ulen,
                        });
                    }
                    self.cur_pos = uoffset;
                } else {
                    self.batch_len = 0;
                    self.cur_pos = 0;
                    *next_coffset = coffset;
                    self.next_batch_coffset = coffset;
                    *eof = true;
                }
                Ok(())
            }
            _ => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "seek_virtual requires a seekable BgzfReader",
            )),
        }
    }

    #[inline]
    fn sync_span(&mut self) {
        while self.cur_span_idx < self.spans.len()
            && self.cur_pos >= self.spans[self.cur_span_idx].out_end
        {
            self.cur_span_idx += 1;
        }
    }

    /// Returns the exact BGZF virtual file offset of the next unread byte.
    #[inline]
    pub fn virtual_offset(&mut self) -> u64 {
        self.sync_span();
        if self.cur_span_idx < self.spans.len() {
            let sp = self.spans[self.cur_span_idx];
            (sp.coffset << 16) | ((self.cur_pos - sp.out_start) as u64)
        } else {
            self.next_batch_coffset << 16
        }
    }

    /// Loads the next non-empty batch of decompressed BGZF blocks. Returns `Ok(false)` at EOF.
    fn load_next_batch(&mut self) -> io::Result<bool> {
        loop {
            match &mut self.source {
                BgzfSource::Stream {
                    scanner,
                    inflaters,
                    raw_cur,
                    descs_cur,
                    raw_next,
                    descs_next,
                    prefetched,
                    eof,
                } => {
                    if *eof {
                        return Ok(false);
                    }
                    let n_workers = inflaters.len();
                    let batch_target = if n_workers > 1 {
                        READ_BATCH_BLOCKS
                    } else {
                        1
                    };
                    let fill_bytes = if n_workers > 1 {
                        3 * 1024 * 1024
                    } else {
                        256 * 1024
                    };

                    let (total_uncomp, end_coffset) = if let Some(pre) = prefetched.take() {
                        std::mem::swap(raw_cur, raw_next);
                        std::mem::swap(descs_cur, descs_next);
                        pre
                    } else {
                        scanner.fill_batch(batch_target, fill_bytes, raw_cur, descs_cur)?
                    };

                    if descs_cur.is_empty() {
                        *eof = true;
                        self.batch_len = 0;
                        self.cur_pos = 0;
                        self.spans.clear();
                        self.cur_span_idx = 0;
                        self.next_batch_coffset = end_coffset;
                        return Ok(false);
                    }

                    if self.batch_data.len() < total_uncomp {
                        self.batch_data.resize(total_uncomp, 0);
                    }

                    let raw_slice = raw_cur.as_slice();
                    let descs_slice = descs_cur.as_slice();
                    let n_blocks = descs_slice.len();
                    if n_workers <= 1 || n_blocks <= 1 {
                        let inf = &mut inflaters[0];
                        for d in descs_slice {
                            let raw = &raw_slice[d.raw_start..d.raw_end];
                            let dst = &mut self.batch_data[d.out_start..d.out_start + d.isize];
                            inf.inflate_bgzf_block_into(raw, dst)?;
                        }
                    } else {
                        // Dynamic work-stealing across `n_workers` threads while overlapping the
                        // next batch's raw read on worker 0 so I/O latency is hidden behind inflate.
                        let active = n_workers.min(n_blocks);
                        let next_idx = AtomicUsize::new(0);
                        let out_ptr = DisjointOutPtr(self.batch_data.as_mut_ptr());
                        let mut results: Vec<io::Result<()>> =
                            (0..active).map(|_| Ok(())).collect();
                        let mut next_batch_res: io::Result<(usize, u64)> = Ok((0, end_coffset));

                        let mut inf_iter = inflaters.iter_mut();
                        let mut res_iter = results.iter_mut();
                        let inf0 = inf_iter.next().unwrap();
                        let res0 = res_iter.next().unwrap();

                        thread::scope(|s| {
                            for _ in 1..active {
                                let inf = inf_iter.next().unwrap();
                                let res_slot = res_iter.next().unwrap();
                                let next_ref = &next_idx;
                                s.spawn(move || loop {
                                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                                    if i >= n_blocks {
                                        break;
                                    }
                                    let d = descs_slice[i];
                                    let raw = &raw_slice[d.raw_start..d.raw_end];
                                    // Each `i` owns a unique disjoint slice `[d.out_start..d.out_start + d.isize]`.
                                    let dst = unsafe {
                                        std::slice::from_raw_parts_mut(
                                            out_ptr.as_ptr().add(d.out_start),
                                            d.isize,
                                        )
                                    };
                                    if let Err(e) = inf.inflate_bgzf_block_into(raw, dst) {
                                        *res_slot = Err(e);
                                        return;
                                    }
                                });
                            }

                            // Prefetch next raw batch while helper threads are already decompressing.
                            next_batch_res =
                                scanner.fill_batch(batch_target, fill_bytes, raw_next, descs_next);

                            // Worker 0 joins the dynamic work-stealing queue until all blocks finish.
                            loop {
                                let i = next_idx.fetch_add(1, Ordering::Relaxed);
                                if i >= n_blocks {
                                    break;
                                }
                                let d = descs_slice[i];
                                let raw = &raw_slice[d.raw_start..d.raw_end];
                                let dst = unsafe {
                                    std::slice::from_raw_parts_mut(
                                        out_ptr.0.add(d.out_start),
                                        d.isize,
                                    )
                                };
                                if let Err(e) = inf0.inflate_bgzf_block_into(raw, dst) {
                                    *res0 = Err(e);
                                    break;
                                }
                            }
                        });

                        for r in results {
                            r?;
                        }
                        *prefetched = Some(next_batch_res?);
                    }

                    self.spans.clear();
                    for d in descs_cur.iter() {
                        if d.isize > 0 {
                            self.spans.push(BlockSpan {
                                coffset: d.coffset,
                                out_start: d.out_start,
                                out_end: d.out_start + d.isize,
                            });
                        }
                    }
                    self.batch_len = total_uncomp;
                    self.cur_pos = 0;
                    self.cur_span_idx = 0;
                    self.next_batch_coffset = end_coffset;
                    if total_uncomp > 0 {
                        return Ok(true);
                    }
                }
                BgzfSource::Seekable {
                    file,
                    inflater,
                    raw_buf,
                    next_coffset,
                    eof,
                } => {
                    if *eof {
                        return Ok(false);
                    }
                    let coff = *next_coffset;
                    match read_raw_bgzf_block_file(file, raw_buf)? {
                        Some(csize) => {
                            *next_coffset = coff + csize as u64;
                            if self.batch_data.len() < BGZF_MAX_COMPRESSED_SIZE {
                                self.batch_data.resize(BGZF_MAX_COMPRESSED_SIZE, 0);
                            }
                            let ulen =
                                inflater.inflate_bgzf_block_into(raw_buf, &mut self.batch_data)?;
                            self.spans.clear();
                            if ulen > 0 {
                                self.spans.push(BlockSpan {
                                    coffset: coff,
                                    out_start: 0,
                                    out_end: ulen,
                                });
                            }
                            self.batch_len = ulen;
                            self.cur_pos = 0;
                            self.cur_span_idx = 0;
                            self.next_batch_coffset = *next_coffset;
                            if ulen > 0 {
                                return Ok(true);
                            }
                        }
                        None => {
                            *eof = true;
                            self.batch_len = 0;
                            self.cur_pos = 0;
                            self.spans.clear();
                            self.cur_span_idx = 0;
                            self.next_batch_coffset = coff;
                            return Ok(false);
                        }
                    }
                }
            }
        }
    }

    /// Advances past `n` uncompressed bytes without copying them out.
    #[inline]
    pub fn skip_exact(&mut self, mut n: usize) -> io::Result<()> {
        while n > 0 {
            if self.cur_pos >= self.batch_len && !self.load_next_batch()? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "unexpected EOF while skipping BGZF bytes",
                ));
            }
            let avail = self.batch_len - self.cur_pos;
            let take = avail.min(n);
            self.cur_pos += take;
            n -= take;
        }
        Ok(())
    }

    /// Reads a little-endian `u32` directly from the current decompressed batch when contiguous.
    #[inline]
    pub fn read_u32_le(&mut self) -> io::Result<u32> {
        let avail = self.batch_len - self.cur_pos;
        if avail >= 4 {
            let p = self.cur_pos;
            let v = u32::from_le_bytes([
                self.batch_data[p],
                self.batch_data[p + 1],
                self.batch_data[p + 2],
                self.batch_data[p + 3],
            ]);
            self.cur_pos = p + 4;
            return Ok(v);
        }
        let mut b = [0u8; 4];
        if !self.read_exact_or_eof(&mut b)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unexpected EOF reading u32 from BGZF stream",
            ));
        }
        Ok(u32::from_le_bytes(b))
    }

    /// Reads exact bytes into `buf`, advancing across BGZF batches as needed.
    /// Returns `Ok(false)` on clean EOF before any byte is read.
    #[inline]
    pub fn read_exact_or_eof(&mut self, mut buf: &mut [u8]) -> io::Result<bool> {
        let mut read_any = false;
        while !buf.is_empty() {
            if self.cur_pos >= self.batch_len {
                if !self.load_next_batch()? {
                    if !read_any {
                        return Ok(false);
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "unexpected EOF inside BGZF stream",
                    ));
                }
            }
            let avail = self.batch_len - self.cur_pos;
            let n = avail.min(buf.len());
            buf[..n].copy_from_slice(&self.batch_data[self.cur_pos..self.cur_pos + n]);
            self.cur_pos += n;
            buf = &mut buf[n..];
            read_any = true;
        }
        Ok(true)
    }

    /// Reads the next raw BAM alignment record (without the 4-byte `block_size` prefix),
    /// borrowing directly from the contiguous decompressed batch buffer with zero copies.
    /// Does not compute virtual offsets (use `next_bam_record` when virtual offsets are needed).
    #[inline]
    pub fn next_bam_record_raw<'a>(
        &'a mut self,
        scratch: &'a mut Vec<u8>,
    ) -> io::Result<Option<&'a [u8]>> {
        if self.cur_pos >= self.batch_len && !self.load_next_batch()? {
            return Ok(None);
        }
        let avail = self.batch_len - self.cur_pos;
        if avail >= 4 {
            let p = self.cur_pos;
            let bsize = u32::from_le_bytes([
                self.batch_data[p],
                self.batch_data[p + 1],
                self.batch_data[p + 2],
                self.batch_data[p + 3],
            ]) as usize;
            if 4 + bsize <= avail {
                self.cur_pos = p + 4 + bsize;
                return Ok(Some(&self.batch_data[p + 4..p + 4 + bsize]));
            }
        }

        // Slow path: record crosses a batch boundary (~1 in 96 BGZF blocks).
        let mut size_buf = [0u8; 4];
        if !self.read_exact_or_eof(&mut size_buf)? {
            return Ok(None);
        }
        let bsize = u32::from_le_bytes(size_buf) as usize;
        if scratch.len() < bsize {
            scratch.resize(bsize, 0);
        }
        if !self.read_exact_or_eof(&mut scratch[..bsize])? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM alignment record",
            ));
        }
        Ok(Some(&scratch[..bsize]))
    }

    /// Reads the next raw BAM alignment record (without the 4-byte `block_size` prefix),
    /// returning exact `(start_voff, end_voff, record_bytes)`.
    #[inline]
    pub fn next_bam_record<'a>(
        &'a mut self,
        scratch: &'a mut Vec<u8>,
    ) -> io::Result<Option<(u64, u64, &'a [u8])>> {
        if self.cur_pos >= self.batch_len && !self.load_next_batch()? {
            return Ok(None);
        }
        let start_voff = self.virtual_offset();
        let avail = self.batch_len - self.cur_pos;
        if avail >= 4 {
            let p = self.cur_pos;
            let bsize = u32::from_le_bytes([
                self.batch_data[p],
                self.batch_data[p + 1],
                self.batch_data[p + 2],
                self.batch_data[p + 3],
            ]) as usize;
            if 4 + bsize <= avail {
                self.cur_pos = p + 4 + bsize;
                let end_voff = self.virtual_offset();
                return Ok(Some((
                    start_voff,
                    end_voff,
                    &self.batch_data[p + 4..p + 4 + bsize],
                )));
            }
        }

        // Slow path: record crosses a batch boundary.
        let mut size_buf = [0u8; 4];
        if !self.read_exact_or_eof(&mut size_buf)? {
            return Ok(None);
        }
        let bsize = u32::from_le_bytes(size_buf) as usize;
        if scratch.len() < bsize {
            scratch.resize(bsize, 0);
        }
        if !self.read_exact_or_eof(&mut scratch[..bsize])? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM alignment record",
            ));
        }
        let end_voff = self.virtual_offset();
        Ok(Some((start_voff, end_voff, &scratch[..bsize])))
    }
}

impl Read for BgzfReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.cur_pos >= self.batch_len && !self.load_next_batch()? {
            return Ok(0);
        }
        let avail = self.batch_len - self.cur_pos;
        let n = avail.min(buf.len());
        buf[..n].copy_from_slice(&self.batch_data[self.cur_pos..self.cur_pos + n]);
        self.cur_pos += n;
        Ok(n)
    }
}

/// Batched multi-threaded BGZF writer backed by system `libdeflate`.
/// Produces byte-for-byte identical output regardless of thread count (`threads=1` vs `threads=N`).
pub struct BgzfWriter {
    writer: BufWriter<Box<dyn Write + Send>>,
    deflaters: Vec<RawDeflater>,
    batch_in: Vec<u8>,
    batch_out: Vec<u8>,
    batch_cap: usize,
    finished: bool,
}

impl BgzfWriter {
    pub fn new<W: Write + Send + 'static>(
        writer: W,
        level: i32,
        threads: usize,
    ) -> io::Result<Self> {
        let n_workers = threads.max(1);
        let mut deflaters = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            deflaters.push(RawDeflater::new(level)?);
        }
        let batch_blocks = if n_workers > 1 { WRITE_BATCH_BLOCKS } else { 1 };
        let batch_cap = batch_blocks * BGZF_MAX_BLOCK_SIZE;
        let boxed: Box<dyn Write + Send> = Box::new(writer);
        Ok(Self {
            writer: BufWriter::with_capacity(
                if n_workers > 1 { 1024 * 1024 } else { 256 * 1024 },
                boxed,
            ),
            deflaters,
            batch_in: Vec::with_capacity(batch_cap),
            batch_out: vec![0u8; batch_blocks * BGZF_MAX_COMPRESSED_SIZE],
            batch_cap,
            finished: false,
        })
    }

    /// Fast-path helper to append a length-prefixed raw BAM record directly into the BGZF batch buffer.
    #[inline]
    pub fn write_bam_record(&mut self, raw_rec: &[u8]) -> io::Result<()> {
        let need = 4 + raw_rec.len();
        if self.batch_in.len() + need <= self.batch_cap {
            self.batch_in
                .extend_from_slice(&(raw_rec.len() as u32).to_le_bytes());
            self.batch_in.extend_from_slice(raw_rec);
            if self.batch_in.len() == self.batch_cap {
                self.flush_batch()?;
            }
            return Ok(());
        }
        self.write_all(&(raw_rec.len() as u32).to_le_bytes())?;
        self.write_all(raw_rec)
    }

    /// Compresses all buffered 65,280-byte BGZF chunks in `batch_in` in parallel and writes them in exact order.
    fn flush_batch(&mut self) -> io::Result<()> {
        if self.batch_in.is_empty() {
            return Ok(());
        }
        let total_in = self.batch_in.len();
        let n_chunks = (total_in + BGZF_MAX_BLOCK_SIZE - 1) / BGZF_MAX_BLOCK_SIZE;
        let n_workers = self.deflaters.len();

        if n_workers <= 1 || n_chunks <= 1 {
            let def = &mut self.deflaters[0];
            for i in 0..n_chunks {
                let s = i * BGZF_MAX_BLOCK_SIZE;
                let e = (s + BGZF_MAX_BLOCK_SIZE).min(total_in);
                let out_len = def.deflate_bgzf_block_into(
                    &self.batch_in[s..e],
                    &mut self.batch_out[..BGZF_MAX_COMPRESSED_SIZE],
                )?;
                self.writer.write_all(&self.batch_out[..out_len])?;
            }
            self.batch_in.clear();
            return Ok(());
        }

        let active = n_workers.min(n_chunks);
        let in_slice = self.batch_in.as_slice();
        let mut comp_lens = vec![0usize; n_chunks];
        let mut errors: Vec<io::Result<()>> = (0..active).map(|_| Ok(())).collect();

        let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(active);
        let mut c_start = 0usize;
        for t in 0..active {
            let rem_c = n_chunks - c_start;
            let rem_w = active - t;
            let take = (rem_c + rem_w - 1) / rem_w;
            ranges.push((c_start, c_start + take));
            c_start += take;
        }

        let mut out_rest = &mut self.batch_out[..n_chunks * BGZF_MAX_COMPRESSED_SIZE];
        let mut len_rest = comp_lens.as_mut_slice();
        let mut def_iter = self.deflaters.iter_mut();
        let mut err_iter = errors.iter_mut();

        thread::scope(|s| {
            let (c0_s, c0_e) = ranges[0];
            let (out0, tail_out) = out_rest.split_at_mut((c0_e - c0_s) * BGZF_MAX_COMPRESSED_SIZE);
            out_rest = tail_out;
            let (len0, tail_len) = len_rest.split_at_mut(c0_e - c0_s);
            len_rest = tail_len;
            let def0 = def_iter.next().unwrap();
            let err0 = err_iter.next().unwrap();

            for &(cs, ce) in &ranges[1..] {
                let count = ce - cs;
                let (slice_out, tail_out) = out_rest.split_at_mut(count * BGZF_MAX_COMPRESSED_SIZE);
                out_rest = tail_out;
                let (slice_len, tail_len) = len_rest.split_at_mut(count);
                len_rest = tail_len;
                let def = def_iter.next().unwrap();
                let err_slot = err_iter.next().unwrap();
                s.spawn(move || {
                    for local_i in 0..count {
                        let gi = cs + local_i;
                        let in_s = gi * BGZF_MAX_BLOCK_SIZE;
                        let in_e = (in_s + BGZF_MAX_BLOCK_SIZE).min(total_in);
                        let out_off = local_i * BGZF_MAX_COMPRESSED_SIZE;
                        match def.deflate_bgzf_block_into(
                            &in_slice[in_s..in_e],
                            &mut slice_out[out_off..out_off + BGZF_MAX_COMPRESSED_SIZE],
                        ) {
                            Ok(n) => slice_len[local_i] = n,
                            Err(e) => {
                                *err_slot = Err(e);
                                return;
                            }
                        }
                    }
                });
            }

            for local_i in 0..(c0_e - c0_s) {
                let gi = c0_s + local_i;
                let in_s = gi * BGZF_MAX_BLOCK_SIZE;
                let in_e = (in_s + BGZF_MAX_BLOCK_SIZE).min(total_in);
                let out_off = local_i * BGZF_MAX_COMPRESSED_SIZE;
                match def0.deflate_bgzf_block_into(
                    &in_slice[in_s..in_e],
                    &mut out0[out_off..out_off + BGZF_MAX_COMPRESSED_SIZE],
                ) {
                    Ok(n) => len0[local_i] = n,
                    Err(e) => {
                        *err0 = Err(e);
                        break;
                    }
                }
            }
        });

        for e in errors {
            e?;
        }

        for (i, &clen) in comp_lens.iter().enumerate() {
            let off = i * BGZF_MAX_COMPRESSED_SIZE;
            self.writer.write_all(&self.batch_out[off..off + clen])?;
        }
        self.batch_in.clear();
        Ok(())
    }

    /// Flushes all buffered data, appends the 28-byte BGZF EOF block, and flushes the sink.
    pub fn finish(mut self) -> io::Result<()> {
        self.finish_inner()
    }

    fn finish_inner(&mut self) -> io::Result<()> {
        if self.finished {
            return Ok(());
        }
        self.finished = true;
        self.flush_batch()?;
        self.writer.write_all(&BGZF_EOF_BLOCK)?;
        self.writer.flush()
    }
}

impl Write for BgzfWriter {
    #[inline]
    fn write(&mut self, mut data: &[u8]) -> io::Result<usize> {
        let total = data.len();
        while !data.is_empty() {
            let space = self.batch_cap - self.batch_in.len();
            let n = space.min(data.len());
            self.batch_in.extend_from_slice(&data[..n]);
            data = &data[n..];
            if self.batch_in.len() == self.batch_cap {
                self.flush_batch()?;
            }
        }
        Ok(total)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_batch()?;
        self.writer.flush()
    }
}

impl Drop for BgzfWriter {
    fn drop(&mut self) {
        let _ = self.finish_inner();
    }
}
