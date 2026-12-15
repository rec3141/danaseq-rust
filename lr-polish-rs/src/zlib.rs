use std::collections::BTreeMap;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void, CString};
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::path::Path;
use std::ptr;
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread::{self, JoinHandle};

const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_FINISH: c_int = 4;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;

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

impl Default for ZStream {
    fn default() -> Self {
        Self {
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
        }
    }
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
    fn crc32(crc: c_ulong, buf: *const u8, len: c_uint) -> c_ulong;

    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

/// Reusable raw-DEFLATE inflater backed by system libz (`windowBits = -15`).
pub struct RawInflater {
    strm: Box<ZStream>,
}

impl RawInflater {
    pub fn new() -> io::Result<Self> {
        let mut strm = Box::new(ZStream::default());
        let rc = unsafe {
            inflateInit2_(
                &mut *strm,
                -15,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2_ failed with code {}", rc),
            ));
        }
        Ok(Self { strm })
    }

    /// Inflates a raw DEFLATE slice into `dst`, validating that the output matches `expected_len`.
    pub fn inflate_raw(
        &mut self,
        src: &[u8],
        expected_len: usize,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let rc = unsafe { inflateReset(&mut *self.strm) };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateReset failed with code {}", rc),
            ));
        }

        let start_len = dst.len();
        let alloc_len = expected_len.max(64);
        dst.resize(start_len + alloc_len, 0);

        self.strm.next_in = src.as_ptr();
        self.strm.avail_in = src.len() as c_uint;
        let mut written = 0usize;

        loop {
            if written == dst.len() - start_len {
                dst.resize(dst.len() + 65536, 0);
            }
            self.strm.next_out = unsafe { dst.as_mut_ptr().add(start_len + written) };
            let space = dst.len() - start_len - written;
            self.strm.avail_out = space as c_uint;

            let rc = unsafe { inflate(&mut *self.strm, Z_FINISH) };
            written = self.strm.total_out as usize;
            if rc == Z_STREAM_END {
                break;
            }
            if (rc == Z_OK || rc == -5) && self.strm.avail_out == 0 {
                continue;
            }
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("zlib raw inflate failed with code {}", rc),
            ));
        }

        dst.truncate(start_len + written);
        if written != expected_len {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF inflated size mismatch: expected {}, got {}",
                    expected_len, written
                ),
            ));
        }
        Ok(())
    }

    /// Inflates a BGZF block into `dst` and verifies its uncompressed length and CRC32 checksum.
    fn inflate_bgzf_block(&mut self, blk: &RawBgzfBlock, dst: &mut Vec<u8>) -> io::Result<()> {
        let start_len = dst.len();
        self.inflate_raw(&blk.cdata, blk.isize_val, dst)?;
        let inflated = &dst[start_len..];
        let actual_crc = if inflated.is_empty() {
            0u32
        } else {
            unsafe { crc32(0, inflated.as_ptr(), inflated.len() as c_uint) as u32 }
        };
        if actual_crc != blk.expected_crc32 {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF CRC32 mismatch: expected 0x{:08x}, got 0x{:08x}",
                    blk.expected_crc32, actual_crc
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

/// Compresses bytes into a valid BGZF stream with an EOF marker block.
pub fn compress_bgzf(data: &[u8]) -> io::Result<Vec<u8>> {
    const MAX_BLOCK: usize = 65280;
    let mut out = Vec::new();
    let mut offset = 0usize;
    while offset < data.len() {
        let end = (offset + MAX_BLOCK).min(data.len());
        write_bgzf_block(&data[offset..end], &mut out)?;
        offset = end;
    }
    write_bgzf_block(&[], &mut out)?;
    Ok(out)
}

fn write_bgzf_block(chunk: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let mut strm = ZStream::default();
    let rc = unsafe {
        deflateInit2_(
            &mut strm,
            6,
            Z_DEFLATED,
            -15,
            8,
            Z_DEFAULT_STRATEGY,
            zlibVersion(),
            std::mem::size_of::<ZStream>() as c_int,
        )
    };
    if rc != Z_OK {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflateInit2_ failed with code {}", rc),
        ));
    }

    let mut cdata = vec![0u8; chunk.len() + 128];
    strm.next_in = chunk.as_ptr();
    strm.avail_in = chunk.len() as c_uint;
    strm.next_out = cdata.as_mut_ptr();
    strm.avail_out = cdata.len() as c_uint;

    let rc = unsafe { deflate(&mut strm, Z_FINISH) };
    let clen = strm.total_out as usize;
    unsafe { deflateEnd(&mut strm) };
    if rc != Z_STREAM_END {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflate failed with code {}", rc),
        ));
    }

    let total_size = 18 + clen + 8;
    let bsize = (total_size - 1) as u16;
    let crc = unsafe { crc32(0, chunk.as_ptr(), chunk.len() as c_uint) } as u32;
    let isize_val = chunk.len() as u32;

    out.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, // ID1, ID2, CM, FLG=FEXTRA
        0, 0, 0, 0, // MTIME
        0, 255, // XFL, OS
        6, 0, // XLEN = 6
        b'B', b'C', 2, 0, // SI1, SI2, SLEN = 2
    ]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&cdata[..clen]);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&isize_val.to_le_bytes());
    Ok(())
}

/// A raw compressed BGZF block ready for raw-DEFLATE inflation and checksum verification.
struct RawBgzfBlock {
    cdata: Vec<u8>,
    expected_crc32: u32,
    isize_val: usize,
    block_len: u64,
}

fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<bool> {
    let mut filled = 0usize;
    while filled < buf.len() {
        let n = r.read(&mut buf[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(false);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF stream",
            ));
        }
        filled += n;
    }
    Ok(true)
}

fn read_next_bgzf_block<R: Read>(reader: &mut R) -> io::Result<Option<RawBgzfBlock>> {
    let mut hdr = [0u8; 12];
    if !read_exact_or_eof(reader, &mut hdr)? {
        return Ok(None);
    }

    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a valid BGZF/gzip block header",
        ));
    }
    let flg = hdr[3];
    if (flg & 0x04) == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "gzip stream lacks BGZF FEXTRA flag",
        ));
    }

    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let mut extra = vec![0u8; xlen];
    reader.read_exact(&mut extra)?;

    let mut bsize_opt: Option<usize> = None;
    let mut pos = 0usize;
    while pos + 4 <= xlen {
        let si1 = extra[pos];
        let si2 = extra[pos + 1];
        let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > xlen {
            break;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            bsize_opt = Some(u16::from_le_bytes([extra[pos], extra[pos + 1]]) as usize);
        }
        pos += slen;
    }

    let bsize = bsize_opt.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "BGZF BC subfield missing")
    })?;
    let total_block_len = bsize + 1;
    let already_read = 12 + xlen;
    if total_block_len < already_read + 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF block length shorter than header + trailer",
        ));
    }

    let remaining = total_block_len - already_read;
    let mut body = vec![0u8; remaining];
    reader.read_exact(&mut body)?;

    let mut payload_start = 0usize;
    if (flg & 0x08) != 0 {
        while payload_start < body.len().saturating_sub(8) && body[payload_start] != 0 {
            payload_start += 1;
        }
        payload_start += 1;
    }
    if (flg & 0x10) != 0 {
        while payload_start < body.len().saturating_sub(8) && body[payload_start] != 0 {
            payload_start += 1;
        }
        payload_start += 1;
    }
    if (flg & 0x02) != 0 {
        payload_start += 2;
    }
    let payload_end = body.len() - 8;
    if payload_start > payload_end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "malformed BGZF optional headers",
        ));
    }

    let expected_crc32 = u32::from_le_bytes([
        body[payload_end],
        body[payload_end + 1],
        body[payload_end + 2],
        body[payload_end + 3],
    ]);
    let isize_val = u32::from_le_bytes([
        body[body.len() - 4],
        body[body.len() - 3],
        body[body.len() - 2],
        body[body.len() - 1],
    ]) as usize;

    let cdata = body[payload_start..payload_end].to_vec();
    Ok(Some(RawBgzfBlock {
        cdata,
        expected_crc32,
        isize_val,
        block_len: total_block_len as u64,
    }))
}

/// Single-threaded BGZF reader supporting direct virtual-offset seeking.
pub struct SingleBgzfReader {
    file: BufReader<File>,
    inflater: RawInflater,
    buf: Vec<u8>,
    pos: usize,
    block_coffset: u64,
    next_coffset: u64,
    eof: bool,
}

impl SingleBgzfReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        Ok(Self {
            file: BufReader::with_capacity(256 * 1024, file),
            inflater: RawInflater::new()?,
            buf: Vec::with_capacity(65536),
            pos: 0,
            block_coffset: 0,
            next_coffset: 0,
            eof: false,
        })
    }

    /// Returns the BGZF virtual offset of the next unread byte.
    pub fn current_voffset(&self) -> u64 {
        if self.pos < self.buf.len() {
            (self.block_coffset << 16) | (self.pos as u64)
        } else {
            self.next_coffset << 16
        }
    }

    /// Seeks to a BGZF virtual file offset (`(coffset << 16) | uoffset`).
    pub fn seek_virtual(&mut self, voffset: u64) -> io::Result<()> {
        let coffset = voffset >> 16;
        let uoffset = (voffset & 0xFFFF) as usize;
        self.file.seek(SeekFrom::Start(coffset))?;
        self.block_coffset = coffset;
        self.next_coffset = coffset;
        self.buf.clear();
        self.pos = 0;
        self.eof = false;
        self.fill_next_block()?;
        if self.eof {
            if uoffset != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF virtual offset points past end of stream",
                ));
            }
            return Ok(());
        }
        if uoffset > self.buf.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BGZF virtual offset exceeds inflated block length",
            ));
        }
        self.pos = uoffset;
        Ok(())
    }

    fn fill_next_block(&mut self) -> io::Result<()> {
        loop {
            self.buf.clear();
            self.pos = 0;
            let start_coff = self.next_coffset;
            match read_next_bgzf_block(&mut self.file)? {
                None => {
                    self.block_coffset = start_coff;
                    self.eof = true;
                    return Ok(());
                }
                Some(blk) => {
                    self.block_coffset = start_coff;
                    self.next_coffset = start_coff.saturating_add(blk.block_len);
                    self.inflater.inflate_bgzf_block(&blk, &mut self.buf)?;
                    if !self.buf.is_empty() {
                        return Ok(());
                    }
                }
            }
        }
    }
}

impl Read for SingleBgzfReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.buf.len() {
            if self.eof {
                return Ok(0);
            }
            self.fill_next_block()?;
            if self.eof {
                return Ok(0);
            }
        }
        let avail = self.buf.len() - self.pos;
        let n = avail.min(out.len());
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Multi-threaded ordered BGZF stream reader that inflates blocks in parallel.
pub struct ParallelBgzfReader {
    rx: Receiver<io::Result<(u64, Vec<u8>)>>,
    reorder: BTreeMap<u64, Vec<u8>>,
    next_seq: u64,
    cur: Vec<u8>,
    pos: usize,
    eof: bool,
    handles: Vec<JoinHandle<()>>,
}

impl ParallelBgzfReader {
    pub fn open(path: &Path, num_workers: usize) -> io::Result<Self> {
        let workers = num_workers.max(1);
        let file = File::open(path)?;
        let mut reader = BufReader::with_capacity(512 * 1024, file);

        let (out_tx, out_rx) = mpsc::sync_channel::<io::Result<(u64, Vec<u8>)>>(workers * 8);
        let mut worker_txs: Vec<SyncSender<(u64, RawBgzfBlock)>> = Vec::with_capacity(workers);
        let mut handles = Vec::with_capacity(workers + 1);

        for _ in 0..workers {
            let (tx, rx) = mpsc::sync_channel::<(u64, RawBgzfBlock)>(8);
            worker_txs.push(tx);
            let otx = out_tx.clone();
            handles.push(thread::spawn(move || {
                let mut inflater = match RawInflater::new() {
                    Ok(i) => i,
                    Err(e) => {
                        let _ = otx.send(Err(e));
                        return;
                    }
                };
                for (seq, blk) in rx {
                    let mut buf = Vec::with_capacity(blk.isize_val);
                    if let Err(e) = inflater.inflate_bgzf_block(&blk, &mut buf) {
                        let _ = otx.send(Err(e));
                        return;
                    }
                    if otx.send(Ok((seq, buf))).is_err() {
                        return;
                    }
                }
            }));
        }

        let err_tx = out_tx;
        handles.push(thread::spawn(move || {
            let mut seq = 0u64;
            loop {
                match read_next_bgzf_block(&mut reader) {
                    Ok(Some(blk)) => {
                        let target = (seq as usize) % worker_txs.len();
                        if worker_txs[target].send((seq, blk)).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                    Ok(None) => break,
                    Err(e) => {
                        let _ = err_tx.send(Err(e));
                        break;
                    }
                }
            }
        }));

        Ok(Self {
            rx: out_rx,
            reorder: BTreeMap::new(),
            next_seq: 0,
            cur: Vec::new(),
            pos: 0,
            eof: false,
            handles,
        })
    }

    fn refill(&mut self) -> io::Result<()> {
        loop {
            if let Some(chunk) = self.reorder.remove(&self.next_seq) {
                self.next_seq += 1;
                if chunk.is_empty() {
                    continue;
                }
                self.cur = chunk;
                self.pos = 0;
                return Ok(());
            }
            match self.rx.recv() {
                Ok(Ok((seq, chunk))) => {
                    if seq == self.next_seq {
                        self.next_seq += 1;
                        if chunk.is_empty() {
                            continue;
                        }
                        self.cur = chunk;
                        self.pos = 0;
                        return Ok(());
                    } else {
                        self.reorder.insert(seq, chunk);
                    }
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => {
                    self.eof = true;
                    return Ok(());
                }
            }
        }
    }
}

impl Read for ParallelBgzfReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.cur.len() {
            if self.eof {
                return Ok(0);
            }
            self.refill()?;
            if self.eof {
                return Ok(0);
            }
        }
        let avail = self.cur.len() - self.pos;
        let n = avail.min(out.len());
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

impl Drop for ParallelBgzfReader {
    fn drop(&mut self) {
        // Replace receiver with a closed one so sender threads exit promptly on early stop.
        let (_tx, rx) = mpsc::sync_channel(1);
        let old_rx = std::mem::replace(&mut self.rx, rx);
        drop(old_rx);
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

/// Transparent gzip/plain reader via zlib `gzopen` for FASTA(.gz) inputs.
pub struct GzFileReader {
    handle: *mut c_void,
}

impl GzFileReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let s = path.to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF8 path for gzopen")
        })?;
        let c_path = CString::new(s).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in file path")
        })?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("failed to open file: {}", path.display()),
            ));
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
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "gzread failed while reading file".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            return Err(io::Error::new(io::ErrorKind::InvalidData, msg));
        }
        if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { std::ffi::CStr::from_ptr(ptr) }
                        .to_string_lossy()
                        .into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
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

/// Checks whether a file starts with the two-byte gzip magic header.
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

/// Opens a BAM file as a streaming reader, using parallel BGZF inflation when `threads > 1`.
pub fn open_bam_stream(path: &Path, threads: usize) -> io::Result<Box<dyn Read>> {
    if is_gzip_file(path)? {
        if threads > 1 {
            match ParallelBgzfReader::open(path, threads) {
                Ok(r) => return Ok(Box::new(r)),
                Err(_) => return Ok(Box::new(GzFileReader::open(path)?)),
            }
        }
        match SingleBgzfReader::open(path) {
            Ok(r) => Ok(Box::new(r)),
            Err(_) => Ok(Box::new(GzFileReader::open(path)?)),
        }
    } else {
        Ok(Box::new(BufReader::with_capacity(
            256 * 1024,
            File::open(path)?,
        )))
    }
}
