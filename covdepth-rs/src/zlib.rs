use std::collections::BTreeMap;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void, CStr, CString};
use std::fs::File;
use std::io::{self, BufReader, Read};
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

    /// Inflates a raw DEFLATE slice into `dst`, verifying both uncompressed size and CRC32.
    pub fn inflate_raw(
        &mut self,
        src: &[u8],
        expected_len: usize,
        expected_crc: u32,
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
            if rc == Z_OK || rc == -5 {
                // Z_BUF_ERROR (-5) with remaining input indicates the output buffer needs to grow.
                if self.strm.avail_out == 0 {
                    continue;
                }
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
        let actual_crc = if written == 0 {
            0u32
        } else {
            unsafe { crc32(0, dst[start_len..].as_ptr(), written as c_uint) as u32 }
        };
        if actual_crc != expected_crc {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF CRC32 mismatch: expected {:#010x}, got {:#010x}",
                    expected_crc, actual_crc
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

/// Compresses bytes into a valid BGZF stream (one or more <= 65280-byte blocks plus EOF marker).
pub fn compress_bgzf(data: &[u8]) -> io::Result<Vec<u8>> {
    const MAX_BLOCK: usize = 65280;
    let mut out = Vec::new();
    let mut offset = 0usize;
    while offset < data.len() {
        let end = (offset + MAX_BLOCK).min(data.len());
        write_bgzf_block(&data[offset..end], &mut out)?;
        offset = end;
    }
    // Standard 28-byte BGZF EOF marker.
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

    // RFC 1952 + BGZF extra subfield BC.
    out.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, // ID1, ID2, CM, FLG=FEXTRA
        0, 0, 0, 0, // MTIME
        0, 255, // XFL, OS
        6, 0, // XLEN = 6
        b'B', b'C', 2, 0, // SI1, SI2, SLEN=2
    ]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&cdata[..clen]);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&isize_val.to_le_bytes());
    Ok(())
}

/// A raw compressed BGZF block ready for raw-DEFLATE inflation.
struct RawBgzfBlock {
    cdata: Vec<u8>,
    crc32_val: u32,
    isize_val: usize,
}

/// Reads the next BGZF block from `reader`. Returns `Ok(None)` at clean EOF.
fn read_next_bgzf_block<R: Read>(reader: &mut R) -> io::Result<Option<RawBgzfBlock>> {
    let mut hdr = [0u8; 12];
    match read_exact_or_eof(reader, &mut hdr)? {
        false => return Ok(None),
        true => {}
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

    // Skip optional RFC 1952 header fields if present before DEFLATE payload.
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
            "corrupt BGZF optional headers",
        ));
    }

    let crc32_val = u32::from_le_bytes([
        body[payload_end],
        body[payload_end + 1],
        body[payload_end + 2],
        body[payload_end + 3],
    ]);
    let isize_val = u32::from_le_bytes([
        body[payload_end + 4],
        body[payload_end + 5],
        body[payload_end + 6],
        body[payload_end + 7],
    ]) as usize;

    let cdata = if payload_start == 0 {
        body.truncate(payload_end);
        body
    } else {
        body[payload_start..payload_end].to_vec()
    };

    Ok(Some(RawBgzfBlock {
        cdata,
        crc32_val,
        isize_val,
    }))
}

fn read_exact_or_eof<R: Read>(reader: &mut R, buf: &mut [u8]) -> io::Result<bool> {
    let mut filled = 0usize;
    while filled < buf.len() {
        let n = reader.read(&mut buf[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(false);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF header",
            ));
        }
        filled += n;
    }
    Ok(true)
}

/// Checks whether a file starts with a BGZF header (`\x1f\x8b\x08` + `FEXTRA` + `BC` subfield).
pub fn is_bgzf_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut hdr = [0u8; 18];
    let n = f.read(&mut hdr)?;
    if n < 18 {
        return Ok(false);
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 || (hdr[3] & 0x04) == 0 {
        return Ok(false);
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    if xlen < 6 {
        return Ok(false);
    }
    // Common case: BC is the first subfield.
    if hdr[12] == b'B' && hdr[13] == b'C' && hdr[14] == 2 && hdr[15] == 0 {
        return Ok(true);
    }
    let mut extra = vec![0u8; xlen];
    let mut f2 = File::open(path)?;
    let mut skip = [0u8; 12];
    f2.read_exact(&mut skip)?;
    f2.read_exact(&mut extra)?;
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
            return Ok(true);
        }
        pos += slen;
    }
    Ok(false)
}

/// Checks whether a file starts with gzip magic bytes (`\x1f\x8b`).
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Transparent gzip/plain reader backed by system libz `gzopen` for `.gz` files.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let path_str = path.to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF8 path for gzopen")
        })?;
        let c_path = CString::new(path_str)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL byte in path"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, 262144);
        }
        Ok(Self { handle })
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
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "zlib gzread failed".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            return Err(io::Error::new(io::ErrorKind::InvalidData, msg));
        }
        if n == 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    String::new()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            if errnum != 0 {
                let err_msg = if msg.is_empty() {
                    format!("truncated or corrupt gzip stream (zlib err {})", errnum)
                } else {
                    msg
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, err_msg));
            }
        }
        Ok(n as usize)
    }
}

impl Drop for GzReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = ptr::null_mut();
        }
    }
}

/// Opens a plain or gzipped text/binary file as a buffered `Read` stream.
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn Read>> {
    if is_gzip_file(path)? {
        Ok(Box::new(BufReader::with_capacity(262144, GzReader::open(path)?)))
    } else {
        Ok(Box::new(BufReader::with_capacity(262144, File::open(path)?)))
    }
}

/// Single-threaded streaming BGZF reader.
pub struct BgzfSeqReader<R: Read> {
    inner: R,
    inflater: RawInflater,
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
}

impl<R: Read> BgzfSeqReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        Ok(Self {
            inner,
            inflater: RawInflater::new()?,
            buf: Vec::with_capacity(65536),
            pos: 0,
            eof: false,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        self.buf.clear();
        self.pos = 0;
        loop {
            match read_next_bgzf_block(&mut self.inner)? {
                None => {
                    self.eof = true;
                    return Ok(false);
                }
                Some(block) => {
                    self.inflater.inflate_raw(
                        &block.cdata,
                        block.isize_val,
                        block.crc32_val,
                        &mut self.buf,
                    )?;
                    if !self.buf.is_empty() {
                        return Ok(true);
                    }
                }
            }
        }
    }
}

impl<R: Read> Read for BgzfSeqReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.buf.len() {
            if self.eof || !self.refill()? {
                return Ok(0);
            }
        }
        let avail = self.buf.len() - self.pos;
        let take = avail.min(out.len());
        out[..take].copy_from_slice(&self.buf[self.pos..self.pos + take]);
        self.pos += take;
        Ok(take)
    }
}

/// Multi-threaded pipelined BGZF reader inflating block batches across worker threads.
pub struct BgzfParallelReader {
    out_rx: Option<Receiver<(usize, io::Result<Vec<u8>>)>>,
    pending: BTreeMap<usize, Vec<u8>>,
    next_batch_id: usize,
    cur_buf: Vec<u8>,
    cur_pos: usize,
    eof: bool,
    handles: Vec<JoinHandle<()>>,
}

impl BgzfParallelReader {
    pub fn open(path: &Path, workers: usize) -> io::Result<Self> {
        const BLOCKS_PER_BATCH: usize = 64;
        let num_workers = workers.max(1);
        let file = File::open(path)?;
        let mut reader = BufReader::with_capacity(1 << 20, file);

        let (out_tx, out_rx) = mpsc::sync_channel::<(usize, io::Result<Vec<u8>>)>(num_workers * 2);
        let mut worker_txs: Vec<SyncSender<(usize, Vec<RawBgzfBlock>)>> =
            Vec::with_capacity(num_workers);
        let mut handles = Vec::with_capacity(num_workers + 1);

        for _ in 0..num_workers {
            let (in_tx, in_rx) = mpsc::sync_channel::<(usize, Vec<RawBgzfBlock>)>(2);
            worker_txs.push(in_tx);
            let tx = out_tx.clone();
            handles.push(thread::spawn(move || {
                let mut inflater = match RawInflater::new() {
                    Ok(i) => i,
                    Err(e) => {
                        let _ = tx.send((0, Err(e)));
                        return;
                    }
                };
                while let Ok((batch_id, blocks)) = in_rx.recv() {
                    let total_out: usize = blocks.iter().map(|b| b.isize_val).sum();
                    let mut out = Vec::with_capacity(total_out);
                    let mut err = None;
                    for b in &blocks {
                        if let Err(e) =
                            inflater.inflate_raw(&b.cdata, b.isize_val, b.crc32_val, &mut out)
                        {
                            err = Some(e);
                            break;
                        }
                    }
                    let res = match err {
                        Some(e) => Err(e),
                        None => Ok(out),
                    };
                    if tx.send((batch_id, res)).is_err() {
                        break;
                    }
                }
            }));
        }
        let reader_out_tx = out_tx;

        handles.push(thread::spawn(move || {
            let mut batch_id = 0usize;
            let mut final_err: Option<io::Error> = None;
            loop {
                let mut blocks = Vec::with_capacity(BLOCKS_PER_BATCH);
                for _ in 0..BLOCKS_PER_BATCH {
                    match read_next_bgzf_block(&mut reader) {
                        Ok(Some(b)) => blocks.push(b),
                        Ok(None) => break,
                        Err(e) => {
                            final_err = Some(e);
                            break;
                        }
                    }
                }
                if final_err.is_some() {
                    break;
                }
                if blocks.is_empty() {
                    break;
                }
                let target = batch_id % num_workers;
                if worker_txs[target].send((batch_id, blocks)).is_err() {
                    break;
                }
                batch_id += 1;
            }
            drop(worker_txs);
            if let Some(e) = final_err {
                let _ = reader_out_tx.send((batch_id, Err(e)));
            }
            drop(reader_out_tx);
        }));

        Ok(Self {
            out_rx: Some(out_rx),
            pending: BTreeMap::new(),
            next_batch_id: 0,
            cur_buf: Vec::new(),
            cur_pos: 0,
            eof: false,
            handles,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        self.cur_buf.clear();
        self.cur_pos = 0;

        loop {
            if let Some(buf) = self.pending.remove(&self.next_batch_id) {
                self.next_batch_id += 1;
                if !buf.is_empty() {
                    self.cur_buf = buf;
                    return Ok(true);
                }
                continue;
            }

            let rx = match self.out_rx.as_ref() {
                Some(r) => r,
                None => {
                    self.eof = true;
                    return Ok(false);
                }
            };

            match rx.recv() {
                Ok((id, Ok(buf))) => {
                    if id == self.next_batch_id {
                        self.next_batch_id += 1;
                        if !buf.is_empty() {
                            self.cur_buf = buf;
                            return Ok(true);
                        }
                    } else {
                        self.pending.insert(id, buf);
                    }
                }
                Ok((_, Err(e))) => return Err(e),
                Err(_) => {
                    self.eof = true;
                    return Ok(false);
                }
            }
        }
    }
}

impl Read for BgzfParallelReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.cur_pos >= self.cur_buf.len() {
            if self.eof || !self.refill()? {
                return Ok(0);
            }
        }
        let avail = self.cur_buf.len() - self.cur_pos;
        let take = avail.min(out.len());
        out[..take].copy_from_slice(&self.cur_buf[self.cur_pos..self.cur_pos + take]);
        self.cur_pos += take;
        Ok(take)
    }
}

impl Drop for BgzfParallelReader {
    fn drop(&mut self) {
        // Close output receiver first so blocked workers and reader thread exit cleanly.
        self.out_rx.take();
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

/// Opens a BAM file using parallel BGZF inflation when `threads > 1`, or sequential BGZF / gz fallback.
pub fn open_bam_stream(path: &Path, threads: usize) -> io::Result<Box<dyn Read>> {
    if is_bgzf_file(path)? {
        if threads > 1 {
            Ok(Box::new(BgzfParallelReader::open(path, threads)?))
        } else {
            let f = BufReader::with_capacity(262144, File::open(path)?);
            Ok(Box::new(BgzfSeqReader::new(f)?))
        }
    } else if is_gzip_file(path)? {
        Ok(Box::new(BufReader::with_capacity(262144, GzReader::open(path)?)))
    } else {
        Ok(Box::new(BufReader::with_capacity(262144, File::open(path)?)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn bgzf_roundtrip_multi_block() {
        let mut payload = Vec::with_capacity(200_000);
        for i in 0..200_000usize {
            payload.push(((i * 37 + 13) & 0xff) as u8);
        }
        let compressed = compress_bgzf(&payload).expect("compress_bgzf");
        assert!(compressed.len() < payload.len() + 1024);

        let mut reader = BgzfSeqReader::new(Cursor::new(compressed.clone())).expect("BgzfSeqReader");
        let mut decoded = Vec::new();
        reader.read_to_end(&mut decoded).expect("read_to_end");
        assert_eq!(decoded, payload);

        // Parallel BGZF roundtrip on a temporary file.
        let ts = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!("covdepth_bgzf_{}.bgz", ts));
        std::fs::write(&path, &compressed).unwrap();
        let mut par = BgzfParallelReader::open(&path, 4).expect("BgzfParallelReader");
        let mut decoded_par = Vec::new();
        par.read_to_end(&mut decoded_par).expect("read_to_end par");
        assert_eq!(decoded_par, payload);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn bgzf_parallel_reader_propagates_truncation_error() {
        // Test both a small stream (< 64 blocks) and a multi-batch stream (> 64 blocks).
        for payload_len in [200_000usize, 4_500_000usize] {
            let mut payload = Vec::with_capacity(payload_len);
            for i in 0..payload_len {
                payload.push(((i * 31 + 7) & 0xff) as u8);
            }
            let compressed = compress_bgzf(&payload).expect("compress_bgzf");
            // Truncate inside the final non-empty BGZF block (removing EOF marker + tail bytes).
            let truncated = &compressed[..compressed.len() - 40];

            let ts = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            let path = std::env::temp_dir().join(format!(
                "covdepth_bgzf_trunc_{}_{}.bgz",
                payload_len, ts
            ));
            std::fs::write(&path, truncated).unwrap();

            let mut par = BgzfParallelReader::open(&path, 4).expect("open parallel");
            let mut decoded = Vec::new();
            let res = par.read_to_end(&mut decoded);
            let _ = std::fs::remove_file(&path);
            assert!(
                res.is_err(),
                "truncated BGZF (payload_len={}) must return Err in BgzfParallelReader",
                payload_len
            );
        }
    }

    #[test]
    fn gz_reader_rejects_truncated_gzip_stream() {
        let mut payload = Vec::with_capacity(32_768);
        for i in 0..32_768usize {
            payload.push(b'A' + (i % 4) as u8);
        }
        // A BGZF block is a valid gzip stream; truncating its trailer or body yields a truncated .gz.
        let compressed = compress_bgzf(&payload).expect("compress_bgzf");

        for &cut in &[4usize, compressed.len() / 2] {
            let ts = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            let path = std::env::temp_dir().join(format!("covdepth_gz_trunc_{}_{}.gz", cut, ts));
            std::fs::write(&path, &compressed[..compressed.len() - cut]).unwrap();

            let mut gz = GzReader::open(&path).expect("GzReader::open");
            let mut out = Vec::new();
            let res = gz.read_to_end(&mut out);
            let _ = std::fs::remove_file(&path);
            let err = res.expect_err("truncated gzip stream must return Err");
            assert_eq!(
                err.kind(),
                io::ErrorKind::UnexpectedEof,
                "expected UnexpectedEof for cut={}, got {:?}",
                cut,
                err
            );
        }
    }

    #[test]
    fn bgzf_rejects_corrupt_crc_in_seq_and_parallel_paths() {
        // Build a stored-DEFLATE BGZF block so mutating one payload byte keeps DEFLATE valid
        // while breaking the trailer CRC32.
        let payload = b"synthetic BAM payload bytes for CRC verification";
        let len = payload.len() as u16;
        let nlen = !len;
        let mut cdata = Vec::with_capacity(5 + payload.len());
        cdata.push(0x01); // BFINAL=1, BTYPE=00 (stored)
        cdata.extend_from_slice(&len.to_le_bytes());
        cdata.extend_from_slice(&nlen.to_le_bytes());
        cdata.extend_from_slice(payload);

        let crc = unsafe { crc32(0, payload.as_ptr(), payload.len() as c_uint) } as u32;
        let isize_val = payload.len() as u32;
        let bsize = (18 + cdata.len() + 8 - 1) as u16;

        let mut valid_bgzf = Vec::new();
        valid_bgzf.extend_from_slice(&[
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0,
        ]);
        valid_bgzf.extend_from_slice(&bsize.to_le_bytes());
        let payload_offset = valid_bgzf.len() + 5;
        valid_bgzf.extend_from_slice(&cdata);
        valid_bgzf.extend_from_slice(&crc.to_le_bytes());
        valid_bgzf.extend_from_slice(&isize_val.to_le_bytes());
        write_bgzf_block(&[], &mut valid_bgzf).unwrap();

        let mut corrupt_bgzf = valid_bgzf.clone();
        corrupt_bgzf[payload_offset] ^= 0x04;

        // Control succeeds in both sequential and parallel readers.
        let mut seq_ok = BgzfSeqReader::new(Cursor::new(valid_bgzf.clone())).unwrap();
        let mut out = Vec::new();
        seq_ok.read_to_end(&mut out).unwrap();
        assert_eq!(out, payload);

        let ts = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let ok_path = std::env::temp_dir().join(format!("covdepth_crc_ok_{}.bgz", ts));
        let bad_path = std::env::temp_dir().join(format!("covdepth_crc_bad_{}.bgz", ts));
        std::fs::write(&ok_path, &valid_bgzf).unwrap();
        std::fs::write(&bad_path, &corrupt_bgzf).unwrap();

        let mut par_ok = BgzfParallelReader::open(&ok_path, 4).unwrap();
        let mut out_par = Vec::new();
        par_ok.read_to_end(&mut out_par).unwrap();
        assert_eq!(out_par, payload);

        // Mutated payload must fail in both sequential and parallel readers.
        let mut seq_bad = BgzfSeqReader::new(Cursor::new(corrupt_bgzf)).unwrap();
        let mut out_bad = Vec::new();
        let err_seq = seq_bad
            .read_to_end(&mut out_bad)
            .expect_err("corrupt BGZF CRC must fail in BgzfSeqReader");
        assert_eq!(err_seq.kind(), io::ErrorKind::InvalidData);

        let mut par_bad = BgzfParallelReader::open(&bad_path, 4).unwrap();
        let mut out_par_bad = Vec::new();
        let err_par = par_bad
            .read_to_end(&mut out_par_bad)
            .expect_err("corrupt BGZF CRC must fail in BgzfParallelReader");
        assert_eq!(err_par.kind(), io::ErrorKind::InvalidData);

        let _ = std::fs::remove_file(&ok_path);
        let _ = std::fs::remove_file(&bad_path);
    }
}
