use std::ffi::{c_char, c_int, c_uint, c_void, CString};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

const GZ_BUF_BYTES: u32 = 256 * 1024;
const IO_BUF_BYTES: usize = 256 * 1024;

pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &str) -> io::Result<Self> {
        let c_path = CString::new(path)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL byte in path"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("Failed to open gzip file for reading: {path}"),
            ));
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_BYTES);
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
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "zlib gzread error while decompressing input".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            Err(io::Error::new(io::ErrorKind::Other, msg))
        } else if n == 0 {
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

pub struct GzWriter {
    handle: *mut c_void,
}

impl GzWriter {
    pub fn create(path: &str, level: u32) -> io::Result<Self> {
        let c_path = CString::new(path)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL byte in path"))?;
        let mode = format!("wb{}", level.clamp(1, 9));
        let c_mode = CString::new(mode).unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("Failed to open gzip file for writing: {path}"),
            ));
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_BYTES);
        }
        Ok(Self { handle })
    }

    pub fn close(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let rc = unsafe { gzclose(self.handle) };
            self.handle = std::ptr::null_mut();
            if rc != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("zlib gzclose failed with code {rc}"),
                ));
            }
        }
        Ok(())
    }
}

impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, max_len) };
        if n <= 0 {
            Err(io::Error::new(
                io::ErrorKind::Other,
                "zlib gzwrite error while compressing output",
            ))
        } else {
            Ok(n as usize)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for GzWriter {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

fn is_gzip_file(path: &str) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

pub fn open_buf_reader(path: &str) -> io::Result<Box<dyn BufRead>> {
    if is_gzip_file(path)? {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_BYTES,
            GzReader::open(path)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_BYTES,
            File::open(path)?,
        )))
    }
}

pub enum OutputWriter {
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzWriter>),
}

impl OutputWriter {
    pub fn create(path: &str, overwrite: bool, level: u32) -> io::Result<Self> {
        if !overwrite && Path::new(path).exists() {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("Output file exists and ow=f: {path}"),
            ));
        }
        if let Some(parent) = Path::new(path).parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        if path.ends_with(".gz") {
            Ok(OutputWriter::Gzip(BufWriter::with_capacity(
                IO_BUF_BYTES,
                GzWriter::create(path, level)?,
            )))
        } else {
            Ok(OutputWriter::Plain(BufWriter::with_capacity(
                IO_BUF_BYTES,
                File::create(path)?,
            )))
        }
    }

    pub fn write_fastq(&mut self, rec: &FastqRecord) -> io::Result<()> {
        self.write_all(b"@")?;
        self.write_all(&rec.header)?;
        self.write_all(b"\n")?;
        self.write_all(&rec.seq)?;
        self.write_all(b"\n+\n")?;
        if rec.qual.len() == rec.seq.len() {
            self.write_all(&rec.qual)?;
        } else {
            for _ in 0..rec.seq.len() {
                self.write_all(b"I")?;
            }
        }
        self.write_all(b"\n")
    }

    pub fn finish(self) -> io::Result<()> {
        match self {
            OutputWriter::Plain(mut w) => w.flush(),
            OutputWriter::Gzip(w) => {
                let gz = w.into_inner().map_err(|e| e.into_error())?;
                gz.close()
            }
        }
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OutputWriter::Plain(w) => w.write(buf),
            OutputWriter::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutputWriter::Plain(w) => w.flush(),
            OutputWriter::Gzip(w) => w.flush(),
        }
    }
}

#[derive(Debug, Clone)]
pub struct FastqRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

#[derive(Debug, Clone)]
pub enum ReadUnit {
    Single(FastqRecord),
    Pair(FastqRecord, FastqRecord),
}

#[inline]
fn trim_line_end(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

pub struct SeqReader {
    reader: Box<dyn BufRead>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
}

impl SeqReader {
    pub fn open(path: &str) -> io::Result<Self> {
        Ok(Self {
            reader: open_buf_reader(path)?,
            line_buf: Vec::with_capacity(512),
            pending_header: None,
        })
    }

    pub fn next_record(&mut self) -> io::Result<Option<FastqRecord>> {
        // Consume any buffered header from a multi-line FASTA record
        let first_line = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(None);
                }
                trim_line_end(&mut self.line_buf);
                if !self.line_buf.is_empty() {
                    break std::mem::take(&mut self.line_buf);
                }
            }
        };

        match first_line[0] {
            b'@' => {
                let header = first_line[1..].to_vec();
                let mut seq = Vec::with_capacity(256);
                let n1 = self.reader.read_until(b'\n', &mut seq)?;
                if n1 == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing sequence line)",
                    ));
                }
                trim_line_end(&mut seq);

                self.line_buf.clear();
                let n2 = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n2 == 0 || !self.line_buf.starts_with(b"+") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "Malformed FASTQ record (missing '+' separator line)",
                    ));
                }

                let mut qual = Vec::with_capacity(seq.len());
                let n3 = self.reader.read_until(b'\n', &mut qual)?;
                if n3 == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "Truncated FASTQ record (missing quality line)",
                    ));
                }
                trim_line_end(&mut qual);
                if qual.len() != seq.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ sequence/quality length mismatch ({} vs {})",
                            seq.len(),
                            qual.len()
                        ),
                    ));
                }

                Ok(Some(FastqRecord { header, seq, qual }))
            }
            b'>' => {
                let header = first_line[1..].to_vec();
                let mut seq = Vec::with_capacity(256);
                loop {
                    self.line_buf.clear();
                    let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                    if n == 0 {
                        break;
                    }
                    trim_line_end(&mut self.line_buf);
                    if self.line_buf.is_empty() {
                        continue;
                    }
                    if self.line_buf[0] == b'>' {
                        self.pending_header = Some(std::mem::take(&mut self.line_buf));
                        break;
                    }
                    seq.extend_from_slice(&self.line_buf);
                }
                let qual = vec![b'I'; seq.len()];
                Ok(Some(FastqRecord { header, seq, qual }))
            }
            other => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Expected FASTQ '@' or FASTA '>' record start, found byte 0x{other:02x}"
                ),
            )),
        }
    }
}

/// Extract the read pair base identifier before whitespace and trailing /1 or /2 mate suffix.
fn pair_base_id(header: &[u8]) -> &[u8] {
    let token_end = header
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(header.len());
    let tok = &header[..token_end];
    if tok.len() >= 2 && tok[tok.len() - 2] == b'/' && matches!(tok[tok.len() - 1], b'1' | b'2') {
        &tok[..tok.len() - 2]
    } else {
        tok
    }
}

pub fn headers_look_paired(h1: &[u8], h2: &[u8]) -> bool {
    let b1 = pair_base_id(h1);
    let b2 = pair_base_id(h2);
    !b1.is_empty() && b1 == b2
}

pub enum ReadStream {
    Separate {
        files1: Vec<String>,
        files2: Vec<String>,
        file_idx: usize,
        r1: Option<SeqReader>,
        r2: Option<SeqReader>,
    },
    SingleOrInterleaved {
        files: Vec<String>,
        file_idx: usize,
        reader: Option<SeqReader>,
        interleaved: Option<bool>,
        peeked: Option<FastqRecord>,
    },
}

impl ReadStream {
    pub fn open(
        in1: &[String],
        in2: &[String],
        interleaved: Option<bool>,
    ) -> io::Result<Self> {
        if !in2.is_empty() {
            Ok(ReadStream::Separate {
                files1: in1.to_vec(),
                files2: in2.to_vec(),
                file_idx: 0,
                r1: None,
                r2: None,
            })
        } else {
            Ok(ReadStream::SingleOrInterleaved {
                files: in1.to_vec(),
                file_idx: 0,
                reader: None,
                interleaved,
                peeked: None,
            })
        }
    }

    pub fn next_unit(&mut self) -> io::Result<Option<ReadUnit>> {
        match self {
            ReadStream::Separate {
                files1,
                files2,
                file_idx,
                r1,
                r2,
            } => loop {
                if r1.is_none() {
                    if *file_idx >= files1.len() {
                        return Ok(None);
                    }
                    *r1 = Some(SeqReader::open(&files1[*file_idx])?);
                    *r2 = Some(SeqReader::open(&files2[*file_idx])?);
                }
                let rec1 = r1.as_mut().unwrap().next_record()?;
                let rec2 = r2.as_mut().unwrap().next_record()?;
                match (rec1, rec2) {
                    (Some(a), Some(b)) => return Ok(Some(ReadUnit::Pair(a, b))),
                    (None, None) => {
                        *r1 = None;
                        *r2 = None;
                        *file_idx += 1;
                    }
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "Paired-end sync error: record count mismatch between '{}' and '{}'",
                                files1[*file_idx], files2[*file_idx]
                            ),
                        ));
                    }
                }
            },
            ReadStream::SingleOrInterleaved {
                files,
                file_idx,
                reader,
                interleaved,
                peeked,
            } => loop {
                if reader.is_none() {
                    if *file_idx >= files.len() {
                        return Ok(None);
                    }
                    *reader = Some(SeqReader::open(&files[*file_idx])?);
                }

                let first = if let Some(p) = peeked.take() {
                    Some(p)
                } else {
                    reader.as_mut().unwrap().next_record()?
                };

                let Some(rec1) = first else {
                    *reader = None;
                    *file_idx += 1;
                    continue;
                };

                let is_interleaved = match *interleaved {
                    Some(b) => b,
                    None => {
                        let second = reader.as_mut().unwrap().next_record()?;
                        match second {
                            Some(rec2) => {
                                let paired = headers_look_paired(&rec1.header, &rec2.header);
                                *interleaved = Some(paired);
                                if paired {
                                    return Ok(Some(ReadUnit::Pair(rec1, rec2)));
                                } else {
                                    *peeked = Some(rec2);
                                    return Ok(Some(ReadUnit::Single(rec1)));
                                }
                            }
                            None => {
                                *interleaved = Some(false);
                                return Ok(Some(ReadUnit::Single(rec1)));
                            }
                        }
                    }
                };

                if is_interleaved {
                    let rec2 = reader.as_mut().unwrap().next_record()?;
                    match rec2 {
                        Some(r2) => return Ok(Some(ReadUnit::Pair(rec1, r2))),
                        None => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!(
                                    "Interleaved paired-end sync error: odd record count in '{}'",
                                    files[*file_idx]
                                ),
                            ));
                        }
                    }
                } else {
                    return Ok(Some(ReadUnit::Single(rec1)));
                }
            },
        }
    }

    pub fn read_batch(&mut self, max_units: usize) -> io::Result<Vec<ReadUnit>> {
        let mut batch = Vec::with_capacity(max_units);
        for _ in 0..max_units {
            match self.next_unit()? {
                Some(u) => batch.push(u),
                None => break,
            }
        }
        Ok(batch)
    }
}

pub struct PairedOutput {
    out1: OutputWriter,
    out2: Option<OutputWriter>,
}

impl PairedOutput {
    pub fn create(
        out1: &str,
        out2: Option<&str>,
        overwrite: bool,
        level: u32,
    ) -> io::Result<Self> {
        let w1 = OutputWriter::create(out1, overwrite, level)?;
        let w2 = match out2 {
            Some(p2) => Some(OutputWriter::create(p2, overwrite, level)?),
            None => None,
        };
        Ok(Self { out1: w1, out2: w2 })
    }

    pub fn write_unit(&mut self, unit: &ReadUnit) -> io::Result<()> {
        match unit {
            ReadUnit::Single(r) => self.out1.write_fastq(r),
            ReadUnit::Pair(r1, r2) => {
                self.out1.write_fastq(r1)?;
                match &mut self.out2 {
                    Some(w2) => w2.write_fastq(r2),
                    None => self.out1.write_fastq(r2),
                }
            }
        }
    }

    pub fn finish(self) -> io::Result<()> {
        self.out1.finish()?;
        if let Some(w2) = self.out2 {
            w2.finish()?;
        }
        Ok(())
    }
}
