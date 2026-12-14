//! High-throughput zero-allocation streaming FASTQ parser.

use std::io::{self, Read};

const INITIAL_BUF_CAP: usize = 512 * 1024;

/// Borrowed view of a single FASTQ record inside the reader's byte buffer.
#[derive(Clone, Copy, Debug)]
pub struct FastqRef<'a> {
    pub header: &'a [u8],
    pub seq: &'a [u8],
    pub qual: &'a [u8],
}

/// Streaming buffered FASTQ reader that yields borrowed slices per record without per-read allocation.
pub struct FastqReader<R: Read> {
    reader: R,
    buf: Vec<u8>,
    pos: usize,
    filled: usize,
    eof: bool,
}

impl<R: Read> FastqReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            buf: vec![0u8; INITIAL_BUF_CAP],
            pos: 0,
            filled: 0,
            eof: false,
        }
    }

    /// Refill buffer after compacting unread tail bytes to offset 0.
    fn refill(&mut self) -> io::Result<usize> {
        if self.eof {
            return Ok(0);
        }
        let rem = self.filled - self.pos;
        if rem > 0 && self.pos > 0 {
            self.buf.copy_within(self.pos..self.filled, 0);
        }
        self.pos = 0;
        self.filled = rem;

        if self.filled == self.buf.len() {
            self.buf.resize(self.buf.len() * 2, 0);
        }

        let mut total_read = 0usize;
        while self.filled < self.buf.len() {
            match self.reader.read(&mut self.buf[self.filled..]) {
                Ok(0) => {
                    self.eof = true;
                    break;
                }
                Ok(n) => {
                    self.filled += n;
                    total_read += n;
                    // Return once we have a substantial chunk to avoid stalling on pipes.
                    if total_read >= 64 * 1024 {
                        break;
                    }
                }
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        Ok(total_read)
    }

    /// Locate 4 line boundaries starting at `self.pos`.
    /// Returns `Some((h_s, h_e, s_s, s_e, q_s, q_e, next_pos))` if all 4 lines are in buffer.
    #[inline]
    fn try_parse_in_buf(&self) -> Option<(usize, usize, usize, usize, usize, usize, usize)> {
        let data = &self.buf[..self.filled];
        let mut cur = self.pos;

        // Skip leading blank lines if any.
        while cur < self.filled && (data[cur] == b'\n' || data[cur] == b'\r') {
            cur += 1;
        }
        if cur >= self.filled {
            return None;
        }

        // Line 1: header
        let h_start = cur;
        let nl1 = find_newline(data, cur)?;
        let h_end = trim_cr(data, h_start, nl1);
        cur = nl1 + 1;

        // Line 2: sequence
        let s_start = cur;
        let nl2 = find_newline(data, cur)?;
        let s_end = trim_cr(data, s_start, nl2);
        cur = nl2 + 1;

        // Line 3: '+' separator
        let nl3 = find_newline(data, cur)?;
        cur = nl3 + 1;

        // Line 4: quality (may terminate at EOF without trailing newline)
        let q_start = cur;
        let (q_end, next_pos) = match find_newline(data, cur) {
            Some(nl4) => (trim_cr(data, q_start, nl4), nl4 + 1),
            None if self.eof => (trim_cr(data, q_start, self.filled), self.filled),
            None => return None,
        };

        Some((h_start, h_end, s_start, s_end, q_start, q_end, next_pos))
    }

    /// Read the next FASTQ record as zero-copy slices into the internal buffer.
    #[inline]
    pub fn next_record(&mut self) -> io::Result<Option<FastqRef<'_>>> {
        loop {
            if let Some((hs, he, ss, se, qs, qe, next)) = self.try_parse_in_buf() {
                self.pos = next;
                let header = &self.buf[hs..he];
                let seq = &self.buf[ss..se];
                let qual = &self.buf[qs..qe];
                if !header.starts_with(b"@") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "invalid FASTQ header (expected '@'): {:?}",
                            String::from_utf8_lossy(&header[..header.len().min(64)])
                        ),
                    ));
                }
                if seq.len() != qual.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTQ sequence/quality length mismatch ({} vs {}) for {}",
                            seq.len(),
                            qual.len(),
                            String::from_utf8_lossy(&header[..header.len().min(64)])
                        ),
                    ));
                }
                return Ok(Some(FastqRef { header, seq, qual }));
            }

            if self.eof {
                // Skip trailing whitespace before declaring clean EOF.
                while self.pos < self.filled
                    && (self.buf[self.pos] == b'\n' || self.buf[self.pos] == b'\r')
                {
                    self.pos += 1;
                }
                if self.pos < self.filled {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated FASTQ record at end of file",
                    ));
                }
                return Ok(None);
            }

            self.refill()?;
        }
    }

    /// Read a contiguous raw chunk containing an even number of complete FASTQ records (pairs),
    /// returning the raw bytes and total record count for parallel worker processing.
    pub fn next_raw_chunk(
        &mut self,
        target_records: usize,
        require_even: bool,
        out: &mut Vec<u8>,
    ) -> io::Result<usize> {
        out.clear();
        let mut count = 0usize;
        while count < target_records {
            if let Some((hs, _he, _ss, _se, _qs, _qe, next)) = self.try_parse_in_buf() {
                out.extend_from_slice(&self.buf[hs..next]);
                if out.last() != Some(&b'\n') {
                    out.push(b'\n');
                }
                self.pos = next;
                count += 1;
                if count >= target_records && (!require_even || count % 2 == 0) {
                    break;
                }
            } else {
                if self.eof {
                    while self.pos < self.filled
                        && (self.buf[self.pos] == b'\n' || self.buf[self.pos] == b'\r')
                    {
                        self.pos += 1;
                    }
                    if self.pos < self.filled {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "truncated FASTQ record at end of file",
                        ));
                    }
                    break;
                }
                self.refill()?;
            }
        }
        Ok(count)
    }
}

#[inline]
fn find_newline(data: &[u8], start: usize) -> Option<usize> {
    data[start..]
        .iter()
        .position(|&b| b == b'\n')
        .map(|rel| start + rel)
}

#[inline]
fn trim_cr(data: &[u8], start: usize, end: usize) -> usize {
    if end > start && data[end - 1] == b'\r' {
        end - 1
    } else {
        end
    }
}

/// Iterate over complete FASTQ records inside an in-memory chunk buffer (produced by `next_raw_chunk`).
pub fn for_each_record_in_chunk<F>(chunk: &[u8], mut f: F) -> io::Result<()>
where
    F: FnMut(FastqRef<'_>),
{
    let len = chunk.len();
    let mut cur = 0usize;
    while cur < len {
        while cur < len && (chunk[cur] == b'\n' || chunk[cur] == b'\r') {
            cur += 1;
        }
        if cur >= len {
            break;
        }
        let hs = cur;
        let nl1 = find_newline(chunk, cur)
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated header"))?;
        let he = trim_cr(chunk, hs, nl1);
        cur = nl1 + 1;

        let ss = cur;
        let nl2 = find_newline(chunk, cur)
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated seq"))?;
        let se = trim_cr(chunk, ss, nl2);
        cur = nl2 + 1;

        let nl3 = find_newline(chunk, cur)
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated plus line"))?;
        cur = nl3 + 1;

        let qs = cur;
        let (qe, next) = match find_newline(chunk, cur) {
            Some(nl4) => (trim_cr(chunk, qs, nl4), nl4 + 1),
            None => (trim_cr(chunk, qs, len), len),
        };
        cur = next;

        let header = &chunk[hs..he];
        let seq = &chunk[ss..se];
        let qual = &chunk[qs..qe];
        if !header.starts_with(b"@") || seq.len() != qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "malformed FASTQ record in chunk",
            ));
        }
        f(FastqRef { header, seq, qual });
    }
    Ok(())
}
