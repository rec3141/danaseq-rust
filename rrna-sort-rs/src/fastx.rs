//! Streaming FASTA and FASTQ readers and writers for single-end and paired-end files.

use std::io;
use std::path::Path;

use crate::gzip::{AutoReader, AutoWriter};

/// A single FASTA or FASTQ sequence record.
#[derive(Clone, Debug)]
pub struct FastxRecord {
    /// Header line without leading `>` or `@`.
    pub header: Vec<u8>,
    /// Sequence bytes (preserved as read; k-mer extraction handles case and U->T).
    pub seq: Vec<u8>,
    /// Quality bytes if FASTQ; empty if FASTA.
    pub qual: Vec<u8>,
    /// True when originating from FASTQ.
    pub is_fastq: bool,
}

impl FastxRecord {
    /// Return the first whitespace-delimited identifier token from the header.
    pub fn id_str(&self) -> &str {
        let end = self
            .header
            .iter()
            .position(|b| b.is_ascii_whitespace())
            .unwrap_or(self.header.len());
        std::str::from_utf8(&self.header[..end]).unwrap_or("")
    }

    /// Return the full header as UTF-8 (lossy if non-UTF-8).
    pub fn header_lossy(&self) -> String {
        String::from_utf8_lossy(&self.header).into_owned()
    }

    /// Serialize this record into a byte buffer.
    pub fn write_to_buf(&self, out: &mut Vec<u8>) {
        if self.is_fastq {
            out.push(b'@');
            out.extend_from_slice(&self.header);
            out.push(b'\n');
            out.extend_from_slice(&self.seq);
            out.extend_from_slice(b"\n+\n");
            out.extend_from_slice(&self.qual);
            out.push(b'\n');
        } else {
            out.push(b'>');
            out.extend_from_slice(&self.header);
            out.push(b'\n');
            out.extend_from_slice(&self.seq);
            out.push(b'\n');
        }
    }

    /// Write this record directly to an `AutoWriter`.
    pub fn write_to(&self, w: &mut AutoWriter, scratch: &mut Vec<u8>) -> io::Result<()> {
        scratch.clear();
        self.write_to_buf(scratch);
        w.write_all(scratch)
    }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum Format {
    Fasta,
    Fastq,
}

/// Streaming reader supporting both FASTA (multiline) and FASTQ (4-line), plain or gzipped.
pub struct FastxReader {
    reader: AutoReader,
    format: Option<Format>,
    pending_header: Option<Vec<u8>>,
    line_buf: Vec<u8>,
}

impl FastxReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let mut reader = AutoReader::open(path)?;
        let format = match reader.peek_first_non_ws()? {
            Some(b'>') => Some(Format::Fasta),
            Some(b'@') => Some(Format::Fastq),
            Some(other) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("unexpected FASTX start byte 0x{other:02x}"),
                ));
            }
            None => None,
        };
        Ok(Self {
            reader,
            format,
            pending_header: None,
            line_buf: Vec::with_capacity(512),
        })
    }

    pub fn next_record(&mut self) -> io::Result<Option<FastxRecord>> {
        match self.format {
            None => Ok(None),
            Some(Format::Fastq) => self.next_fastq(),
            Some(Format::Fasta) => self.next_fasta(),
        }
    }

    fn next_fastq(&mut self) -> io::Result<Option<FastxRecord>> {
        loop {
            let n = self.reader.read_line_bytes(&mut self.line_buf)?;
            if n == 0 {
                return Ok(None);
            }
            if self.line_buf.is_empty() {
                continue;
            }
            if self.line_buf[0] != b'@' {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "malformed FASTQ header line (expected '@')",
                ));
            }
            let header = self.line_buf[1..].to_vec();

            let n_seq = self.reader.read_line_bytes(&mut self.line_buf)?;
            if n_seq == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record at sequence line",
                ));
            }
            let seq = self.line_buf.clone();

            let n_plus = self.reader.read_line_bytes(&mut self.line_buf)?;
            if n_plus == 0 || self.line_buf.first() != Some(&b'+') {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "malformed FASTQ separator line (expected '+')",
                ));
            }

            let n_qual = self.reader.read_line_bytes(&mut self.line_buf)?;
            if n_qual == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record at quality line",
                ));
            }
            let qual = self.line_buf.clone();

            return Ok(Some(FastxRecord {
                header,
                seq,
                qual,
                is_fastq: true,
            }));
        }
    }

    fn next_fasta(&mut self) -> io::Result<Option<FastxRecord>> {
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                let n = self.reader.read_line_bytes(&mut self.line_buf)?;
                if n == 0 {
                    return Ok(None);
                }
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] != b'>' {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "malformed FASTA header line (expected '>')",
                    ));
                }
                break self.line_buf[1..].to_vec();
            }
        };

        let mut seq = Vec::with_capacity(1024);
        loop {
            let n = self.reader.read_line_bytes(&mut self.line_buf)?;
            if n == 0 {
                break;
            }
            if self.line_buf.is_empty() {
                continue;
            }
            if self.line_buf[0] == b'>' {
                self.pending_header = Some(self.line_buf[1..].to_vec());
                break;
            }
            for &b in &self.line_buf {
                if !b.is_ascii_whitespace() {
                    seq.push(b);
                }
            }
        }

        Ok(Some(FastxRecord {
            header,
            seq,
            qual: Vec::new(),
            is_fastq: false,
        }))
    }
}

/// Collect reference FASTA files from a single file path or directory (sorted).
pub fn collect_fasta_paths(paths: &[String]) -> io::Result<Vec<std::path::PathBuf>> {
    let mut out = Vec::new();
    for p_str in paths {
        let p = Path::new(p_str);
        if p.is_dir() {
            let mut entries = Vec::new();
            for entry in std::fs::read_dir(p)? {
                let entry = entry?;
                let ep = entry.path();
                if ep.is_file() && is_fasta_filename(&ep) {
                    entries.push(ep);
                }
            }
            entries.sort();
            out.extend(entries);
        } else if p.exists() {
            out.push(p.to_path_buf());
        } else {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("input path does not exist: {}", p.display()),
            ));
        }
    }
    Ok(out)
}

fn is_fasta_filename(p: &Path) -> bool {
    let s = p.to_string_lossy().to_ascii_lowercase();
    s.ends_with(".fa")
        || s.ends_with(".fasta")
        || s.ends_with(".fna")
        || s.ends_with(".fa.gz")
        || s.ends_with(".fasta.gz")
        || s.ends_with(".fna.gz")
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum PathIdentity {
    #[cfg(unix)]
    FileInode(u64, u64),
    Canonical(std::path::PathBuf),
}

fn resolve_path_identity(p: &Path) -> Option<PathIdentity> {
    if let Ok(meta) = std::fs::metadata(p) {
        if !meta.file_type().is_file() {
            // Non-regular targets (e.g. /dev/null) do not alias regular files.
            return None;
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            return Some(PathIdentity::FileInode(meta.dev(), meta.ino()));
        }
    }
    if let Ok(canon) = std::fs::canonicalize(p) {
        return Some(PathIdentity::Canonical(canon));
    }
    // Resolve existing parent directory plus final file name for outputs not yet created.
    let file_name = p.file_name()?;
    let parent = match p.parent() {
        Some(par) if !par.as_os_str().is_empty() => par,
        _ => Path::new("."),
    };
    let canon_parent = std::fs::canonicalize(parent).unwrap_or_else(|_| parent.to_path_buf());
    Some(PathIdentity::Canonical(canon_parent.join(file_name)))
}

/// Rejects any output path that aliases an input file (by path, symlink, or hard link)
/// or collides with another planned regular output path.
pub fn validate_no_io_collisions(
    inputs: &[&Path],
    outputs: &[(&str, &Path)],
) -> io::Result<()> {
    let mut input_ids: Vec<(&Path, PathIdentity)> = Vec::with_capacity(inputs.len());
    for &inp in inputs {
        if let Some(id) = resolve_path_identity(inp) {
            input_ids.push((inp, id));
        }
    }

    let mut seen_outputs: Vec<(&str, &Path, PathIdentity)> = Vec::with_capacity(outputs.len());
    for &(label, out) in outputs {
        let Some(out_id) = resolve_path_identity(out) else {
            continue;
        };
        for (inp, inp_id) in &input_ids {
            if &out_id == inp_id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output {label} ('{}') aliases input file '{}' (refusing to overwrite input)",
                        out.display(),
                        inp.display()
                    ),
                ));
            }
        }
        for (prev_label, prev_out, prev_id) in &seen_outputs {
            if &out_id == prev_id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output {label} ('{}') collides with output {prev_label} ('{}')",
                        out.display(),
                        prev_out.display()
                    ),
                ));
            }
        }
        seen_outputs.push((label, out, out_id));
    }
    Ok(())
}
