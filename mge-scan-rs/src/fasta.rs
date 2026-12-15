//! Streaming FASTA reader supporting plain and `.gz` assemblies with on-the-fly length filtering.

use std::fs;
use std::io::{self, BufRead, Write};
use std::path::{Component, Path, PathBuf};

use crate::gzip::open_maybe_gz;

#[derive(Clone, Debug, PartialEq, Eq)]
enum PathId {
    #[cfg(unix)]
    Inode(u64, u64),
    Normalized(PathBuf),
}

fn is_dev_null(path: &Path) -> bool {
    if path == Path::new("/dev/null") {
        return true;
    }
    fs::canonicalize(path)
        .map(|p| p == Path::new("/dev/null"))
        .unwrap_or(false)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn canonicalize_with_suffix(start: &Path) -> Option<PathBuf> {
    let mut suffix: Vec<std::ffi::OsString> = Vec::new();
    let mut probe = start;
    loop {
        if let Ok(canon) = fs::canonicalize(probe) {
            let mut resolved = canon;
            for part in suffix.into_iter().rev() {
                resolved.push(part);
            }
            return Some(resolved);
        }
        match (probe.parent(), probe.file_name()) {
            (Some(parent), Some(name)) if parent != probe => {
                suffix.push(name.to_os_string());
                probe = parent;
            }
            _ => return None,
        }
    }
}

fn resolve_path_id(path: &Path) -> Result<PathId, String> {
    if let Ok(meta) = fs::metadata(path) {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            return Ok(PathId::Inode(meta.dev(), meta.ino()));
        }
        #[cfg(not(unix))]
        {
            let _ = meta;
            if let Ok(canon) = fs::canonicalize(path) {
                return Ok(PathId::Normalized(canon));
            }
        }
    }

    let mut cur = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map_err(|e| format!("failed to resolve current directory: {}", e))?
            .join(path)
    };

    for _ in 0..16 {
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                if let Ok(target) = fs::read_link(&cur) {
                    cur = if target.is_absolute() {
                        target
                    } else {
                        cur.parent().unwrap_or_else(|| Path::new("/")).join(target)
                    };
                    if let Ok(m) = fs::metadata(&cur) {
                        #[cfg(unix)]
                        {
                            use std::os::unix::fs::MetadataExt;
                            return Ok(PathId::Inode(m.dev(), m.ino()));
                        }
                        #[cfg(not(unix))]
                        {
                            let _ = m;
                            if let Ok(canon) = fs::canonicalize(&cur) {
                                return Ok(PathId::Normalized(canon));
                            }
                        }
                    }
                    continue;
                }
                break;
            }
            _ => break,
        }
    }

    if let Some(resolved) = canonicalize_with_suffix(&cur) {
        return Ok(PathId::Normalized(resolved));
    }
    let cleaned = normalize_lexical(&cur);
    if let Some(resolved) = canonicalize_with_suffix(&cleaned) {
        return Ok(PathId::Normalized(resolved));
    }
    Ok(PathId::Normalized(cleaned))
}

/// Rejects overlapping output paths and output paths that alias any input path.
pub fn validate_io_paths(inputs: &[&Path], outputs: &[&Path]) -> Result<(), String> {
    let mut out_ids: Vec<(&Path, PathId)> = Vec::with_capacity(outputs.len());
    for &out in outputs {
        if is_dev_null(out) {
            continue;
        }
        let id = resolve_path_id(out)?;
        for &(prev_path, ref prev_id) in &out_ids {
            if *prev_id == id {
                return Err(format!(
                    "overlapping output paths: '{}' and '{}' resolve to the same file",
                    prev_path.display(),
                    out.display()
                ));
            }
        }
        out_ids.push((out, id));
    }

    for &inp in inputs {
        if is_dev_null(inp) {
            continue;
        }
        let in_id = resolve_path_id(inp)?;
        for &(out_path, ref out_id) in &out_ids {
            if *out_id == in_id {
                return Err(format!(
                    "output path '{}' aliases input path '{}'",
                    out_path.display(),
                    inp.display()
                ));
            }
        }
    }
    Ok(())
}

#[derive(Debug, Clone)]
pub struct Contig {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Streaming FASTA reader yielding contigs in memory-bounded batches.
pub struct FastaStream {
    reader: Box<dyn BufRead>,
    min_len: usize,
    pending_id: Option<String>,
    buf: Vec<u8>,
    eof: bool,
    pub total_seen: usize,
    pub total_kept: usize,
}

impl FastaStream {
    pub fn open(path: &Path, min_len: usize) -> Result<Self, String> {
        let reader = open_maybe_gz(path)
            .map_err(|e| format!("failed to open FASTA {}: {}", path.display(), e))?;
        Ok(Self {
            reader,
            min_len,
            pending_id: None,
            buf: Vec::with_capacity(65536),
            eof: false,
            total_seen: 0,
            total_kept: 0,
        })
    }

    /// Reads the next batch of contigs passing `min_len`, stopping once either
    /// `max_contigs` or `max_bytes` is reached.
    pub fn next_batch(
        &mut self,
        max_contigs: usize,
        max_bytes: usize,
    ) -> Result<Vec<Contig>, String> {
        if self.eof {
            return Ok(Vec::new());
        }
        let mut batch = Vec::new();
        let mut batch_bytes = 0usize;
        let mut cur_seq: Vec<u8> = Vec::with_capacity(16384);

        loop {
            self.buf.clear();
            let n = self
                .reader
                .read_until(b'\n', &mut self.buf)
                .map_err(|e| format!("FASTA read error: {}", e))?;
            if n == 0 {
                self.eof = true;
                if let Some(id) = self.pending_id.take() {
                    self.total_seen += 1;
                    if cur_seq.len() >= self.min_len {
                        self.total_kept += 1;
                        batch.push(Contig { id, seq: cur_seq });
                    }
                }
                break;
            }
            let line = trim_line(&self.buf);
            if line.is_empty() {
                continue;
            }
            if line[0] == b'>' {
                let next_id = parse_header_id(&line[1..]);
                if let Some(prev_id) = self.pending_id.replace(next_id) {
                    self.total_seen += 1;
                    if cur_seq.len() >= self.min_len {
                        self.total_kept += 1;
                        batch_bytes += cur_seq.len();
                        batch.push(Contig {
                            id: prev_id,
                            seq: std::mem::take(&mut cur_seq),
                        });
                        if batch.len() >= max_contigs || batch_bytes >= max_bytes {
                            break;
                        }
                    } else {
                        cur_seq.clear();
                    }
                }
            } else if self.pending_id.is_some() {
                cur_seq.reserve(line.len());
                for &b in line {
                    if !b.is_ascii_whitespace() {
                        cur_seq.push(b.to_ascii_uppercase());
                    }
                }
            }
        }
        Ok(batch)
    }
}

fn trim_line(mut s: &[u8]) -> &[u8] {
    while let Some(&last) = s.last() {
        if last == b'\n' || last == b'\r' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

fn parse_header_id(rest: &[u8]) -> String {
    let mut end = 0;
    while end < rest.len() && !rest[end].is_ascii_whitespace() {
        end += 1;
    }
    String::from_utf8_lossy(&rest[..end]).into_owned()
}

/// Writes a FASTA record wrapped at 80 bp per line.
pub fn write_fasta_record<W: Write>(w: &mut W, header: &str, seq: &[u8]) -> io::Result<()> {
    writeln!(w, ">{}", header)?;
    for chunk in seq.chunks(80) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// Returns the reverse complement of an uppercase DNA slice.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(comp_base(b));
    }
    out
}

#[inline]
pub fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'T' | b't' => b'A',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        _ => b'N',
    }
}

/// Encodes A=0, C=1, G=2, T=3; any other byte maps to 4.
#[inline]
pub fn base_to_idx(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Protein record parsed from a `--faa` FASTA file.
#[derive(Debug, Clone)]
pub struct ProteinRecord {
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    pub seq: Vec<u8>,
}

/// Loads protein records from a FASTA (plain or `.gz`), parsing Prodigal/orfcall-style
/// headers (`>contig_1 # start # end # strand # ...`) into contig-grouped proteins.
pub fn load_proteins_faa(
    path: &Path,
) -> Result<std::collections::HashMap<String, Vec<ProteinRecord>>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("failed to open protein FASTA {}: {}", path.display(), e))?;
    let mut by_contig: std::collections::HashMap<String, Vec<ProteinRecord>> =
        std::collections::HashMap::new();
    let mut buf = Vec::with_capacity(65536);
    let mut cur_meta: Option<(String, usize, usize, i8)> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(512);

    let flush_rec = |meta: Option<(String, usize, usize, i8)>,
                     seq: &mut Vec<u8>,
                     map: &mut std::collections::HashMap<String, Vec<ProteinRecord>>| {
        if let Some((contig_id, start, end, strand)) = meta {
            if !seq.is_empty() {
                map.entry(contig_id)
                    .or_default()
                    .push(ProteinRecord {
                        start,
                        end,
                        strand,
                        seq: std::mem::take(seq),
                    });
            }
        }
        seq.clear();
    };

    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("FAA read error: {}", e))?;
        if n == 0 {
            flush_rec(cur_meta.take(), &mut cur_seq, &mut by_contig);
            break;
        }
        let line = trim_line(&buf);
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            flush_rec(cur_meta.take(), &mut cur_seq, &mut by_contig);
            let header = String::from_utf8_lossy(&line[1..]);
            let id = parse_header_id(&line[1..]);
            let (start, end, strand) = parse_prodigal_coords(&header);
            let contig_id = infer_contig_from_protein_id(&id);
            cur_meta = Some((contig_id, start, end, strand));
        } else if cur_meta.is_some() {
            for &b in line {
                if b.is_ascii_alphabetic() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }

    for v in by_contig.values_mut() {
        if v.iter().any(|p| p.start > 0) {
            v.sort_by_key(|p| (p.start, p.end));
        }
    }
    Ok(by_contig)
}

fn parse_prodigal_coords(header: &str) -> (usize, usize, i8) {
    let parts: Vec<&str> = header.split('#').collect();
    if parts.len() >= 4 {
        let s = parts[1].trim().parse::<usize>().unwrap_or(0);
        let e = parts[2].trim().parse::<usize>().unwrap_or(0);
        let st = match parts[3].trim() {
            "-1" | "-" => -1i8,
            _ => 1i8,
        };
        return (s, e, st);
    }
    (0, 0, 1)
}

/// Extracts parent contig ID from Prodigal-style `<contig>_<gene_num>` protein IDs.
fn infer_contig_from_protein_id(id: &str) -> String {
    if let Some(pos) = id.rfind('_') {
        let suffix = &id[pos + 1..];
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return id[..pos].to_string();
        }
    }
    id.to_string()
}

/// Loads circular contig IDs from a plain 1-column list or a Flye `assembly_info.txt` table
/// (selecting rows whose 4th column is `Y`).
pub fn load_circular_ids(path: &Path) -> Result<std::collections::HashSet<String>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("failed to open circular IDs {}: {}", path.display(), e))?;
    let mut set = std::collections::HashSet::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("circular IDs read error: {}", e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 4 {
            if cols[3].eq_ignore_ascii_case("Y") || cols[3].eq_ignore_ascii_case("true") {
                set.insert(cols[0].to_string());
            }
        } else {
            let id = cols[0].split_whitespace().next().unwrap_or("");
            if !id.is_empty() && id != "seq_name" && id != "contig_id" {
                set.insert(id.to_string());
            }
        }
    }
    Ok(set)
}
