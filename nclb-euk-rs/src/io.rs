//! FASTA, depth-table, eukscreen TSV, contig-to-bin, and JSON I/O utilities.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

use crate::gz::open_maybe_gz;

/// A single assembled contig record.
#[derive(Debug, Clone)]
pub struct ContigRecord {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Multi-sample or single-sample contig coverage table.
#[derive(Debug, Clone)]
pub struct DepthMatrix {
    #[allow(dead_code)]
    pub sample_names: Vec<String>,
    pub n_samples: usize,
    /// Per-contig depth vector (`contig_id -> Vec<f32>` of length `n_samples`).
    pub rows: HashMap<String, Vec<f32>>,
    /// Per-contig total average depth (`contig_id -> f32`).
    pub total_depth: HashMap<String, f32>,
}

impl DepthMatrix {
    /// Parses MetaBAT2/JGI `depths.txt` (plain or `.gz`), multi-sample TSV, or 2-column `contig\tdepth` TSV.
    pub fn from_file(path: &Path, allowed: Option<&HashSet<String>>) -> Result<Self, String> {
        let mut reader = open_maybe_gz(path)?;
        let mut line = String::new();
        let mut header_cols: Vec<String> = Vec::new();
        let mut first_data_line: Option<String> = None;

        // Read first non-empty non-comment line to detect header structure.
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("error reading {}: {}", path.display(), e))?;
            if n == 0 {
                return Ok(Self {
                    sample_names: Vec::new(),
                    n_samples: 0,
                    rows: HashMap::new(),
                    total_depth: HashMap::new(),
                });
            }
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            let is_header = cols[0].eq_ignore_ascii_case("contigName")
                || cols[0].eq_ignore_ascii_case("contig")
                || cols[0].eq_ignore_ascii_case("contig_id")
                || (cols.len() >= 2 && cols[1].parse::<f64>().is_err());
            if is_header {
                header_cols = cols.iter().map(|s| s.to_string()).collect();
            } else {
                first_data_line = Some(trimmed.to_string());
            }
            break;
        }

        // Determine sample depth columns and total depth column.
        let (sample_cols, sample_names, total_col) = if !header_cols.is_empty() {
            let is_jgi = header_cols.len() >= 3
                && (header_cols[0].eq_ignore_ascii_case("contigName")
                    || header_cols[2].to_ascii_lowercase().contains("depth"));
            if is_jgi {
                let mut sc = Vec::new();
                let mut sn = Vec::new();
                for (i, h) in header_cols.iter().enumerate().skip(3) {
                    if !h.ends_with("-var") && !h.to_ascii_lowercase().ends_with("_var") {
                        sc.push(i);
                        sn.push(h.clone());
                    }
                }
                if sc.is_empty() {
                    sc.push(2);
                    sn.push(header_cols[2].clone());
                }
                (sc, sn, Some(2usize))
            } else {
                let sc: Vec<usize> = (1..header_cols.len()).collect();
                let sn: Vec<String> = header_cols[1..].to_vec();
                (sc, sn, None)
            }
        } else if let Some(ref fl) = first_data_line {
            let ncols = fl.split('\t').count();
            let sc: Vec<usize> = (1..ncols).collect();
            let sn: Vec<String> = (0..sc.len()).map(|i| format!("sample_{}", i)).collect();
            (sc, sn, None)
        } else {
            (Vec::new(), Vec::new(), None)
        };

        let n_samples = sample_cols.len();
        let mut rows: HashMap<String, Vec<f32>> = HashMap::new();
        let mut total_depth: HashMap<String, f32> = HashMap::new();

        let mut process_line = |raw: &str| {
            let trimmed = raw.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                return;
            }
            let mut iter = trimmed.split('\t');
            let cid = match iter.next() {
                Some(c) if !c.is_empty() => c,
                _ => return,
            };
            if let Some(allow) = allowed {
                if !allow.contains(cid) {
                    return;
                }
            }
            let cols: Vec<&str> = std::iter::once(cid).chain(iter).collect();
            let mut vals = Vec::with_capacity(n_samples);
            let mut sum = 0.0f32;
            for &idx in &sample_cols {
                let v = cols
                    .get(idx)
                    .and_then(|s| s.parse::<f32>().ok())
                    .filter(|v| v.is_finite() && *v >= 0.0)
                    .unwrap_or(0.0);
                vals.push(v);
                sum += v;
            }
            let tot = total_col
                .and_then(|idx| cols.get(idx))
                .and_then(|s| s.parse::<f32>().ok())
                .filter(|v| v.is_finite() && *v >= 0.0)
                .unwrap_or(sum);
            let key = cid.to_string();
            rows.insert(key.clone(), vals);
            total_depth.insert(key, tot);
        };

        if let Some(ref fl) = first_data_line {
            process_line(fl);
        }
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("error reading {}: {}", path.display(), e))?;
            if n == 0 {
                break;
            }
            process_line(&line);
        }

        Ok(Self {
            sample_names,
            n_samples,
            rows,
            total_depth,
        })
    }
}

/// Streams FASTA records (`>= min_len`, optionally restricted to `allowed_ids`) from plain or `.gz` FASTA.
pub fn read_fasta_filtered(
    path: &Path,
    min_len: usize,
    allowed_ids: Option<&HashSet<String>>,
) -> Result<(Vec<ContigRecord>, usize), String> {
    read_fasta_filtered_with_all_ids(path, min_len, allowed_ids, None)
}

/// Streams FASTA records (`>= min_len`, optionally restricted to `allowed_ids`) from plain or `.gz` FASTA,
/// optionally populating `all_seen_ids` with every contig ID present in the file prior to filtering.
pub fn read_fasta_filtered_with_all_ids(
    path: &Path,
    min_len: usize,
    allowed_ids: Option<&HashSet<String>>,
    mut all_seen_ids: Option<&mut HashSet<String>>,
) -> Result<(Vec<ContigRecord>, usize), String> {
    let mut reader = open_maybe_gz(path)?;
    let mut records = Vec::new();
    let mut total_seen = 0usize;

    let mut cur_id: Option<String> = None;
    let mut cur_keep = false;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(16384);
    let mut buf: Vec<u8> = Vec::with_capacity(16384);

    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("error reading FASTA {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = trim_crlf(&buf);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed[0] == b'>' {
            if let Some(id) = cur_id.take() {
                total_seen += 1;
                if cur_keep && cur_seq.len() >= min_len {
                    records.push(ContigRecord {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let header = &trimmed[1..];
            let id_end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            let id = String::from_utf8_lossy(&header[..id_end]).into_owned();
            if let Some(seen) = all_seen_ids.as_deref_mut() {
                seen.insert(id.clone());
            }
            cur_keep = match allowed_ids {
                Some(set) => set.contains(&id),
                None => true,
            };
            cur_id = Some(id);
        } else if cur_keep {
            cur_seq.extend(trimmed.iter().map(|&b| b.to_ascii_uppercase()));
        }
    }

    if let Some(id) = cur_id.take() {
        total_seen += 1;
        if cur_keep && cur_seq.len() >= min_len {
            records.push(ContigRecord { id, seq: cur_seq });
        }
    }

    Ok((records, total_seen))
}

#[inline]
fn trim_crlf(b: &[u8]) -> &[u8] {
    let mut end = b.len();
    while end > 0 && (b[end - 1] == b'\n' || b[end - 1] == b'\r') {
        end -= 1;
    }
    &b[..end]
}

/// Parses either a `eukscreen-rs` / Tiara classification TSV (keeping rows with `eukarya` / `euk`)
/// or a plain 1-column contig ID list.
pub fn read_euk_ids(path: &Path) -> Result<HashSet<String>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut out = HashSet::new();
    let mut line = String::new();
    let mut first = true;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("error reading euk IDs {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if first {
            first = false;
            if cols[0].eq_ignore_ascii_case("sequence_id")
                || cols[0].eq_ignore_ascii_case("contig_id")
                || cols[0].eq_ignore_ascii_case("contig")
            {
                continue;
            }
        }
        if cols.len() == 1 {
            out.insert(cols[0].to_string());
        } else {
            let cls = cols[1].to_ascii_lowercase();
            if cls == "eukarya" || cls == "euk" || cls == "eukaryote" || cls == "fungi" {
                out.insert(cols[0].to_string());
            }
        }
    }

    Ok(out)
}

/// Reads a `contig_id\tbin_id` mapping TSV (preserving deterministic order).
pub fn read_contig2bin(path: &Path) -> Result<Vec<(String, String)>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut pairs = Vec::new();
    let mut line = String::new();
    let mut first = true;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("error reading bins {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        if first {
            first = false;
            let c0 = cols[0].to_ascii_lowercase();
            let c1 = cols[1].to_ascii_lowercase();
            if (c0 == "contig" || c0 == "contig_id" || c0 == "sequence_id")
                && (c1 == "bin" || c1 == "bin_id" || c1 == "cluster")
            {
                continue;
            }
        }
        pairs.push((cols[0].to_string(), cols[1].to_string()));
    }

    Ok(pairs)
}

/// Writes a `contig_id\tbin_id` TSV file (sorted deterministically by bin then contig).
pub fn write_contig2bin(path: &Path, mapping: &[(String, String)]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(1 << 18, file);
    for (cid, bid) in mapping {
        writeln!(w, "{}\t{}", cid, bid)
            .map_err(|e| format!("failed to write {}: {}", path.display(), e))?;
    }
    w.flush()
        .map_err(|e| format!("failed to flush {}: {}", path.display(), e))?;
    Ok(())
}

/// Writes one FASTA file per bin into `bins_dir` (`<bin_id>.fa`).
pub fn write_bins_fasta(
    bins_dir: &Path,
    records: &[ContigRecord],
    contig_to_bin: &HashMap<String, String>,
) -> Result<usize, String> {
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("failed to create {}: {}", bins_dir.display(), e))?;

    let mut by_bin: BTreeMap<&str, Vec<&ContigRecord>> = BTreeMap::new();
    for rec in records {
        if let Some(bid) = contig_to_bin.get(&rec.id) {
            by_bin.entry(bid.as_str()).or_default().push(rec);
        }
    }

    let mut n_written = 0usize;
    for (bid, ctgs) in by_bin {
        let out_path = bins_dir.join(format!("{}.fa", bid));
        let f = File::create(&out_path)
            .map_err(|e| format!("failed to create {}: {}", out_path.display(), e))?;
        let mut w = BufWriter::with_capacity(1 << 18, f);
        for rec in ctgs {
            writeln!(w, ">{}", rec.id).map_err(|e| e.to_string())?;
            for chunk in rec.seq.chunks(80) {
                w.write_all(chunk).map_err(|e| e.to_string())?;
                w.write_all(b"\n").map_err(|e| e.to_string())?;
            }
        }
        w.flush().map_err(|e| e.to_string())?;
        n_written += 1;
    }
    Ok(n_written)
}

/// Streams `fasta_path` (plain or `.gz`, with no minimum length cutoff) record-by-record into
/// per-bin FASTA files (`<bin_id>.fa`) inside `bins_dir` without loading the assembly into memory.
pub fn write_bins_fasta_from_file(
    fasta_path: &Path,
    bins_dir: &Path,
    contig_to_bin: &HashMap<String, String>,
) -> Result<usize, String> {
    const MAX_OPEN_WRITERS: usize = 64;

    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("failed to create {}: {}", bins_dir.display(), e))?;

    let mut reader = open_maybe_gz(fasta_path)?;
    let mut writers: HashMap<String, BufWriter<File>> = HashMap::new();
    let mut created_bins: HashSet<String> = HashSet::new();
    let mut written_contigs: HashSet<String> = HashSet::new();
    let mut buf: Vec<u8> = Vec::with_capacity(16384);
    let mut cur_bin: Option<String> = None;
    let mut col: usize = 0;

    let finish_record =
        |cur_bin: &mut Option<String>,
         col: &mut usize,
         writers: &mut HashMap<String, BufWriter<File>>|
         -> Result<(), String> {
            if let Some(bid) = cur_bin.take() {
                if *col > 0 {
                    if let Some(w) = writers.get_mut(&bid) {
                        w.write_all(b"\n").map_err(|e| e.to_string())?;
                    }
                    *col = 0;
                }
            }
            Ok(())
        };

    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("error reading FASTA {}: {}", fasta_path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = trim_crlf(&buf);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed[0] == b'>' {
            finish_record(&mut cur_bin, &mut col, &mut writers)?;
            let header = &trimmed[1..];
            let id_end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            let id = String::from_utf8_lossy(&header[..id_end]).into_owned();
            if let Some(bid) = contig_to_bin.get(&id) {
                if !writers.contains_key(bid) {
                    if writers.len() >= MAX_OPEN_WRITERS {
                        if let Some(evict_key) = writers.keys().next().cloned() {
                            if let Some(mut old_w) = writers.remove(&evict_key) {
                                old_w.flush().map_err(|e| e.to_string())?;
                            }
                        }
                    }
                    let out_path = bins_dir.join(format!("{}.fa", bid));
                    let file = if created_bins.insert(bid.clone()) {
                        File::create(&out_path)
                            .map_err(|e| format!("failed to create {}: {}", out_path.display(), e))?
                    } else {
                        OpenOptions::new()
                            .append(true)
                            .open(&out_path)
                            .map_err(|e| format!("failed to reopen {}: {}", out_path.display(), e))?
                    };
                    writers.insert(bid.clone(), BufWriter::with_capacity(1 << 16, file));
                }
                let w = writers.get_mut(bid).unwrap();
                writeln!(w, ">{}", id).map_err(|e| e.to_string())?;
                written_contigs.insert(id);
                cur_bin = Some(bid.clone());
                col = 0;
            }
        } else if let Some(ref bid) = cur_bin {
            let w = writers.get_mut(bid).unwrap();
            let mut offset = 0usize;
            while offset < trimmed.len() {
                let take = (80 - col).min(trimmed.len() - offset);
                for &b in &trimmed[offset..offset + take] {
                    let up = b.to_ascii_uppercase();
                    w.write_all(&[up]).map_err(|e| e.to_string())?;
                }
                offset += take;
                col += take;
                if col == 80 {
                    w.write_all(b"\n").map_err(|e| e.to_string())?;
                    col = 0;
                }
            }
        }
    }

    finish_record(&mut cur_bin, &mut col, &mut writers)?;
    for (_, mut w) in writers {
        w.flush().map_err(|e| e.to_string())?;
    }

    if written_contigs.len() < contig_to_bin.len() {
        let mut missing: Vec<&str> = contig_to_bin
            .keys()
            .filter(|id| !written_contigs.contains(*id))
            .map(|s| s.as_str())
            .collect();
        missing.sort_unstable();
        let sample = missing.iter().take(5).copied().collect::<Vec<_>>().join(", ");
        return Err(format!(
            "cannot materialize all bins in {}: {} mapped contig(s) absent from FASTA {} (e.g. {})",
            bins_dir.display(),
            missing.len(),
            fasta_path.display(),
            sample
        ));
    }

    Ok(created_bins.len())
}

/// Escapes a string as a JSON literal.
pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Reads peak RSS in MiB from `/proc/self/status` (`VmHWM`).
pub fn peak_rss_mb() -> f64 {
    if let Ok(text) = fs::read_to_string("/proc/self/status") {
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(kb_str) = rest.split_whitespace().next() {
                    if let Ok(kb) = kb_str.parse::<f64>() {
                        return kb / 1024.0;
                    }
                }
            }
        }
    }
    0.0
}
