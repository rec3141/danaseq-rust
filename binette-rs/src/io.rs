use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::json::{parse_marker_sets_json, stream_contig_markers_json};
use crate::markers::{ContigMarkers, MarkerModel};

/// Dense contig index mapping contig names to compact `u32` IDs and lengths.
#[derive(Debug)]
pub struct ContigIndex {
    pub names: Vec<String>,
    pub lengths: Vec<u32>,
    pub name_to_id: HashMap<String, u32>,
}

/// Input bin loaded from a single binner TSV.
#[derive(Debug, Clone)]
pub struct InputBin {
    pub binner_idx: u16,
    /// Sorted, deduplicated contig IDs.
    pub contigs: Vec<u32>,
    pub total_bp: u64,
}

/// Loads contig IDs and lengths from either a TSV (`contig_id\tlength`) or a FASTA file.
pub fn load_contigs_meta(path: &Path) -> Result<ContigIndex, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open contigs-meta {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    // Peek at the first non-empty line to detect FASTA vs TSV.
    let mut first_line = String::new();
    loop {
        first_line.clear();
        let n = reader
            .read_line(&mut first_line)
            .map_err(|e| format!("Read error in {}: {}", path.display(), e))?;
        if n == 0 {
            return Ok(ContigIndex {
                names: Vec::new(),
                lengths: Vec::new(),
                name_to_id: HashMap::new(),
            });
        }
        if !first_line.trim().is_empty() {
            break;
        }
    }

    let is_fasta = first_line.trim_start().starts_with('>');
    if is_fasta {
        load_contigs_fasta(first_line, reader)
    } else {
        load_contigs_tsv(first_line, reader)
    }
}

fn load_contigs_fasta<R: BufRead>(
    first_line: String,
    mut reader: R,
) -> Result<ContigIndex, String> {
    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut name_to_id = HashMap::new();

    let mut cur_name: Option<String> = None;
    let mut cur_len: u64 = 0;

    let process_header = |line: &str,
                              cur_name: &mut Option<String>,
                              cur_len: &mut u64,
                              names: &mut Vec<String>,
                              lengths: &mut Vec<u32>,
                              name_to_id: &mut HashMap<String, u32>| {
        if let Some(prev) = cur_name.take() {
            let id = names.len() as u32;
            name_to_id.insert(prev.clone(), id);
            names.push(prev);
            lengths.push((*cur_len).min(u32::MAX as u64) as u32);
        }
        let header = line.trim_start_matches('>').trim();
        let cid = header.split_whitespace().next().unwrap_or("").to_owned();
        *cur_name = Some(cid);
        *cur_len = 0;
    };

    process_header(
        &first_line,
        &mut cur_name,
        &mut cur_len,
        &mut names,
        &mut lengths,
        &mut name_to_id,
    );

    let mut buf = Vec::with_capacity(4096);
    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("FASTA read error: {}", e))?;
        if n == 0 {
            break;
        }
        if buf[0] == b'>' {
            let line = String::from_utf8_lossy(&buf);
            process_header(
                &line,
                &mut cur_name,
                &mut cur_len,
                &mut names,
                &mut lengths,
                &mut name_to_id,
            );
        } else {
            // Trim trailing CR/LF and whitespace.
            let mut end = buf.len();
            while end > 0 && matches!(buf[end - 1], b'\n' | b'\r' | b' ' | b'\t') {
                end -= 1;
            }
            cur_len += end as u64;
        }
    }

    if let Some(prev) = cur_name.take() {
        let id = names.len() as u32;
        name_to_id.insert(prev.clone(), id);
        names.push(prev);
        lengths.push(cur_len.min(u32::MAX as u64) as u32);
    }

    Ok(ContigIndex {
        names,
        lengths,
        name_to_id,
    })
}

fn load_contigs_tsv<R: BufRead>(
    first_line: String,
    mut reader: R,
) -> Result<ContigIndex, String> {
    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut name_to_id = HashMap::new();

    let mut parse_row = |line: &str| {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            return;
        }
        let mut parts = s.split('\t');
        let cid = match parts.next() {
            Some(c) if !c.is_empty() => c,
            _ => return,
        };
        let len_str = match parts.next() {
            Some(l) => l.trim(),
            None => return,
        };
        if let Ok(len) = len_str.parse::<u64>() {
            if !name_to_id.contains_key(cid) {
                let id = names.len() as u32;
                name_to_id.insert(cid.to_owned(), id);
                names.push(cid.to_owned());
                lengths.push(len.min(u32::MAX as u64) as u32);
            }
        }
    };

    parse_row(&first_line);
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("TSV read error: {}", e))?;
        if n == 0 {
            break;
        }
        parse_row(&line);
    }

    Ok(ContigIndex {
        names,
        lengths,
        name_to_id,
    })
}

/// Loads `marker_sets.json` into a `MarkerModel`.
pub fn load_marker_sets(path: &Path) -> Result<MarkerModel, String> {
    let mut bytes = Vec::new();
    File::open(path)
        .map_err(|e| format!("Failed to open marker-sets {}: {}", path.display(), e))?
        .read_to_end(&mut bytes)
        .map_err(|e| format!("Failed to read marker-sets {}: {}", path.display(), e))?;
    let sets = parse_marker_sets_json(&bytes)?;
    Ok(MarkerModel::from_marker_sets(&sets))
}

/// Loads contig markers from either JSON (`{"contig": ["M1", ...]}`) or TSV (`contig\tM1,M2,...`).
pub fn load_contig_markers(
    path: &Path,
    contigs: &ContigIndex,
    model: &MarkerModel,
) -> Result<ContigMarkers, String> {
    let mut bytes = Vec::new();
    File::open(path)
        .map_err(|e| format!("Failed to open markers {}: {}", path.display(), e))?
        .read_to_end(&mut bytes)
        .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;

    let first_non_ws = bytes
        .iter()
        .copied()
        .find(|b| !matches!(b, b' ' | b'\t' | b'\n' | b'\r'));

    let mut per_contig: Vec<Vec<u16>> = vec![Vec::new(); contigs.names.len()];

    if first_non_ws == Some(b'{') {
        stream_contig_markers_json(&bytes, |cid, ms| {
            if let Some(&idx) = contigs.name_to_id.get(cid) {
                let slot = &mut per_contig[idx as usize];
                for m in ms {
                    if let Some(&mid) = model.marker_to_id.get(m) {
                        slot.push(mid);
                    }
                }
            }
        })?;
    } else {
        let text = std::str::from_utf8(&bytes)
            .map_err(|e| format!("Invalid UTF-8 in markers TSV {}: {}", path.display(), e))?;
        for line in text.lines() {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let mut parts = s.split('\t');
            let cid = match parts.next() {
                Some(c) => c.trim(),
                None => continue,
            };
            let rest = match parts.next() {
                Some(r) => r.trim(),
                None => continue,
            };
            if let Some(&idx) = contigs.name_to_id.get(cid) {
                let slot = &mut per_contig[idx as usize];
                for m in rest.split(',').map(str::trim).filter(|m| !m.is_empty()) {
                    if let Some(&mid) = model.marker_to_id.get(m) {
                        slot.push(mid);
                    }
                }
            }
        }
    }

    Ok(ContigMarkers::from_per_contig(
        contigs.names.len(),
        per_contig,
    ))
}

/// Loads one binner's `contig2bin.tsv` and filters bins below `min_input_bp`.
pub fn load_binner_tsv(
    path: &Path,
    binner_idx: u16,
    contigs: &ContigIndex,
    min_input_bp: u64,
) -> Result<(Vec<InputBin>, usize), String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open binner TSV {}: {}", path.display(), e))?;
    let reader = BufReader::with_capacity(256 * 1024, file);

    let mut raw_bins: HashMap<String, Vec<u32>> = HashMap::new();
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("Read error in {}: {}", path.display(), e))?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with('@') {
            continue;
        }
        let mut parts = s.split('\t');
        let cid = match parts.next() {
            Some(c) => c,
            None => continue,
        };
        let bid = match parts.next() {
            Some(b) if !b.is_empty() => b,
            _ => continue,
        };
        if matches!(cid, "contig_id" | "contig" | "sequence_id") {
            continue;
        }
        if let Some(&idx) = contigs.name_to_id.get(cid) {
            raw_bins.entry(bid.to_owned()).or_default().push(idx);
        }
    }

    let total_bins = raw_bins.len();
    let mut keys: Vec<String> = raw_bins.keys().cloned().collect();
    keys.sort();

    let mut out = Vec::new();
    for bin_name in keys {
        let mut idxs = raw_bins.remove(&bin_name).unwrap();
        idxs.sort_unstable();
        idxs.dedup();
        let total_bp: u64 = idxs.iter().map(|&c| contigs.lengths[c as usize] as u64).sum();
        if total_bp >= min_input_bp {
            out.push(InputBin {
                binner_idx,
                contigs: idxs,
                total_bp,
            });
        }
    }

    Ok((out, total_bins))
}

/// Writes `contig_id\tbin_id` sorted deterministically by contig name.
pub fn write_contig2bin_tsv(
    path: &Path,
    assignments: &[(u32, String)],
    contigs: &ContigIndex,
) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                format!("Failed to create output directory {}: {}", parent.display(), e)
            })?;
        }
    }
    let mut rows: Vec<(&str, &str)> = assignments
        .iter()
        .map(|(cid, bid)| (contigs.names[*cid as usize].as_str(), bid.as_str()))
        .collect();
    rows.sort_unstable_by(|a, b| a.0.cmp(b.0));

    let file = File::create(path)
        .map_err(|e| format!("Failed to create output {}: {}", path.display(), e))?;
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    for (cid, bid) in rows {
        writeln!(writer, "{}\t{}", cid, bid)
            .map_err(|e| format!("Write error in {}: {}", path.display(), e))?;
    }
    writer
        .flush()
        .map_err(|e| format!("Flush error in {}: {}", path.display(), e))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_fasta_and_tsv_contig_loading() {
        let fasta = b">ctg1 desc here\nACGTACGT\nTTAA\n>ctg2\nGGGG\n";
        let mut cursor = Cursor::new(&fasta[..]);
        let mut first = String::new();
        cursor.read_line(&mut first).unwrap();
        let idx = load_contigs_fasta(first, cursor).unwrap();
        assert_eq!(idx.names, vec!["ctg1", "ctg2"]);
        assert_eq!(idx.lengths, vec![12, 4]);

        let tsv = b"contig_id\tlength\nctg1\t1200\n# comment\nctg2\t4500\n";
        let mut cursor2 = Cursor::new(&tsv[..]);
        let mut first2 = String::new();
        cursor2.read_line(&mut first2).unwrap();
        let idx2 = load_contigs_tsv(first2, cursor2).unwrap();
        assert_eq!(idx2.names, vec!["ctg1", "ctg2"]);
        assert_eq!(idx2.lengths, vec![1200, 4500]);
    }
}
