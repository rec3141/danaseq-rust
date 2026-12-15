//! Pure-Rust FASTA filtering, per-bin FASTA extraction, and unbinned star-metric calculation.

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::os::unix::fs::MetadataExt;
use std::path::{Component, Path, PathBuf};

/// Streams a FASTA file and writes only contigs with length `>= min_len` to `out_path`.
/// Returns `(kept_contigs, kept_bp, total_contigs, total_bp)`.
pub fn filter_fasta_min_len(
    in_path: &Path,
    out_path: &Path,
    min_len: usize,
) -> Result<(usize, u64, usize, u64), String> {
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent)
            .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
    }
    let reader = BufReader::with_capacity(
        1 << 18,
        File::open(in_path).map_err(|e| format!("failed to open {}: {}", in_path.display(), e))?,
    );
    let mut writer = BufWriter::with_capacity(
        1 << 18,
        File::create(out_path)
            .map_err(|e| format!("failed to create {}: {}", out_path.display(), e))?,
    );

    let mut cur_hdr = String::new();
    let mut cur_seq = String::new();
    let mut kept_n = 0usize;
    let mut kept_bp = 0u64;
    let mut tot_n = 0usize;
    let mut tot_bp = 0u64;

    let flush_record = |hdr: &str,
                        seq: &str,
                        w: &mut BufWriter<File>,
                        kept_n: &mut usize,
                        kept_bp: &mut u64,
                        tot_n: &mut usize,
                        tot_bp: &mut u64|
     -> Result<(), String> {
        if hdr.is_empty() {
            return Ok(());
        }
        let len = seq.len();
        *tot_n += 1;
        *tot_bp += len as u64;
        if len >= min_len {
            *kept_n += 1;
            *kept_bp += len as u64;
            writeln!(w, ">{}", hdr).map_err(|e| e.to_string())?;
            for chunk in seq.as_bytes().chunks(80) {
                w.write_all(chunk).map_err(|e| e.to_string())?;
                w.write_all(b"\n").map_err(|e| e.to_string())?;
            }
        }
        Ok(())
    };

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("read error in {}: {}", in_path.display(), e))?;
        if let Some(rest) = line.strip_prefix('>') {
            flush_record(
                &cur_hdr,
                &cur_seq,
                &mut writer,
                &mut kept_n,
                &mut kept_bp,
                &mut tot_n,
                &mut tot_bp,
            )?;
            cur_hdr.clear();
            cur_hdr.push_str(rest.trim());
            cur_seq.clear();
        } else {
            cur_seq.push_str(line.trim());
        }
    }
    flush_record(
        &cur_hdr,
        &cur_seq,
        &mut writer,
        &mut kept_n,
        &mut kept_bp,
        &mut tot_n,
        &mut tot_bp,
    )?;
    writer.flush().map_err(|e| e.to_string())?;
    Ok((kept_n, kept_bp, tot_n, tot_bp))
}

/// Reads contig lengths (`contig_id -> bp`) from a FASTA file.
pub fn read_fasta_lengths(path: &Path) -> Result<HashMap<String, u64>, String> {
    let reader = BufReader::with_capacity(
        1 << 18,
        File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?,
    );
    let mut lengths = HashMap::new();
    let mut cur_id: Option<String> = None;
    let mut cur_len = 0u64;

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                lengths.insert(id, cur_len);
            }
            let id = rest.trim().split_whitespace().next().unwrap_or("").to_string();
            cur_id = Some(id);
            cur_len = 0;
        } else {
            cur_len += line.trim().len() as u64;
        }
    }
    if let Some(id) = cur_id.take() {
        lengths.insert(id, cur_len);
    }
    Ok(lengths)
}

/// Reads a `contig_id\tbin_id` TSV (skipping comments and header lines) into a map.
pub fn read_contig2bin(path: &Path) -> Result<HashMap<String, String>, String> {
    let reader = BufReader::new(
        File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?,
    );
    let mut map = HashMap::new();
    for (idx, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with('@') {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let cid = match parts.next() {
            Some(c) => c.trim(),
            None => continue,
        };
        let bid = match parts.next() {
            Some(b) => b.trim(),
            None => continue,
        };
        if idx == 0
            && (cid.eq_ignore_ascii_case("contig")
                || cid.eq_ignore_ascii_case("contig_id")
                || cid.eq_ignore_ascii_case("contigname")
                || cid.eq_ignore_ascii_case("sequence_id"))
        {
            continue;
        }
        if !cid.is_empty() && !bid.is_empty() {
            map.insert(cid.to_string(), bid.to_string());
        }
    }
    Ok(map)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn resolve_path_follow(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let norm = normalize_lexical(&abs);
    let mut cur = norm.as_path();
    let mut tail = Vec::new();
    while !cur.exists() {
        if let Some(name) = cur.file_name() {
            tail.push(name.to_os_string());
        }
        match cur.parent() {
            Some(parent) if parent != cur => cur = parent,
            _ => break,
        }
    }
    let mut base = fs::canonicalize(cur).unwrap_or_else(|_| cur.to_path_buf());
    for seg in tail.into_iter().rev() {
        base.push(seg);
    }
    normalize_lexical(&base)
}

fn canonical_entry_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    match (abs.parent(), abs.file_name()) {
        (Some(parent), Some(name)) => resolve_path_follow(parent).join(name),
        _ => resolve_path_follow(&abs),
    }
}

fn paths_collide(a: &Path, b: &Path) -> bool {
    let a_entry = canonical_entry_path(a);
    let a_canon = resolve_path_follow(a);
    let b_entry = canonical_entry_path(b);
    let b_canon = resolve_path_follow(b);
    if a_entry == b_entry || a_entry == b_canon || a_canon == b_canon || a_canon == b_entry {
        return true;
    }
    let a_meta = fs::metadata(a).ok().map(|m| (m.dev(), m.ino()));
    let b_meta = fs::metadata(b).ok().map(|m| (m.dev(), m.ino()));
    if a_meta.is_some() && a_meta == b_meta {
        return true;
    }
    let a_lmeta = fs::symlink_metadata(a).ok().map(|m| (m.dev(), m.ino()));
    let b_lmeta = fs::symlink_metadata(b).ok().map(|m| (m.dev(), m.ino()));
    if a_lmeta.is_some() && (a_lmeta == b_lmeta || a_lmeta == b_meta) {
        return true;
    }
    if b_lmeta.is_some() && b_lmeta == a_meta {
        return true;
    }
    false
}

/// Extracts per-bin FASTA files (`<bins_dir>/<bin_id>.fa`) from `fasta_path` + `c2b_path`.
/// Returns `(num_bins_written, num_contigs_written, total_bp_written)`.
#[cfg(test)]
pub fn extract_bins_fasta(
    fasta_path: &Path,
    c2b_path: &Path,
    bins_dir: &Path,
) -> Result<(usize, usize, u64), String> {
    extract_bins_fasta_protected(fasta_path, c2b_path, bins_dir, &[fasta_path, c2b_path])
}

/// Extracts per-bin FASTA files while preserving subdirectories, non-`.fa` sentinels,
/// and every path listed in `protected_paths`.
pub fn extract_bins_fasta_protected(
    fasta_path: &Path,
    c2b_path: &Path,
    bins_dir: &Path,
    protected_paths: &[&Path],
) -> Result<(usize, usize, u64), String> {
    let c2b = read_contig2bin(c2b_path)?;

    // Group contig sequences by bin on a single pass over the FASTA file before touching bins_dir.
    let mut bin_seqs: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();
    let mut n_contigs = 0usize;
    let mut total_bp = 0u64;

    if !c2b.is_empty() {
        let reader = BufReader::with_capacity(
            1 << 18,
            File::open(fasta_path)
                .map_err(|e| format!("failed to open {}: {}", fasta_path.display(), e))?,
        );

        let mut cur_id: Option<String> = None;
        let mut cur_bin: Option<String> = None;
        let mut cur_seq = String::new();

        let flush = |id: Option<String>,
                     bin: Option<String>,
                     seq: &mut String,
                     bins: &mut BTreeMap<String, Vec<(String, String)>>,
                     n_contigs: &mut usize,
                     total_bp: &mut u64| {
            if let (Some(cid), Some(bid)) = (id, bin) {
                *n_contigs += 1;
                *total_bp += seq.len() as u64;
                bins.entry(bid).or_default().push((cid, std::mem::take(seq)));
            } else {
                seq.clear();
            }
        };

        for line_res in reader.lines() {
            let line =
                line_res.map_err(|e| format!("read error in {}: {}", fasta_path.display(), e))?;
            if let Some(rest) = line.strip_prefix('>') {
                flush(
                    cur_id.take(),
                    cur_bin.take(),
                    &mut cur_seq,
                    &mut bin_seqs,
                    &mut n_contigs,
                    &mut total_bp,
                );
                let id = rest.trim().split_whitespace().next().unwrap_or("");
                if let Some(bid) = c2b.get(id) {
                    cur_id = Some(id.to_string());
                    cur_bin = Some(bid.clone());
                }
            } else if cur_bin.is_some() {
                cur_seq.push_str(line.trim());
            }
        }
        flush(
            cur_id.take(),
            cur_bin.take(),
            &mut cur_seq,
            &mut bin_seqs,
            &mut n_contigs,
            &mut total_bp,
        );
    }

    // Validate planned per-bin output paths against protected inputs before mutating bins_dir.
    let mut planned_outputs: Vec<(PathBuf, &Vec<(String, String)>)> =
        Vec::with_capacity(bin_seqs.len());
    for (bid, entries) in &bin_seqs {
        let safe_name: String = bid
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '_' || c == '-' || c == '.' {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        let out_fa = bins_dir.join(format!("{}.fa", safe_name));
        for prot in protected_paths {
            if paths_collide(&out_fa, prot) {
                return Err(format!(
                    "refusing to overwrite protected input {} with bin FASTA {}",
                    prot.display(),
                    out_fa.display()
                ));
            }
        }
        planned_outputs.push((out_fa, entries));
    }

    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("failed to create {}: {}", bins_dir.display(), e))?;

    // Remove only stale `.fa` bin files directly inside `bins_dir`, preserving subdirectories,
    // non-`.fa` sentinels, and protected inputs.
    if let Ok(entries) = fs::read_dir(bins_dir) {
        for entry in entries.flatten() {
            let p = entry.path();
            let is_fa = p
                .extension()
                .and_then(|e| e.to_str())
                .map(|e| e.eq_ignore_ascii_case("fa"))
                .unwrap_or(false);
            if !is_fa {
                continue;
            }
            let Ok(lmeta) = fs::symlink_metadata(&p) else {
                continue;
            };
            if lmeta.is_dir() {
                continue;
            }
            if protected_paths.iter().any(|prot| paths_collide(&p, prot)) {
                continue;
            }
            fs::remove_file(&p)
                .map_err(|e| format!("failed to remove stale bin file {}: {}", p.display(), e))?;
        }
    }

    for (out_fa, entries) in planned_outputs {
        let mut w = BufWriter::with_capacity(
            1 << 16,
            File::create(&out_fa)
                .map_err(|e| format!("failed to create {}: {}", out_fa.display(), e))?,
        );
        for (cid, seq) in entries {
            writeln!(w, ">{}", cid).map_err(|e| e.to_string())?;
            for chunk in seq.as_bytes().chunks(80) {
                w.write_all(chunk).map_err(|e| e.to_string())?;
                w.write_all(b"\n").map_err(|e| e.to_string())?;
            }
        }
        w.flush().map_err(|e| e.to_string())?;
    }

    Ok((bin_seqs.len(), n_contigs, total_bp))
}

/// Reads total average depth per contig from a MetaBAT2 JGI `depths.txt` or 2-column TSV.
pub fn read_total_depths(path: &Path) -> Result<HashMap<String, f64>, String> {
    let reader = BufReader::new(
        File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?,
    );
    let mut map = HashMap::new();
    let mut is_jgi = false;
    for (idx, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if idx == 0 {
            if cols.len() >= 3 && cols[0].eq_ignore_ascii_case("contigname") {
                is_jgi = true;
                continue;
            }
            if cols.len() >= 2 && cols[1].parse::<f64>().is_err() {
                continue;
            }
        }
        let cid = cols[0].trim();
        if is_jgi && cols.len() >= 3 {
            if let Ok(d) = cols[2].trim().parse::<f64>() {
                map.insert(cid.to_string(), d.max(0.0));
            }
        } else if cols.len() >= 2 {
            let mut sum = 0.0f64;
            let mut any = false;
            for c in &cols[1..] {
                if let Ok(v) = c.trim().parse::<f64>() {
                    sum += v.max(0.0);
                    any = true;
                }
            }
            if any {
                map.insert(cid.to_string(), sum);
            }
        }
    }
    Ok(map)
}

#[derive(Debug, Clone)]
pub struct StarMetrics {
    pub n_bins: usize,
    pub contigs_total: usize,
    pub contigs_binned: usize,
    pub ctg_out_pct: f64,
    pub bp_total: u64,
    pub bp_binned: u64,
    pub bp_out_pct: f64,
    pub depth_proxy_out_pct: f64,
}

/// Computes unbinned star-metrics (`ctg_out`, `bp_out`, `depth_proxy_out`) for a `contig2bin.tsv`
/// over all contigs in `fasta_path` with length `>= min_len`.
pub fn compute_star_metrics(
    fasta_path: &Path,
    depths_path: Option<&Path>,
    c2b_path: &Path,
    min_len: u64,
) -> Result<StarMetrics, String> {
    let lengths = read_fasta_lengths(fasta_path)?;
    let depths = match depths_path {
        Some(p) => read_total_depths(p)?,
        None => HashMap::new(),
    };
    let c2b = read_contig2bin(c2b_path)?;

    let mut bins = std::collections::HashSet::new();
    let mut contigs_total = 0usize;
    let mut contigs_binned = 0usize;
    let mut bp_total = 0u64;
    let mut bp_binned = 0u64;
    let mut rp_total = 0.0f64;
    let mut rp_binned = 0.0f64;

    for (cid, &len) in &lengths {
        if len < min_len {
            continue;
        }
        contigs_total += 1;
        bp_total += len;
        let d = depths.get(cid).copied().unwrap_or(1.0);
        let rp = (len as f64) * d;
        rp_total += rp;

        if let Some(bid) = c2b.get(cid) {
            bins.insert(bid.as_str());
            contigs_binned += 1;
            bp_binned += len;
            rp_binned += rp;
        }
    }

    let ctg_out_pct = if contigs_total > 0 {
        100.0 * ((contigs_total - contigs_binned) as f64) / (contigs_total as f64)
    } else {
        0.0
    };
    let bp_out_pct = if bp_total > 0 {
        100.0 * ((bp_total - bp_binned) as f64) / (bp_total as f64)
    } else {
        0.0
    };
    let depth_proxy_out_pct = if rp_total > 0.0 {
        100.0 * (rp_total - rp_binned) / rp_total
    } else {
        0.0
    };

    Ok(StarMetrics {
        n_bins: bins.len(),
        contigs_total,
        contigs_binned,
        ctg_out_pct,
        bp_total,
        bp_binned,
        bp_out_pct,
        depth_proxy_out_pct,
    })
}
