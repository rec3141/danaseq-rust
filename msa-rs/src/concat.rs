//! Parallel multi-marker alignment, gap trimming, and supermatrix concatenation (`concat` subcommand).

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::io::{read_fasta, FastaRecord};
use crate::{align_records, AlignConfig};

/// Configuration for multi-marker supermatrix concatenation.
#[derive(Clone, Debug)]
pub struct ConcatConfig {
    pub align_cfg: AlignConfig,
    /// Maximum allowed gap fraction per column in each marker alignment before concatenation (default `0.5`).
    pub trim_gap: f64,
    /// Minimum number of markers present for a genome to be retained in the supermatrix.
    pub min_markers: usize,
    /// Optional delimiter used to strip gene suffix from sequence ID (e.g. `"__"` turns `genomeA__gene1` into `genomeA`).
    pub id_delim: Option<String>,
    /// Optional output path to exclude from marker discovery so reruns do not ingest their own supermatrix.
    pub exclude_path: Option<PathBuf>,
}

/// Summary statistics for a single marker family in `concat`.
#[derive(Clone, Debug)]
pub struct MarkerSummary {
    pub name: String,
    pub path: PathBuf,
    pub num_genomes: usize,
    pub dropped_duplicates: usize,
    pub raw_aligned_len: usize,
    pub trimmed_len: usize,
    pub sp_initial: f64,
    pub sp_final: f64,
    pub mean_conservation: f64,
    pub elapsed_secs: f64,
}

/// Result of multi-marker supermatrix concatenation.
#[derive(Clone, Debug)]
pub struct ConcatOutput {
    pub genome_ids: Vec<String>,
    pub supermatrix_seqs: Vec<Vec<u8>>,
    pub markers: Vec<MarkerSummary>,
    pub total_cols: usize,
    pub total_missing_cells: usize,
    pub total_secs: f64,
}

fn is_fasta_file(path: &Path) -> bool {
    let name = match path.file_name().and_then(|s| s.to_str()) {
        Some(n) => n.to_ascii_lowercase(),
        None => return false,
    };
    let stem = name.strip_suffix(".gz").unwrap_or(&name);
    stem.ends_with(".fa")
        || stem.ends_with(".faa")
        || stem.ends_with(".fna")
        || stem.ends_with(".fasta")
        || stem.ends_with(".fas")
}

fn marker_name_from_path(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("marker");
    let no_gz = name.strip_suffix(".gz").unwrap_or(name);
    for ext in [".fasta", ".faa", ".fna", ".fas", ".fa"] {
        if let Some(s) = no_gz.strip_suffix(ext) {
            return s.to_string();
        }
    }
    no_gz.to_string()
}

fn extract_genome_id(seq_id: &str, delim: Option<&str>) -> String {
    if let Some(d) = delim {
        if !d.is_empty() {
            if let Some((prefix, _)) = seq_id.rsplit_once(d) {
                if !prefix.is_empty() {
                    return prefix.to_string();
                }
            }
        }
    }
    seq_id.to_string()
}

/// Deduplicates multiple copies of the same marker within one genome by retaining the longest copy.
/// Returns `(deduplicated_records, dropped_duplicate_count)`.
fn deduplicate_by_genome(records: Vec<FastaRecord>, delim: Option<&str>) -> (Vec<FastaRecord>, usize) {
    let mut best: BTreeMap<String, FastaRecord> = BTreeMap::new();
    let mut dropped = 0usize;
    for mut rec in records {
        let gid = extract_genome_id(&rec.id, delim);
        rec.id = gid.clone();
        rec.header = gid.clone();
        match best.get(&gid) {
            Some(prev) => {
                dropped += 1;
                if rec.seq.len() > prev.seq.len() {
                    best.insert(gid, rec);
                }
            }
            None => {
                best.insert(gid, rec);
            }
        }
    }
    (best.into_values().collect(), dropped)
}

struct AlignedMarker {
    summary: MarkerSummary,
    seqs_by_genome: BTreeMap<String, Vec<u8>>,
}

fn same_file_path(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    if let (Ok(ca), Ok(cb)) = (fs::canonicalize(a), fs::canonicalize(b)) {
        return ca == cb;
    }
    let norm = |p: &Path| -> Option<(PathBuf, std::ffi::OsString)> {
        let fname = p.file_name()?.to_os_string();
        let parent = p
            .parent()
            .filter(|par| !par.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        Some((fs::canonicalize(parent).ok()?, fname))
    };
    match (norm(a), norm(b)) {
        (Some(na), Some(nb)) => na == nb,
        _ => false,
    }
}

/// Aligns all marker FASTA files in `markers_dir` in parallel, trims gap-heavy columns,
/// pads missing markers with `'-'`, and concatenates all genomes into a supermatrix.
pub fn run_concat(markers_dir: &Path, cfg: &ConcatConfig) -> io::Result<ConcatOutput> {
    let t_all = Instant::now();
    let mut files: Vec<PathBuf> = Vec::new();
    for entry in fs::read_dir(markers_dir)? {
        let entry = entry?;
        let path = entry.path();
        if path.is_file() && is_fasta_file(&path) {
            if cfg
                .exclude_path
                .as_deref()
                .is_some_and(|ex| same_file_path(&path, ex))
            {
                continue;
            }
            files.push(path);
        }
    }
    files.sort();
    if files.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("no FASTA marker files found in {}", markers_dir.display()),
        ));
    }

    let n_files = files.len();
    let threads = cfg.align_cfg.threads.max(1).min(n_files);
    // Run each marker single-threaded while parallelizing across markers when multiple markers exist;
    // when a single marker is present, give all threads to that marker.
    let inner_threads = if n_files == 1 {
        cfg.align_cfg.threads.max(1)
    } else {
        1
    };

    let mut per_marker_cfg = cfg.align_cfg.clone();
    per_marker_cfg.threads = inner_threads;
    per_marker_cfg.trim_gap = Some(cfg.trim_gap);

    let next_idx = AtomicUsize::new(0);
    let mut results: Vec<Option<io::Result<AlignedMarker>>> = (0..n_files).map(|_| None).collect();

    if threads <= 1 {
        for (i, path) in files.iter().enumerate() {
            results[i] = Some(align_single_marker(
                path,
                &per_marker_cfg,
                cfg.id_delim.as_deref(),
            ));
        }
    } else {
        let mut slot_vecs: Vec<Vec<(usize, io::Result<AlignedMarker>)>> = Vec::with_capacity(threads);
        std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(threads);
            let files_ref = &files;
            let cfg_ref = &per_marker_cfg;
            let delim_ref = cfg.id_delim.as_deref();
            let next_ref = &next_idx;

            for _ in 0..threads {
                handles.push(s.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= files_ref.len() {
                            break;
                        }
                        let res = align_single_marker(&files_ref[idx], cfg_ref, delim_ref);
                        local.push((idx, res));
                    }
                    local
                }));
            }
            for h in handles {
                slot_vecs.push(h.join().expect("concat worker panicked"));
            }
        });
        for local in slot_vecs {
            for (idx, res) in local {
                results[idx] = Some(res);
            }
        }
    }

    let mut aligned_markers: Vec<AlignedMarker> = Vec::with_capacity(n_files);
    for slot in results {
        let m = slot.expect("missing marker result")?;
        if m.summary.dropped_duplicates > 0 {
            eprintln!(
                "[msa-rs] warning: marker '{}' deduplicated {} duplicate sequence(s) sharing a genome ID (kept longest copy per genome)",
                m.summary.name, m.summary.dropped_duplicates
            );
        }
        if m.summary.trimmed_len > 0 {
            aligned_markers.push(m);
        }
    }

    // Collect union of all genome IDs and count present markers per genome.
    let mut genome_marker_counts: BTreeMap<String, usize> = BTreeMap::new();
    for m in &aligned_markers {
        for gid in m.seqs_by_genome.keys() {
            *genome_marker_counts.entry(gid.clone()).or_insert(0) += 1;
        }
    }

    let retained_genomes: BTreeSet<String> = genome_marker_counts
        .into_iter()
        .filter(|&(_, cnt)| cnt >= cfg.min_markers.max(1))
        .map(|(gid, _)| gid)
        .collect();

    let total_cols: usize = aligned_markers.iter().map(|m| m.summary.trimmed_len).sum();
    let genome_ids: Vec<String> = retained_genomes.into_iter().collect();
    let mut supermatrix_seqs: Vec<Vec<u8>> = genome_ids
        .iter()
        .map(|_| Vec::with_capacity(total_cols))
        .collect();

    let mut total_missing_cells: usize = 0;

    for m in &aligned_markers {
        let width = m.summary.trimmed_len;
        for (gi, gid) in genome_ids.iter().enumerate() {
            if let Some(seq) = m.seqs_by_genome.get(gid) {
                supermatrix_seqs[gi].extend_from_slice(seq);
            } else {
                let new_len = supermatrix_seqs[gi].len() + width;
                supermatrix_seqs[gi].resize(new_len, b'-');
                total_missing_cells += width;
            }
        }
    }

    let summaries: Vec<MarkerSummary> = aligned_markers.into_iter().map(|m| m.summary).collect();
    let total_secs = t_all.elapsed().as_secs_f64();

    Ok(ConcatOutput {
        genome_ids,
        supermatrix_seqs,
        markers: summaries,
        total_cols,
        total_missing_cells,
        total_secs,
    })
}

fn align_single_marker(
    path: &Path,
    cfg: &AlignConfig,
    id_delim: Option<&str>,
) -> io::Result<AlignedMarker> {
    let t0 = Instant::now();
    let raw_records = read_fasta(path)?;
    let (records, dropped_duplicates) = deduplicate_by_genome(raw_records, id_delim);
    let name = marker_name_from_path(path);

    if records.is_empty() {
        return Ok(AlignedMarker {
            summary: MarkerSummary {
                name,
                path: path.to_path_buf(),
                num_genomes: 0,
                dropped_duplicates,
                raw_aligned_len: 0,
                trimmed_len: 0,
                sp_initial: 0.0,
                sp_final: 0.0,
                mean_conservation: 0.0,
                elapsed_secs: t0.elapsed().as_secs_f64(),
            },
            seqs_by_genome: BTreeMap::new(),
        });
    }

    let out = align_records(&records, cfg);
    let mut seqs_by_genome = BTreeMap::new();
    for (rec, aln) in records.iter().zip(out.aligned_ascii.into_iter()) {
        seqs_by_genome.insert(rec.id.clone(), aln);
    }

    let summary = MarkerSummary {
        name,
        path: path.to_path_buf(),
        num_genomes: records.len(),
        dropped_duplicates,
        raw_aligned_len: out.pre_trim_len,
        trimmed_len: out.post_trim_len,
        sp_initial: out.refine_stats.initial_sp,
        sp_final: out.refine_stats.final_sp,
        mean_conservation: out.metrics.mean_conservation,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    };

    Ok(AlignedMarker {
        summary,
        seqs_by_genome,
    })
}
