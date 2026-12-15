//! Multi-threaded idempotent ingestion engine (`DB_INTEGRATION` / `import_all.py` replacement).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use crate::io::write_string_file;
use crate::json::JsonVal;
use crate::parsers::{
    parse_annotation_gff, parse_annotation_tsv, parse_fasta_ids, parse_kraken_report,
    parse_kraken_tsv, parse_lengths_file, parse_mapping_file, parse_protein_hits_file,
    parse_sketch_tsv, parse_tetra_lrn, AnnotRow, KrakenReportRow, KrakenRow, LocusRow, MappingRow,
    ParsedProteinFile, ReadContigRow, ReadLengthRow, SketchRow, StatsRow, TetraRow,
};
use crate::sqlite::{ensure_schema, ensure_tetra_table, SqliteDb, CANONICAL_TETRA_COLS};

#[derive(Debug, Clone)]
pub struct IngestConfig {
    pub input: PathBuf,
    pub db_name: String,
    pub threads: usize,
    pub snapshot_dir: Option<PathBuf>,
    pub no_sqlite: bool,
    pub force_reparse: bool,
    pub watch_secs: Option<u64>,
    pub min_file_age_secs: u64,
}

#[derive(Debug, Default, Clone)]
pub struct IngestStats {
    pub barcodes: usize,
    pub files_imported: usize,
    pub kraken_rows: usize,
    pub krakenreport_rows: usize,
    pub sketch_rows: usize,
    pub tetra_rows: usize,
    pub length_rows: usize,
    pub annot_rows: usize,
    pub stats_rows: usize,
    pub locus_rows: usize,
    pub read_contig_rows: usize,
    pub mapping_rows: usize,
    pub protein_hit_rows: usize,
    pub protein_annot_rows: usize,
    pub protein_search_rows: usize,
    pub chunks_updated: usize,
    pub elapsed_secs: f64,
}

impl IngestStats {
    pub fn total_rows(&self) -> usize {
        self.kraken_rows
            + self.krakenreport_rows
            + self.sketch_rows
            + self.tetra_rows
            + self.length_rows
            + self.annot_rows
            + self.stats_rows
            + self.locus_rows
            + self.read_contig_rows
            + self.mapping_rows
            + self.protein_hit_rows
            + self.protein_annot_rows
            + self.protein_search_rows
    }

    pub fn add(&mut self, other: &IngestStats) {
        self.barcodes += other.barcodes;
        self.files_imported += other.files_imported;
        self.kraken_rows += other.kraken_rows;
        self.krakenreport_rows += other.krakenreport_rows;
        self.sketch_rows += other.sketch_rows;
        self.tetra_rows += other.tetra_rows;
        self.length_rows += other.length_rows;
        self.annot_rows += other.annot_rows;
        self.stats_rows += other.stats_rows;
        self.locus_rows += other.locus_rows;
        self.read_contig_rows += other.read_contig_rows;
        self.mapping_rows += other.mapping_rows;
        self.protein_hit_rows += other.protein_hit_rows;
        self.protein_annot_rows += other.protein_annot_rows;
        self.protein_search_rows += other.protein_search_rows;
        self.chunks_updated += other.chunks_updated;
    }
}

#[derive(Debug, Default)]
struct ChunkAccum {
    flowcell: String,
    lengths_reads: i64,
    lengths_bases: i64,
    annot_reads: i64,
    annot_bases: i64,
    lrn_reads: i64,
    n_classified: i64,
    n_sketch_classified: i64,
    n_genes: i64,
    n_mappings: i64,
    n_protein_hits: i64,
}

impl ChunkAccum {
    /// Resolves `(n_reads, total_bases)` with consistent source precedence:
    /// `lengths` > `annotation` > `tetra_lrn`.
    fn resolved_reads_bases(&self) -> (i64, i64) {
        if self.lengths_reads > 0 {
            (self.lengths_reads, self.lengths_bases)
        } else if self.annot_reads > 0 {
            (self.annot_reads, self.annot_bases)
        } else {
            (self.lrn_reads, 0)
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FileStamp {
    pub(crate) len: u64,
    pub(crate) mtime_secs: i64,
    pub(crate) mtime_nanos: i64,
}

fn file_stamp(path: &Path) -> Option<FileStamp> {
    let meta = fs::metadata(path).ok()?;
    let mtime = meta.modified().ok()?;
    let (secs, nanos) = match mtime.duration_since(UNIX_EPOCH) {
        Ok(d) => (d.as_secs() as i64, d.subsec_nanos() as i64),
        Err(e) => {
            let d = e.duration();
            (-(d.as_secs() as i64), -(d.subsec_nanos() as i64))
        }
    };
    Some(FileStamp {
        len: meta.len(),
        mtime_secs: secs,
        mtime_nanos: nanos,
    })
}

fn stamp_to_system_time(stamp: FileStamp) -> SystemTime {
    if stamp.mtime_secs >= 0 && stamp.mtime_nanos >= 0 {
        UNIX_EPOCH + Duration::new(stamp.mtime_secs as u64, stamp.mtime_nanos as u32)
    } else {
        let secs = stamp.mtime_secs.unsigned_abs();
        let nanos = stamp.mtime_nanos.unsigned_abs() as u32;
        UNIX_EPOCH.checked_sub(Duration::new(secs, nanos)).unwrap_or(UNIX_EPOCH)
    }
}

fn is_already_imported(
    imported: &HashMap<String, Option<FileStamp>>,
    rel: &str,
    path: &Path,
) -> bool {
    match imported.get(rel) {
        None => false,
        Some(None) => true,
        Some(Some(logged)) => file_stamp(path) == Some(*logged),
    }
}

fn is_temp_or_hidden(path: &Path) -> bool {
    let Some(name) = path.file_name().and_then(|s| s.to_str()) else {
        return true;
    };
    name.starts_with('.')
        || name.ends_with(".tmp")
        || name.ends_with(".part")
        || name.ends_with(".partial")
        || name.ends_with(".swp")
        || name.ends_with('~')
}

/// Returns `Some(stamp)` if `path` is ready for ingestion under the configured settle policy
/// (`min_file_age_secs` and watch-mode matching prior size/mtime observation), or `None` if it
/// may still be written.
fn check_file_settled(
    path: &Path,
    min_age_secs: u64,
    watch_prev: Option<&HashMap<PathBuf, FileStamp>>,
    watch_next: Option<&mut HashMap<PathBuf, FileStamp>>,
) -> Option<FileStamp> {
    let stamp = file_stamp(path)?;
    if let Some(next_map) = watch_next {
        next_map.insert(path.to_path_buf(), stamp);
    }
    if min_age_secs > 0 || watch_prev.is_some() {
        if stamp.len == 0 {
            return None;
        }
    }
    if min_age_secs > 0 {
        let now = SystemTime::now();
        let mtime = stamp_to_system_time(stamp);
        match now.duration_since(mtime) {
            Ok(age) if age >= Duration::from_secs(min_age_secs) => {}
            _ => return None,
        }
    }
    if let Some(prev_map) = watch_prev {
        match prev_map.get(path) {
            Some(&prev_stamp) if prev_stamp == stamp => {}
            _ => return None,
        }
    }
    Some(stamp)
}

fn stamp_unchanged(path: &Path, before: FileStamp) -> bool {
    file_stamp(path).map(|after| after == before).unwrap_or(false)
}

enum ParseJob {
    KrakenTsv { rel: String, path: PathBuf, chunk: String, stamp: FileStamp },
    KrakenReport { rel: String, path: PathBuf, stamp: FileStamp },
    Sketch { rel: String, path: PathBuf, chunk: String, stamp: FileStamp },
    TetraLrn { rel: String, path: PathBuf, chunk: String, expected_cols: usize, stamp: FileStamp },
    TetraLengths { rel: String, path: PathBuf, chunk: String, stamp: FileStamp },
    Annotation {
        rel_tsv: String,
        rel_gff: String,
        tsv_path: PathBuf,
        gff_path: PathBuf,
        fa_path: Option<PathBuf>,
        fileid: String,
        is_bakta: bool,
        tsv_stamp: FileStamp,
        gff_stamp: FileStamp,
    },
    Mapping { rel: String, path: PathBuf, reference: String, chunk: String, stamp: FileStamp },
    Protein { rel: String, path: PathBuf, stamp: FileStamp },
}

enum ParsedPayload {
    KrakenTsv { rel: String, chunk: String, stamp: FileStamp, rows: Vec<KrakenRow> },
    KrakenReport { rel: String, stamp: FileStamp, rows: Vec<KrakenReportRow> },
    Sketch { rel: String, chunk: String, stamp: FileStamp, rows: Vec<SketchRow> },
    TetraLrn { rel: String, chunk: String, stamp: FileStamp, rows: Vec<TetraRow> },
    TetraLengths { rel: String, chunk: String, stamp: FileStamp, rows: Vec<ReadLengthRow> },
    Annotation {
        rel_tsv: String,
        rel_gff: String,
        chunk: String,
        tsv_stamp: FileStamp,
        gff_stamp: FileStamp,
        annots: Vec<AnnotRow>,
        stats: Vec<StatsRow>,
        locus: Vec<LocusRow>,
        rcm: Vec<ReadContigRow>,
    },
    Mapping { rel: String, chunk: String, stamp: FileStamp, rows: Vec<MappingRow> },
    Protein { pf: ParsedProteinFile, stamp: FileStamp },
}

fn is_barcode_dir(dir: &Path) -> bool {
    for sub in ["kraken", "sketch", "tetra", "bakta", "prokka", "map", "hmm", "protdb"] {
        if dir.join(sub).is_dir() {
            return true;
        }
    }
    false
}

/// Discover barcode directories from either a single barcode directory,
/// a flowcell directory (`<flowcell>/barcode*`), or a run root (`<root>/<flowcell>/barcode*`).
pub fn discover_barcode_dirs(input: &Path) -> Vec<PathBuf> {
    if is_barcode_dir(input) {
        return vec![input.to_path_buf()];
    }
    let mut found = Vec::new();
    let Ok(rd1) = fs::read_dir(input) else {
        return found;
    };
    let mut level1: Vec<PathBuf> = rd1.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
    level1.sort();
    for d1 in level1 {
        let name1 = d1.file_name().and_then(|s| s.to_str()).unwrap_or("");
        if name1.starts_with("barcode") && is_barcode_dir(&d1) {
            found.push(d1);
            continue;
        }
        if let Ok(rd2) = fs::read_dir(&d1) {
            let mut level2: Vec<PathBuf> =
                rd2.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
            level2.sort();
            for d2 in level2 {
                let name2 = d2.file_name().and_then(|s| s.to_str()).unwrap_or("");
                if name2.starts_with("barcode") && is_barcode_dir(&d2) {
                    found.push(d2);
                }
            }
        }
    }
    found
}

fn rel_string(base: &Path, path: &Path) -> String {
    path.strip_prefix(base)
        .unwrap_or(path)
        .to_string_lossy()
        .replace('\\', "/")
}

fn chunk_from_stem(path: &Path) -> String {
    let fname = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    for suf in [
        ".sendsketch_reads.tsv.gz",
        ".sendsketch_reads.tsv",
        ".tsv.gz",
        ".tsv",
        ".report.gz",
        ".report",
        ".lrn.gz",
        ".lrn",
        ".lengths.gz",
        ".lengths",
    ] {
        if let Some(stem) = fname.strip_suffix(suf) {
            return stem.to_string();
        }
    }
    path.file_stem().and_then(|s| s.to_str()).unwrap_or(fname).to_string()
}

fn list_sorted_files(dir: &Path) -> Vec<PathBuf> {
    let Ok(rd) = fs::read_dir(dir) else {
        return Vec::new();
    };
    let mut out: Vec<PathBuf> = rd
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.is_file() && !is_temp_or_hidden(p))
        .collect();
    out.sort();
    out
}

fn read_or_default_tnfs(barcode_dir: &Path) -> Vec<String> {
    let tnfs_path = barcode_dir.join("tnfs.txt");
    if let Ok(text) = fs::read_to_string(&tnfs_path) {
        if let Some(first_line) = text.lines().next() {
            let cols: Vec<String> = first_line
                .split('\t')
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
                .collect();
            if cols.len() >= 2 {
                return cols;
            }
        }
    }
    CANONICAL_TETRA_COLS.iter().map(|s| (*s).to_string()).collect()
}

/// Collect all pending settled parse jobs for one barcode directory.
fn collect_jobs(
    barcode_dir: &Path,
    imported: &HashMap<String, Option<FileStamp>>,
    tnfs: &[String],
    min_age_secs: u64,
    watch_prev: Option<&HashMap<PathBuf, FileStamp>>,
    mut watch_next: Option<&mut HashMap<PathBuf, FileStamp>>,
) -> Vec<ParseJob> {
    let mut jobs = Vec::new();

    // 1. kraken/*.tsv and kraken/*.report
    for p in list_sorted_files(&barcode_dir.join("kraken")) {
        let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
        let rel = rel_string(barcode_dir, &p);
        if is_already_imported(imported, &rel, &p) {
            continue;
        }
        if name.ends_with(".tsv") || name.ends_with(".tsv.gz") {
            let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
                continue;
            };
            let chunk = chunk_from_stem(&p);
            jobs.push(ParseJob::KrakenTsv { rel, path: p, chunk, stamp });
        } else if name.ends_with(".report") || name.ends_with(".report.gz") {
            let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
                continue;
            };
            jobs.push(ParseJob::KrakenReport { rel, path: p, stamp });
        }
    }

    // 2. sketch/*.sendsketch_reads.tsv (or *.tsv)
    for p in list_sorted_files(&barcode_dir.join("sketch")) {
        let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
        if !(name.ends_with(".sendsketch_reads.tsv")
            || name.ends_with(".sendsketch_reads.tsv.gz")
            || name.ends_with(".tsv")
            || name.ends_with(".tsv.gz"))
        {
            continue;
        }
        let rel = rel_string(barcode_dir, &p);
        if is_already_imported(imported, &rel, &p) {
            continue;
        }
        let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
            continue;
        };
        let chunk = chunk_from_stem(&p);
        jobs.push(ParseJob::Sketch { rel, path: p, chunk, stamp });
    }

    // 3. tetra/*.lrn and tetra/*.lengths
    for p in list_sorted_files(&barcode_dir.join("tetra")) {
        let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
        let rel = rel_string(barcode_dir, &p);
        if is_already_imported(imported, &rel, &p) {
            continue;
        }
        if name.ends_with(".lrn") || name.ends_with(".lrn.gz") {
            let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
                continue;
            };
            let chunk = chunk_from_stem(&p);
            jobs.push(ParseJob::TetraLrn {
                rel,
                path: p,
                chunk,
                expected_cols: tnfs.len(),
                stamp,
            });
        } else if name.ends_with(".lengths") || name.ends_with(".lengths.gz") {
            let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
                continue;
            };
            let chunk = chunk_from_stem(&p);
            jobs.push(ParseJob::TetraLengths { rel, path: p, chunk, stamp });
        }
    }

    // 4. prokka/<batch>/*.tsv + .gff and bakta/<batch>/*.tsv + .gff3
    for (subdir, gff_ext, is_bakta) in [("prokka", ".gff", false), ("bakta", ".gff3", true)] {
        let root = barcode_dir.join(subdir);
        let Ok(rd) = fs::read_dir(&root) else {
            continue;
        };
        let mut batch_dirs: Vec<PathBuf> =
            rd.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
        batch_dirs.sort();
        for bdir in batch_dirs {
            let fileid = bdir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("")
                .to_string();
            for tsv_path in list_sorted_files(&bdir) {
                let name = tsv_path.file_name().and_then(|s| s.to_str()).unwrap_or("");
                if !name.ends_with(".tsv") {
                    continue;
                }
                if is_bakta
                    && (name.ends_with(".hypotheticals.tsv") || name.ends_with(".inference.tsv"))
                {
                    continue;
                }
                let gff_name = format!("{}{}", &name[..name.len() - 4], gff_ext);
                let gff_path = bdir.join(&gff_name);
                if !gff_path.exists() {
                    continue;
                }
                let rel_tsv = rel_string(barcode_dir, &tsv_path);
                let rel_gff = rel_string(barcode_dir, &gff_path);
                if is_already_imported(imported, &rel_tsv, &tsv_path)
                    && is_already_imported(imported, &rel_gff, &gff_path)
                {
                    continue;
                }
                let tsv_opt =
                    check_file_settled(&tsv_path, min_age_secs, watch_prev, watch_next.as_deref_mut());
                let gff_opt =
                    check_file_settled(&gff_path, min_age_secs, watch_prev, watch_next.as_deref_mut());
                let (Some(tsv_stamp), Some(gff_stamp)) = (tsv_opt, gff_opt) else {
                    continue;
                };
                let fa_plain = barcode_dir.join("fa").join(format!("{}.fa", fileid));
                let fa_gz = barcode_dir.join("fa").join(format!("{}.fa.gz", fileid));
                let fa_path = if fa_plain.exists() {
                    Some(fa_plain)
                } else if fa_gz.exists() {
                    Some(fa_gz)
                } else {
                    None
                };
                jobs.push(ParseJob::Annotation {
                    rel_tsv,
                    rel_gff,
                    tsv_path,
                    gff_path,
                    fa_path,
                    fileid: fileid.clone(),
                    is_bakta,
                    tsv_stamp,
                    gff_stamp,
                });
            }
        }
    }

    // 5. map/<chunk>/<refname>.{txt,sam,paf,paf.gz}
    let map_root = barcode_dir.join("map");
    if let Ok(rd) = fs::read_dir(&map_root) {
        let mut chunk_dirs: Vec<PathBuf> =
            rd.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
        chunk_dirs.sort();
        for cdir in chunk_dirs {
            let chunk = cdir
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("")
                .to_string();
            for p in list_sorted_files(&cdir) {
                let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
                let ref_name = name
                    .strip_suffix(".txt")
                    .or_else(|| name.strip_suffix(".sam"))
                    .or_else(|| name.strip_suffix(".paf.gz"))
                    .or_else(|| name.strip_suffix(".paf"));
                let Some(reference) = ref_name.map(|s| s.to_string()) else {
                    continue;
                };
                let rel = rel_string(barcode_dir, &p);
                if is_already_imported(imported, &rel, &p) {
                    continue;
                }
                let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
                    continue;
                };
                jobs.push(ParseJob::Mapping {
                    rel,
                    path: p,
                    reference,
                    chunk: chunk.clone(),
                    stamp,
                });
            }
        }
    }

    // 6. hmm/*.tsv, protdb/*.tsv (and standalone hmm/*.tbl or protdb/*.m8 without matching .tsv)
    for subdir in ["hmm", "protdb"] {
        let files = list_sorted_files(&barcode_dir.join(subdir));
        let tsv_stems: HashSet<String> = files
            .iter()
            .filter_map(|p| {
                let n = p.file_name()?.to_str()?;
                n.strip_suffix(".tsv").map(|s| s.to_string())
            })
            .collect();
        for p in files {
            let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
            let accept = if name.ends_with(".tsv") {
                true
            } else if let Some(stem) = name
                .strip_suffix(".tbl")
                .or_else(|| name.strip_suffix(".tblout"))
                .or_else(|| name.strip_suffix(".m8"))
                .or_else(|| name.strip_suffix(".outfmt6"))
            {
                !tsv_stems.contains(stem)
            } else {
                false
            };
            if !accept {
                continue;
            }
            let rel = rel_string(barcode_dir, &p);
            if is_already_imported(imported, &rel, &p) {
                continue;
            }
            let Some(stamp) = check_file_settled(&p, min_age_secs, watch_prev, watch_next.as_deref_mut()) else {
                continue;
            };
            jobs.push(ParseJob::Protein { rel, path: p, stamp });
        }
    }

    jobs
}

/// Ingest a single barcode directory into SQLite (WAL + prepared-statement transaction)
/// and optionally write TSV/JSONL snapshots.
pub fn ingest_barcode_dir(barcode_dir: &Path, cfg: &IngestConfig) -> Result<IngestStats, String> {
    ingest_barcode_dir_with_watch(barcode_dir, cfg, None, None)
}

pub(crate) fn ingest_barcode_dir_with_watch(
    barcode_dir: &Path,
    cfg: &IngestConfig,
    watch_prev: Option<&HashMap<PathBuf, FileStamp>>,
    watch_next: Option<&mut HashMap<PathBuf, FileStamp>>,
) -> Result<IngestStats, String> {
    let t0 = Instant::now();
    let barcode = barcode_dir
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("barcode00")
        .to_string();
    let flowcell = barcode_dir
        .parent()
        .and_then(|p| p.file_name())
        .and_then(|s| s.to_str())
        .unwrap_or("unknown")
        .to_string();

    let db = if cfg.no_sqlite {
        None
    } else {
        let db_path = barcode_dir.join(&cfg.db_name);
        let conn = SqliteDb::open(&db_path)?;
        ensure_schema(&conn)?;
        Some(conn)
    };

    let imported: HashMap<String, Option<FileStamp>> = if cfg.force_reparse {
        HashMap::new()
    } else if let Some(conn) = db.as_ref() {
        let mut map = HashMap::new();
        let mut st = conn.prepare(
            "SELECT filename, file_size, mtime_secs, mtime_nanos FROM import_log",
        )?;
        while st.step_row()? {
            let fname = st.col_string(0);
            let stamp = match (st.col_opt_i64(1), st.col_opt_i64(2), st.col_opt_i64(3)) {
                (Some(sz), Some(sec), Some(ns)) if sz >= 0 => Some(FileStamp {
                    len: sz as u64,
                    mtime_secs: sec,
                    mtime_nanos: ns,
                }),
                _ => None,
            };
            map.insert(fname, stamp);
        }
        map
    } else {
        HashMap::new()
    };

    let tnfs = read_or_default_tnfs(barcode_dir);
    let jobs = collect_jobs(
        barcode_dir,
        &imported,
        &tnfs,
        cfg.min_file_age_secs,
        watch_prev,
        watch_next,
    );
    if jobs.is_empty() && !cfg.force_reparse {
        return Ok(IngestStats {
            barcodes: 1,
            elapsed_secs: t0.elapsed().as_secs_f64(),
            ..Default::default()
        });
    }

    // Parse all pending files in parallel across `cfg.threads` worker threads,
    // verifying each file's (size, mtime) did not change during parsing.
    let n_threads = if jobs.is_empty() { 0 } else { cfg.threads.max(1).min(jobs.len()) };
    let next_idx = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<ParsedPayload>>> =
        Mutex::new((0..jobs.len()).map(|_| None).collect());

    std::thread::scope(|scope| {
        for _ in 0..n_threads {
            scope.spawn(|| loop {
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= jobs.len() {
                    break;
                }
                let parsed = match &jobs[idx] {
                    ParseJob::KrakenTsv { rel, path, chunk, stamp } => match parse_kraken_tsv(path) {
                        Ok(rows) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::KrakenTsv {
                            rel: rel.clone(),
                            chunk: chunk.clone(),
                            stamp: *stamp,
                            rows,
                        }),
                        Ok(_) => {
                            eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                            None
                        }
                        Err(e) => {
                            eprintln!("[WARNING] kraken read failed {}: {}", rel, e);
                            None
                        }
                    },
                    ParseJob::KrakenReport { rel, path, stamp } => {
                        match parse_kraken_report(path, &flowcell, &barcode) {
                            Ok(rows) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::KrakenReport {
                                rel: rel.clone(),
                                stamp: *stamp,
                                rows,
                            }),
                            Ok(_) => {
                                eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                                None
                            }
                            Err(e) => {
                                eprintln!("[WARNING] krakenreport read failed {}: {}", rel, e);
                                None
                            }
                        }
                    }
                    ParseJob::Sketch { rel, path, chunk, stamp } => match parse_sketch_tsv(path) {
                        Ok(rows) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::Sketch {
                            rel: rel.clone(),
                            chunk: chunk.clone(),
                            stamp: *stamp,
                            rows,
                        }),
                        Ok(_) => {
                            eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                            None
                        }
                        Err(e) => {
                            eprintln!("[WARNING] sketch read failed {}: {}", rel, e);
                            None
                        }
                    },
                    ParseJob::TetraLrn {
                        rel,
                        path,
                        chunk,
                        expected_cols,
                        stamp,
                    } => match parse_tetra_lrn(path, *expected_cols) {
                        Ok(rows) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::TetraLrn {
                            rel: rel.clone(),
                            chunk: chunk.clone(),
                            stamp: *stamp,
                            rows,
                        }),
                        Ok(_) => {
                            eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                            None
                        }
                        Err(e) => {
                            eprintln!("[WARNING] tetra read failed {}: {}", rel, e);
                            None
                        }
                    },
                    ParseJob::TetraLengths { rel, path, chunk, stamp } => match parse_lengths_file(path) {
                        Ok(rows) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::TetraLengths {
                            rel: rel.clone(),
                            chunk: chunk.clone(),
                            stamp: *stamp,
                            rows,
                        }),
                        Ok(_) => {
                            eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                            None
                        }
                        Err(e) => {
                            eprintln!("[WARNING] lengths read failed {}: {}", rel, e);
                            None
                        }
                    },
                    ParseJob::Annotation {
                        rel_tsv,
                        rel_gff,
                        tsv_path,
                        gff_path,
                        fa_path,
                        fileid,
                        is_bakta,
                        tsv_stamp,
                        gff_stamp,
                    } => {
                        let res = (|| -> Result<ParsedPayload, String> {
                            let annots = parse_annotation_tsv(tsv_path, *is_bakta)?;
                            let (stats, locus, contig_order) =
                                parse_annotation_gff(gff_path, fileid, *is_bakta)?;
                            let mut rcm = Vec::new();
                            if let Some(fp) = fa_path {
                                if !contig_order.is_empty() {
                                    let uuids = parse_fasta_ids(fp)?;
                                    let n = uuids.len().min(contig_order.len());
                                    rcm.reserve(n);
                                    for i in 0..n {
                                        rcm.push(ReadContigRow {
                                            read_id: uuids[i].clone(),
                                            contig_id: format!("{}:{}", fileid, contig_order[i]),
                                            fileid: fileid.clone(),
                                        });
                                    }
                                }
                            }
                            Ok(ParsedPayload::Annotation {
                                rel_tsv: rel_tsv.clone(),
                                rel_gff: rel_gff.clone(),
                                chunk: fileid.clone(),
                                tsv_stamp: *tsv_stamp,
                                gff_stamp: *gff_stamp,
                                annots,
                                stats,
                                locus,
                                rcm,
                            })
                        })();
                        match res {
                            Ok(p)
                                if stamp_unchanged(tsv_path, *tsv_stamp)
                                    && stamp_unchanged(gff_path, *gff_stamp) =>
                            {
                                Some(p)
                            }
                            Ok(_) => {
                                eprintln!(
                                    "[WARNING] annotation changed while reading, deferring: {}",
                                    rel_tsv
                                );
                                None
                            }
                            Err(e) => {
                                eprintln!("[WARNING] annotation failed {}: {}", rel_tsv, e);
                                None
                            }
                        }
                    }
                    ParseJob::Mapping {
                        rel,
                        path,
                        reference,
                        chunk,
                        stamp,
                    } => match parse_mapping_file(path, reference) {
                        Ok(rows) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::Mapping {
                            rel: rel.clone(),
                            chunk: chunk.clone(),
                            stamp: *stamp,
                            rows,
                        }),
                        Ok(_) => {
                            eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                            None
                        }
                        Err(e) => {
                            eprintln!("[WARNING] mapping read failed {}: {}", rel, e);
                            None
                        }
                    },
                    ParseJob::Protein { rel, path, stamp } => {
                        match parse_protein_hits_file(barcode_dir, path, rel) {
                            Ok(pf) if stamp_unchanged(path, *stamp) => Some(ParsedPayload::Protein {
                                pf,
                                stamp: *stamp,
                            }),
                            Ok(_) => {
                                eprintln!("[WARNING] file changed while reading, deferring: {}", rel);
                                None
                            }
                            Err(e) => {
                                eprintln!("[WARNING] protein hits read failed {}: {}", rel, e);
                                None
                            }
                        }
                    }
                };
                if let Some(payload) = parsed {
                    let mut guard = results.lock().unwrap();
                    guard[idx] = Some(payload);
                }
            });
        }
    });

    let payloads: Vec<ParsedPayload> = results
        .into_inner()
        .unwrap()
        .into_iter()
        .flatten()
        .collect();

    // Aggregate per-chunk summary and collect log entries while writing atomically.
    let mut stats = IngestStats {
        barcodes: 1,
        ..Default::default()
    };
    let mut chunk_map: BTreeMap<String, ChunkAccum> = BTreeMap::new();
    let mut has_tetra = false;
    for p in &payloads {
        if let ParsedPayload::TetraLrn { rows, .. } = p {
            if !rows.is_empty() {
                has_tetra = true;
            }
        }
    }

    if let Some(conn) = db.as_ref() {
        if has_tetra {
            ensure_tetra_table(conn, &tnfs)?;
        }
        conn.begin()?;
        if cfg.force_reparse {
            for tbl in [
                "import_log",
                "kraken",
                "krakenreport",
                "sendsketch",
                "stats",
                "read_lengths",
                "sequence_index",
                "locus_index",
                "prokka_annotations",
                "read_contig_map",
                "mapping",
                "protein_hits",
                "protein_db_annot",
                "protein_db_searches",
                "chunks",
                "chunk_file_stats",
            ] {
                conn.exec(&format!("DELETE FROM {tbl}"))?;
            }
            if conn.table_exists("tetra_data") {
                conn.exec("DELETE FROM tetra_data")?;
            }
        }

        let write_res = (|| -> Result<(), String> {
            let mut stmt_log = conn.prepare(
                "INSERT INTO import_log (filename, file_size, mtime_secs, mtime_nanos) \
                 VALUES (?1, ?2, ?3, ?4) \
                 ON CONFLICT(filename) DO UPDATE SET \
                 file_size = excluded.file_size, \
                 mtime_secs = excluded.mtime_secs, \
                 mtime_nanos = excluded.mtime_nanos, \
                 imported_at = CURRENT_TIMESTAMP",
            )?;
            let mut stmt_kraken = conn.prepare(
                "INSERT OR REPLACE INTO kraken (seqid, taxid, taxa_name) VALUES (?1, ?2, ?3)",
            )?;
            let mut stmt_kr = conn.prepare(
                "INSERT INTO krakenreport \
                 (percent, reads, direct, rank, taxid, name, level, flowcell, barcode, taxonomy, rank_full) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11)",
            )?;
            let mut stmt_sketch = conn.prepare(
                "INSERT OR REPLACE INTO sendsketch (read_id, status, ani, ref_name, lineage) \
                 VALUES (?1, ?2, ?3, ?4, ?5)",
            )?;
            let mut stmt_seq = conn.prepare(
                "INSERT OR REPLACE INTO sequence_index (seqid, fileid) VALUES (?1, ?2)",
            )?;
            let mut stmt_len = conn.prepare(
                "INSERT OR REPLACE INTO read_lengths (seqid, length, mean_q) VALUES (?1, ?2, ?3)",
            )?;
            let mut stmt_stats =
                conn.prepare("INSERT OR REPLACE INTO stats (seqid, length) VALUES (?1, ?2)")?;
            let mut stmt_annot = conn.prepare(
                "INSERT OR REPLACE INTO prokka_annotations \
                 (locus_tag, ftype, length_bp, gene, ec_number, cog, product) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7)",
            )?;
            let mut stmt_locus = conn.prepare(
                "INSERT OR REPLACE INTO locus_index (seqid, locus_tag) VALUES (?1, ?2)",
            )?;
            let mut stmt_rcm = conn.prepare(
                "INSERT OR REPLACE INTO read_contig_map (read_id, contig_id, fileid) \
                 VALUES (?1, ?2, ?3)",
            )?;
            let mut stmt_map = conn.prepare(
                "INSERT OR REPLACE INTO mapping \
                 (reference, qname, flag, rname, pos, mapq, cigar, nm, as_score, de, identity_pct, aligned_len) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12)",
            )?;
            let mut stmt_ph_del =
                conn.prepare("DELETE FROM protein_hits WHERE db = ?1 AND chunk = ?2")?;
            let mut stmt_ph_ins = conn.prepare(
                "INSERT INTO protein_hits \
                 (db, chunk, gene_id, target, evalue, score, pident, qcov, scov) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9)",
            )?;
            let mut stmt_pa_ins = conn.prepare(
                "INSERT INTO protein_db_annot (db, target, gene, category, pathway, subpathway) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6) \
                 ON CONFLICT(db, target) DO UPDATE SET \
                 gene = excluded.gene, category = excluded.category, \
                 pathway = excluded.pathway, subpathway = excluded.subpathway",
            )?;
            let mut stmt_ps_ins = conn.prepare(
                "INSERT INTO protein_db_searches (db, chunk, n_proteins, n_hits, params) \
                 VALUES (?1, ?2, ?3, ?4, ?5) \
                 ON CONFLICT(db, chunk) DO UPDATE SET \
                 n_proteins = excluded.n_proteins, n_hits = excluded.n_hits, params = excluded.params",
            )?;
            let mut stmt_cfs = conn.prepare(
                "INSERT OR REPLACE INTO chunk_file_stats \
                 (barcode, chunk_id, source_kind, filename, flowcell, n_reads, total_bases, n_classified, n_sketch_classified, n_genes, n_mappings) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11)",
            )?;
            let mut stmt_tetra = if has_tetra {
                let placeholders: Vec<String> =
                    (1..=tnfs.len()).map(|i| format!("?{}", i)).collect();
                let sql = format!(
                    "INSERT OR REPLACE INTO tetra_data VALUES ({})",
                    placeholders.join(",")
                );
                Some(conn.prepare(&sql)?)
            } else {
                None
            };

            let mut seen_kraken: HashSet<String> = HashSet::new();
            let mut seen_sketch: HashSet<String> = HashSet::new();
            let mut touched_chunks: BTreeSet<String> = BTreeSet::new();

            let mut record_log = |rel: &str, stamp: FileStamp| -> Result<(), String> {
                stmt_log.reset();
                stmt_log.bind_text(1, rel)?;
                stmt_log.bind_i64(2, stamp.len as i64)?;
                stmt_log.bind_i64(3, stamp.mtime_secs)?;
                stmt_log.bind_i64(4, stamp.mtime_nanos)?;
                stmt_log.step_done()
            };

            let mut record_cfs = |chunk_id: &str,
                                  source_kind: &str,
                                  filename: &str,
                                  n_reads: i64,
                                  total_bases: i64,
                                  n_classified: i64,
                                  n_sketch_classified: i64,
                                  n_genes: i64,
                                  n_mappings: i64|
             -> Result<(), String> {
                stmt_cfs.reset();
                stmt_cfs.bind_text(1, &barcode)?;
                stmt_cfs.bind_text(2, chunk_id)?;
                stmt_cfs.bind_text(3, source_kind)?;
                stmt_cfs.bind_text(4, filename)?;
                stmt_cfs.bind_text(5, &flowcell)?;
                stmt_cfs.bind_i64(6, n_reads)?;
                stmt_cfs.bind_i64(7, total_bases)?;
                stmt_cfs.bind_i64(8, n_classified)?;
                stmt_cfs.bind_i64(9, n_sketch_classified)?;
                stmt_cfs.bind_i64(10, n_genes)?;
                stmt_cfs.bind_i64(11, n_mappings)?;
                stmt_cfs.step_done()
            };

            for payload in &payloads {
                match payload {
                    ParsedPayload::KrakenTsv { rel, chunk, stamp, rows } => {
                        let mut added = 0i64;
                        for r in rows {
                            if !seen_kraken.insert(r.seqid.clone()) {
                                continue;
                            }
                            stmt_kraken.reset();
                            stmt_kraken.bind_text(1, &r.seqid)?;
                            stmt_kraken.bind_opt_i64(2, r.taxid)?;
                            stmt_kraken.bind_text(3, &r.taxa_name)?;
                            stmt_kraken.step_done()?;
                            added += 1;
                        }
                        stats.kraken_rows += added as usize;
                        let entry = chunk_map.entry(chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.n_classified += added;
                        record_cfs(chunk, "kraken", rel, 0, 0, added, 0, 0, 0)?;
                        touched_chunks.insert(chunk.clone());
                        record_log(rel, *stamp)?;
                        stats.files_imported += 1;
                    }
                    ParsedPayload::KrakenReport { rel, stamp, rows } => {
                        for r in rows {
                            stmt_kr.reset();
                            stmt_kr.bind_f64(1, r.percent)?;
                            stmt_kr.bind_i64(2, r.reads)?;
                            stmt_kr.bind_i64(3, r.direct)?;
                            stmt_kr.bind_text(4, &r.rank)?;
                            stmt_kr.bind_i64(5, r.taxid)?;
                            stmt_kr.bind_text(6, &r.name)?;
                            stmt_kr.bind_i64(7, r.level)?;
                            stmt_kr.bind_text(8, &r.flowcell)?;
                            stmt_kr.bind_text(9, &r.barcode)?;
                            stmt_kr.bind_text(10, &r.taxonomy)?;
                            stmt_kr.bind_text(11, &r.rank_full)?;
                            stmt_kr.step_done()?;
                        }
                        stats.krakenreport_rows += rows.len();
                        record_log(rel, *stamp)?;
                        stats.files_imported += 1;
                    }
                    ParsedPayload::Sketch { rel, chunk, stamp, rows } => {
                        let mut added = 0i64;
                        let mut cls = 0i64;
                        for r in rows {
                            if !seen_sketch.insert(r.read_id.clone()) {
                                continue;
                            }
                            stmt_sketch.reset();
                            stmt_sketch.bind_text(1, &r.read_id)?;
                            stmt_sketch.bind_text(2, &r.status)?;
                            stmt_sketch.bind_f64(3, r.ani)?;
                            stmt_sketch.bind_text(4, &r.ref_name)?;
                            stmt_sketch.bind_text(5, &r.lineage)?;
                            stmt_sketch.step_done()?;
                            added += 1;
                            if r.status == "C" {
                                cls += 1;
                            }
                        }
                        stats.sketch_rows += added as usize;
                        let entry = chunk_map.entry(chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.n_sketch_classified += cls;
                        record_cfs(chunk, "sketch", rel, 0, 0, 0, cls, 0, 0)?;
                        touched_chunks.insert(chunk.clone());
                        record_log(rel, *stamp)?;
                        stats.files_imported += 1;
                    }
                    ParsedPayload::TetraLrn { rel, chunk, stamp, rows } => {
                        if let Some(st_t) = stmt_tetra.as_mut() {
                            for r in rows {
                                stmt_seq.reset();
                                stmt_seq.bind_text(1, &r.seqid)?;
                                stmt_seq.bind_text(2, &r.fileid)?;
                                stmt_seq.step_done()?;

                                st_t.reset();
                                st_t.bind_text(1, &r.seqid)?;
                                for (i, &v) in r.freqs.iter().enumerate() {
                                    st_t.bind_f64((i + 2) as i32, v)?;
                                }
                                st_t.step_done()?;
                            }
                        }
                        stats.tetra_rows += rows.len();
                        let entry = chunk_map.entry(chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.lrn_reads = rows.len() as i64;
                        record_cfs(chunk, "tetra_lrn", rel, rows.len() as i64, 0, 0, 0, 0, 0)?;
                        touched_chunks.insert(chunk.clone());
                        record_log(rel, *stamp)?;
                        stats.files_imported += 1;
                    }
                    ParsedPayload::TetraLengths { rel, chunk, stamp, rows } => {
                        let mut bases = 0i64;
                        for r in rows {
                            stmt_len.reset();
                            stmt_len.bind_text(1, &r.seqid)?;
                            stmt_len.bind_i64(2, r.length)?;
                            stmt_len.bind_opt_f64(3, r.mean_q)?;
                            stmt_len.step_done()?;
                            bases += r.length;
                        }
                        stats.length_rows += rows.len();
                        let entry = chunk_map.entry(chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.lengths_reads = rows.len() as i64;
                        entry.lengths_bases = bases;
                        record_cfs(chunk, "lengths", rel, rows.len() as i64, bases, 0, 0, 0, 0)?;
                        touched_chunks.insert(chunk.clone());
                        record_log(rel, *stamp)?;
                        stats.files_imported += 1;
                    }
                    ParsedPayload::Annotation {
                        rel_tsv,
                        rel_gff,
                        chunk,
                        tsv_stamp,
                        gff_stamp,
                        annots,
                        stats: st_rows,
                        locus,
                        rcm,
                    } => {
                        for r in annots {
                            stmt_annot.reset();
                            stmt_annot.bind_text(1, &r.locus_tag)?;
                            stmt_annot.bind_text(2, &r.ftype)?;
                            stmt_annot.bind_i64(3, r.length_bp)?;
                            stmt_annot.bind_text(4, &r.gene)?;
                            stmt_annot.bind_text(5, &r.ec_number)?;
                            stmt_annot.bind_text(6, &r.cog)?;
                            stmt_annot.bind_text(7, &r.product)?;
                            stmt_annot.step_done()?;
                        }
                        let mut bases = 0i64;
                        for r in st_rows {
                            stmt_stats.reset();
                            stmt_stats.bind_text(1, &r.seqid)?;
                            stmt_stats.bind_i64(2, r.length)?;
                            stmt_stats.step_done()?;
                            bases += r.length;
                        }
                        for r in locus {
                            stmt_locus.reset();
                            stmt_locus.bind_text(1, &r.seqid)?;
                            stmt_locus.bind_text(2, &r.locus_tag)?;
                            stmt_locus.step_done()?;
                        }
                        for r in rcm {
                            stmt_rcm.reset();
                            stmt_rcm.bind_text(1, &r.read_id)?;
                            stmt_rcm.bind_text(2, &r.contig_id)?;
                            stmt_rcm.bind_text(3, &r.fileid)?;
                            stmt_rcm.step_done()?;
                        }
                        stats.annot_rows += annots.len();
                        stats.stats_rows += st_rows.len();
                        stats.locus_rows += locus.len();
                        stats.read_contig_rows += rcm.len();

                        let entry = chunk_map.entry(chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.annot_reads = st_rows.len() as i64;
                        entry.annot_bases = bases;
                        entry.n_genes += annots.len() as i64;
                        record_cfs(
                            chunk,
                            "annotation",
                            rel_tsv,
                            st_rows.len() as i64,
                            bases,
                            0,
                            0,
                            annots.len() as i64,
                            0,
                        )?;
                        touched_chunks.insert(chunk.clone());

                        record_log(rel_tsv, *tsv_stamp)?;
                        record_log(rel_gff, *gff_stamp)?;
                        stats.files_imported += 2;
                    }
                    ParsedPayload::Mapping { rel, chunk, stamp, rows } => {
                        for r in rows {
                            stmt_map.reset();
                            stmt_map.bind_text(1, &r.reference)?;
                            stmt_map.bind_text(2, &r.qname)?;
                            stmt_map.bind_i64(3, r.flag)?;
                            stmt_map.bind_text(4, &r.rname)?;
                            stmt_map.bind_i64(5, r.pos)?;
                            stmt_map.bind_i64(6, r.mapq)?;
                            stmt_map.bind_text(7, &r.cigar)?;
                            stmt_map.bind_opt_i64(8, r.nm)?;
                            stmt_map.bind_opt_i64(9, r.as_score)?;
                            stmt_map.bind_opt_f64(10, r.de)?;
                            stmt_map.bind_opt_f64(11, r.identity_pct)?;
                            stmt_map.bind_i64(12, r.aligned_len)?;
                            stmt_map.step_done()?;
                        }
                        stats.mapping_rows += rows.len();
                        let entry = chunk_map.entry(chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.n_mappings += rows.len() as i64;
                        record_cfs(chunk, "mapping", rel, 0, 0, 0, 0, 0, rows.len() as i64)?;
                        touched_chunks.insert(chunk.clone());

                        record_log(rel, *stamp)?;
                        stats.files_imported += 1;
                    }
                    ParsedPayload::Protein { pf, stamp } => {
                        stmt_ph_del.reset();
                        stmt_ph_del.bind_text(1, &pf.db)?;
                        stmt_ph_del.bind_text(2, &pf.chunk)?;
                        stmt_ph_del.step_done()?;

                        for r in &pf.hits {
                            stmt_ph_ins.reset();
                            stmt_ph_ins.bind_text(1, &r.db)?;
                            stmt_ph_ins.bind_text(2, &r.chunk)?;
                            stmt_ph_ins.bind_text(3, &r.gene_id)?;
                            stmt_ph_ins.bind_text(4, &r.target)?;
                            stmt_ph_ins.bind_opt_f64(5, r.evalue)?;
                            stmt_ph_ins.bind_opt_f64(6, r.score)?;
                            stmt_ph_ins.bind_opt_f64(7, r.pident)?;
                            stmt_ph_ins.bind_opt_f64(8, r.qcov)?;
                            stmt_ph_ins.bind_opt_f64(9, r.scov)?;
                            stmt_ph_ins.step_done()?;
                        }
                        for a in &pf.annots {
                            stmt_pa_ins.reset();
                            stmt_pa_ins.bind_text(1, &a.db)?;
                            stmt_pa_ins.bind_text(2, &a.target)?;
                            stmt_pa_ins.bind_text(3, &a.gene)?;
                            stmt_pa_ins.bind_text(4, &a.category)?;
                            stmt_pa_ins.bind_text(5, &a.pathway)?;
                            stmt_pa_ins.bind_text(6, &a.subpathway)?;
                            stmt_pa_ins.step_done()?;
                        }
                        stmt_ps_ins.reset();
                        stmt_ps_ins.bind_text(1, &pf.search.db)?;
                        stmt_ps_ins.bind_text(2, &pf.search.chunk)?;
                        stmt_ps_ins.bind_opt_i64(3, pf.search.n_proteins)?;
                        stmt_ps_ins.bind_i64(4, pf.search.n_hits)?;
                        stmt_ps_ins.bind_text(5, &pf.search.params)?;
                        stmt_ps_ins.step_done()?;

                        stats.protein_hit_rows += pf.hits.len();
                        stats.protein_annot_rows += pf.annots.len();
                        stats.protein_search_rows += 1;

                        let entry = chunk_map.entry(pf.chunk.clone()).or_default();
                        entry.flowcell = flowcell.clone();
                        entry.n_protein_hits += pf.hits.len() as i64;
                        touched_chunks.insert(pf.chunk.clone());

                        record_log(&pf.rel_path, *stamp)?;
                        stats.files_imported += 1;
                    }
                }
            }

            // Recompute per-chunk summary rows from `chunk_file_stats` with arrival-order-invariant
            // read/base precedence (`lengths` > `annotation` > `tetra_lrn`) and per-file sums for
            // multi-file counts so re-ingested or incremental passes produce identical totals.
            let mut stmt_chunk_agg = conn.prepare(
                "SELECT source_kind, COALESCE(SUM(n_reads), 0), COALESCE(SUM(total_bases), 0), \
                 COALESCE(SUM(n_classified), 0), COALESCE(SUM(n_sketch_classified), 0), \
                 COALESCE(SUM(n_genes), 0), COALESCE(SUM(n_mappings), 0) \
                 FROM chunk_file_stats WHERE barcode = ?1 AND chunk_id = ?2 GROUP BY source_kind",
            )?;
            let mut stmt_chunk = conn.prepare(
                "INSERT OR REPLACE INTO chunks \
                 (barcode, chunk_id, flowcell, n_reads, total_bases, n_classified, n_sketch_classified, n_genes, n_mappings, n_protein_hits) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, (SELECT COUNT(*) FROM protein_hits WHERE chunk = ?2))",
            )?;
            for chunk_id in &touched_chunks {
                let mut len_reads = 0i64;
                let mut len_bases = 0i64;
                let mut ann_reads = 0i64;
                let mut ann_bases = 0i64;
                let mut lrn_reads = 0i64;
                let mut n_classified = 0i64;
                let mut n_sketch_classified = 0i64;
                let mut n_genes = 0i64;
                let mut n_mappings = 0i64;

                stmt_chunk_agg.reset();
                stmt_chunk_agg.bind_text(1, &barcode)?;
                stmt_chunk_agg.bind_text(2, chunk_id)?;
                while stmt_chunk_agg.step_row()? {
                    let kind = stmt_chunk_agg.col_string(0);
                    let nr = stmt_chunk_agg.col_i64(1);
                    let tb = stmt_chunk_agg.col_i64(2);
                    n_classified += stmt_chunk_agg.col_i64(3);
                    n_sketch_classified += stmt_chunk_agg.col_i64(4);
                    n_genes += stmt_chunk_agg.col_i64(5);
                    n_mappings += stmt_chunk_agg.col_i64(6);
                    match kind.as_str() {
                        "lengths" => {
                            len_reads += nr;
                            len_bases += tb;
                        }
                        "annotation" => {
                            ann_reads += nr;
                            ann_bases += tb;
                        }
                        "tetra_lrn" => {
                            lrn_reads += nr;
                        }
                        _ => {}
                    }
                }
                let (n_reads, total_bases) = if len_reads > 0 {
                    (len_reads, len_bases)
                } else if ann_reads > 0 {
                    (ann_reads, ann_bases)
                } else {
                    (lrn_reads, 0)
                };

                stmt_chunk.reset();
                stmt_chunk.bind_text(1, &barcode)?;
                stmt_chunk.bind_text(2, chunk_id)?;
                stmt_chunk.bind_text(3, &flowcell)?;
                stmt_chunk.bind_i64(4, n_reads)?;
                stmt_chunk.bind_i64(5, total_bases)?;
                stmt_chunk.bind_i64(6, n_classified)?;
                stmt_chunk.bind_i64(7, n_sketch_classified)?;
                stmt_chunk.bind_i64(8, n_genes)?;
                stmt_chunk.bind_i64(9, n_mappings)?;
                stmt_chunk.step_done()?;
                stats.chunks_updated += 1;
            }
            Ok(())
        })();

        match write_res {
            Ok(()) => conn.commit()?,
            Err(e) => {
                conn.rollback();
                return Err(e);
            }
        }
    } else {
        // Pure-snapshot mode (--no-sqlite): tally stats from parsed payloads.
        for payload in &payloads {
            match payload {
                ParsedPayload::KrakenTsv { chunk, rows, .. } => {
                    stats.kraken_rows += rows.len();
                    stats.files_imported += 1;
                    let e = chunk_map.entry(chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.n_classified += rows.len() as i64;
                }
                ParsedPayload::KrakenReport { rows, .. } => {
                    stats.krakenreport_rows += rows.len();
                    stats.files_imported += 1;
                }
                ParsedPayload::Sketch { chunk, rows, .. } => {
                    stats.sketch_rows += rows.len();
                    stats.files_imported += 1;
                    let e = chunk_map.entry(chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.n_sketch_classified += rows.iter().filter(|r| r.status == "C").count() as i64;
                }
                ParsedPayload::TetraLrn { chunk, rows, .. } => {
                    stats.tetra_rows += rows.len();
                    stats.files_imported += 1;
                    let e = chunk_map.entry(chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.lrn_reads = rows.len() as i64;
                }
                ParsedPayload::TetraLengths { chunk, rows, .. } => {
                    stats.length_rows += rows.len();
                    stats.files_imported += 1;
                    let e = chunk_map.entry(chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.lengths_reads = rows.len() as i64;
                    e.lengths_bases = rows.iter().map(|r| r.length).sum();
                }
                ParsedPayload::Annotation {
                    chunk,
                    annots,
                    stats: st_rows,
                    locus,
                    rcm,
                    ..
                } => {
                    stats.annot_rows += annots.len();
                    stats.stats_rows += st_rows.len();
                    stats.locus_rows += locus.len();
                    stats.read_contig_rows += rcm.len();
                    stats.files_imported += 2;
                    let e = chunk_map.entry(chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.annot_reads = st_rows.len() as i64;
                    e.annot_bases = st_rows.iter().map(|r| r.length).sum();
                    e.n_genes += annots.len() as i64;
                }
                ParsedPayload::Mapping { chunk, rows, .. } => {
                    stats.mapping_rows += rows.len();
                    stats.files_imported += 1;
                    let e = chunk_map.entry(chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.n_mappings += rows.len() as i64;
                }
                ParsedPayload::Protein { pf, .. } => {
                    stats.protein_hit_rows += pf.hits.len();
                    stats.protein_annot_rows += pf.annots.len();
                    stats.protein_search_rows += 1;
                    stats.files_imported += 1;
                    let e = chunk_map.entry(pf.chunk.clone()).or_default();
                    e.flowcell = flowcell.clone();
                    e.n_protein_hits += pf.hits.len() as i64;
                }
            }
        }
        stats.chunks_updated = chunk_map.len();
    }

    // Optional columnar TSV + JSONL snapshots.
    if let Some(snap_root) = cfg.snapshot_dir.as_ref() {
        let bsnap = snap_root.join(format!("{}_{}", flowcell, barcode));
        write_snapshots(&bsnap, &flowcell, &barcode, &chunk_map, &stats, &payloads)?;
    }

    stats.elapsed_secs = t0.elapsed().as_secs_f64();
    Ok(stats)
}

fn write_snapshots(
    out_dir: &Path,
    flowcell: &str,
    barcode: &str,
    chunk_map: &BTreeMap<String, ChunkAccum>,
    stats: &IngestStats,
    payloads: &[ParsedPayload],
) -> Result<(), String> {
    fs::create_dir_all(out_dir).map_err(|e| e.to_string())?;

    // 1. chunks.tsv
    let mut chunks_tsv = String::from(
        "flowcell\tbarcode\tchunk_id\tn_reads\ttotal_bases\tn_classified\tn_sketch_classified\tn_genes\tn_mappings\tn_protein_hits\n",
    );
    for (cid, acc) in chunk_map {
        use std::fmt::Write;
        let (n_reads, total_bases) = acc.resolved_reads_bases();
        let _ = writeln!(
            chunks_tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            flowcell,
            barcode,
            cid,
            n_reads,
            total_bases,
            acc.n_classified,
            acc.n_sketch_classified,
            acc.n_genes,
            acc.n_mappings,
            acc.n_protein_hits
        );
    }
    write_string_file(out_dir.join("chunks.tsv"), &chunks_tsv).map_err(|e| e.to_string())?;

    // 2. ingest_summary.jsonl (one JSON record per chunk + barcode summary)
    let f = fs::File::create(out_dir.join("ingest_summary.jsonl")).map_err(|e| e.to_string())?;
    let mut w = BufWriter::new(f);
    let summary = JsonVal::Obj(vec![
        ("record_type".into(), JsonVal::Str("barcode_summary".into())),
        ("flowcell".into(), JsonVal::Str(flowcell.into())),
        ("barcode".into(), JsonVal::Str(barcode.into())),
        ("files_imported".into(), JsonVal::Int(stats.files_imported as i64)),
        ("total_rows".into(), JsonVal::Int(stats.total_rows() as i64)),
        ("kraken_rows".into(), JsonVal::Int(stats.kraken_rows as i64)),
        ("krakenreport_rows".into(), JsonVal::Int(stats.krakenreport_rows as i64)),
        ("sketch_rows".into(), JsonVal::Int(stats.sketch_rows as i64)),
        ("tetra_rows".into(), JsonVal::Int(stats.tetra_rows as i64)),
        ("annot_rows".into(), JsonVal::Int(stats.annot_rows as i64)),
        ("mapping_rows".into(), JsonVal::Int(stats.mapping_rows as i64)),
        ("protein_hit_rows".into(), JsonVal::Int(stats.protein_hit_rows as i64)),
    ]);
    writeln!(w, "{}", summary.to_compact_string()).map_err(|e| e.to_string())?;

    // 3. Per-read compact TSV snapshot (`reads.tsv`) joining kraken + sketch + length when available.
    let mut kmap: HashMap<&str, (Option<i64>, &str)> = HashMap::new();
    let mut smap: HashMap<&str, (&str, f64, &str)> = HashMap::new();
    let mut lmap: HashMap<&str, (i64, Option<f64>)> = HashMap::new();
    for p in payloads {
        match p {
            ParsedPayload::KrakenTsv { rows, .. } => {
                for r in rows {
                    kmap.entry(&r.seqid).or_insert((r.taxid, &r.taxa_name));
                }
            }
            ParsedPayload::Sketch { rows, .. } => {
                for r in rows {
                    smap.entry(&r.read_id).or_insert((&r.status, r.ani, &r.lineage));
                }
            }
            ParsedPayload::TetraLengths { rows, .. } => {
                for r in rows {
                    lmap.entry(&r.seqid).or_insert((r.length, r.mean_q));
                }
            }
            _ => {}
        }
    }
    if !kmap.is_empty() || !smap.is_empty() || !lmap.is_empty() {
        let rf = fs::File::create(out_dir.join("reads.tsv")).map_err(|e| e.to_string())?;
        let mut rw = BufWriter::with_capacity(256 * 1024, rf);
        writeln!(rw, "read_id\tlength\tmean_q\tkraken_taxid\tkraken_taxa\tsketch_status\tsketch_ani\tsketch_lineage")
            .map_err(|e| e.to_string())?;
        let mut all_ids: Vec<&str> = lmap
            .keys()
            .chain(smap.keys())
            .chain(kmap.keys())
            .copied()
            .collect();
        all_ids.sort_unstable();
        all_ids.dedup();
        for rid in all_ids {
            let (len, mq) = lmap.get(rid).copied().unwrap_or((0, None));
            let (ktid, kname) = kmap.get(rid).copied().unwrap_or((None, ""));
            let (sst, sani, slin) = smap.get(rid).copied().unwrap_or(("", 0.0, ""));
            writeln!(
                rw,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}",
                rid,
                len,
                mq.map(|v| format!("{:.2}", v)).unwrap_or_default(),
                ktid.map(|v| v.to_string()).unwrap_or_default(),
                kname,
                sst,
                sani,
                slin
            )
            .map_err(|e| e.to_string())?;
        }
        rw.flush().map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())?;
    Ok(())
}

/// Run `ingest` across one barcode directory or an entire run root.
pub fn run_ingest(cfg: &IngestConfig) -> Result<IngestStats, String> {
    let is_watch = matches!(cfg.watch_secs, Some(s) if s > 0);
    let mut watch_state: HashMap<PathBuf, FileStamp> = HashMap::new();
    loop {
        let t0 = Instant::now();
        let dirs = discover_barcode_dirs(&cfg.input);
        if dirs.is_empty() {
            return Err(format!("No barcode directories found under {:?}", cfg.input));
        }

        let mut total = IngestStats::default();
        let mut next_watch_state: HashMap<PathBuf, FileStamp> = HashMap::new();
        if dirs.len() == 1 || cfg.threads <= 1 {
            for d in &dirs {
                let s = if is_watch {
                    ingest_barcode_dir_with_watch(d, cfg, Some(&watch_state), Some(&mut next_watch_state))?
                } else {
                    ingest_barcode_dir(d, cfg)?
                };
                total.add(&s);
            }
        } else {
            // Parallelize across barcodes when there are multiple barcodes; cap inner threads.
            let n_outer = cfg.threads.min(dirs.len());
            let inner_threads = (cfg.threads / n_outer).max(1);
            let mut inner_cfg = cfg.clone();
            inner_cfg.threads = inner_threads;
            let next = AtomicUsize::new(0);
            let results: Mutex<Vec<Result<IngestStats, String>>> = Mutex::new(Vec::new());
            let next_st_mutex: Mutex<HashMap<PathBuf, FileStamp>> = Mutex::new(HashMap::new());
            let prev_ref = if is_watch { Some(&watch_state) } else { None };

            std::thread::scope(|scope| {
                for _ in 0..n_outer {
                    scope.spawn(|| loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= dirs.len() {
                            break;
                        }
                        let res = if is_watch {
                            let mut local_next = HashMap::new();
                            let r = ingest_barcode_dir_with_watch(
                                &dirs[i],
                                &inner_cfg,
                                prev_ref,
                                Some(&mut local_next),
                            );
                            next_st_mutex.lock().unwrap().extend(local_next);
                            r
                        } else {
                            ingest_barcode_dir(&dirs[i], &inner_cfg)
                        };
                        results.lock().unwrap().push(res);
                    });
                }
            });

            next_watch_state = next_st_mutex.into_inner().unwrap();
            for res in results.into_inner().unwrap() {
                total.add(&res?);
            }
        }
        if is_watch {
            watch_state = next_watch_state;
        }

        total.elapsed_secs = t0.elapsed().as_secs_f64();
        let rows = total.total_rows();
        let rps = if total.elapsed_secs > 0.0 {
            rows as f64 / total.elapsed_secs
        } else {
            0.0
        };
        eprintln!(
            "[live-db-rs] ingest: {} barcodes, {} files, {} rows ({:.0} rows/s) | kraken={} kr_rep={} sketch={} tetra={} annot={} map={} prot={} ({:.3}s)",
            total.barcodes,
            total.files_imported,
            rows,
            rps,
            total.kraken_rows,
            total.krakenreport_rows,
            total.sketch_rows,
            total.tetra_rows,
            total.annot_rows,
            total.mapping_rows,
            total.protein_hit_rows,
            total.elapsed_secs
        );

        match cfg.watch_secs {
            Some(secs) if secs > 0 => {
                std::thread::sleep(std::time::Duration::from_secs(secs));
            }
            _ => return Ok(total),
        }
    }
}
