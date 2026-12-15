//! `filter` subcommand: exact Phred mean-Q + sliding-window Nanopore read filtering,
//! Filtlong-style two-pass compact selection (`--target-bases` / `--keep-percent`),
//! cropping, deduplication, ID exclusion, and single-pass FASTQ-to-FASTA conversion.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::thread;

use crate::fastq::{write_record, FastqReader, FastqRecord};
use crate::gzip::{has_gz_extension, AutoReader, AutoWriter};
use crate::quality::{
    compute_mean_quality_only, compute_read_quality, err_to_phred, filtlong_composite_score,
    ScoreWeights, NANO_HQ_MAX_ERR,
};

#[derive(Debug, Clone)]
pub struct FilterConfig {
    pub inputs: Vec<PathBuf>,
    pub output: Option<PathBuf>,
    pub min_length: usize,
    pub max_length: Option<usize>,
    pub min_mean_q: f64,
    pub min_window_q: f64,
    pub min_mean_acc: f64,
    pub min_window_acc: f64,
    pub window_size: usize,
    pub target_bases: Option<u64>,
    pub keep_percent: Option<f64>,
    pub weights: ScoreWeights,
    pub headcrop: usize,
    pub tailcrop: usize,
    pub to_fasta: bool,
    pub dedupe: bool,
    pub exclude_ids: Option<PathBuf>,
    pub nano_hq: bool,
    pub nano_hq_check: bool,
    pub gzip_level: u8,
    pub threads: usize,
    pub verbose: bool,
    pub json_out: Option<PathBuf>,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            output: None,
            min_length: 0,
            max_length: None,
            min_mean_q: 0.0,
            min_window_q: 0.0,
            min_mean_acc: 0.0,
            min_window_acc: 0.0,
            window_size: 250,
            target_bases: None,
            keep_percent: None,
            weights: ScoreWeights::default(),
            headcrop: 0,
            tailcrop: 0,
            to_fasta: false,
            dedupe: false,
            exclude_ids: None,
            nano_hq: false,
            nano_hq_check: false,
            gzip_level: 3,
            threads: 2,
            verbose: false,
            json_out: None,
        }
    }
}

#[derive(Debug, Default, Clone)]
pub struct FilterStats {
    pub total_reads: u64,
    pub input_bases: u64,
    pub excluded_reads: u64,
    pub dup_reads: u64,
    pub short_reads: u64,
    pub long_reads: u64,
    pub low_q_reads: u64,
    pub low_win_q_reads: u64,
    pub unfit_reads: u64,
    pub unfit_bases: u64,
    pub passing_reads: u64,
    pub passing_bases: u64,
    pub kept_reads: u64,
    pub kept_bases: u64,
    pub score_threshold: Option<f64>,
}

impl FilterStats {
    pub fn to_json(&self) -> String {
        let thresh = match self.score_threshold {
            Some(v) => format!("{v:.4}"),
            None => "null".to_string(),
        };
        format!(
            concat!(
                "{{\n",
                "  \"total_reads\": {},\n",
                "  \"input_bases\": {},\n",
                "  \"excluded_reads\": {},\n",
                "  \"duplicate_reads\": {},\n",
                "  \"short_reads\": {},\n",
                "  \"long_reads\": {},\n",
                "  \"low_mean_q_reads\": {},\n",
                "  \"low_window_q_reads\": {},\n",
                "  \"nano_hq_unfit_reads\": {},\n",
                "  \"nano_hq_unfit_bases\": {},\n",
                "  \"passing_reads\": {},\n",
                "  \"passing_bases\": {},\n",
                "  \"kept_reads\": {},\n",
                "  \"kept_bases\": {},\n",
                "  \"score_threshold\": {}\n",
                "}}"
            ),
            self.total_reads,
            self.input_bases,
            self.excluded_reads,
            self.dup_reads,
            self.short_reads,
            self.long_reads,
            self.low_q_reads,
            self.low_win_q_reads,
            self.unfit_reads,
            self.unfit_bases,
            self.passing_reads,
            self.passing_bases,
            self.kept_reads,
            self.kept_bases,
            thresh,
        )
    }
}

/// Compact per-candidate metadata retained in Pass 1 (24 bytes per passing read; zero sequence data).
#[derive(Debug, Clone, Copy)]
struct ReadCandidate {
    read_idx: u64,
    len: u32,
    mean_acc: f32,
    window_acc: f32,
}

/// Compact scored selection handle (16 bytes per passing read).
#[derive(Debug, Clone, Copy)]
struct ScoredRead {
    score: f32,
    len: u32,
    read_idx: u64,
}

/// Compact bitset storing 1 bit per input read for Pass 2 selection.
struct BitSet {
    words: Vec<u64>,
}

impl BitSet {
    fn new(n_bits: usize) -> Self {
        Self {
            words: vec![0u64; (n_bits + 63) / 64],
        }
    }

    #[inline]
    fn set(&mut self, idx: usize) {
        self.words[idx >> 6] |= 1u64 << (idx & 63);
    }

    #[inline]
    fn get(&self, idx: usize) -> bool {
        let w = idx >> 6;
        w < self.words.len() && ((self.words[w] >> (idx & 63)) & 1) != 0
    }
}

/// Flat batch of cropped quality slices transferred from the I/O thread to a scoring worker.
struct QualBatch {
    quals: Vec<u8>,
    /// `(read_idx, start_offset, slice_len)`
    items: Vec<(u64, usize, usize)>,
}

impl QualBatch {
    fn with_capacity() -> Self {
        Self {
            quals: Vec::with_capacity(2 * 1024 * 1024),
            items: Vec::with_capacity(512),
        }
    }

    fn clear(&mut self) {
        self.quals.clear();
        self.items.clear();
    }
}

fn load_exclude_ids(path: &Path) -> io::Result<HashSet<Vec<u8>>> {
    let f = File::open(path)?;
    let reader = BufReader::with_capacity(64 * 1024, f);
    let mut set = HashSet::new();
    for line in reader.lines() {
        let l = line?;
        let trimmed = l.trim_start_matches('@');
        let id = trimmed.split([' ', '\t', '\r', '\n']).next().unwrap_or("");
        if !id.is_empty() {
            set.insert(id.as_bytes().to_vec());
        }
    }
    Ok(set)
}

fn effective_min_mean_q(cfg: &FilterConfig) -> f64 {
    if cfg.nano_hq {
        let hq_q = err_to_phred(NANO_HQ_MAX_ERR);
        cfg.min_mean_q.max(hq_q)
    } else {
        cfg.min_mean_q
    }
}

/// Run the `filter` pipeline and return summary statistics.
pub fn run_filter(cfg: &FilterConfig) -> io::Result<FilterStats> {
    if cfg.window_size == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--window-size must be >= 1",
        ));
    }
    let inputs: Vec<PathBuf> = if cfg.inputs.is_empty() {
        vec![PathBuf::from("-")]
    } else {
        cfg.inputs.clone()
    };

    let need_two_pass = cfg.target_bases.is_some()
        || cfg
            .keep_percent
            .map(|p| p > 0.0 && p < 100.0)
            .unwrap_or(false);

    if need_two_pass && inputs.iter().any(|p| p == Path::new("-")) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--target-bases and --keep-percent require seekable file inputs (not stdin '-')",
        ));
    }

    let exclude_set = match &cfg.exclude_ids {
        Some(p) => Some(load_exclude_ids(p)?),
        None => None,
    };

    let stats = if need_two_pass {
        run_two_pass(cfg, &inputs, exclude_set.as_ref())?
    } else {
        run_single_pass(cfg, &inputs, exclude_set.as_ref())?
    };

    log_filter_summary(cfg, &stats);
    if let Some(jp) = &cfg.json_out {
        let mut jf = File::create(jp)?;
        jf.write_all(stats.to_json().as_bytes())?;
        jf.write_all(b"\n")?;
    }
    Ok(stats)
}

fn log_filter_summary(cfg: &FilterConfig, stats: &FilterStats) {
    eprintln!("[filtlong-rs] Total reads: {}", stats.total_reads);
    eprintln!("[filtlong-rs] Input bases: {}", stats.input_bases);
    if stats.excluded_reads > 0 {
        eprintln!("[filtlong-rs] Excluded: {}", stats.excluded_reads);
    }
    if stats.dup_reads > 0 {
        eprintln!("[filtlong-rs] Duplicates dropped: {}", stats.dup_reads);
    }
    eprintln!(
        "[filtlong-rs] Filtered out: short={} long={} low_mean_q={} low_window_q={}",
        stats.short_reads, stats.long_reads, stats.low_q_reads, stats.low_win_q_reads
    );
    if cfg.nano_hq || cfg.nano_hq_check {
        let pct = if stats.input_bases > 0 {
            100.0 * stats.unfit_bases as f64 / stats.input_bases as f64
        } else {
            0.0
        };
        eprintln!(
            "[filtlong-rs] nano-hq fit: {} reads / {} bases ({:.2}%) above 5% mean error",
            stats.unfit_reads, stats.unfit_bases, pct
        );
    }
    if let Some(th) = stats.score_threshold {
        eprintln!("[filtlong-rs] Score threshold: {:.3}", th);
    }
    eprintln!(
        "[filtlong-rs] Kept reads: {} ({} bases)",
        stats.kept_reads, stats.kept_bases
    );
}

fn use_async_writer(cfg: &FilterConfig) -> bool {
    cfg.threads >= 2
        && cfg
            .output
            .as_ref()
            .map(|p| has_gz_extension(p))
            .unwrap_or(false)
}

fn run_single_pass(
    cfg: &FilterConfig,
    inputs: &[PathBuf],
    exclude_set: Option<&HashSet<Vec<u8>>>,
) -> io::Result<FilterStats> {
    let min_q = effective_min_mean_q(cfg);
    let check_hq = cfg.nano_hq || cfg.nano_hq_check;
    let check_window = cfg.min_window_q > 0.0 || cfg.min_window_acc > 0.0;
    let mut seen_ids: Option<HashSet<Vec<u8>>> = if cfg.dedupe {
        Some(HashSet::new())
    } else {
        None
    };

    let mut stats = FilterStats::default();
    let writer = AutoWriter::create(cfg.output.as_deref(), cfg.gzip_level)?;

    if use_async_writer(cfg) {
        let (tx, rx) = mpsc::sync_channel::<Vec<u8>>(8);
        let (ret_tx, ret_rx) = mpsc::sync_channel::<Vec<u8>>(8);
        for _ in 0..8 {
            let _ = ret_tx.send(Vec::with_capacity(256 * 1024));
        }

        let write_res: io::Result<()> = thread::scope(|s| {
            let wh = s.spawn(move || -> io::Result<()> {
                let mut w = writer;
                while let Ok(buf) = rx.recv() {
                    w.write_all(&buf)?;
                    let _ = ret_tx.send(buf);
                }
                w.finish()
            });

            let mut out_buf = ret_rx
                .recv()
                .unwrap_or_else(|_| Vec::with_capacity(256 * 1024));
            out_buf.clear();
            let mut rec = FastqRecord::default();

            let prod_res: io::Result<()> = (|| {
                for path in inputs {
                    let reader = AutoReader::open(path, false)?;
                    let mut fq = FastqReader::new(reader);
                    while fq.read_record(&mut rec)? {
                        if process_single_pass_record(
                            cfg,
                            &rec,
                            min_q,
                            check_hq,
                            check_window,
                            exclude_set,
                            &mut seen_ids,
                            &mut stats,
                            &mut out_buf,
                        )? && out_buf.len() >= 256 * 1024
                        {
                            let send_buf = std::mem::replace(
                                &mut out_buf,
                                ret_rx
                                    .recv()
                                    .unwrap_or_else(|_| Vec::with_capacity(256 * 1024)),
                            );
                            out_buf.clear();
                            if tx.send(send_buf).is_err() {
                                return Err(io::Error::new(
                                    io::ErrorKind::BrokenPipe,
                                    "writer thread terminated early",
                                ));
                            }
                        }
                    }
                }
                if !out_buf.is_empty() {
                    let _ = tx.send(out_buf);
                }
                Ok(())
            })();

            drop(tx);
            let wr = wh.join().map_err(|_| {
                io::Error::new(io::ErrorKind::Other, "writer thread panicked")
            })?;
            prod_res?;
            wr
        });
        write_res?;
    } else {
        let mut w = writer;
        let mut rec = FastqRecord::default();
        for path in inputs {
            let reader = AutoReader::open(path, false)?;
            let mut fq = FastqReader::new(reader);
            while fq.read_record(&mut rec)? {
                process_single_pass_record(
                    cfg,
                    &rec,
                    min_q,
                    check_hq,
                    check_window,
                    exclude_set,
                    &mut seen_ids,
                    &mut stats,
                    &mut w,
                )?;
            }
        }
        w.finish()?;
    }

    Ok(stats)
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn process_single_pass_record<W: Write>(
    cfg: &FilterConfig,
    rec: &FastqRecord,
    min_q: f64,
    check_hq: bool,
    check_window: bool,
    exclude_set: Option<&HashSet<Vec<u8>>>,
    seen_ids: &mut Option<HashSet<Vec<u8>>>,
    stats: &mut FilterStats,
    out: &mut W,
) -> io::Result<bool> {
    stats.total_reads += 1;
    let raw_len = rec.seq.len();
    stats.input_bases += raw_len as u64;

    if let Some(ex) = exclude_set {
        if ex.contains(rec.id()) {
            stats.excluded_reads += 1;
            return Ok(false);
        }
    }
    if let Some(seen) = seen_ids.as_mut() {
        if !seen.insert(rec.id().to_vec()) {
            stats.dup_reads += 1;
            return Ok(false);
        }
    }

    let crop_total = cfg.headcrop.saturating_add(cfg.tailcrop);
    let eff_len = raw_len.saturating_sub(crop_total);
    if eff_len < cfg.min_length || eff_len == 0 {
        stats.short_reads += 1;
        return Ok(false);
    }
    if let Some(max_l) = cfg.max_length {
        if eff_len > max_l {
            stats.long_reads += 1;
            return Ok(false);
        }
    }

    let qual_slice = &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop];
    let need_qual = min_q > 0.0 || cfg.min_mean_acc > 0.0 || check_window || check_hq;
    if need_qual {
        let win = if check_window { cfg.window_size } else { 0 };
        let m = compute_read_quality(qual_slice, win);
        if check_hq && m.mean_err > NANO_HQ_MAX_ERR {
            stats.unfit_reads += 1;
            stats.unfit_bases += eff_len as u64;
        }
        if (min_q > 0.0 && m.mean_phred_q < min_q)
            || (cfg.min_mean_acc > 0.0 && m.mean_acc < cfg.min_mean_acc)
        {
            stats.low_q_reads += 1;
            return Ok(false);
        }
        if (cfg.min_window_q > 0.0 && m.min_window_phred_q < cfg.min_window_q)
            || (cfg.min_window_acc > 0.0 && m.min_window_acc < cfg.min_window_acc)
        {
            stats.low_win_q_reads += 1;
            return Ok(false);
        }
    }

    stats.passing_reads += 1;
    stats.passing_bases += eff_len as u64;
    stats.kept_reads += 1;
    stats.kept_bases += eff_len as u64;
    write_record(out, rec, cfg.headcrop, cfg.tailcrop, cfg.to_fasta)?;
    Ok(true)
}

fn run_two_pass(
    cfg: &FilterConfig,
    inputs: &[PathBuf],
    exclude_set: Option<&HashSet<Vec<u8>>>,
) -> io::Result<FilterStats> {
    let min_q = effective_min_mean_q(cfg);
    let check_hq = cfg.nano_hq || cfg.nano_hq_check;
    let mut stats = FilterStats::default();

    // Pass 1: stream all inputs, filter by length/Q/window-Q, collect compact candidates
    // and global min/max mean accuracy across all reads (matching Filtlong score scaling).
    let (candidates, min_acc, max_acc) = if cfg.threads >= 2 {
        pass1_pipelined(cfg, inputs, exclude_set, min_q, check_hq, &mut stats)?
    } else {
        pass1_serial(cfg, inputs, exclude_set, min_q, check_hq, &mut stats)?
    };

    if candidates.is_empty() {
        let w = AutoWriter::create(cfg.output.as_deref(), cfg.gzip_level)?;
        w.finish()?;
        return Ok(stats);
    }

    let mut scored: Vec<ScoredRead> = Vec::with_capacity(candidates.len());
    for c in &candidates {
        let (ls, ms, ws, final_s) = filtlong_composite_score(
            c.len,
            c.mean_acc as f64,
            c.window_acc as f64,
            min_acc,
            max_acc,
            cfg.weights,
        );
        if cfg.verbose {
            eprintln!(
                "read#{}\tlen={}\tmean_acc={:.2}\twin_acc={:.2}\tlen_s={:.2}\tmean_s={:.2}\twin_s={:.2}\tfinal={:.2}",
                c.read_idx, c.len, c.mean_acc, c.window_acc, ls, ms, ws, final_s
            );
        }
        scored.push(ScoredRead {
            score: final_s as f32,
            len: c.len,
            read_idx: c.read_idx,
        });
    }
    drop(candidates);

    // O(N log N) deterministic descending sort by composite score (tie-break by read_idx).
    scored.sort_unstable_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| a.read_idx.cmp(&b.read_idx))
    });

    let budget_t = cfg.target_bases.unwrap_or(u64::MAX);
    let budget_p = cfg
        .keep_percent
        .map(|p| ((stats.input_bases as f64) * (p.clamp(0.0, 100.0) / 100.0)).round() as u64)
        .unwrap_or(u64::MAX);
    let budget = budget_t.min(budget_p);

    let mut selected = BitSet::new(stats.total_reads as usize);
    let mut kept_bases = 0u64;
    let mut kept_reads = 0u64;
    let mut last_score: Option<f64> = None;

    for s in &scored {
        if kept_bases >= budget {
            break;
        }
        selected.set(s.read_idx as usize);
        kept_bases += s.len as u64;
        kept_reads += 1;
        last_score = Some(s.score as f64);
    }
    drop(scored);

    stats.kept_reads = kept_reads;
    stats.kept_bases = kept_bases;
    stats.score_threshold = last_score;

    // Pass 2: stream inputs in original order and emit only selected reads.
    pass2_emit(cfg, inputs, &selected)?;

    Ok(stats)
}

fn record_acc_bounds(min_acc: &mut f64, max_acc: &mut f64, acc: f64) {
    if acc < *min_acc {
        *min_acc = acc;
    }
    if acc > *max_acc {
        *max_acc = acc;
    }
}

fn pass1_serial(
    cfg: &FilterConfig,
    inputs: &[PathBuf],
    exclude_set: Option<&HashSet<Vec<u8>>>,
    min_q: f64,
    check_hq: bool,
    stats: &mut FilterStats,
) -> io::Result<(Vec<ReadCandidate>, f64, f64)> {
    let mut seen_ids: Option<HashSet<Vec<u8>>> = if cfg.dedupe {
        Some(HashSet::new())
    } else {
        None
    };
    let mut candidates = Vec::new();
    let mut min_acc = f64::INFINITY;
    let mut max_acc = f64::NEG_INFINITY;
    let mut rec = FastqRecord::default();
    let mut read_idx = 0u64;

    for path in inputs {
        let reader = AutoReader::open(path, false)?;
        let mut fq = FastqReader::new(reader);
        while fq.read_record(&mut rec)? {
            let idx = read_idx;
            read_idx += 1;
            stats.total_reads += 1;
            let raw_len = rec.seq.len();
            stats.input_bases += raw_len as u64;

            if let Some(ex) = exclude_set {
                if ex.contains(rec.id()) {
                    stats.excluded_reads += 1;
                    continue;
                }
            }
            if let Some(seen) = seen_ids.as_mut() {
                if !seen.insert(rec.id().to_vec()) {
                    stats.dup_reads += 1;
                    continue;
                }
            }

            let crop_total = cfg.headcrop.saturating_add(cfg.tailcrop);
            let eff_len = raw_len.saturating_sub(crop_total);
            if eff_len < cfg.min_length || eff_len == 0 {
                if !rec.qual.is_empty() {
                    let qslice = if eff_len > 0 {
                        &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop]
                    } else {
                        &rec.qual[..]
                    };
                    let (mean_err, _) = compute_mean_quality_only(qslice);
                    let acc = ((1.0 - mean_err) * 100.0).clamp(0.0, 100.0);
                    record_acc_bounds(&mut min_acc, &mut max_acc, acc);
                }
                stats.short_reads += 1;
                continue;
            }
            if let Some(max_l) = cfg.max_length {
                if eff_len > max_l {
                    let qslice = &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop];
                    let (mean_err, _) = compute_mean_quality_only(qslice);
                    let acc = ((1.0 - mean_err) * 100.0).clamp(0.0, 100.0);
                    record_acc_bounds(&mut min_acc, &mut max_acc, acc);
                    stats.long_reads += 1;
                    continue;
                }
            }

            let qual_slice = &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop];
            let m = compute_read_quality(qual_slice, cfg.window_size);
            record_acc_bounds(&mut min_acc, &mut max_acc, m.mean_acc);
            if check_hq && m.mean_err > NANO_HQ_MAX_ERR {
                stats.unfit_reads += 1;
                stats.unfit_bases += eff_len as u64;
            }
            if (min_q > 0.0 && m.mean_phred_q < min_q)
                || (cfg.min_mean_acc > 0.0 && m.mean_acc < cfg.min_mean_acc)
            {
                stats.low_q_reads += 1;
                continue;
            }
            if (cfg.min_window_q > 0.0 && m.min_window_phred_q < cfg.min_window_q)
                || (cfg.min_window_acc > 0.0 && m.min_window_acc < cfg.min_window_acc)
            {
                stats.low_win_q_reads += 1;
                continue;
            }

            stats.passing_reads += 1;
            stats.passing_bases += eff_len as u64;
            candidates.push(ReadCandidate {
                read_idx: idx,
                len: eff_len.min(u32::MAX as usize) as u32,
                mean_acc: m.mean_acc as f32,
                window_acc: m.min_window_acc as f32,
            });
        }
    }

    Ok((candidates, min_acc, max_acc))
}

/// Pipelined Pass 1: thread 1 decompresses & parses FASTQ into flat quality batches;
/// thread 2 scores Phred error rates and sliding windows concurrently.
fn pass1_pipelined(
    cfg: &FilterConfig,
    inputs: &[PathBuf],
    exclude_set: Option<&HashSet<Vec<u8>>>,
    min_q: f64,
    check_hq: bool,
    stats: &mut FilterStats,
) -> io::Result<(Vec<ReadCandidate>, f64, f64)> {
    let (work_tx, work_rx) = mpsc::sync_channel::<QualBatch>(4);
    let (pool_tx, pool_rx) = mpsc::sync_channel::<QualBatch>(4);
    for _ in 0..4 {
        let _ = pool_tx.send(QualBatch::with_capacity());
    }

    let window_size = cfg.window_size;
    let min_win_q = cfg.min_window_q;
    let min_mean_acc = cfg.min_mean_acc;
    let min_win_acc = cfg.min_window_acc;

    struct WorkerOutcome {
        candidates: Vec<ReadCandidate>,
        min_acc: f64,
        max_acc: f64,
        low_q_reads: u64,
        low_win_q_reads: u64,
        unfit_reads: u64,
        unfit_bases: u64,
        passing_reads: u64,
        passing_bases: u64,
    }

    let (prod_res, prod_min_acc, prod_max_acc, worker_out) = thread::scope(|s| {
        let worker = s.spawn(move || -> WorkerOutcome {
            let mut out = WorkerOutcome {
                candidates: Vec::new(),
                min_acc: f64::INFINITY,
                max_acc: f64::NEG_INFINITY,
                low_q_reads: 0,
                low_win_q_reads: 0,
                unfit_reads: 0,
                unfit_bases: 0,
                passing_reads: 0,
                passing_bases: 0,
            };
            while let Ok(batch) = work_rx.recv() {
                for &(read_idx, start, len) in &batch.items {
                    let qslice = &batch.quals[start..start + len];
                    let m = compute_read_quality(qslice, window_size);
                    record_acc_bounds(&mut out.min_acc, &mut out.max_acc, m.mean_acc);
                    if check_hq && m.mean_err > NANO_HQ_MAX_ERR {
                        out.unfit_reads += 1;
                        out.unfit_bases += len as u64;
                    }
                    if (min_q > 0.0 && m.mean_phred_q < min_q)
                        || (min_mean_acc > 0.0 && m.mean_acc < min_mean_acc)
                    {
                        out.low_q_reads += 1;
                        continue;
                    }
                    if (min_win_q > 0.0 && m.min_window_phred_q < min_win_q)
                        || (min_win_acc > 0.0 && m.min_window_acc < min_win_acc)
                    {
                        out.low_win_q_reads += 1;
                        continue;
                    }
                    out.passing_reads += 1;
                    out.passing_bases += len as u64;
                    out.candidates.push(ReadCandidate {
                        read_idx,
                        len: len.min(u32::MAX as usize) as u32,
                        mean_acc: m.mean_acc as f32,
                        window_acc: m.min_window_acc as f32,
                    });
                }
                let _ = pool_tx.send(batch);
            }
            out
        });

        let mut seen_ids: Option<HashSet<Vec<u8>>> = if cfg.dedupe {
            Some(HashSet::new())
        } else {
            None
        };
        let mut prod_min_acc = f64::INFINITY;
        let mut prod_max_acc = f64::NEG_INFINITY;
        let mut rec = FastqRecord::default();
        let mut read_idx = 0u64;
        let mut batch = pool_rx.recv().unwrap_or_else(|_| QualBatch::with_capacity());
        batch.clear();

        let prod_res: io::Result<()> = (|| {
            for path in inputs {
                let reader = AutoReader::open(path, false)?;
                let mut fq = FastqReader::new(reader);
                while fq.read_record(&mut rec)? {
                    let idx = read_idx;
                    read_idx += 1;
                    stats.total_reads += 1;
                    let raw_len = rec.seq.len();
                    stats.input_bases += raw_len as u64;

                    if let Some(ex) = exclude_set {
                        if ex.contains(rec.id()) {
                            stats.excluded_reads += 1;
                            continue;
                        }
                    }
                    if let Some(seen) = seen_ids.as_mut() {
                        if !seen.insert(rec.id().to_vec()) {
                            stats.dup_reads += 1;
                            continue;
                        }
                    }

                    let crop_total = cfg.headcrop.saturating_add(cfg.tailcrop);
                    let eff_len = raw_len.saturating_sub(crop_total);
                    if eff_len < cfg.min_length || eff_len == 0 {
                        if !rec.qual.is_empty() {
                            let qslice = if eff_len > 0 {
                                &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop]
                            } else {
                                &rec.qual[..]
                            };
                            let (mean_err, _) = compute_mean_quality_only(qslice);
                            let acc = ((1.0 - mean_err) * 100.0).clamp(0.0, 100.0);
                            record_acc_bounds(&mut prod_min_acc, &mut prod_max_acc, acc);
                        }
                        stats.short_reads += 1;
                        continue;
                    }
                    if let Some(max_l) = cfg.max_length {
                        if eff_len > max_l {
                            let qslice = &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop];
                            let (mean_err, _) = compute_mean_quality_only(qslice);
                            let acc = ((1.0 - mean_err) * 100.0).clamp(0.0, 100.0);
                            record_acc_bounds(&mut prod_min_acc, &mut prod_max_acc, acc);
                            stats.long_reads += 1;
                            continue;
                        }
                    }

                    let qslice = &rec.qual[cfg.headcrop..raw_len - cfg.tailcrop];
                    let start = batch.quals.len();
                    batch.quals.extend_from_slice(qslice);
                    batch.items.push((idx, start, eff_len));

                    if batch.items.len() >= 512 || batch.quals.len() >= 2 * 1024 * 1024 {
                        let next = pool_rx.recv().unwrap_or_else(|_| QualBatch::with_capacity());
                        let full = std::mem::replace(&mut batch, next);
                        batch.clear();
                        let _ = work_tx.send(full);
                    }
                }
            }
            if !batch.items.is_empty() {
                let _ = work_tx.send(batch);
            }
            Ok(())
        })();

        drop(work_tx);
        let worker_out = worker.join().expect("scoring worker thread panicked");
        (prod_res, prod_min_acc, prod_max_acc, worker_out)
    });

    prod_res?;
    stats.low_q_reads += worker_out.low_q_reads;
    stats.low_win_q_reads += worker_out.low_win_q_reads;
    stats.unfit_reads += worker_out.unfit_reads;
    stats.unfit_bases += worker_out.unfit_bases;
    stats.passing_reads += worker_out.passing_reads;
    stats.passing_bases += worker_out.passing_bases;
    let min_acc = prod_min_acc.min(worker_out.min_acc);
    let max_acc = prod_max_acc.max(worker_out.max_acc);
    Ok((worker_out.candidates, min_acc, max_acc))
}

fn pass2_emit(cfg: &FilterConfig, inputs: &[PathBuf], selected: &BitSet) -> io::Result<()> {
    let writer = AutoWriter::create(cfg.output.as_deref(), cfg.gzip_level)?;

    if use_async_writer(cfg) {
        let (tx, rx) = mpsc::sync_channel::<Vec<u8>>(8);
        let (ret_tx, ret_rx) = mpsc::sync_channel::<Vec<u8>>(8);
        for _ in 0..8 {
            let _ = ret_tx.send(Vec::with_capacity(256 * 1024));
        }

        thread::scope(|s| {
            let wh = s.spawn(move || -> io::Result<()> {
                let mut w = writer;
                while let Ok(buf) = rx.recv() {
                    w.write_all(&buf)?;
                    let _ = ret_tx.send(buf);
                }
                w.finish()
            });

            let mut out_buf = ret_rx
                .recv()
                .unwrap_or_else(|_| Vec::with_capacity(256 * 1024));
            out_buf.clear();
            let mut rec = FastqRecord::default();
            let mut read_idx = 0usize;

            let prod_res: io::Result<()> = (|| {
                for path in inputs {
                    let reader = AutoReader::open(path, false)?;
                    let mut fq = FastqReader::new(reader);
                    while fq.read_record(&mut rec)? {
                        if selected.get(read_idx) {
                            write_record(
                                &mut out_buf,
                                &rec,
                                cfg.headcrop,
                                cfg.tailcrop,
                                cfg.to_fasta,
                            )?;
                            if out_buf.len() >= 256 * 1024 {
                                let send_buf = std::mem::replace(
                                    &mut out_buf,
                                    ret_rx
                                        .recv()
                                        .unwrap_or_else(|_| Vec::with_capacity(256 * 1024)),
                                );
                                out_buf.clear();
                                if tx.send(send_buf).is_err() {
                                    return Err(io::Error::new(
                                        io::ErrorKind::BrokenPipe,
                                        "writer thread terminated early",
                                    ));
                                }
                            }
                        }
                        read_idx += 1;
                    }
                }
                if !out_buf.is_empty() {
                    let _ = tx.send(out_buf);
                }
                Ok(())
            })();

            drop(tx);
            let wr = wh.join().map_err(|_| {
                io::Error::new(io::ErrorKind::Other, "writer thread panicked")
            })?;
            prod_res?;
            wr
        })
    } else {
        let mut w = writer;
        let mut rec = FastqRecord::default();
        let mut read_idx = 0usize;
        for path in inputs {
            let reader = AutoReader::open(path, false)?;
            let mut fq = FastqReader::new(reader);
            while fq.read_record(&mut rec)? {
                if selected.get(read_idx) {
                    write_record(&mut w, &rec, cfg.headcrop, cfg.tailcrop, cfg.to_fasta)?;
                }
                read_idx += 1;
            }
        }
        w.finish()
    }
}
