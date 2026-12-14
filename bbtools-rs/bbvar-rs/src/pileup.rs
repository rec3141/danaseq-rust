//! `pileup` (`pileup.sh`): direct BAM/SAM per-contig coverage, GC, median, stddev,
//! coverage histogram, RPKM/FPKM, and binned coverage via O(reads + genome_len) difference arrays.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use crate::bam_sam::{
    AlignmentReader, AlignmentRecord, CigarOp, FastaRef, FLAG_DUP, FLAG_PAIRED, FLAG_PROPER_PAIR,
    FLAG_QCFAIL, FLAG_READ1, FLAG_REVERSE, FLAG_SECONDARY, FLAG_UNMAP,
};
use crate::cli::{filter_null_path, is_stdout_spec, ParsedArgs};

const HIST_DIRECT_CAP: usize = 65536;

/// Configuration for `pileup`.
#[derive(Debug, Clone)]
pub struct PileupConfig {
    pub in_path: String,
    pub ref_path: Option<String>,
    pub out_path: Option<String>,
    pub hist_path: Option<String>,
    pub rpkm_path: Option<String>,
    pub bincov_path: Option<String>,
    pub binsize: usize,
    pub keepshortbins: bool,
    pub minmapq: u8,
    pub mincov: u32,
    pub secondary: bool,
    pub delcoverage: bool,
    pub addfromref: bool,
    pub nzo: bool,
    pub twocolumn: bool,
    pub header: bool,
    pub headerpound: bool,
    pub covminscaf: usize,
    pub threads: usize,
    pub quiet: bool,
}

impl PileupConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let in_path = args
            .get(&["in", "in1"])
            .map(str::to_string)
            .or_else(|| args.positionals.first().cloned())
            .ok_or_else(|| "pileup requires in=<bam|sam|sam.gz>".to_string())?;
        let ref_path = filter_null_path(args.get(&["ref"]).map(str::to_string));
        let out_path = filter_null_path(args.get(&["out", "covstats"]).map(str::to_string));
        let hist_path = filter_null_path(args.get(&["hist", "covhist"]).map(str::to_string));
        let rpkm_path = filter_null_path(args.get(&["rpkm", "fpkm"]).map(str::to_string));
        let bincov_path = filter_null_path(args.get(&["bincov"]).map(str::to_string));
        let binsize = args.get_usize(&["binsize"], 1000)?.max(1);
        let keepshortbins = args.get_bool(&["keepshortbins", "ksb"], true)?;
        let minmapq = args.get_usize(&["minmapq", "minq"], 0)?.min(255) as u8;
        let mincov = args.get_u32(&["mincov"], 1)?;
        let secondary = args.get_bool(&["secondary"], false)?;
        let delcoverage = args.get_bool(&["delcoverage", "delcov"], true)?;
        let addfromref = args.get_bool(&["addfromref"], true)?;
        let nzo = args.get_bool(&["nzo"], false)?;
        let twocolumn = args.get_bool(&["twocolumn"], false)?;
        let header = args.get_bool(&["header", "hdr"], true)?;
        let headerpound = args.get_bool(&["headerpound", "#"], true)?;
        let covminscaf = args.get_usize(&["covminscaf", "minscaf"], 0)?;
        let threads = args.threads()?;
        let quiet = args.get_bool(&["quiet", "q"], false)?;

        Ok(Self {
            in_path,
            ref_path,
            out_path,
            hist_path,
            rpkm_path,
            bincov_path,
            binsize,
            keepshortbins,
            minmapq,
            mincov,
            secondary,
            delcoverage,
            addfromref,
            nzo,
            twocolumn,
            header,
            headerpound,
            covminscaf,
            threads,
            quiet,
        })
    }
}

/// Finalized per-contig coverage statistics.
#[derive(Debug, Clone, Default)]
pub struct ContigCovStats {
    pub name: String,
    pub len: usize,
    pub ref_gc: f64,
    pub avg_fold: f64,
    pub covered_bases: usize,
    pub covered_percent: f64,
    pub plus_reads: u64,
    pub minus_reads: u64,
    pub frags: u64,
    pub read_bases: u64,
    pub read_gc_bases: u64,
    pub read_acgt_bases: u64,
    pub median_fold: u32,
    pub std_dev: f64,
}

impl ContigCovStats {
    pub fn read_gc(&self) -> f64 {
        if self.read_acgt_bases == 0 {
            0.0
        } else {
            self.read_gc_bases as f64 / self.read_acgt_bases as f64
        }
    }
}

/// One bin entry for `bincov=` output.
#[derive(Debug, Clone)]
struct BinRecord {
    tid: usize,
    cov: f64,
    pos: usize,
    running_pos: u64,
}

/// Global depth histogram supporting arbitrary depths.
#[derive(Default)]
struct GlobalHist {
    direct: Vec<u64>,
    overflow: HashMap<u32, u64>,
    max_depth: u32,
}

impl GlobalHist {
    fn new() -> Self {
        Self {
            direct: vec![0u64; 1024],
            overflow: HashMap::new(),
            max_depth: 0,
        }
    }

    #[inline]
    fn add(&mut self, depth: u32, count: u64) {
        if count == 0 {
            return;
        }
        if depth > self.max_depth {
            self.max_depth = depth;
        }
        let d = depth as usize;
        if d < HIST_DIRECT_CAP {
            if d >= self.direct.len() {
                let new_len = (d + 1).next_power_of_two().min(HIST_DIRECT_CAP);
                self.direct.resize(new_len, 0);
            }
            self.direct[d] += count;
        } else {
            *self.overflow.entry(depth).or_insert(0) += count;
        }
    }

    fn merge(&mut self, other: &GlobalHist) {
        for (d, &c) in other.direct.iter().enumerate() {
            if c > 0 {
                self.add(d as u32, c);
            }
        }
        for (&d, &c) in &other.overflow {
            self.add(d, c);
        }
    }
}

/// Applies CIGAR reference coverage spans to a difference array `diff[0..=contig_len]`.
#[inline]
fn apply_cigar_diff(
    diff: &mut [i32],
    contig_len: usize,
    start_pos: i32,
    cigar: &[(CigarOp, u32)],
    delcoverage: bool,
) -> u64 {
    if start_pos < 0 || contig_len == 0 {
        return 0;
    }
    let mut ref_pos = start_pos as usize;
    let mut covered_ref_bases = 0u64;
    let mut seg_start: Option<usize> = None;

    for &(op, len) in cigar {
        let l = len as usize;
        match op {
            CigarOp::Match | CigarOp::Equal | CigarOp::Diff => {
                if seg_start.is_none() {
                    seg_start = Some(ref_pos);
                }
                ref_pos = ref_pos.saturating_add(l);
            }
            CigarOp::Del => {
                if delcoverage {
                    if seg_start.is_none() {
                        seg_start = Some(ref_pos);
                    }
                    ref_pos = ref_pos.saturating_add(l);
                } else {
                    if let Some(s) = seg_start.take() {
                        covered_ref_bases += add_interval(diff, contig_len, s, ref_pos);
                    }
                    ref_pos = ref_pos.saturating_add(l);
                }
            }
            CigarOp::RefSkip => {
                if let Some(s) = seg_start.take() {
                    covered_ref_bases += add_interval(diff, contig_len, s, ref_pos);
                }
                ref_pos = ref_pos.saturating_add(l);
            }
            CigarOp::Ins | CigarOp::SoftClip | CigarOp::HardClip | CigarOp::Pad => {}
        }
    }
    if let Some(s) = seg_start {
        covered_ref_bases += add_interval(diff, contig_len, s, ref_pos);
    }
    covered_ref_bases
}

#[inline(always)]
fn add_interval(diff: &mut [i32], contig_len: usize, start: usize, end: usize) -> u64 {
    if start >= contig_len || end <= start {
        return 0;
    }
    let e = end.min(contig_len);
    diff[start] += 1;
    diff[e] -= 1;
    (e - start) as u64
}

/// Finalizes one contig from its difference array `diff[0..=len]`, updating stats,
/// global histogram, and optional binned coverage.
fn finalize_contig(
    tid: usize,
    diff: &[i32],
    stat: &mut ContigCovStats,
    mincov: u32,
    want_hist: bool,
    global_hist: &mut GlobalHist,
    bincov_opts: Option<(usize, bool, u64)>,
    bins_out: &mut Vec<BinRecord>,
    local_counts: &mut Vec<u32>,
    overflow_depths: &mut Vec<u32>,
) {
    let len = stat.len;
    if len == 0 {
        return;
    }

    local_counts.clear();
    overflow_depths.clear();
    let mut cur: i64 = 0;
    let mut sum_depth: u64 = 0;
    let mut covered: usize = 0;
    let mut max_d: usize = 0;

    let mut bin_sum: u64 = 0;
    let mut bin_len: usize = 0;
    let (binsize, keepshort, base_running) = bincov_opts.unwrap_or((0, false, 0));

    for i in 0..len {
        cur += diff[i] as i64;
        let d = if cur > 0 { cur as u32 } else { 0 };
        sum_depth += d as u64;
        if d >= mincov {
            covered += 1;
        }
        let du = d as usize;
        if du < HIST_DIRECT_CAP {
            if du >= local_counts.len() {
                local_counts.resize((du + 1).max(64).next_power_of_two().min(HIST_DIRECT_CAP), 0);
            }
            local_counts[du] += 1;
            if du > max_d {
                max_d = du;
            }
        } else {
            overflow_depths.push(d);
        }

        if binsize > 0 {
            bin_sum += d as u64;
            bin_len += 1;
            if bin_len == binsize {
                let start_off = i + 1 - bin_len;
                bins_out.push(BinRecord {
                    tid,
                    cov: bin_sum as f64 / bin_len as f64,
                    pos: i + 1,
                    running_pos: base_running + start_off as u64,
                });
                bin_sum = 0;
                bin_len = 0;
            }
        }
    }

    if binsize > 0 && bin_len > 0 && keepshort {
        let start_off = len - bin_len;
        bins_out.push(BinRecord {
            tid,
            cov: bin_sum as f64 / bin_len as f64,
            pos: len,
            running_pos: base_running + start_off as u64,
        });
    }

    let mean = sum_depth as f64 / len as f64;
    stat.avg_fold = mean;
    stat.covered_bases = covered;
    stat.covered_percent = 100.0 * covered as f64 / len as f64;

    // Exact median (lower middle element matching BBTools) and exact centered population Std_Dev.
    let target = (len + 1) / 2;
    let mut cum = 0usize;
    let mut median_found = false;
    let mut median = 0u32;
    let mut sum_sq_diff = 0.0f64;

    let upper = (max_d + 1).min(local_counts.len());
    for (d, &cnt) in local_counts[..upper].iter().enumerate() {
        if cnt == 0 {
            continue;
        }
        let c64 = cnt as u64;
        if want_hist {
            global_hist.add(d as u32, c64);
        }
        if !median_found {
            cum += cnt as usize;
            if cum >= target {
                median = d as u32;
                median_found = true;
            }
        }
        let delta = d as f64 - mean;
        sum_sq_diff += (cnt as f64) * delta * delta;
    }

    if !overflow_depths.is_empty() {
        if !median_found {
            overflow_depths.sort_unstable();
        }
        for &d in overflow_depths.iter() {
            if want_hist {
                global_hist.add(d, 1);
            }
            if !median_found {
                cum += 1;
                if cum >= target {
                    median = d;
                    median_found = true;
                }
            }
            let delta = d as f64 - mean;
            sum_sq_diff += delta * delta;
        }
    }

    stat.median_fold = median;
    stat.std_dev = (sum_sq_diff / len as f64).max(0.0).sqrt();
}

/// Executes the `pileup` subcommand.
pub fn run_pileup(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }
    let cfg = PileupConfig::from_args(args)?;
    let t0 = Instant::now();

    let mut reader = AlignmentReader::open(Path::new(&cfg.in_path), cfg.threads)
        .map_err(|e| format!("failed to open alignment '{}': {e}", cfg.in_path))?;

    let header = reader.header().clone();
    let mut stats: Vec<ContigCovStats> = header
        .contigs
        .iter()
        .map(|c| ContigCovStats {
            name: c.name.clone(),
            len: c.len,
            ..Default::default()
        })
        .collect();

    if let Some(ref ref_path) = cfg.ref_path {
        let mut name_to_tid: HashMap<String, usize> = header.name_to_tid.clone();
        let ref_meta = FastaRef::load_metadata(Path::new(ref_path))
            .map_err(|e| format!("failed to load reference '{}': {e}", ref_path))?;
        for (name, len, gc) in ref_meta {
            if let Some(&tid) = name_to_tid.get(&name) {
                stats[tid].ref_gc = gc;
                if stats[tid].len == 0 {
                    stats[tid].len = len;
                }
            } else if cfg.addfromref {
                let tid = stats.len();
                name_to_tid.insert(name.clone(), tid);
                stats.push(ContigCovStats {
                    name,
                    len,
                    ref_gc: gc,
                    ..Default::default()
                });
            }
        }
    }

    let n_contigs = stats.len();
    let mut running_offsets = Vec::with_capacity(n_contigs);
    let mut acc_off = 0u64;
    for s in &stats {
        running_offsets.push(acc_off);
        acc_off += s.len as u64;
    }

    let want_hist = cfg.hist_path.is_some();
    let want_bincov = cfg.bincov_path.is_some();

    let mut total_reads = 0u64;
    let mut mapped_reads = 0u64;
    let mut mapped_frags = 0u64;
    let mut proper_pairs = 0u64;
    let mut global_hist = GlobalHist::new();
    let mut all_bins: Vec<BinRecord> = Vec::new();

    let mut rec = AlignmentRecord::default();

    if header.coordinate_sorted && n_contigs > 0 {
        // Streaming single-buffer mode for coordinate-sorted BAM/SAM: O(max_contig_len) RAM.
        let mut cur_tid: Option<usize> = None;
        let mut finalized = vec![false; n_contigs];
        let mut diff: Vec<i32> = Vec::new();
        let mut local_counts: Vec<u32> = Vec::new();
        let mut overflow_depths: Vec<u32> = Vec::new();
        let mut fallback_diffs: HashMap<usize, Vec<i32>> = HashMap::new();
        let mut fell_back = false;

        while reader
            .next_record(&mut rec, false)
            .map_err(|e| format!("error reading alignment '{}': {e}", cfg.in_path))?
        {
            if (rec.flag & (FLAG_QCFAIL | FLAG_DUP)) != 0 {
                continue;
            }
            let is_sec = (rec.flag & FLAG_SECONDARY) != 0;
            if is_sec && !cfg.secondary {
                continue;
            }
            if !is_sec {
                total_reads += 1;
            }
            if (rec.flag & FLAG_UNMAP) != 0 || rec.tid < 0 {
                continue;
            }
            let tid = rec.tid as usize;
            if tid >= n_contigs {
                continue;
            }
            if rec.mapq < cfg.minmapq {
                continue;
            }

            mapped_reads += 1;
            if (rec.flag & FLAG_PAIRED) == 0 || (rec.flag & FLAG_READ1) != 0 {
                mapped_frags += 1;
                stats[tid].frags += 1;
            }
            if (rec.flag & FLAG_PROPER_PAIR) != 0 {
                proper_pairs += 1;
            }
            if (rec.flag & FLAG_REVERSE) != 0 {
                stats[tid].minus_reads += 1;
            } else {
                stats[tid].plus_reads += 1;
            }
            stats[tid].read_gc_bases += rec.gc_bases as u64;
            stats[tid].read_acgt_bases += rec.acgt_bases as u64;
            stats[tid].read_bases += rec.seq_len as u64;

            let clen = stats[tid].len;
            if clen == 0 {
                continue;
            }

            if !fell_back {
                if cur_tid != Some(tid) {
                    if finalized[tid] {
                        // Input was mislabeled SO:coordinate; spill remaining contigs to lazy map.
                        if let Some(prev) = cur_tid.take() {
                            let plen = stats[prev].len;
                            let bopts = want_bincov.then_some((
                                cfg.binsize,
                                cfg.keepshortbins,
                                running_offsets[prev],
                            ));
                            finalize_contig(
                                prev,
                                &diff[..=plen],
                                &mut stats[prev],
                                cfg.mincov,
                                want_hist,
                                &mut global_hist,
                                bopts,
                                &mut all_bins,
                                &mut local_counts,
                                &mut overflow_depths,
                            );
                            finalized[prev] = true;
                        }
                        fell_back = true;
                    } else {
                        if let Some(prev) = cur_tid {
                            let plen = stats[prev].len;
                            let bopts = want_bincov.then_some((
                                cfg.binsize,
                                cfg.keepshortbins,
                                running_offsets[prev],
                            ));
                            finalize_contig(
                                prev,
                                &diff[..=plen],
                                &mut stats[prev],
                                cfg.mincov,
                                want_hist,
                                &mut global_hist,
                                bopts,
                                &mut all_bins,
                                &mut local_counts,
                                &mut overflow_depths,
                            );
                            finalized[prev] = true;
                        }
                        diff.clear();
                        diff.resize(clen + 1, 0);
                        cur_tid = Some(tid);
                    }
                }
                if !fell_back {
                    apply_cigar_diff(&mut diff, clen, rec.pos, &rec.cigar, cfg.delcoverage);
                }
            }

            if fell_back {
                let d = fallback_diffs
                    .entry(tid)
                    .or_insert_with(|| vec![0i32; clen + 1]);
                apply_cigar_diff(d, clen, rec.pos, &rec.cigar, cfg.delcoverage);
            }
        }

        if let Some(prev) = cur_tid {
            let plen = stats[prev].len;
            let bopts = want_bincov.then_some((
                cfg.binsize,
                cfg.keepshortbins,
                running_offsets[prev],
            ));
            finalize_contig(
                prev,
                &diff[..=plen],
                &mut stats[prev],
                cfg.mincov,
                want_hist,
                &mut global_hist,
                bopts,
                &mut all_bins,
                &mut local_counts,
                &mut overflow_depths,
            );
            finalized[prev] = true;
        }

        for (tid, d) in fallback_diffs {
            let bopts = want_bincov.then_some((
                cfg.binsize,
                cfg.keepshortbins,
                running_offsets[tid],
            ));
            finalize_contig(
                tid,
                &d,
                &mut stats[tid],
                cfg.mincov,
                want_hist,
                &mut global_hist,
                bopts,
                &mut all_bins,
                &mut local_counts,
                &mut overflow_depths,
            );
            finalized[tid] = true;
        }

        // Account for uncovered contigs in global histogram and bincov.
        for tid in 0..n_contigs {
            if !finalized[tid] && stats[tid].len > 0 {
                if want_hist {
                    global_hist.add(0, stats[tid].len as u64);
                }
                if want_bincov {
                    emit_zero_bins(
                        tid,
                        stats[tid].len,
                        cfg.binsize,
                        cfg.keepshortbins,
                        running_offsets[tid],
                        &mut all_bins,
                    );
                }
            }
        }
        if want_bincov {
            all_bins.sort_by_key(|b| (b.tid, b.pos));
        }
    } else {
        // Unsorted BAM/SAM: lazily allocate difference arrays only for contigs with reads.
        let mut diffs: Vec<Option<Vec<i32>>> = vec![None; n_contigs];

        while reader
            .next_record(&mut rec, false)
            .map_err(|e| format!("error reading alignment '{}': {e}", cfg.in_path))?
        {
            if (rec.flag & (FLAG_QCFAIL | FLAG_DUP)) != 0 {
                continue;
            }
            let is_sec = (rec.flag & FLAG_SECONDARY) != 0;
            if is_sec && !cfg.secondary {
                continue;
            }
            if !is_sec {
                total_reads += 1;
            }
            if (rec.flag & FLAG_UNMAP) != 0 || rec.tid < 0 {
                continue;
            }
            let tid = rec.tid as usize;
            if tid >= n_contigs {
                continue;
            }
            if rec.mapq < cfg.minmapq {
                continue;
            }

            mapped_reads += 1;
            if (rec.flag & FLAG_PAIRED) == 0 || (rec.flag & FLAG_READ1) != 0 {
                mapped_frags += 1;
                stats[tid].frags += 1;
            }
            if (rec.flag & FLAG_PROPER_PAIR) != 0 {
                proper_pairs += 1;
            }
            if (rec.flag & FLAG_REVERSE) != 0 {
                stats[tid].minus_reads += 1;
            } else {
                stats[tid].plus_reads += 1;
            }
            stats[tid].read_gc_bases += rec.gc_bases as u64;
            stats[tid].read_acgt_bases += rec.acgt_bases as u64;
            stats[tid].read_bases += rec.seq_len as u64;

            let clen = stats[tid].len;
            if clen == 0 {
                continue;
            }
            let d = diffs[tid].get_or_insert_with(|| vec![0i32; clen + 1]);
            apply_cigar_diff(d, clen, rec.pos, &rec.cigar, cfg.delcoverage);
        }

        let n_threads = cfg.threads.min(n_contigs.max(1));
        if n_threads <= 1 || n_contigs < 64 {
            let mut local_counts = Vec::new();
            let mut overflow_depths = Vec::new();
            for tid in 0..n_contigs {
                if let Some(ref d) = diffs[tid] {
                    let bopts = want_bincov.then_some((
                        cfg.binsize,
                        cfg.keepshortbins,
                        running_offsets[tid],
                    ));
                    finalize_contig(
                        tid,
                        d,
                        &mut stats[tid],
                        cfg.mincov,
                        want_hist,
                        &mut global_hist,
                        bopts,
                        &mut all_bins,
                        &mut local_counts,
                        &mut overflow_depths,
                    );
                } else if stats[tid].len > 0 {
                    if want_hist {
                        global_hist.add(0, stats[tid].len as u64);
                    }
                    if want_bincov {
                        emit_zero_bins(
                            tid,
                            stats[tid].len,
                            cfg.binsize,
                            cfg.keepshortbins,
                            running_offsets[tid],
                            &mut all_bins,
                        );
                    }
                }
            }
        } else {
            let chunk_size = (n_contigs + n_threads - 1) / n_threads;
            let mut partial_results: Vec<(GlobalHist, Vec<BinRecord>)> = Vec::with_capacity(n_threads);
            let diffs_ref = &diffs;
            let running_ref = &running_offsets;
            std::thread::scope(|s| {
                let mut handles = Vec::new();
                for (chunk_idx, stat_chunk) in stats.chunks_mut(chunk_size).enumerate() {
                    let start_tid = chunk_idx * chunk_size;
                    let mincov = cfg.mincov;
                    let binsize = cfg.binsize;
                    let ksb = cfg.keepshortbins;
                    handles.push(s.spawn(move || {
                        let mut gh = GlobalHist::new();
                        let mut bins = Vec::new();
                        let mut lc = Vec::new();
                        let mut ov = Vec::new();
                        for (off, st) in stat_chunk.iter_mut().enumerate() {
                            let tid = start_tid + off;
                            if let Some(ref d) = diffs_ref[tid] {
                                let bopts =
                                    want_bincov.then_some((binsize, ksb, running_ref[tid]));
                                finalize_contig(
                                    tid, d, st, mincov, want_hist, &mut gh, bopts, &mut bins,
                                    &mut lc, &mut ov,
                                );
                            } else if st.len > 0 {
                                if want_hist {
                                    gh.add(0, st.len as u64);
                                }
                                if want_bincov {
                                    emit_zero_bins(
                                        tid,
                                        st.len,
                                        binsize,
                                        ksb,
                                        running_ref[tid],
                                        &mut bins,
                                    );
                                }
                            }
                        }
                        (gh, bins)
                    }));
                }
                for h in handles {
                    partial_results.push(h.join().unwrap());
                }
            });
            for (gh, bins) in partial_results {
                if want_hist {
                    global_hist.merge(&gh);
                }
                if want_bincov {
                    all_bins.extend(bins);
                }
            }
        }
    }

    // Write covstats (`out=`) if requested or if no other output file was specified.
    let write_covstats = cfg.out_path.is_some()
        || (cfg.hist_path.is_none() && cfg.rpkm_path.is_none() && cfg.bincov_path.is_none());
    if write_covstats {
        let out_spec = cfg.out_path.as_deref().unwrap_or("stdout");
        write_covstats_file(out_spec, &stats, &cfg)
            .map_err(|e| format!("failed to write covstats '{out_spec}': {e}"))?;
    }

    if let Some(ref hist_path) = cfg.hist_path {
        write_hist_file(hist_path, &global_hist, &cfg)
            .map_err(|e| format!("failed to write hist '{hist_path}': {e}"))?;
    }

    if let Some(ref rpkm_path) = cfg.rpkm_path {
        write_rpkm_file(
            rpkm_path,
            &cfg.in_path,
            total_reads,
            mapped_reads,
            mapped_frags,
            &stats,
            &cfg,
        )
        .map_err(|e| format!("failed to write rpkm '{rpkm_path}': {e}"))?;
    }

    if let Some(ref bincov_path) = cfg.bincov_path {
        write_bincov_file(bincov_path, &all_bins, &stats, &cfg)
            .map_err(|e| format!("failed to write bincov '{bincov_path}': {e}"))?;
    }

    if !cfg.quiet {
        let total_bases: u64 = stats.iter().map(|s| s.len as u64).sum();
        let total_cov_bases: u64 = stats.iter().map(|s| s.covered_bases as u64).sum();
        let weighted_cov: f64 = stats.iter().map(|s| s.avg_fold * s.len as f64).sum();
        let avg_cov = if total_bases > 0 {
            weighted_cov / total_bases as f64
        } else {
            0.0
        };
        let pct_mapped = if total_reads > 0 {
            100.0 * mapped_reads as f64 / total_reads as f64
        } else {
            0.0
        };
        let pct_proper = if total_reads > 0 {
            100.0 * proper_pairs as f64 / total_reads as f64
        } else {
            0.0
        };
        let pct_bases_cov = if total_bases > 0 {
            100.0 * total_cov_bases as f64 / total_bases as f64
        } else {
            0.0
        };
        eprintln!(
            "[bbvar-rs:pileup] contigs={} reads={} mapped={} ({:.2}%) proper_pairs={:.2}% avg_cov={:.4} bases_cov={:.2}% | {:.3}s",
            n_contigs,
            total_reads,
            mapped_reads,
            pct_mapped,
            pct_proper,
            avg_cov,
            pct_bases_cov,
            t0.elapsed().as_secs_f64()
        );
    }

    Ok(())
}

fn emit_zero_bins(
    tid: usize,
    len: usize,
    binsize: usize,
    keepshort: bool,
    base_running: u64,
    out: &mut Vec<BinRecord>,
) {
    let mut start = 0usize;
    while start < len {
        let end = (start + binsize).min(len);
        if end - start == binsize || keepshort {
            out.push(BinRecord {
                tid,
                cov: 0.0,
                pos: end,
                running_pos: base_running + start as u64,
            });
        }
        start = end;
    }
}

fn open_text_writer(path: &str) -> io::Result<BufWriter<Box<dyn Write>>> {
    let w: Box<dyn Write> = if is_stdout_spec(path) {
        Box::new(io::stdout())
    } else {
        Box::new(File::create(path)?)
    };
    Ok(BufWriter::with_capacity(256 * 1024, w))
}

fn write_covstats_file(path: &str, stats: &[ContigCovStats], cfg: &PileupConfig) -> io::Result<()> {
    let mut w = open_text_writer(path)?;
    if cfg.header {
        let prefix = if cfg.headerpound { "#" } else { "" };
        if cfg.twocolumn {
            writeln!(w, "{prefix}ID\tAvg_fold")?;
        } else {
            writeln!(
                w,
                "{prefix}ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\tPlus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev"
            )?;
        }
    }
    for s in stats {
        if s.len < cfg.covminscaf {
            continue;
        }
        if cfg.nzo && s.covered_bases == 0 && s.plus_reads == 0 && s.minus_reads == 0 {
            continue;
        }
        if cfg.twocolumn {
            writeln!(w, "{}\t{:.4}", s.name, s.avg_fold)?;
        } else {
            writeln!(
                w,
                "{}\t{:.4}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{:.2}",
                s.name,
                s.avg_fold,
                s.len,
                s.ref_gc,
                s.covered_percent,
                s.covered_bases,
                s.plus_reads,
                s.minus_reads,
                s.read_gc(),
                s.median_fold,
                s.std_dev
            )?;
        }
    }
    w.flush()
}

fn write_hist_file(path: &str, hist: &GlobalHist, cfg: &PileupConfig) -> io::Result<()> {
    let mut w = open_text_writer(path)?;
    if cfg.header {
        let prefix = if cfg.headerpound { "#" } else { "" };
        writeln!(w, "{prefix}Coverage\tnumBases")?;
    }
    let direct_limit = (hist.max_depth as usize + 1).min(hist.direct.len());
    for d in 0..direct_limit {
        writeln!(w, "{}\t{}", d, hist.direct[d])?;
    }
    if !hist.overflow.is_empty() {
        let mut keys: Vec<u32> = hist.overflow.keys().copied().collect();
        keys.sort_unstable();
        for d in keys {
            writeln!(w, "{}\t{}", d, hist.overflow[&d])?;
        }
    }
    w.flush()
}

fn write_rpkm_file(
    path: &str,
    in_path: &str,
    total_reads: u64,
    mapped_reads: u64,
    mapped_frags: u64,
    stats: &[ContigCovStats],
    cfg: &PileupConfig,
) -> io::Result<()> {
    let mut w = open_text_writer(path)?;
    if cfg.header {
        let p = if cfg.headerpound { "#" } else { "" };
        writeln!(w, "{p}File\t{in_path}")?;
        writeln!(w, "{p}Reads\t{total_reads}")?;
        writeln!(w, "{p}Mapped\t{mapped_reads}")?;
        writeln!(w, "{p}RefSequences\t{}", stats.len())?;
        writeln!(w, "{p}Name\tLength\tBases\tCoverage\tReads\tRPKM\tFrags\tFPKM")?;
    }
    let mr = mapped_reads.max(1) as f64;
    let mf = mapped_frags.max(1) as f64;
    for s in stats {
        if s.len < cfg.covminscaf {
            continue;
        }
        let reads = s.plus_reads + s.minus_reads;
        if cfg.nzo && reads == 0 {
            continue;
        }
        let rpkm = if s.len > 0 && mapped_reads > 0 {
            (reads as f64 * 1e9) / (s.len as f64 * mr)
        } else {
            0.0
        };
        let fpkm = if s.len > 0 && mapped_frags > 0 {
            (s.frags as f64 * 1e9) / (s.len as f64 * mf)
        } else {
            0.0
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{:.4}\t{}\t{:.4}\t{}\t{:.4}",
            s.name, s.len, s.read_bases, s.avg_fold, reads, rpkm, s.frags, fpkm
        )?;
    }
    w.flush()
}

fn write_bincov_file(
    path: &str,
    bins: &[BinRecord],
    stats: &[ContigCovStats],
    cfg: &PileupConfig,
) -> io::Result<()> {
    let mut w = open_text_writer(path)?;
    let n = bins.len();
    let mean = if n > 0 {
        bins.iter().map(|b| b.cov).sum::<f64>() / n as f64
    } else {
        0.0
    };
    let stdev = if n > 0 {
        (bins
            .iter()
            .map(|b| {
                let d = b.cov - mean;
                d * d
            })
            .sum::<f64>()
            / n as f64)
            .sqrt()
    } else {
        0.0
    };
    if cfg.header {
        let p = if cfg.headerpound { "#" } else { "" };
        writeln!(w, "{p}Mean\t{mean:.3}")?;
        writeln!(w, "{p}STDev\t{stdev:.3}")?;
        writeln!(w, "{p}RefName\tCov\tPos\tRunningPos")?;
    }
    for b in bins {
        let name = &stats[b.tid].name;
        writeln!(w, "{}\t{:.2}\t{}\t{}", name, b.cov, b.pos, b.running_pos)?;
    }
    w.flush()
}

fn print_help() {
    eprintln!(
        "bbvar-rs pileup (pileup.sh) - Pure-Rust BAM/SAM coverage pileup\n\
         Usage: pileup in=<bam|sam|sam.gz> [ref=<fa[.gz]>] [out=<covstats.txt>] [hist=<hist.txt>] [rpkm=<rpkm.txt>] [bincov=<bin.txt>]\n\
         Options: binsize=1000 minmapq=0 mincov=1 secondary=f delcoverage=t nzo=f twocolumn=f threads=<N>"
    );
}
