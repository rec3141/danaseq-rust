//! Multi-threaded `bbmerge` paired-end overlap merger and `ecco=t` overlap error corrector.

use std::collections::BTreeMap;
use std::io::{self, BufWriter, Write};
use std::sync::{mpsc, Mutex};
use std::thread;
use std::time::Instant;

use crate::cli::{parse_bool, wants_fasta_output, IoConfig, ParsedArgs};
use crate::io::{
    create_output_file, validate_output_paths, FastqRecord, PairReader, PairWriter, ReadUnit,
};
use crate::kmer::COMPLEMENT_BYTE;
use crate::qc::{find_best_overlap, revcomp_into, OverlapHit, OverlapParams};

const CHUNK_UNITS: usize = 2048;

#[derive(Debug, Clone)]
pub struct BbmergeConfig {
    pub io: IoConfig,
    pub outu1: Option<String>,
    pub outu2: Option<String>,
    pub ihist_path: Option<String>,
    pub ecco: bool,
    pub mix: bool,
    pub params: OverlapParams,
    pub threads: usize,
}

impl BbmergeConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let mut io = IoConfig::from_args(args)?;
        // For bbmerge, `out=` is merged/corrected output, `outu=` is unmerged pairs.
        io.out1 = args.get(&["out", "out1"]).and_then(non_null);
        io.out2 = args.get(&["out2"]).and_then(non_null);
        let outu1 = args.get(&["outu", "outu1"]).and_then(non_null);
        let outu2 = args.get(&["outu2"]).and_then(non_null);

        let vstrict = args.get_bool(&["vstrict", "xstrict", "ustrict"], false)?;
        let strict = args.get_bool(&["strict"], false)?;
        let loose = args.get_bool(&["loose", "vloose"], false)?;

        let mut params = if vstrict {
            OverlapParams::vstrict_merge()
        } else if strict {
            OverlapParams::strict_merge()
        } else if loose {
            OverlapParams::loose_merge()
        } else {
            OverlapParams::default_merge()
        };
        params.qin = 33;
        let mut unsupported_ext: Vec<&str> = Vec::new();
        for &flag in &["extend2", "rem", "k", "prefilter"] {
            if let Some(val) = args.kv.get(flag) {
                if flag == "rem" && parse_bool(val) == Some(false) {
                    continue;
                }
                unsupported_ext.push(flag);
            }
        }
        if !unsupported_ext.is_empty() {
            eprintln!(
                "[WARNING] bbmerge: k-mer extension options ({}) are not implemented; running overlap-only merging without k-mer read extension",
                unsupported_ext.join(", ")
            );
        }
        if let Some(v) = args.get(&["minoverlap"]) {
            params.min_overlap = v
                .parse()
                .map_err(|_| format!("invalid minoverlap '{v}'"))?;
        }
        if let Some(v) = args.get(&["mininsert"]) {
            params.min_insert = v
                .parse()
                .map_err(|_| format!("invalid mininsert '{v}'"))?;
        }
        if let Some(v) = args.get(&["maxratio"]) {
            params.max_mismatch_ratio = v
                .parse()
                .map_err(|_| format!("invalid maxratio '{v}'"))?;
        }
        if let Some(v) = args.get(&["mismatches"]) {
            params.max_mismatches = Some(
                v.parse()
                    .map_err(|_| format!("invalid mismatches '{v}'"))?,
            );
        }
        if let Some(v) = args.get(&["minentropy", "entropy"]) {
            params.min_entropy = v
                .parse()
                .map_err(|_| format!("invalid minentropy '{v}'"))?;
        }

        let ecco = args.get_bool(&["ecco"], false)?;
        let mix = args.get_bool(&["mix"], ecco)?;

        Ok(Self {
            io,
            outu1,
            outu2,
            ihist_path: args.get(&["ihist"]).map(str::to_string),
            ecco,
            mix,
            params,
            threads: args.threads()?,
        })
    }
}

fn non_null(s: &str) -> Option<String> {
    if s.eq_ignore_ascii_case("null") || s.eq_ignore_ascii_case("none") {
        None
    } else {
        Some(s.to_string())
    }
}

#[derive(Debug, Default)]
struct MergeStats {
    pairs_in: u64,
    pairs_merged: u64,
    pairs_unmerged: u64,
    bases_corrected: u64,
    ihist: BTreeMap<usize, u64>,
}

impl MergeStats {
    fn merge_from(&mut self, other: &MergeStats) {
        self.pairs_in += other.pairs_in;
        self.pairs_merged += other.pairs_merged;
        self.pairs_unmerged += other.pairs_unmerged;
        self.bases_corrected += other.bases_corrected;
        for (&len, &cnt) in &other.ihist {
            *self.ihist.entry(len).or_insert(0) += cnt;
        }
    }
}

struct MergeChunkOut {
    out_buf1: Vec<u8>,
    out_buf2: Vec<u8>,
    unmerged_buf1: Vec<u8>,
    unmerged_buf2: Vec<u8>,
    stats: MergeStats,
}

struct MergeCtx {
    cfg: BbmergeConfig,
    write_out: bool,
    split_out: bool,
    write_unmerged: bool,
    split_unmerged: bool,
    out_fasta1: bool,
    out_fasta2: bool,
    unmerged_fasta1: bool,
    unmerged_fasta2: bool,
}

pub fn run_bbmerge(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        eprintln!(
            "bbduk-rs bbmerge - Pure-Rust drop-in replacement for BBTools bbmerge.sh\n\
             Usage: bbduk-rs bbmerge in=<fq> [in2=<fq>] out=<merged.fq> [outu=<unmerged.fq>]\n\
             Flags: ecco=t|f mix=t|f strict vstrict loose minoverlap=12 mininsert=35 maxratio=0.09\n\
                    mismatches=N minentropy=0.42 qin=auto|33|64 ihist=<txt> t=N\n\
             Note: bbmerge-auto k-mer read extension options (extend2=, rem, k=, prefilter=) are\n\
                   not implemented; overlap-only merging is performed and a stderr warning is\n\
                   emitted when those flags are passed."
        );
        return Ok(());
    }
    let t0 = Instant::now();
    let cfg = BbmergeConfig::from_args(args)?;

    let input_paths: Vec<&str> = [cfg.io.in1.as_deref(), cfg.io.in2.as_deref()]
        .into_iter()
        .flatten()
        .collect();
    let output_paths: Vec<&str> = [
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.outu1.as_deref(),
        cfg.outu2.as_deref(),
        cfg.ihist_path.as_deref(),
    ]
    .into_iter()
    .flatten()
    .collect();
    validate_output_paths(&input_paths, &output_paths, cfg.io.overwrite)
        .map_err(|e| e.to_string())?;

    let mut reader = PairReader::open(&cfg.io, true).map_err(|e| e.to_string())?;
    let mut out_writer = PairWriter::open(
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.io.zip_level,
        cfg.io.overwrite,
    )
    .map_err(|e| e.to_string())?;
    let mut unmerged_writer = PairWriter::open(
        cfg.outu1.as_deref(),
        cfg.outu2.as_deref(),
        cfg.io.zip_level,
        cfg.io.overwrite,
    )
    .map_err(|e| e.to_string())?;

    let ctx = MergeCtx {
        write_out: out_writer.is_active(),
        split_out: cfg.io.out2.is_some(),
        write_unmerged: unmerged_writer.is_active(),
        split_unmerged: cfg.outu2.is_some(),
        out_fasta1: cfg.io.out1.as_deref().map_or(false, wants_fasta_output),
        out_fasta2: cfg.io.out2.as_deref().map_or(false, wants_fasta_output),
        unmerged_fasta1: cfg.outu1.as_deref().map_or(false, wants_fasta_output),
        unmerged_fasta2: cfg.outu2.as_deref().map_or(false, wants_fasta_output),
        cfg,
    };

    let mut total_stats = MergeStats::default();

    if ctx.cfg.threads <= 1 {
        let mut rc_seq = Vec::with_capacity(512);
        let mut rc_qual = Vec::with_capacity(512);
        loop {
            let chunk = reader.next_chunk(CHUNK_UNITS).map_err(|e| e.to_string())?;
            if chunk.is_empty() {
                break;
            }
            let out = process_merge_chunk(chunk, &ctx, &mut rc_seq, &mut rc_qual);
            out_writer
                .write_raw_buffers(&out.out_buf1, &out.out_buf2)
                .map_err(|e| e.to_string())?;
            unmerged_writer
                .write_raw_buffers(&out.unmerged_buf1, &out.unmerged_buf2)
                .map_err(|e| e.to_string())?;
            total_stats.merge_from(&out.stats);
        }
    } else {
        let n_workers = ctx.cfg.threads;
        let (work_tx, work_rx) = mpsc::sync_channel::<(usize, Vec<ReadUnit>)>(n_workers * 2);
        let (done_tx, done_rx) = mpsc::sync_channel::<(usize, MergeChunkOut)>(n_workers * 2);
        let work_rx = Mutex::new(work_rx);
        let ctx_ref = &ctx;

        let mut reader_err: Option<String> = None;
        let mut writer_err: Option<String> = None;

        thread::scope(|s| {
            let reader_handle = s.spawn(move || -> Result<(), String> {
                let mut cid = 0usize;
                loop {
                    let chunk = reader.next_chunk(CHUNK_UNITS).map_err(|e| e.to_string())?;
                    if chunk.is_empty() {
                        break;
                    }
                    if work_tx.send((cid, chunk)).is_err() {
                        break;
                    }
                    cid += 1;
                }
                Ok(())
            });

            for _ in 0..n_workers {
                let rx_ref = &work_rx;
                let tx = done_tx.clone();
                s.spawn(move || {
                    let mut rc_seq = Vec::with_capacity(512);
                    let mut rc_qual = Vec::with_capacity(512);
                    loop {
                        let item = {
                            let guard = rx_ref.lock().unwrap();
                            guard.recv()
                        };
                        match item {
                            Ok((cid, chunk)) => {
                                let res =
                                    process_merge_chunk(chunk, ctx_ref, &mut rc_seq, &mut rc_qual);
                                if tx.send((cid, res)).is_err() {
                                    break;
                                }
                            }
                            Err(_) => break,
                        }
                    }
                });
            }
            drop(done_tx);

            let mut next_cid = 0usize;
            let mut pending: BTreeMap<usize, MergeChunkOut> = BTreeMap::new();
            for (cid, out) in done_rx {
                pending.insert(cid, out);
                while let Some(ready) = pending.remove(&next_cid) {
                    if writer_err.is_none() {
                        if let Err(e) =
                            out_writer.write_raw_buffers(&ready.out_buf1, &ready.out_buf2)
                        {
                            writer_err = Some(e.to_string());
                        } else if let Err(e) = unmerged_writer
                            .write_raw_buffers(&ready.unmerged_buf1, &ready.unmerged_buf2)
                        {
                            writer_err = Some(e.to_string());
                        }
                    }
                    total_stats.merge_from(&ready.stats);
                    next_cid += 1;
                }
            }

            if let Ok(Err(e)) = reader_handle.join() {
                reader_err = Some(e);
            }
        });

        if let Some(e) = reader_err {
            return Err(e);
        }
        if let Some(e) = writer_err {
            return Err(e);
        }
    }

    out_writer.finish().map_err(|e| e.to_string())?;
    unmerged_writer.finish().map_err(|e| e.to_string())?;
    drop(out_writer);
    drop(unmerged_writer);

    if let Some(ref ihist_path) = ctx.cfg.ihist_path {
        write_ihist(ihist_path, &total_stats, ctx.cfg.io.overwrite).map_err(|e| e.to_string())?;
    }

    let pct_joined = if total_stats.pairs_in == 0 {
        0.0
    } else {
        100.0 * (total_stats.pairs_merged as f64) / (total_stats.pairs_in as f64)
    };
    eprintln!("Pairs:               \t{}", total_stats.pairs_in);
    eprintln!(
        "Joined:              \t{}       \t{:.3}%",
        total_stats.pairs_merged, pct_joined
    );
    if ctx.cfg.ecco {
        eprintln!("Corrected bases:     \t{}", total_stats.bases_corrected);
    }
    eprintln!(
        "Time:                \t{:.3} seconds.",
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn process_merge_chunk(
    chunk: Vec<ReadUnit>,
    ctx: &MergeCtx,
    rc_seq: &mut Vec<u8>,
    rc_qual: &mut Vec<u8>,
) -> MergeChunkOut {
    let mut stats = MergeStats::default();
    let est = chunk.len() * 300;
    let mut out_buf1 = if ctx.write_out {
        Vec::with_capacity(est)
    } else {
        Vec::new()
    };
    let mut out_buf2 = if ctx.write_out && ctx.split_out {
        Vec::with_capacity(est)
    } else {
        Vec::new()
    };
    let mut unmerged_buf1 = if ctx.write_unmerged {
        Vec::with_capacity(est)
    } else {
        Vec::new()
    };
    let mut unmerged_buf2 = if ctx.write_unmerged && ctx.split_unmerged {
        Vec::with_capacity(est)
    } else {
        Vec::new()
    };

    let qin = 33u8;

    for mut unit in chunk {
        stats.pairs_in += 1;
        let mut r2 = match unit.r2 {
            Some(r) => r,
            None => continue,
        };
        revcomp_into(&r2.seq, &r2.qual, rc_seq, rc_qual);
        let hit = find_best_overlap(
            &unit.r1.seq,
            &unit.r1.qual,
            rc_seq,
            rc_qual,
            &ctx.cfg.params,
            true,
        );

        if ctx.cfg.ecco {
            if let Some(h) = hit {
                stats.pairs_merged += 1;
                *stats.ihist.entry(h.insert_len).or_insert(0) += 1;
                let corr = error_correct_overlap(&mut unit.r1, &mut r2, h, qin);
                stats.bases_corrected += corr;
                if ctx.write_out {
                    unit.r1.append_formatted(&mut out_buf1, ctx.out_fasta1);
                    if ctx.split_out {
                        r2.append_formatted(&mut out_buf2, ctx.out_fasta2);
                    } else {
                        r2.append_formatted(&mut out_buf1, ctx.out_fasta1);
                    }
                }
            } else {
                stats.pairs_unmerged += 1;
                if ctx.cfg.mix {
                    if ctx.write_out {
                        unit.r1.append_formatted(&mut out_buf1, ctx.out_fasta1);
                        if ctx.split_out {
                            r2.append_formatted(&mut out_buf2, ctx.out_fasta2);
                        } else {
                            r2.append_formatted(&mut out_buf1, ctx.out_fasta1);
                        }
                    }
                } else if ctx.write_unmerged {
                    unit.r1
                        .append_formatted(&mut unmerged_buf1, ctx.unmerged_fasta1);
                    if ctx.split_unmerged {
                        r2.append_formatted(&mut unmerged_buf2, ctx.unmerged_fasta2);
                    } else {
                        r2.append_formatted(&mut unmerged_buf1, ctx.unmerged_fasta1);
                    }
                }
            }
        } else if let Some(h) = hit {
            stats.pairs_merged += 1;
            *stats.ihist.entry(h.insert_len).or_insert(0) += 1;
            if ctx.write_out {
                let merged = build_merged_read(&unit.r1, rc_seq, rc_qual, h, qin);
                merged.append_formatted(&mut out_buf1, ctx.out_fasta1);
            }
        } else {
            stats.pairs_unmerged += 1;
            if ctx.cfg.mix {
                if ctx.write_out {
                    unit.r1.append_formatted(&mut out_buf1, ctx.out_fasta1);
                    if ctx.split_out {
                        r2.append_formatted(&mut out_buf2, ctx.out_fasta2);
                    } else {
                        r2.append_formatted(&mut out_buf1, ctx.out_fasta1);
                    }
                }
            } else if ctx.write_unmerged {
                unit.r1
                    .append_formatted(&mut unmerged_buf1, ctx.unmerged_fasta1);
                if ctx.split_unmerged {
                    r2.append_formatted(&mut unmerged_buf2, ctx.unmerged_fasta2);
                } else {
                    r2.append_formatted(&mut unmerged_buf1, ctx.unmerged_fasta1);
                }
            }
        }
    }

    MergeChunkOut {
        out_buf1,
        out_buf2,
        unmerged_buf1,
        unmerged_buf2,
        stats,
    }
}

/// Merge R1 and R2_rc across `hit` with Bayesian-style Phred quality combination.
pub fn build_merged_read(
    r1: &FastqRecord,
    r2_rc_seq: &[u8],
    r2_rc_qual: &[u8],
    hit: OverlapHit,
    qin: u8,
) -> FastqRecord {
    let ins = hit.insert_len;
    let mut seq = Vec::with_capacity(ins);
    let mut qual = Vec::with_capacity(ins);
    let max_q = qin.saturating_add(41);

    // Prefix covered only by R1
    if hit.r1_start > 0 {
        seq.extend_from_slice(&r1.seq[..hit.r1_start]);
        qual.extend_from_slice(&r1.qual[..hit.r1_start]);
    }

    // Overlap region
    for k in 0..hit.overlap_len {
        let b1 = r1.seq[hit.r1_start + k];
        let q1 = r1.qual[hit.r1_start + k];
        let b2 = r2_rc_seq[hit.r2_rc_start + k];
        let q2 = r2_rc_qual[hit.r2_rc_start + k];
        if b1 == b2 {
            seq.push(b1);
            let combined = q1
                .saturating_sub(qin)
                .saturating_add(q2.saturating_sub(qin))
                .min(41);
            qual.push(qin.saturating_add(combined).min(max_q));
        } else if b1 == b'N' || b1 == b'n' {
            seq.push(b2);
            qual.push(q2);
        } else if b2 == b'N' || b2 == b'n' {
            seq.push(b1);
            qual.push(q1);
        } else if q1 > q2 {
            seq.push(b1);
            let diff = q1.saturating_sub(q2).max(2);
            qual.push(qin.saturating_add(diff).min(max_q));
        } else if q2 > q1 {
            seq.push(b2);
            let diff = q2.saturating_sub(q1).max(2);
            qual.push(qin.saturating_add(diff).min(max_q));
        } else {
            seq.push(b1);
            qual.push(qin.saturating_add(2));
        }
    }

    // Suffix covered only by R2_rc (when insert > r1.len())
    let r2_tail_start = hit.r2_rc_start + hit.overlap_len;
    if r2_tail_start < r2_rc_seq.len() && seq.len() < ins {
        let take = (ins - seq.len()).min(r2_rc_seq.len() - r2_tail_start);
        seq.extend_from_slice(&r2_rc_seq[r2_tail_start..r2_tail_start + take]);
        qual.extend_from_slice(&r2_rc_qual[r2_tail_start..r2_tail_start + take]);
    }

    FastqRecord {
        header: r1.header.clone(),
        seq,
        qual,
    }
}

/// Minimum Phred quality advantage required before overwriting a called base during `ecco`.
const MIN_ECCO_QDIFF: u8 = 6;

/// Error-correct mismatches in the overlapping region of R1 and R2 in-place (`ecco=t`).
/// Always adjusts concordant overlap qualities (matching BBTools `Read.joinRead`),
/// always replaces `N` with a defined mate base, and requires `|q1 - q2| >= MIN_ECCO_QDIFF`
/// before overwriting a called base.
pub fn error_correct_overlap(
    r1: &mut FastqRecord,
    r2: &mut FastqRecord,
    hit: OverlapHit,
    qin: u8,
) -> u64 {
    let l2 = r2.seq.len();
    let max_q = qin.saturating_add(41);
    let mut corrected = 0u64;

    for k in 0..hit.overlap_len {
        let i1 = hit.r1_start + k;
        let j2_rc = hit.r2_rc_start + k;
        let i2 = l2 - 1 - j2_rc;

        let b1 = r1.seq[i1];
        let q1 = r1.qual[i1];
        let b2_rc = COMPLEMENT_BYTE[r2.seq[i2] as usize];
        let q2 = r2.qual[i2];

        let b1_def = !matches!(b1, b'N' | b'n');
        let b2_def = !matches!(b2_rc, b'N' | b'n');
        let q1p = q1.saturating_sub(qin);
        let q2p = q2.saturating_sub(qin);

        if !b1_def && !b2_def {
            continue;
        } else if !b1_def {
            r1.seq[i1] = b2_rc;
            r1.qual[i1] = q2;
            corrected += 1;
        } else if !b2_def {
            r2.seq[i2] = COMPLEMENT_BYTE[b1 as usize];
            r2.qual[i2] = q1;
            corrected += 1;
        } else if b1.eq_ignore_ascii_case(&b2_rc) {
            let boosted_phred = q1p.max(q2p).saturating_add(q1p.min(q2p) / 4).min(41);
            let boosted = qin.saturating_add(boosted_phred).min(max_q);
            r1.qual[i1] = boosted;
            r2.qual[i2] = boosted;
        } else if q1p >= q2p.saturating_add(MIN_ECCO_QDIFF) {
            r2.seq[i2] = COMPLEMENT_BYTE[b1 as usize];
            let adj = qin.saturating_add((q1p - q2p).max(2)).min(max_q);
            r1.qual[i1] = adj;
            r2.qual[i2] = adj;
            corrected += 1;
        } else if q2p >= q1p.saturating_add(MIN_ECCO_QDIFF) {
            r1.seq[i1] = b2_rc;
            let adj = qin.saturating_add((q2p - q1p).max(2)).min(max_q);
            r1.qual[i1] = adj;
            r2.qual[i2] = adj;
            corrected += 1;
        }
    }
    corrected
}

fn write_ihist(path: &str, stats: &MergeStats, overwrite: bool) -> io::Result<()> {
    let f = create_output_file(path, overwrite)?;
    let mut w = BufWriter::new(f);

    let total: u64 = stats.ihist.values().sum();
    let (mean, median, mode, stdev) = if total == 0 {
        (0.0, 0usize, 0usize, 0.0)
    } else {
        let sum: f64 = stats
            .ihist
            .iter()
            .map(|(&len, &cnt)| (len as f64) * (cnt as f64))
            .sum();
        let mean = sum / (total as f64);
        let var: f64 = stats
            .ihist
            .iter()
            .map(|(&len, &cnt)| {
                let d = (len as f64) - mean;
                d * d * (cnt as f64)
            })
            .sum::<f64>()
            / (total as f64);
        let stdev = var.sqrt();
        let mut cum = 0u64;
        let half = (total + 1) / 2;
        let mut median = 0usize;
        let mut mode = 0usize;
        let mut mode_cnt = 0u64;
        for (&len, &cnt) in &stats.ihist {
            if cnt > mode_cnt {
                mode_cnt = cnt;
                mode = len;
            }
            if median == 0 {
                cum += cnt;
                if cum >= half {
                    median = len;
                }
            }
        }
        (mean, median, mode, stdev)
    };

    let pct = if stats.pairs_in == 0 {
        0.0
    } else {
        100.0 * (stats.pairs_merged as f64) / (stats.pairs_in as f64)
    };

    writeln!(w, "#Mean\t{mean:.3}")?;
    writeln!(w, "#Median\t{median}")?;
    writeln!(w, "#Mode\t{mode}")?;
    writeln!(w, "#STDev\t{stdev:.3}")?;
    writeln!(w, "#PercentOfPairs\t{pct:.3}")?;
    writeln!(w, "#InsertSize\tCount")?;
    for (&len, &cnt) in &stats.ihist {
        writeln!(w, "{len}\t{cnt}")?;
    }
    w.flush()
}
