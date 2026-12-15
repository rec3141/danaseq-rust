//! `bbmap-rs`: Zero-dependency pure-Rust short-read mapper and host decontamination tool.

pub mod align;
pub mod covstats;
pub mod dehost;
pub mod gz;
pub mod minimizer;
pub mod sam;
pub mod seq;

use align::{align_pair, align_single, AlignConfig, AlignScratch};
use covstats::CovAccumulator;
use gz::{check_overwrite, open_writer_with_overwrite, OutputWriter};
use minimizer::MinimizerIndex;
use sam::{format_pair_sam, format_single_sam, write_sam_header, SamLine, SortOrder};
use seq::{read_fasta_packed, ReadInput, ReadUnit};
use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};

/// Complete configuration for the `map` subcommand.
#[derive(Clone, Debug)]
pub struct MapConfig {
    pub ref_path: String,
    pub in1: String,
    pub in2: Option<String>,
    pub interleaved: Option<bool>,
    pub out_sam: Option<String>,
    pub covstats_path: Option<String>,
    pub covhist_path: Option<String>,
    pub k: usize,
    pub w: usize,
    pub max_occ: usize,
    pub threads: usize,
    pub sort_order: SortOrder,
    pub overwrite: bool,
    pub align: AlignConfig,
    pub cmdline: String,
}

/// Summary statistics returned by `run_map`.
#[derive(Clone, Debug, Default)]
pub struct MapStats {
    pub contigs: usize,
    pub total_ref_bp: u64,
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub proper_pairs: u64,
    pub secondary_alns: u64,
    pub total_bases: u64,
    pub index_secs: f64,
    pub map_secs: f64,
}

/// Runs the multi-threaded `map` pipeline: builds minimizer index, maps reads, writes SAM + covstats/covhist.
pub fn run_map(cfg: &MapConfig) -> io::Result<MapStats> {
    if let Some(p) = cfg.out_sam.as_deref() {
        check_overwrite(p, cfg.overwrite)?;
    }
    if let Some(p) = cfg.covstats_path.as_deref() {
        check_overwrite(p, cfg.overwrite)?;
    }
    if let Some(p) = cfg.covhist_path.as_deref() {
        check_overwrite(p, cfg.overwrite)?;
    }

    let t0 = std::time::Instant::now();
    let contigs = read_fasta_packed(&cfg.ref_path)?;
    let n_threads = cfg.threads.max(1);
    let index = MinimizerIndex::build(contigs, cfg.k, cfg.w, cfg.max_occ, n_threads);
    let index_secs = t0.elapsed().as_secs_f64();

    let t1 = std::time::Instant::now();
    let cov = CovAccumulator::new(&index.contigs);
    let mut input = ReadInput::open(&cfg.in1, cfg.in2.as_deref(), cfg.interleaved)?;

    let mut sam_writer: Option<OutputWriter> = match cfg.out_sam.as_deref() {
        Some(p) if !p.eq_ignore_ascii_case("null") && !p.eq_ignore_ascii_case("none") => {
            let mut w = open_writer_with_overwrite(p, cfg.overwrite)?;
            write_sam_header(&mut w, &index.contigs, cfg.sort_order, &cfg.cmdline)?;
            Some(w)
        }
        _ => None,
    };

    let mut coord_buf: Vec<SamLine> = Vec::new();
    let total_reads = AtomicU64::new(0);
    let mapped_reads = AtomicU64::new(0);
    let proper_pairs = AtomicU64::new(0);
    let secondary_alns = AtomicU64::new(0);
    let total_bases = AtomicU64::new(0);

    const BATCH_SIZE: usize = 2048;
    let mut batch: Vec<ReadUnit> = Vec::with_capacity(BATCH_SIZE);
    let mut order_counter: u64 = 0;

    loop {
        let n = input.read_batch(BATCH_SIZE, &mut batch)?;
        if n == 0 {
            break;
        }
        let batch_base_order = order_counter;
        order_counter += (n as u64) * 64;

        let chunk_size = (n + n_threads - 1) / n_threads;
        let emit_sam = sam_writer.is_some();

        let mut worker_outs: Vec<Vec<SamLine>> = (0..n_threads).map(|_| Vec::new()).collect();

        std::thread::scope(|s| {
            for (tid, (u_chunk, out_vec)) in batch
                .chunks(chunk_size)
                .zip(worker_outs.iter_mut())
                .enumerate()
            {
                let idx_ref = &index;
                let cov_ref = &cov;
                let align_cfg = &cfg.align;
                let tr = &total_reads;
                let mr = &mapped_reads;
                let pp = &proper_pairs;
                let sa = &secondary_alns;
                let tb = &total_bases;
                let chunk_start = tid * chunk_size;

                s.spawn(move || {
                    let mut scratch = AlignScratch::new();
                    let mut rc_buf = Vec::with_capacity(512);
                    let mut loc_total = 0u64;
                    let mut loc_mapped = 0u64;
                    let mut loc_proper = 0u64;
                    let mut loc_sec = 0u64;
                    let mut loc_bases = 0u64;

                    for (local_i, unit) in u_chunk.iter().enumerate() {
                        let base_ord = batch_base_order + ((chunk_start + local_i) as u64) * 64;
                        match &unit.r2 {
                            None => {
                                loc_total += 1;
                                loc_bases += unit.r1.seq.len() as u64;
                                let alns = align_single(&unit.r1, idx_ref, align_cfg, &mut scratch);
                                if let Some(primary) = alns.first() {
                                    loc_mapped += 1;
                                    cov_ref.record_alignment(primary, &unit.r1.seq);
                                    if alns.len() > 1 {
                                        loc_sec += (alns.len() - 1) as u64;
                                    }
                                }
                                if emit_sam {
                                    if alns.is_empty() {
                                        out_vec.push(format_single_sam(
                                            &unit.r1,
                                            None,
                                            &idx_ref.contigs,
                                            base_ord,
                                            &mut rc_buf,
                                        ));
                                    } else {
                                        for (ai, a) in alns.iter().enumerate() {
                                            out_vec.push(format_single_sam(
                                                &unit.r1,
                                                Some(a),
                                                &idx_ref.contigs,
                                                base_ord + ai as u64,
                                                &mut rc_buf,
                                            ));
                                        }
                                    }
                                }
                            }
                            Some(r2) => {
                                loc_total += 2;
                                loc_bases += (unit.r1.seq.len() + r2.seq.len()) as u64;
                                let res = align_pair(&unit.r1, r2, idx_ref, align_cfg, &mut scratch);
                                if let Some(p1) = res.r1_alns.first() {
                                    loc_mapped += 1;
                                    cov_ref.record_alignment(p1, &unit.r1.seq);
                                    if res.r1_alns.len() > 1 {
                                        loc_sec += (res.r1_alns.len() - 1) as u64;
                                    }
                                }
                                if let Some(p2) = res.r2_alns.first() {
                                    loc_mapped += 1;
                                    cov_ref.record_alignment(p2, &r2.seq);
                                    if res.r2_alns.len() > 1 {
                                        loc_sec += (res.r2_alns.len() - 1) as u64;
                                    }
                                }
                                if res.proper_pair {
                                    loc_proper += 1;
                                }
                                if emit_sam {
                                    format_pair_sam(
                                        &unit.r1,
                                        r2,
                                        &res.r1_alns,
                                        &res.r2_alns,
                                        res.proper_pair,
                                        &idx_ref.contigs,
                                        base_ord,
                                        &mut rc_buf,
                                        out_vec,
                                    );
                                }
                            }
                        }
                    }

                    tr.fetch_add(loc_total, Ordering::Relaxed);
                    mr.fetch_add(loc_mapped, Ordering::Relaxed);
                    pp.fetch_add(loc_proper, Ordering::Relaxed);
                    sa.fetch_add(loc_sec, Ordering::Relaxed);
                    tb.fetch_add(loc_bases, Ordering::Relaxed);
                });
            }
        });

        if let Some(w) = sam_writer.as_mut() {
            match cfg.sort_order {
                SortOrder::Query => {
                    for out_vec in &worker_outs {
                        for sl in out_vec {
                            w.write_all(sl.line.as_bytes())?;
                        }
                    }
                }
                SortOrder::Coordinate => {
                    for mut out_vec in worker_outs {
                        coord_buf.append(&mut out_vec);
                    }
                }
            }
        }
    }

    if let Some(w) = sam_writer.as_mut() {
        if cfg.sort_order == SortOrder::Coordinate {
            coord_buf.sort_unstable_by_key(|sl| (sl.tid, sl.pos, sl.order));
            for sl in &coord_buf {
                w.write_all(sl.line.as_bytes())?;
            }
        }
        w.finish()?;
    }

    cov.write_reports_with_overwrite(
        &index.contigs,
        cfg.covstats_path.as_deref(),
        cfg.covhist_path.as_deref(),
        cfg.overwrite,
    )?;

    let map_secs = t1.elapsed().as_secs_f64();
    Ok(MapStats {
        contigs: index.contigs.len(),
        total_ref_bp: index.total_bp,
        total_reads: total_reads.into_inner(),
        mapped_reads: mapped_reads.into_inner(),
        proper_pairs: proper_pairs.into_inner(),
        secondary_alns: secondary_alns.into_inner(),
        total_bases: total_bases.into_inner(),
        index_secs,
        map_secs,
    })
}
