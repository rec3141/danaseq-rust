//! Thread-safe exact per-base coverage accumulator producing BBMap-format `covstats.txt` and `covhist.txt`.

use crate::align::Alignment;
use crate::gz::open_writer_with_overwrite;
use crate::seq::Contig;
use std::collections::BTreeMap;
use std::io::{self, Write};
use std::sync::atomic::{AtomicI32, AtomicU64, Ordering};

/// Computed per-contig coverage summary matching BBMap `covstats.txt` columns.
#[derive(Clone, Debug)]
pub struct ContigCovStats {
    pub id: String,
    pub avg_fold: f64,
    pub length: usize,
    pub ref_gc: f64,
    pub covered_percent: f64,
    pub covered_bases: usize,
    pub plus_reads: u64,
    pub minus_reads: u64,
    pub read_gc: f64,
    pub median_fold: u64,
    pub std_dev: f64,
}

/// Lock-free coverage difference-array accumulator shared across mapper worker threads.
pub struct CovAccumulator {
    contig_offsets: Vec<usize>,
    contig_lens: Vec<usize>,
    diff: Vec<AtomicI32>,
    plus_reads: Vec<AtomicU64>,
    minus_reads: Vec<AtomicU64>,
    read_gc: Vec<AtomicU64>,
    read_acgt: Vec<AtomicU64>,
}

impl CovAccumulator {
    /// Allocates a difference array covering all contigs (`len + 1` sentinel slot per contig).
    pub fn new(contigs: &[Contig]) -> Self {
        let mut contig_offsets = Vec::with_capacity(contigs.len());
        let mut contig_lens = Vec::with_capacity(contigs.len());
        let mut total_slots = 0usize;

        for c in contigs {
            contig_offsets.push(total_slots);
            contig_lens.push(c.seq.len);
            total_slots += c.seq.len + 1;
        }

        let mut diff = Vec::with_capacity(total_slots);
        diff.resize_with(total_slots, || AtomicI32::new(0));

        let n = contigs.len();
        let mut plus_reads = Vec::with_capacity(n);
        let mut minus_reads = Vec::with_capacity(n);
        let mut read_gc = Vec::with_capacity(n);
        let mut read_acgt = Vec::with_capacity(n);
        plus_reads.resize_with(n, || AtomicU64::new(0));
        minus_reads.resize_with(n, || AtomicU64::new(0));
        read_gc.resize_with(n, || AtomicU64::new(0));
        read_acgt.resize_with(n, || AtomicU64::new(0));

        Self {
            contig_offsets,
            contig_lens,
            diff,
            plus_reads,
            minus_reads,
            read_gc,
            read_acgt,
        }
    }

    /// Records a mapped alignment's reference intervals and read GC/strand counts.
    pub fn record_alignment(&self, aln: &Alignment, read_seq: &[u8]) {
        let cid = aln.contig_id as usize;
        if cid >= self.contig_offsets.len() {
            return;
        }
        let base = self.contig_offsets[cid];
        let clen = self.contig_lens[cid];

        let mut rpos = aln.pos as usize;
        for op in &aln.cigar {
            let len = op.len as usize;
            match op.op {
                b'M' | b'=' | b'X' => {
                    let s = rpos.min(clen);
                    let e = (rpos + len).min(clen);
                    if s < e {
                        self.diff[base + s].fetch_add(1, Ordering::Relaxed);
                        self.diff[base + e].fetch_sub(1, Ordering::Relaxed);
                    }
                    rpos += len;
                }
                b'D' | b'N' => {
                    rpos += len;
                }
                _ => {}
            }
        }

        if aln.is_rev {
            self.minus_reads[cid].fetch_add(1, Ordering::Relaxed);
        } else {
            self.plus_reads[cid].fetch_add(1, Ordering::Relaxed);
        }

        let mut gc = 0u64;
        let mut acgt = 0u64;
        for &b in read_seq {
            match b {
                b'G' | b'g' | b'C' | b'c' => {
                    gc += 1;
                    acgt += 1;
                }
                b'A' | b'a' | b'T' | b't' | b'U' | b'u' => {
                    acgt += 1;
                }
                _ => {}
            }
        }
        if acgt > 0 {
            self.read_gc[cid].fetch_add(gc, Ordering::Relaxed);
            self.read_acgt[cid].fetch_add(acgt, Ordering::Relaxed);
        }
    }

    /// Finalizes exact per-contig stats and global coverage histogram via prefix sums.
    pub fn finalize(&self, contigs: &[Contig]) -> (Vec<ContigCovStats>, BTreeMap<u64, u64>) {
        let mut stats = Vec::with_capacity(contigs.len());
        let mut global_hist: BTreeMap<u64, u64> = BTreeMap::new();

        const FAST_HIST_CAP: usize = 65536;
        let mut local_hist = vec![0u32; FAST_HIST_CAP];
        let mut overflow: Vec<u64> = Vec::new();

        for (cid, contig) in contigs.iter().enumerate() {
            let len = contig.seq.len;
            let base = self.contig_offsets[cid];
            let plus = self.plus_reads[cid].load(Ordering::Relaxed);
            let minus = self.minus_reads[cid].load(Ordering::Relaxed);
            let r_gc = self.read_gc[cid].load(Ordering::Relaxed);
            let r_acgt = self.read_acgt[cid].load(Ordering::Relaxed);
            let read_gc = if r_acgt == 0 {
                0.0
            } else {
                r_gc as f64 / r_acgt as f64
            };

            if len == 0 {
                stats.push(ContigCovStats {
                    id: contig.name.clone(),
                    avg_fold: 0.0,
                    length: 0,
                    ref_gc: 0.0,
                    covered_percent: 0.0,
                    covered_bases: 0,
                    plus_reads: plus,
                    minus_reads: minus,
                    read_gc,
                    median_fold: 0,
                    std_dev: 0.0,
                });
                continue;
            }

            let mut cur_depth: i64 = 0;
            let mut sum_d: u128 = 0;
            let mut sum_d2: u128 = 0;
            let mut covered_bases: usize = 0;
            let mut max_fast_d: usize = 0;
            overflow.clear();

            for i in 0..len {
                cur_depth += self.diff[base + i].load(Ordering::Relaxed) as i64;
                let d = cur_depth.max(0) as u64;
                if d > 0 {
                    covered_bases += 1;
                }
                sum_d += d as u128;
                sum_d2 += (d as u128) * (d as u128);

                if (d as usize) < FAST_HIST_CAP {
                    let du = d as usize;
                    local_hist[du] += 1;
                    if du > max_fast_d {
                        max_fast_d = du;
                    }
                } else {
                    overflow.push(d);
                }
            }

            // Compute exact median (index len / 2 in sorted order) and merge into global_hist.
            let target_rank = len / 2;
            let mut seen: usize = 0;
            let mut median_fold: Option<u64> = None;

            for d in 0..=max_fast_d {
                let cnt = local_hist[d];
                if cnt > 0 {
                    *global_hist.entry(d as u64).or_insert(0) += cnt as u64;
                    if median_fold.is_none() && seen + (cnt as usize) > target_rank {
                        median_fold = Some(d as u64);
                    }
                    seen += cnt as usize;
                    local_hist[d] = 0;
                }
            }
            if !overflow.is_empty() {
                overflow.sort_unstable();
                for &d in &overflow {
                    *global_hist.entry(d).or_insert(0) += 1;
                }
                if median_fold.is_none() {
                    let idx = target_rank.saturating_sub(seen).min(overflow.len() - 1);
                    median_fold = Some(overflow[idx]);
                }
            }

            let avg_fold = (sum_d as f64) / (len as f64);
            let mean_sq = (sum_d2 as f64) / (len as f64);
            let variance = (mean_sq - avg_fold * avg_fold).max(0.0);
            let std_dev = variance.sqrt();
            let covered_percent = 100.0 * (covered_bases as f64) / (len as f64);

            stats.push(ContigCovStats {
                id: contig.name.clone(),
                avg_fold,
                length: len,
                ref_gc: contig.seq.gc_fraction(),
                covered_percent,
                covered_bases,
                plus_reads: plus,
                minus_reads: minus,
                read_gc,
                median_fold: median_fold.unwrap_or(0),
                std_dev,
            });
        }

        (stats, global_hist)
    }

    /// Writes exact BBMap-format `covstats.txt` and/or `covhist.txt`.
    pub fn write_reports(
        &self,
        contigs: &[Contig],
        covstats_path: Option<&str>,
        covhist_path: Option<&str>,
    ) -> io::Result<()> {
        self.write_reports_with_overwrite(contigs, covstats_path, covhist_path, true)
    }

    /// Writes `covstats.txt` and/or `covhist.txt`, respecting `overwrite` and finalizing gzip outputs.
    pub fn write_reports_with_overwrite(
        &self,
        contigs: &[Contig],
        covstats_path: Option<&str>,
        covhist_path: Option<&str>,
        overwrite: bool,
    ) -> io::Result<()> {
        if covstats_path.is_none() && covhist_path.is_none() {
            return Ok(());
        }
        let (stats, hist) = self.finalize(contigs);

        if let Some(path) = covstats_path {
            let mut w = open_writer_with_overwrite(path, overwrite)?;
            writeln!(
                w,
                "#ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\tPlus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev"
            )?;
            for s in &stats {
                writeln!(
                    w,
                    "{}\t{:.4}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{:.2}",
                    s.id,
                    s.avg_fold,
                    s.length,
                    s.ref_gc,
                    s.covered_percent,
                    s.covered_bases,
                    s.plus_reads,
                    s.minus_reads,
                    s.read_gc,
                    s.median_fold,
                    s.std_dev
                )?;
            }
            w.finish()?;
        }

        if let Some(path) = covhist_path {
            let mut w = open_writer_with_overwrite(path, overwrite)?;
            writeln!(w, "#Coverage\tnumBases")?;
            for (cov, bases) in &hist {
                writeln!(w, "{}\t{}", cov, bases)?;
            }
            w.finish()?;
        }

        Ok(())
    }
}
