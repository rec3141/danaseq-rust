//! `stats` subcommand: fast Nanopore run QC summary (reads, bases, N50, L50, N90,
//! mean/median length, exact Phred mean/median Q, Q10/Q15/Q20/Q30 fractions, and
//! read-length histogram).

use std::fs::File;
use std::io::{self, Write};
use std::path::PathBuf;
use std::sync::mpsc;
use std::thread;

use crate::fastq::{FastqReader, FastqRecord};
use crate::gzip::AutoReader;
use crate::quality::{compute_mean_quality_only, QcAccumulator, QcSummary, HIST_LABELS};

#[derive(Debug, Clone)]
pub struct StatsConfig {
    pub inputs: Vec<PathBuf>,
    pub json: bool,
    pub json_out: Option<PathBuf>,
    pub threads: usize,
}

impl Default for StatsConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            json: false,
            json_out: None,
            threads: 2,
        }
    }
}

struct StatsBatch {
    quals: Vec<u8>,
    lens: Vec<usize>,
}

impl StatsBatch {
    fn new() -> Self {
        Self {
            quals: Vec::with_capacity(2 * 1024 * 1024),
            lens: Vec::with_capacity(512),
        }
    }

    fn clear(&mut self) {
        self.quals.clear();
        self.lens.clear();
    }
}

pub fn compute_stats(cfg: &StatsConfig) -> io::Result<QcSummary> {
    let inputs: Vec<PathBuf> = if cfg.inputs.is_empty() {
        vec![PathBuf::from("-")]
    } else {
        cfg.inputs.clone()
    };

    if cfg.threads >= 2 {
        compute_stats_pipelined(&inputs)
    } else {
        compute_stats_serial(&inputs)
    }
}

fn compute_stats_serial(inputs: &[PathBuf]) -> io::Result<QcSummary> {
    let mut acc = QcAccumulator::default();
    let mut rec = FastqRecord::default();
    for path in inputs {
        let reader = AutoReader::open(path, false)?;
        let mut fq = FastqReader::new(reader);
        while fq.read_record(&mut rec)? {
            let (mean_err, mean_q) = compute_mean_quality_only(&rec.qual);
            acc.record(rec.seq.len(), mean_err, mean_q);
        }
    }
    Ok(acc.finalize())
}

fn compute_stats_pipelined(inputs: &[PathBuf]) -> io::Result<QcSummary> {
    let (work_tx, work_rx) = mpsc::sync_channel::<StatsBatch>(4);
    let (pool_tx, pool_rx) = mpsc::sync_channel::<StatsBatch>(4);
    for _ in 0..4 {
        let _ = pool_tx.send(StatsBatch::new());
    }

    let (prod_res, acc) = thread::scope(|s| {
        let worker = s.spawn(move || -> QcAccumulator {
            let mut acc = QcAccumulator::default();
            while let Ok(batch) = work_rx.recv() {
                let mut off = 0usize;
                for &len in &batch.lens {
                    let qslice = &batch.quals[off..off + len];
                    let (mean_err, mean_q) = compute_mean_quality_only(qslice);
                    acc.record(len, mean_err, mean_q);
                    off += len;
                }
                let _ = pool_tx.send(batch);
            }
            acc
        });

        let mut rec = FastqRecord::default();
        let mut batch = pool_rx.recv().unwrap_or_else(|_| StatsBatch::new());
        batch.clear();

        let res: io::Result<()> = (|| {
            for path in inputs {
                let reader = AutoReader::open(path, false)?;
                let mut fq = FastqReader::new(reader);
                while fq.read_record(&mut rec)? {
                    batch.quals.extend_from_slice(&rec.qual);
                    batch.lens.push(rec.qual.len());
                    if batch.lens.len() >= 512 || batch.quals.len() >= 2 * 1024 * 1024 {
                        let next = pool_rx.recv().unwrap_or_else(|_| StatsBatch::new());
                        let full = std::mem::replace(&mut batch, next);
                        batch.clear();
                        let _ = work_tx.send(full);
                    }
                }
            }
            if !batch.lens.is_empty() {
                let _ = work_tx.send(batch);
            }
            Ok(())
        })();

        drop(work_tx);
        let acc = worker.join().expect("stats worker panicked");
        (res, acc)
    });

    prod_res?;
    Ok(acc.finalize())
}

pub fn format_stats_table(s: &QcSummary) -> String {
    let mut out = String::with_capacity(1024);
    out.push_str(&format!("Reads:          {}\n", s.reads));
    out.push_str(&format!(
        "Bases:          {} ({:.2} Mb)\n",
        s.bases,
        s.bases as f64 / 1e6
    ));
    out.push_str(&format!("N50 / L50:      {} bp / {}\n", s.n50, s.l50));
    out.push_str(&format!("N90:            {} bp\n", s.n90));
    out.push_str(&format!(
        "Length (bp):    min={} median={:.1} mean={:.1} max={}\n",
        s.min_length, s.median_length, s.mean_length, s.max_length
    ));
    out.push_str(&format!(
        "Quality (Q):    mean={:.2} median={:.2}\n",
        s.mean_q, s.median_q
    ));
    out.push_str(&format!(
        "Read Q fracs:   Q10={:.2}%  Q15={:.2}%  Q20={:.2}%  Q30={:.2}%\n",
        s.q10_read_pct, s.q15_read_pct, s.q20_read_pct, s.q30_read_pct
    ));
    out.push_str(&format!(
        "Base Q fracs:   Q10={:.2}%  Q15={:.2}%  Q20={:.2}%  Q30={:.2}%\n",
        s.q10_base_pct, s.q15_base_pct, s.q20_base_pct, s.q30_base_pct
    ));
    out.push_str("Length histogram:\n");
    for i in 0..8 {
        let pct = if s.reads > 0 {
            100.0 * s.hist_reads[i] as f64 / s.reads as f64
        } else {
            0.0
        };
        out.push_str(&format!(
            "  {:>8}  {:>10} reads ({:5.1}%)  {:>14} bp\n",
            HIST_LABELS[i], s.hist_reads[i], pct, s.hist_bases[i]
        ));
    }
    out
}

pub fn run_stats_cli(cfg: &StatsConfig) -> io::Result<()> {
    let summary = compute_stats(cfg)?;
    if cfg.json {
        println!("{}", summary.to_json(None));
    } else {
        print!("{}", format_stats_table(&summary));
    }
    if let Some(jp) = &cfg.json_out {
        let mut f = File::create(jp)?;
        f.write_all(summary.to_json(None).as_bytes())?;
        f.write_all(b"\n")?;
    }
    Ok(())
}
