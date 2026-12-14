//! `validate` subcommand: strict plain/gzip FASTQ validation (guaranteed detection
//! of truncated gzip/EOF, bad CRC, trailing junk, malformed records, and invalid
//! ASCII quality bytes without deadlocks), exact `<reads> <bases>` summary + JSON QC
//! stats, and optional member-by-member salvage of corrupt multi-member `.fastq.gz`.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::thread;

use crate::fastq::{validate_record_strict, FastqReader, FastqRecord};
use crate::gzip::{salvage_gzip_bytes, AutoReader, AutoWriter};
use crate::quality::{compute_mean_quality_only, QcAccumulator, QcSummary};

#[derive(Debug, Clone)]
pub struct ValidateConfig {
    pub inputs: Vec<PathBuf>,
    pub json_out: Option<PathBuf>,
    pub salvage_out: Option<PathBuf>,
    pub gzip_level: u8,
    pub threads: usize,
}

impl Default for ValidateConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            json_out: None,
            salvage_out: None,
            gzip_level: 3,
            threads: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ValidateResult {
    pub summary: QcSummary,
    pub gzip_members: u64,
}

struct QualChunk {
    quals: Vec<u8>,
    lens: Vec<usize>,
}

impl QualChunk {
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

/// Strictly validate input FASTQ files and return QC summary on success.
pub fn validate_inputs(cfg: &ValidateConfig) -> Result<ValidateResult, String> {
    let inputs: Vec<PathBuf> = if cfg.inputs.is_empty() {
        vec![PathBuf::from("-")]
    } else {
        cfg.inputs.clone()
    };

    if cfg.threads >= 2 {
        validate_pipelined(&inputs)
    } else {
        validate_serial(&inputs)
    }
}

fn validate_serial(inputs: &[PathBuf]) -> Result<ValidateResult, String> {
    let mut acc = QcAccumulator::default();
    let mut total_members = 0u64;
    let mut rec = FastqRecord::default();
    let mut rec_idx = 0u64;

    for path in inputs {
        let reader = AutoReader::open(path, true)
            .map_err(|e| format!("{}: {}", path.display(), e))?;
        let mut fq = FastqReader::new(reader);
        loop {
            match fq.read_record(&mut rec) {
                Ok(true) => {
                    rec_idx += 1;
                    validate_record_strict(&rec, rec_idx)
                        .map_err(|e| format!("{}: {}", path.display(), e))?;
                    let (mean_err, mean_q) = compute_mean_quality_only(&rec.qual);
                    acc.record(rec.seq.len(), mean_err, mean_q);
                }
                Ok(false) => break,
                Err(e) => {
                    return Err(format!(
                        "{}: {} (after {} valid records, line {})",
                        path.display(),
                        e,
                        rec_idx,
                        fq.line_number()
                    ));
                }
            }
        }
        total_members += fq.inner().gzip_members();
    }

    Ok(ValidateResult {
        summary: acc.finalize(),
        gzip_members: total_members,
    })
}

fn validate_pipelined(inputs: &[PathBuf]) -> Result<ValidateResult, String> {
    let (work_tx, work_rx) = mpsc::sync_channel::<QualChunk>(4);
    let (pool_tx, pool_rx) = mpsc::sync_channel::<QualChunk>(4);
    for _ in 0..4 {
        let _ = pool_tx.send(QualChunk::new());
    }

    let (prod_res, acc) = thread::scope(|s| {
        let worker = s.spawn(move || -> QcAccumulator {
            let mut acc = QcAccumulator::default();
            while let Ok(chunk) = work_rx.recv() {
                let mut off = 0usize;
                for &len in &chunk.lens {
                    let qslice = &chunk.quals[off..off + len];
                    let (mean_err, mean_q) = compute_mean_quality_only(qslice);
                    acc.record(len, mean_err, mean_q);
                    off += len;
                }
                let _ = pool_tx.send(chunk);
            }
            acc
        });

        let mut total_members = 0u64;
        let mut rec = FastqRecord::default();
        let mut rec_idx = 0u64;
        let mut chunk = pool_rx.recv().unwrap_or_else(|_| QualChunk::new());
        chunk.clear();

        let res: Result<u64, String> = (|| {
            for path in inputs {
                let reader = AutoReader::open(path, true)
                    .map_err(|e| format!("{}: {}", path.display(), e))?;
                let mut fq = FastqReader::new(reader);
                loop {
                    match fq.read_record(&mut rec) {
                        Ok(true) => {
                            rec_idx += 1;
                            validate_record_strict(&rec, rec_idx)
                                .map_err(|e| format!("{}: {}", path.display(), e))?;
                            chunk.quals.extend_from_slice(&rec.qual);
                            chunk.lens.push(rec.qual.len());
                            if chunk.lens.len() >= 512 || chunk.quals.len() >= 2 * 1024 * 1024 {
                                let next = pool_rx.recv().unwrap_or_else(|_| QualChunk::new());
                                let full = std::mem::replace(&mut chunk, next);
                                chunk.clear();
                                let _ = work_tx.send(full);
                            }
                        }
                        Ok(false) => break,
                        Err(e) => {
                            return Err(format!(
                                "{}: {} (after {} valid records, line {})",
                                path.display(),
                                e,
                                rec_idx,
                                fq.line_number()
                            ));
                        }
                    }
                }
                total_members += fq.inner().gzip_members();
            }
            if !chunk.lens.is_empty() {
                let _ = work_tx.send(chunk);
            }
            Ok(total_members)
        })();

        drop(work_tx);
        let acc = worker.join().expect("validate worker panicked");
        (res, acc)
    });

    let members = prod_res?;
    Ok(ValidateResult {
        summary: acc.finalize(),
        gzip_members: members,
    })
}

/// Salvage intact, structurally valid, deduplicated FASTQ records from a damaged `.fastq.gz`.
pub fn salvage_fastq_gz(
    input: &Path,
    output: &Path,
    gzip_level: u8,
) -> Result<(u64, u64), String> {
    let mut raw = Vec::new();
    File::open(input)
        .and_then(|mut f| f.read_to_end(&mut raw))
        .map_err(|e| format!("failed to read {}: {}", input.display(), e))?;

    let mut writer = AutoWriter::create(Some(output), gzip_level)
        .map_err(|e| format!("failed to create {}: {}", output.display(), e))?;

    let mut pending: Vec<u8> = Vec::new();
    let mut seen: HashSet<Vec<u8>> = HashSet::new();
    let mut kept_reads = 0u64;
    let mut kept_bases = 0u64;
    let mut dups = 0u64;
    let mut dropped = 0u64;

    let mut rec = FastqRecord::default();

    let flush_pending = |pending: &mut Vec<u8>,
                         writer: &mut AutoWriter,
                         seen: &mut HashSet<Vec<u8>>,
                         kept_reads: &mut u64,
                         kept_bases: &mut u64,
                         dups: &mut u64,
                         dropped: &mut u64,
                         rec: &mut FastqRecord|
     -> io::Result<()> {
        let mut lines: Vec<&[u8]> = pending.split(|&b| b == b'\n').collect();
        let tail = lines.pop().unwrap_or(&[]).to_vec();
        let mut i = 0usize;
        while i + 4 <= lines.len() {
            let h = strip_cr(lines[i]);
            let s = strip_cr(lines[i + 1]);
            let p = strip_cr(lines[i + 2]);
            let q = strip_cr(lines[i + 3]);

            rec.header.clear();
            rec.header.extend_from_slice(h);
            rec.seq.clear();
            rec.seq.extend_from_slice(s);
            rec.plus.clear();
            rec.plus.extend_from_slice(p);
            rec.qual.clear();
            rec.qual.extend_from_slice(q);

            if validate_record_strict(rec, *kept_reads + 1).is_ok() {
                if seen.insert(rec.id().to_vec()) {
                    writer.write_all(h)?;
                    writer.write_all(b"\n")?;
                    writer.write_all(s)?;
                    writer.write_all(b"\n")?;
                    writer.write_all(p)?;
                    writer.write_all(b"\n")?;
                    writer.write_all(q)?;
                    writer.write_all(b"\n")?;
                    *kept_reads += 1;
                    *kept_bases += s.len() as u64;
                } else {
                    *dups += 1;
                }
                i += 4;
            } else {
                *dropped += 1;
                i += 1;
                while i < lines.len() && lines[i].first() != Some(&b'@') {
                    i += 1;
                }
            }
        }

        let mut remaining = Vec::new();
        for l in &lines[i..] {
            remaining.extend_from_slice(l);
            remaining.push(b'\n');
        }
        remaining.extend_from_slice(&tail);
        *pending = remaining;
        Ok(())
    };

    let stats = salvage_gzip_bytes(&raw, |ev| match ev {
        Some(chunk) => {
            pending.extend_from_slice(chunk);
            flush_pending(
                &mut pending,
                &mut writer,
                &mut seen,
                &mut kept_reads,
                &mut kept_bases,
                &mut dups,
                &mut dropped,
                &mut rec,
            )
        }
        None => {
            if !pending.is_empty() {
                dropped += 1;
                pending.clear();
            }
            Ok(())
        }
    })
    .map_err(|e| format!("salvage error: {e}"))?;

    if !pending.is_empty() {
        pending.push(b'\n');
        let _ = flush_pending(
            &mut pending,
            &mut writer,
            &mut seen,
            &mut kept_reads,
            &mut kept_bases,
            &mut dups,
            &mut dropped,
            &mut rec,
        );
        if !pending.is_empty() {
            dropped += 1;
        }
    }

    writer
        .finish()
        .map_err(|e| format!("failed to finalize {}: {}", output.display(), e))?;

    eprintln!(
        "members_ok={} members_bad={} bytes_skipped={} records_kept={} duplicates_dropped={} fragments_dropped={}",
        stats.members_ok, stats.members_bad, stats.bytes_skipped, kept_reads, dups, dropped
    );

    if kept_reads == 0 {
        return Err("salvage recovered 0 intact FASTQ records".to_string());
    }
    Ok((kept_reads, kept_bases))
}

#[inline]
fn strip_cr(s: &[u8]) -> &[u8] {
    if s.last() == Some(&b'\r') {
        &s[..s.len() - 1]
    } else {
        s
    }
}

/// CLI entrypoint for `validate`.
pub fn run_validate_cli(cfg: &ValidateConfig) -> Result<(), String> {
    if let Some(salvage_out) = &cfg.salvage_out {
        if cfg.inputs.len() != 1 {
            return Err("--salvage requires exactly one input .fastq.gz file".to_string());
        }
        let (reads, bases) = salvage_fastq_gz(&cfg.inputs[0], salvage_out, cfg.gzip_level)?;
        println!("{reads} {bases}");
        return Ok(());
    }

    let res = validate_inputs(cfg)?;
    let _ = res.gzip_members;
    let json = res.summary.to_json(Some(true));

    if let Some(jp) = &cfg.json_out {
        if jp == Path::new("-") {
            println!("{json}");
        } else {
            println!("{} {}", res.summary.reads, res.summary.bases);
            File::create(jp)
                .and_then(|mut f| {
                    f.write_all(json.as_bytes())?;
                    f.write_all(b"\n")
                })
                .map_err(|e| format!("failed to write {}: {}", jp.display(), e))?;
        }
    } else {
        println!("{} {}", res.summary.reads, res.summary.bases);
        eprintln!("{json}");
    }

    Ok(())
}
