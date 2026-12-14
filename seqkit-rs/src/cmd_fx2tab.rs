//! Parallel tabular export (`fx2tab`): id, length, gc, gc_skew, n_count, mean_q, sha256_seq.

use std::fmt::Write as FmtWrite;
use std::io::{self, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::fastx::{FastxReader, Record};
use crate::io_util::{AutoReader, AutoWriter};
use crate::seq_ops::{sha256_hex, sha256_hex_upper};

#[derive(Clone, Debug)]
pub struct Fx2TabArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub threads: usize,
    pub header_line: bool,
    pub phred_offset: u8,
    pub case_sensitive: bool,
    pub include_seq: bool,
    pub skip_hash: bool,
    pub full_name: bool,
}

impl Default for Fx2TabArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            threads: 2,
            header_line: true,
            phred_offset: 33,
            case_sensitive: false,
            include_seq: false,
            skip_hash: false,
            full_name: false,
        }
    }
}

struct CompactRec {
    id: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn format_record_line(r: &CompactRec, args: &Fx2TabArgs, buf: &mut String) {
    let len = r.seq.len();
    // Branchless byte histogram avoids branch mispredictions on nucleotide streams.
    let mut counts = [0u64; 256];
    for &b in &r.seq {
        counts[b as usize] += 1;
    }
    let g_cnt = counts[b'G' as usize] + counts[b'g' as usize];
    let c_cnt = counts[b'C' as usize] + counts[b'c' as usize];
    let n_cnt = counts[b'N' as usize] + counts[b'n' as usize];
    let gc_sum = g_cnt + c_cnt;
    let gc_pct = if len > 0 {
        100.0 * (gc_sum as f64) / (len as f64)
    } else {
        0.0
    };
    let gc_skew = if gc_sum > 0 {
        100.0 * ((g_cnt as f64) - (c_cnt as f64)) / (gc_sum as f64)
    } else {
        0.0
    };
    let mean_q = if !r.qual.is_empty() {
        let sum: u64 = r
            .qual
            .iter()
            .map(|&q| q.saturating_sub(args.phred_offset) as u64)
            .sum();
        (sum as f64) / (r.qual.len() as f64)
    } else {
        0.0
    };

    let id_str = String::from_utf8_lossy(&r.id);
    if args.include_seq {
        let seq_str = String::from_utf8_lossy(&r.seq);
        let _ = write!(
            buf,
            "{id_str}\t{seq_str}\t{len}\t{gc_pct:.2}\t{gc_skew:.2}\t{n_cnt}\t{mean_q:.2}"
        );
    } else {
        let _ = write!(
            buf,
            "{id_str}\t{len}\t{gc_pct:.2}\t{gc_skew:.2}\t{n_cnt}\t{mean_q:.2}"
        );
    }

    if !args.skip_hash {
        let has_lower = counts[b'a' as usize..=b'z' as usize].iter().any(|&v| v > 0);
        let hex = if args.case_sensitive || !has_lower {
            sha256_hex(&r.seq)
        } else {
            sha256_hex_upper(&r.seq)
        };
        let hex_str = std::str::from_utf8(&hex).unwrap();
        buf.push('\t');
        buf.push_str(hex_str);
    }
    buf.push('\n');
}

fn process_batch(batch: &[CompactRec], args: &Fx2TabArgs, threads: usize) -> String {
    if threads <= 1 || batch.len() < 2 {
        let mut out = String::with_capacity(batch.len() * 112);
        for r in batch {
            format_record_line(r, args, &mut out);
        }
        return out;
    }

    let n_workers = threads.min(batch.len());
    // Dynamic work-stealing over records balances heavy multi-Mb contigs across threads while preserving order.
    let next_idx = AtomicUsize::new(0);
    let slots: Vec<std::sync::Mutex<String>> = (0..batch.len())
        .map(|_| std::sync::Mutex::new(String::new()))
        .collect();
    let stride = if batch.len() >= 128 { 16 } else { 1 };

    thread::scope(|s| {
        for _ in 0..n_workers {
            let next_ref = &next_idx;
            let slots_ref = &slots;
            s.spawn(move || loop {
                let start = next_ref.fetch_add(stride, Ordering::Relaxed);
                if start >= batch.len() {
                    break;
                }
                let end = (start + stride).min(batch.len());
                for idx in start..end {
                    let mut line = String::with_capacity(128);
                    format_record_line(&batch[idx], args, &mut line);
                    *slots_ref[idx].lock().unwrap() = line;
                }
            });
        }
    });

    let mut joined = String::with_capacity(batch.len() * 112);
    for slot in slots {
        joined.push_str(&slot.into_inner().unwrap());
    }
    joined
}

pub fn run_fx2tab(args: &Fx2TabArgs) -> io::Result<()> {
    let inputs: Vec<String> = if args.files.is_empty() {
        vec!["-".to_string()]
    } else {
        args.files.clone()
    };

    let mut out = AutoWriter::create(&args.out_file)?;
    if args.header_line {
        match (args.include_seq, args.skip_hash) {
            (false, false) => writeln!(out, "id\tlength\tgc\tgc_skew\tn_count\tmean_q\tsha256_seq")?,
            (false, true) => writeln!(out, "id\tlength\tgc\tgc_skew\tn_count\tmean_q")?,
            (true, false) => writeln!(out, "id\tseq\tlength\tgc\tgc_skew\tn_count\tmean_q\tsha256_seq")?,
            (true, true) => writeln!(out, "id\tseq\tlength\tgc\tgc_skew\tn_count\tmean_q")?,
        }
    }

    let threads = args.threads.max(1);
    const BATCH_BYTES: usize = 16 * 1024 * 1024;
    const BATCH_RECS: usize = 4096;

    let mut rec = Record::default();
    let mut batch: Vec<CompactRec> = Vec::with_capacity(BATCH_RECS);
    let mut batch_bytes = 0usize;

    for path in &inputs {
        let mut fx = FastxReader::new(AutoReader::open(path)?);
        while fx.next_record(&mut rec)? {
            let id_slice = if args.full_name {
                &rec.header[..]
            } else {
                rec.id()
            };
            batch_bytes += rec.seq.len() + rec.qual.len();
            batch.push(CompactRec {
                id: id_slice.to_vec(),
                seq: rec.seq.clone(),
                qual: rec.qual.clone(),
            });
            if batch.len() >= BATCH_RECS || batch_bytes >= BATCH_BYTES {
                let text = process_batch(&batch, args, threads);
                out.write_all(text.as_bytes())?;
                batch.clear();
                batch_bytes = 0;
            }
        }
    }

    if !batch.is_empty() {
        let text = process_batch(&batch, args, threads);
        out.write_all(text.as_bytes())?;
    }

    out.finish()
}
