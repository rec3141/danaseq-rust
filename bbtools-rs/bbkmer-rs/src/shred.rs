//! Contig shredder (`shred.sh`) producing fixed- or variable-length tiling windows
//! with coordinate headers (`contig_start_end`).

use std::io::{self, Write};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use crate::fastx::{infer_format_from_name, write_fasta, write_fastq, FastxReader, FastxRecord, SeqFormat};
use crate::gzip::{open_auto_reader, AutoWriter};
use crate::kmer::Rng;

#[derive(Debug, Clone)]
pub struct ShredConfig {
    pub in1: String,
    pub out: String,
    pub length: usize,
    pub min_length: usize,
    pub max_length: Option<usize>,
    pub overlap: usize,
    pub variance: usize,
    pub median: Option<usize>,
    pub equal: bool,
    pub max_reads: Option<u64>,
    pub seed: i64,
    pub qfake: u8,
    pub wrap: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for ShredConfig {
    fn default() -> Self {
        Self {
            in1: String::new(),
            out: "stdout.fa".to_string(),
            length: 5000,
            min_length: 500,
            max_length: None,
            overlap: 0,
            variance: 0,
            median: None,
            equal: false,
            max_reads: None,
            seed: 42,
            qfake: 30,
            wrap: 70,
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ShredSummary {
    pub contigs_in: u64,
    pub bases_in: u64,
    pub shreds_out: u64,
    pub bases_out: u64,
    pub elapsed_secs: f64,
}

/// Shreds input FASTA/FASTQ records into fixed or variable-length windows with
/// coordinate headers formatted as `{contig_id}_{start}_{end}`.
pub fn run_shred(cfg: &ShredConfig) -> io::Result<ShredSummary> {
    let t0 = Instant::now();
    if cfg.in1.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "shred requires in=<file>",
        ));
    }

    let base_len = cfg.median.unwrap_or(cfg.length).max(1);
    let min_len = cfg.min_length.max(1);

    let seed = if cfg.seed < 0 {
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos() as u64)
            .unwrap_or(42)
    } else {
        cfg.seed as u64
    };
    let mut rng = Rng::from_seed(seed);

    let mut fx = FastxReader::new(open_auto_reader(&cfg.in1)?);
    let mut rec = FastxRecord::default();
    let mut out = AutoWriter::create(&cfg.out, cfg.overwrite, cfg.ziplevel)?;

    let out_fastq = matches!(infer_format_from_name(&cfg.out), Some(SeqFormat::Fastq));
    let fake_q_char = cfg.qfake.clamp(2, 41) + 33;

    let mut contigs_in = 0u64;
    let mut bases_in = 0u64;
    let mut shreds_out = 0u64;
    let mut bases_out = 0u64;

    let mut hdr_buf = Vec::with_capacity(256);
    let mut qual_buf = Vec::new();

    while fx.next_record(&mut rec)? {
        if let Some(limit) = cfg.max_reads {
            if contigs_in >= limit {
                break;
            }
        }
        contigs_in += 1;
        let slen = rec.seq.len();
        bases_in += slen as u64;
        if slen < min_len {
            continue;
        }

        let cid = rec.id();

        if cfg.equal {
            // Divide contig into equal-sized windows of length <= `base_len`.
            let n_pieces = ((slen + base_len - 1) / base_len).max(1);
            let step = (slen as f64) / (n_pieces as f64);
            for p in 0..n_pieces {
                let start = (p as f64 * step).round() as usize;
                let end = if p + 1 == n_pieces {
                    slen
                } else {
                    (((p + 1) as f64) * step).round() as usize
                }
                .min(slen);
                if end <= start || (end - start) < min_len {
                    continue;
                }
                emit_shred(
                    &mut out,
                    cid,
                    start,
                    end,
                    &rec.seq[start..end],
                    if rec.is_fastq { Some(&rec.qual[start..end]) } else { None },
                    out_fastq,
                    fake_q_char,
                    cfg.wrap,
                    &mut hdr_buf,
                    &mut qual_buf,
                )?;
                shreds_out += 1;
                bases_out += (end - start) as u64;
            }
            continue;
        }

        let mut start = 0usize;
        while start < slen {
            let win_len = if let Some(max_l) = cfg.max_length {
                let lo = min_len.min(max_l);
                let hi = max_l.max(lo);
                lo + rng.gen_range_usize(hi - lo + 1)
            } else if cfg.variance > 0 {
                let lo = base_len.saturating_sub(cfg.variance).max(min_len);
                let hi = base_len.saturating_add(cfg.variance).max(lo);
                lo + rng.gen_range_usize(hi - lo + 1)
            } else {
                base_len
            };

            let end = (start + win_len).min(slen);
            let frag_len = end - start;
            if frag_len >= min_len {
                emit_shred(
                    &mut out,
                    cid,
                    start,
                    end,
                    &rec.seq[start..end],
                    if rec.is_fastq { Some(&rec.qual[start..end]) } else { None },
                    out_fastq,
                    fake_q_char,
                    cfg.wrap,
                    &mut hdr_buf,
                    &mut qual_buf,
                )?;
                shreds_out += 1;
                bases_out += frag_len as u64;
            }

            if end >= slen {
                break;
            }
            let step = win_len.saturating_sub(cfg.overlap).max(1);
            start += step;
        }
    }

    out.finish()?;
    Ok(ShredSummary {
        contigs_in,
        bases_in,
        shreds_out,
        bases_out,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}

#[allow(clippy::too_many_arguments)]
fn emit_shred(
    out: &mut AutoWriter,
    cid: &[u8],
    start: usize,
    end: usize,
    seq: &[u8],
    qual: Option<&[u8]>,
    out_fastq: bool,
    fake_q_char: u8,
    wrap: usize,
    hdr_buf: &mut Vec<u8>,
    qual_buf: &mut Vec<u8>,
) -> io::Result<()> {
    hdr_buf.clear();
    hdr_buf.extend_from_slice(cid);
    let _ = write!(hdr_buf, "_{}_{}", start, end);
    if out_fastq {
        if let Some(q) = qual {
            write_fastq(out, hdr_buf, seq, q)
        } else {
            qual_buf.clear();
            qual_buf.resize(seq.len(), fake_q_char);
            write_fastq(out, hdr_buf, seq, qual_buf)
        }
    } else {
        write_fasta(out, hdr_buf, seq, wrap)
    }
}
