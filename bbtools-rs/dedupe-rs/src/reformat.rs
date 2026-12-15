//! Streaming FASTA/FASTQ reformatter, validator, interleaver/deinterleaver, and subsampler
//! (`reformat.sh` equivalent). Single-threaded streaming I/O avoids multithreaded gzip deadlocks.

use std::io;
use std::time::Instant;

use crate::fastx::{
    infer_format_from_name, pair_names_match, write_fasta, write_fastq, FastxReader, FastxRecord,
    QualityOffset, SeqFormat,
};
use crate::gzip::{open_auto_reader, validate_output_paths, AutoWriter};

#[derive(Debug, Clone)]
pub struct ReformatConfig {
    pub in1: Option<String>,
    pub in2: Option<String>,
    pub out1: Option<String>,
    pub out2: Option<String>,
    pub interleaved: Option<bool>,
    pub verify_pairing: bool,
    pub min_length: usize,
    pub max_length: usize,
    pub max_reads: Option<u64>,
    pub sample_rate: Option<f64>,
    pub sample_seed: u64,
    pub qin: QualityOffset,
    pub qfake: u8,
    pub out_format: Option<SeqFormat>,
    pub overwrite: bool,
    pub ziplevel: i32,
    pub wrap: usize,
}

impl Default for ReformatConfig {
    fn default() -> Self {
        Self {
            in1: None,
            in2: None,
            out1: None,
            out2: None,
            interleaved: None,
            verify_pairing: false,
            min_length: 0,
            max_length: 0,
            max_reads: None,
            sample_rate: None,
            sample_seed: 42,
            qin: QualityOffset::Auto,
            qfake: b'I',
            out_format: None,
            overwrite: true,
            ziplevel: 2,
            wrap: 0,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct ReformatSummary {
    pub input_reads: u64,
    pub input_bases: u64,
    pub output_reads: u64,
    pub output_bases: u64,
    pub paired: bool,
    pub elapsed_secs: f64,
}

struct FastRng {
    state: u64,
}

impl FastRng {
    fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 { 0x9e3779b97f4a7c15 } else { seed },
        }
    }

    #[inline]
    fn next_f64(&mut self) -> f64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        let bits = x.wrapping_mul(0x2545f4914f6cdd1d);
        ((bits >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

/// Executes streaming `reformat` according to `cfg`.
pub fn run_reformat(cfg: &ReformatConfig) -> io::Result<ReformatSummary> {
    let t0 = Instant::now();
    let in1_spec = cfg.in1.as_deref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "reformat requires input file (in=<file> or in1=<file>)",
        )
    })?;

    if let Some(rate) = cfg.sample_rate {
        if !(0.0..=1.0).contains(&rate) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("samplerate must be between 0.0 and 1.0, got {}", rate),
            ));
        }
    }

    let paired_input = cfg.in2.is_some();
    let paired_output = cfg.out2.is_some();
    let is_interleaved_in = match cfg.interleaved {
        Some(v) => v,
        None => !paired_input && paired_output,
    };

    if paired_input && is_interleaved_in {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cannot specify both in2= and interleaved=t",
        ));
    }

    let is_paired = paired_input || is_interleaved_in;

    let out1_spec = cfg.out1.as_deref().unwrap_or("null");
    let mut input_paths: Vec<&str> = vec![in1_spec];
    if let Some(ref in2_spec) = cfg.in2 {
        input_paths.push(in2_spec.as_str());
    }
    let mut output_paths: Vec<&str> = vec![out1_spec];
    if let Some(ref s2) = cfg.out2 {
        output_paths.push(s2.as_str());
    }
    validate_output_paths(&input_paths, &output_paths, cfg.overwrite)?;

    let mut writer1 = AutoWriter::create(out1_spec, cfg.overwrite, cfg.ziplevel)?;
    let mut writer2 = if let Some(ref s2) = cfg.out2 {
        Some(AutoWriter::create(s2, cfg.overwrite, cfg.ziplevel)?)
    } else {
        None
    };

    let out_fmt1 = cfg.out_format.or_else(|| infer_format_from_name(out1_spec));
    let out_fmt2 = cfg
        .out_format
        .or_else(|| cfg.out2.as_deref().and_then(infer_format_from_name));

    let mut summary = ReformatSummary {
        paired: is_paired,
        ..Default::default()
    };
    let mut rng = FastRng::new(cfg.sample_seed);
    let mut fake_buf = Vec::new();

    if !is_paired {
        // Single-end streaming mode.
        let r1 = open_auto_reader(in1_spec)?;
        let mut fx1 = FastxReader::new(r1, infer_format_from_name(in1_spec), cfg.qin);
        let mut rec = FastxRecord::default();

        while fx1.next_record(&mut rec)? {
            if let Some(limit) = cfg.max_reads {
                if summary.input_reads >= limit {
                    break;
                }
            }
            summary.input_reads += 1;
            summary.input_bases += rec.seq.len() as u64;

            if !passes_length(&rec, cfg.min_length, cfg.max_length) {
                continue;
            }
            if let Some(rate) = cfg.sample_rate {
                if rate < 1.0 && rng.next_f64() >= rate {
                    continue;
                }
            }

            emit_record(&mut writer1, &rec, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
            summary.output_reads += 1;
            summary.output_bases += rec.seq.len() as u64;
        }
    } else if paired_input {
        // Two-file paired input (interleave to out= or paired write to out1=/out2=).
        let in2_spec = cfg.in2.as_deref().unwrap();
        let r1 = open_auto_reader(in1_spec)?;
        let r2 = open_auto_reader(in2_spec)?;
        let mut fx1 = FastxReader::new(r1, infer_format_from_name(in1_spec), cfg.qin);
        let mut fx2 = FastxReader::new(r2, infer_format_from_name(in2_spec), cfg.qin);
        let mut rec1 = FastxRecord::default();
        let mut rec2 = FastxRecord::default();
        let mut pair_idx = 0u64;

        loop {
            if let Some(limit) = cfg.max_reads {
                if pair_idx >= limit {
                    break;
                }
            }
            let ok1 = fx1.next_record(&mut rec1)?;
            let ok2 = fx2.next_record(&mut rec2)?;
            match (ok1, ok2) {
                (false, false) => break,
                (true, false) | (false, true) => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!(
                            "paired input files have mismatched record counts after {} pairs",
                            pair_idx
                        ),
                    ));
                }
                (true, true) => {}
            }

            pair_idx += 1;
            if cfg.verify_pairing && !pair_names_match(&rec1.header, &rec2.header) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "pairing mismatch at pair {}: '{}' vs '{}'",
                        pair_idx,
                        String::from_utf8_lossy(rec1.id()),
                        String::from_utf8_lossy(rec2.id())
                    ),
                ));
            }

            summary.input_reads += 2;
            summary.input_bases += (rec1.seq.len() + rec2.seq.len()) as u64;

            if !passes_length(&rec1, cfg.min_length, cfg.max_length)
                || !passes_length(&rec2, cfg.min_length, cfg.max_length)
            {
                continue;
            }
            if let Some(rate) = cfg.sample_rate {
                if rate < 1.0 && rng.next_f64() >= rate {
                    continue;
                }
            }

            if let Some(ref mut w2) = writer2 {
                emit_record(&mut writer1, &rec1, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
                emit_record(w2, &rec2, out_fmt2, cfg.qfake, cfg.wrap, &mut fake_buf)?;
            } else {
                emit_record(&mut writer1, &rec1, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
                emit_record(&mut writer1, &rec2, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
            }
            summary.output_reads += 2;
            summary.output_bases += (rec1.seq.len() + rec2.seq.len()) as u64;
        }
    } else {
        // Interleaved single-file input (deinterleave to out1=/out2= or stream interleaved to out=).
        let r1 = open_auto_reader(in1_spec)?;
        let mut fx = FastxReader::new(r1, infer_format_from_name(in1_spec), cfg.qin);
        let mut rec1 = FastxRecord::default();
        let mut rec2 = FastxRecord::default();
        let mut pair_idx = 0u64;

        loop {
            if let Some(limit) = cfg.max_reads {
                if pair_idx >= limit {
                    break;
                }
            }
            let ok1 = fx.next_record(&mut rec1)?;
            if !ok1 {
                break;
            }
            let ok2 = fx.next_record(&mut rec2)?;
            if !ok2 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!(
                        "interleaved input has odd number of records (orphan mate '{}' after {} pairs)",
                        String::from_utf8_lossy(rec1.id()),
                        pair_idx
                    ),
                ));
            }

            pair_idx += 1;
            if cfg.verify_pairing && !pair_names_match(&rec1.header, &rec2.header) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "interleaved pairing mismatch at pair {}: '{}' vs '{}'",
                        pair_idx,
                        String::from_utf8_lossy(rec1.id()),
                        String::from_utf8_lossy(rec2.id())
                    ),
                ));
            }

            summary.input_reads += 2;
            summary.input_bases += (rec1.seq.len() + rec2.seq.len()) as u64;

            if !passes_length(&rec1, cfg.min_length, cfg.max_length)
                || !passes_length(&rec2, cfg.min_length, cfg.max_length)
            {
                continue;
            }
            if let Some(rate) = cfg.sample_rate {
                if rate < 1.0 && rng.next_f64() >= rate {
                    continue;
                }
            }

            if let Some(ref mut w2) = writer2 {
                emit_record(&mut writer1, &rec1, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
                emit_record(w2, &rec2, out_fmt2, cfg.qfake, cfg.wrap, &mut fake_buf)?;
            } else {
                emit_record(&mut writer1, &rec1, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
                emit_record(&mut writer1, &rec2, out_fmt1, cfg.qfake, cfg.wrap, &mut fake_buf)?;
            }
            summary.output_reads += 2;
            summary.output_bases += (rec1.seq.len() + rec2.seq.len()) as u64;
        }
    }

    writer1.finish()?;
    if let Some(w2) = writer2 {
        w2.finish()?;
    }
    summary.elapsed_secs = t0.elapsed().as_secs_f64();
    Ok(summary)
}

#[inline]
fn passes_length(rec: &FastxRecord, min_len: usize, max_len: usize) -> bool {
    let len = rec.seq.len();
    if len < min_len {
        return false;
    }
    if max_len > 0 && len > max_len {
        return false;
    }
    true
}

fn emit_record(
    writer: &mut AutoWriter,
    rec: &FastxRecord,
    out_fmt: Option<SeqFormat>,
    qfake: u8,
    wrap: usize,
    fake_buf: &mut Vec<u8>,
) -> io::Result<()> {
    if matches!(writer, AutoWriter::Null) {
        return Ok(());
    }
    let fmt = out_fmt.unwrap_or(if rec.is_fastq {
        SeqFormat::Fastq
    } else {
        SeqFormat::Fasta
    });
    match fmt {
        SeqFormat::Fasta => write_fasta(writer, &rec.header, &rec.seq, wrap),
        SeqFormat::Fastq => write_fastq(writer, &rec.header, &rec.seq, &rec.qual, qfake, fake_buf),
    }
}

/// Prints BBTools-compatible `Input:` / `Output:` tab-delimited summary to stderr.
pub fn print_reformat_summary(s: &ReformatSummary) {
    let read_pct = if s.input_reads > 0 {
        100.0 * (s.output_reads as f64) / (s.input_reads as f64)
    } else {
        0.0
    };
    let base_pct = if s.input_bases > 0 {
        100.0 * (s.output_bases as f64) / (s.input_bases as f64)
    } else {
        0.0
    };
    eprintln!(
        "Input is being processed as {}",
        if s.paired { "paired" } else { "unpaired" }
    );
    eprintln!(
        "Input:                  \t{} reads          \t{} bases",
        s.input_reads, s.input_bases
    );
    eprintln!(
        "Output:                 \t{} reads ({:.2}%) \t{} bases ({:.2}%)",
        s.output_reads, read_pct, s.output_bases, base_pct
    );
    eprintln!("Time:                         \t{:.3} seconds.", s.elapsed_secs);
}
