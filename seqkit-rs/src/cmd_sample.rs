//! Deterministic proportion and exact reservoir subsampling (`sample`), including lockstep paired-end mode.

use std::io;

use crate::fastx::{write_record, FastxReader, Record};
use crate::io_util::{validate_no_path_collisions, AutoReader, AutoWriter};
use crate::seq_ops::Rng;

#[derive(Clone, Debug)]
pub struct SampleArgs {
    pub file: Option<String>,
    pub out_file: String,
    pub read1: Option<String>,
    pub read2: Option<String>,
    pub out1: Option<String>,
    pub out2: Option<String>,
    pub proportion: Option<f64>,
    pub number: Option<usize>,
    pub seed: u64,
    pub line_width: usize,
}

impl Default for SampleArgs {
    fn default() -> Self {
        Self {
            file: None,
            out_file: "-".to_string(),
            read1: None,
            read2: None,
            out1: None,
            out2: None,
            proportion: None,
            number: None,
            seed: 42,
            line_width: 60,
        }
    }
}

/// Perform exact Algorithm R reservoir sampling over `0..total`, returning sorted indices.
fn reservoir_indices(total: usize, k: usize, rng: &mut Rng) -> Vec<usize> {
    if k == 0 || total == 0 {
        return Vec::new();
    }
    if k >= total {
        return (0..total).collect();
    }
    let mut res: Vec<usize> = (0..k).collect();
    for i in k..total {
        let j = rng.gen_range((i + 1) as u64) as usize;
        if j < k {
            res[j] = i;
        }
    }
    res.sort_unstable();
    res
}

pub fn run_sample(args: &SampleArgs) -> io::Result<()> {
    if args.proportion.is_none() && args.number.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "sample requires -p/--proportion or -n/--number",
        ));
    }
    if args.proportion.is_some() && args.number.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "specify only one of -p/--proportion or -n/--number",
        ));
    }
    if let Some(p) = args.proportion {
        if !(0.0..=1.0).contains(&p) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "proportion must be in [0.0, 1.0]",
            ));
        }
    }

    let is_paired = args.read1.is_some() || args.read2.is_some();
    if is_paired {
        let r1 = args.read1.as_deref().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "paired sample requires both -1 and -2")
        })?;
        let r2 = args.read2.as_deref().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "paired sample requires both -1 and -2")
        })?;
        let o1 = args.out1.as_deref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "paired sample requires --out1/-o1 and --out2/-o2",
            )
        })?;
        let o2 = args.out2.as_deref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "paired sample requires --out1/-o1 and --out2/-o2",
            )
        })?;
        return run_sample_paired(r1, r2, o1, o2, args);
    }

    let input = args.file.as_deref().unwrap_or("-");
    run_sample_single(input, args)
}

fn run_sample_single(input: &str, args: &SampleArgs) -> io::Result<()> {
    validate_no_path_collisions(&[input], &[&args.out_file])?;
    let mut rng = Rng::from_seed(args.seed);
    let mut out = AutoWriter::create(&args.out_file)?;
    let mut rec = Record::default();

    if let Some(prop) = args.proportion {
        let mut fx = FastxReader::new(AutoReader::open(input)?);
        while fx.next_record(&mut rec)? {
            if rng.next_f64() < prop {
                write_record(&mut out, &rec, args.line_width)?;
            }
        }
        return out.finish();
    }

    let k = args.number.unwrap();
    if k == 0 {
        return out.finish();
    }

    if input == "-" {
        // Stdin is non-seekable: run single-pass in-memory Algorithm R reservoir sampling.
        let mut fx = FastxReader::new(AutoReader::open(input)?);
        let mut reservoir: Vec<(usize, Record)> = Vec::with_capacity(k.min(65536));
        let mut seen = 0usize;
        while fx.next_record(&mut rec)? {
            if seen < k {
                reservoir.push((seen, rec.clone()));
            } else {
                let j = rng.gen_range((seen + 1) as u64) as usize;
                if j < k {
                    reservoir[j] = (seen, rec.clone());
                }
            }
            seen += 1;
        }
        reservoir.sort_unstable_by_key(|(idx, _)| *idx);
        for (_, r) in &reservoir {
            write_record(&mut out, r, args.line_width)?;
        }
        return out.finish();
    }

    // Two-pass exact reservoir on files: O(k) integer RAM, preserving input order.
    let mut total = 0usize;
    {
        let mut fx = FastxReader::new(AutoReader::open(input)?);
        while fx.next_record(&mut rec)? {
            total += 1;
        }
    }
    let selected = reservoir_indices(total, k, &mut rng);
    if selected.is_empty() {
        return out.finish();
    }
    let mut fx = FastxReader::new(AutoReader::open(input)?);
    let mut idx = 0usize;
    let mut sel_pos = 0usize;
    while sel_pos < selected.len() && fx.next_record(&mut rec)? {
        if idx == selected[sel_pos] {
            write_record(&mut out, &rec, args.line_width)?;
            sel_pos += 1;
        }
        idx += 1;
    }
    out.finish()
}

fn run_sample_paired(
    r1_path: &str,
    r2_path: &str,
    o1_path: &str,
    o2_path: &str,
    args: &SampleArgs,
) -> io::Result<()> {
    validate_no_path_collisions(&[r1_path, r2_path], &[o1_path, o2_path])?;
    let mut rng = Rng::from_seed(args.seed);
    let mut w1 = AutoWriter::create(o1_path)?;
    let mut w2 = AutoWriter::create(o2_path)?;
    let mut rec1 = Record::default();
    let mut rec2 = Record::default();

    if let Some(prop) = args.proportion {
        let mut fx1 = FastxReader::new(AutoReader::open(r1_path)?);
        let mut fx2 = FastxReader::new(AutoReader::open(r2_path)?);
        loop {
            let h1 = fx1.next_record(&mut rec1)?;
            let h2 = fx2.next_record(&mut rec2)?;
            if h1 != h2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "paired-end files have mismatched record counts",
                ));
            }
            if !h1 {
                break;
            }
            if rng.next_f64() < prop {
                write_record(&mut w1, &rec1, args.line_width)?;
                write_record(&mut w2, &rec2, args.line_width)?;
            }
        }
        w1.finish()?;
        w2.finish()?;
        return Ok(());
    }

    let k = args.number.unwrap();
    if k == 0 {
        w1.finish()?;
        w2.finish()?;
        return Ok(());
    }

    // Pass 1: count pairs while validating strict lockstep length parity between R1 and R2.
    let mut total_pairs = 0usize;
    {
        let mut fx1 = FastxReader::new(AutoReader::open(r1_path)?);
        let mut fx2 = FastxReader::new(AutoReader::open(r2_path)?);
        loop {
            let h1 = fx1.next_record(&mut rec1)?;
            let h2 = fx2.next_record(&mut rec2)?;
            if h1 != h2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "paired-end files have mismatched record counts",
                ));
            }
            if !h1 {
                break;
            }
            total_pairs += 1;
        }
    }

    let selected = reservoir_indices(total_pairs, k, &mut rng);
    if selected.is_empty() {
        w1.finish()?;
        w2.finish()?;
        return Ok(());
    }

    // Pass 2: emit selected pair indices strictly in lockstep.
    let mut fx1 = FastxReader::new(AutoReader::open(r1_path)?);
    let mut fx2 = FastxReader::new(AutoReader::open(r2_path)?);
    let mut idx = 0usize;
    let mut sel_pos = 0usize;
    while sel_pos < selected.len() {
        let h1 = fx1.next_record(&mut rec1)?;
        let h2 = fx2.next_record(&mut rec2)?;
        if !h1 || !h2 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unexpected EOF during pass 2 of paired-end sampling",
            ));
        }
        if idx == selected[sel_pos] {
            write_record(&mut w1, &rec1, args.line_width)?;
            write_record(&mut w2, &rec2, args.line_width)?;
            sel_pos += 1;
        }
        idx += 1;
    }

    w1.finish()?;
    w2.finish()?;
    Ok(())
}
