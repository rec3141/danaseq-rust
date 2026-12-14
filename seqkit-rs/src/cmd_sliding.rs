//! Fixed-window sequence tiling (`sliding`).

use std::io::{self, Write};

use crate::fastx::{write_wrapped, FastxReader, Record};
use crate::io_util::{AutoReader, AutoWriter};

#[derive(Clone, Debug)]
pub struct SlidingArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub window: usize,
    pub step: usize,
    pub greedy: bool,
    pub circular: bool,
    pub line_width: usize,
}

impl Default for SlidingArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            window: 0,
            step: 0,
            greedy: false,
            circular: false,
            line_width: 60,
        }
    }
}

pub fn run_sliding(args: &SlidingArgs) -> io::Result<()> {
    if args.window == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "sliding requires -W/--window >= 1",
        ));
    }
    let step = if args.step == 0 { args.window } else { args.step };
    let win = args.window;

    let inputs: Vec<String> = if args.files.is_empty() {
        vec!["-".to_string()]
    } else {
        args.files.clone()
    };

    let mut out = AutoWriter::create(&args.out_file)?;
    let mut rec = Record::default();
    let mut circ_seq: Vec<u8> = Vec::new();
    let mut circ_qual: Vec<u8> = Vec::new();

    for path in &inputs {
        let mut fx = FastxReader::new(AutoReader::open(path)?);
        while fx.next_record(&mut rec)? {
            let len = rec.seq.len();
            if len == 0 {
                continue;
            }
            let id = rec.id();

            if args.circular {
                let mut start = 0usize;
                while start < len {
                    circ_seq.clear();
                    circ_qual.clear();
                    for offset in 0..win {
                        let idx = (start + offset) % len;
                        circ_seq.push(rec.seq[idx]);
                        if rec.is_fastq && idx < rec.qual.len() {
                            circ_qual.push(rec.qual[idx]);
                        }
                    }
                    let start_1 = start + 1;
                    let end_1 = ((start + win - 1) % len) + 1;
                    write_slide_record(
                        &mut out,
                        id,
                        start_1,
                        end_1,
                        &circ_seq,
                        &circ_qual,
                        rec.is_fastq,
                        args.line_width,
                    )?;
                    start += step;
                }
            } else {
                let mut start = 0usize;
                while start < len {
                    let end = (start + win).min(len);
                    let sub_len = end - start;
                    if sub_len < win && !args.greedy {
                        break;
                    }
                    let sub_seq = &rec.seq[start..end];
                    let sub_qual = if rec.is_fastq && end <= rec.qual.len() {
                        &rec.qual[start..end]
                    } else {
                        &[]
                    };
                    write_slide_record(
                        &mut out,
                        id,
                        start + 1,
                        end,
                        sub_seq,
                        sub_qual,
                        rec.is_fastq,
                        args.line_width,
                    )?;
                    if end == len {
                        break;
                    }
                    start += step;
                }
            }
        }
    }

    out.finish()
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn write_slide_record<W: Write>(
    w: &mut W,
    id: &[u8],
    start_1: usize,
    end_1: usize,
    seq: &[u8],
    qual: &[u8],
    is_fastq: bool,
    wrap: usize,
) -> io::Result<()> {
    if is_fastq {
        w.write_all(b"@")?;
        w.write_all(id)?;
        write!(w, "_sliding:{start_1}-{end_1}\n")?;
        w.write_all(seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(qual)?;
        w.write_all(b"\n")
    } else {
        w.write_all(b">")?;
        w.write_all(id)?;
        write!(w, "_sliding:{start_1}-{end_1}\n")?;
        write_wrapped(w, seq, wrap)
    }
}
