//! Streaming sequence transformation and filtering (`seq`).

use std::io::{self, Write};

use crate::fastx::{write_record, write_wrapped, FastxReader, Record};
use crate::io_util::{validate_no_path_collisions, AutoReader, AutoWriter};
use crate::seq_ops::{
    build_byte_table, complement_in_place, dna2rna_in_place, remove_gaps, rna2dna_in_place,
    to_lower_in_place, to_upper_in_place,
};

#[derive(Clone, Debug)]
pub struct SeqArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub min_len: Option<usize>,
    pub max_len: Option<usize>,
    pub min_qual: Option<f64>,
    pub max_qual: Option<f64>,
    pub phred_offset: u8,
    pub reverse: bool,
    pub complement: bool,
    pub upper_case: bool,
    pub lower_case: bool,
    pub rna2dna: bool,
    pub dna2rna: bool,
    pub remove_gaps: bool,
    pub gap_letters: Vec<u8>,
    pub name_only: bool,
    pub only_id: bool,
    pub seq_only: bool,
    pub qual_only: bool,
    pub line_width: usize,
}

impl Default for SeqArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            min_len: None,
            max_len: None,
            min_qual: None,
            max_qual: None,
            phred_offset: 33,
            reverse: false,
            complement: false,
            upper_case: false,
            lower_case: false,
            rna2dna: false,
            dna2rna: false,
            remove_gaps: false,
            gap_letters: b"- \t.".to_vec(),
            name_only: false,
            only_id: false,
            seq_only: false,
            qual_only: false,
            line_width: 60,
        }
    }
}

pub fn run_seq(args: &SeqArgs) -> io::Result<()> {
    let inputs: Vec<String> = if args.files.is_empty() {
        vec!["-".to_string()]
    } else {
        args.files.clone()
    };

    validate_no_path_collisions(&inputs, &[&args.out_file])?;
    let gap_table = build_byte_table(&args.gap_letters);
    let mut out = AutoWriter::create(&args.out_file)?;
    let mut rec = Record::default();

    for path in &inputs {
        let reader = AutoReader::open(path)?;
        let mut fx = FastxReader::new(reader);
        while fx.next_record(&mut rec)? {
            if args.remove_gaps {
                remove_gaps(&mut rec.seq, &mut rec.qual, &gap_table);
            }

            let len = rec.seq.len();
            if let Some(m) = args.min_len {
                if len < m {
                    continue;
                }
            }
            if let Some(m) = args.max_len {
                if len > m {
                    continue;
                }
            }
            if args.min_qual.is_some() || args.max_qual.is_some() {
                let mean_q = if rec.is_fastq && !rec.qual.is_empty() {
                    let sum: u64 = rec
                        .qual
                        .iter()
                        .map(|&q| q.saturating_sub(args.phred_offset) as u64)
                        .sum();
                    sum as f64 / rec.qual.len() as f64
                } else {
                    0.0
                };
                if let Some(mq) = args.min_qual {
                    if mean_q < mq {
                        continue;
                    }
                }
                if let Some(mq) = args.max_qual {
                    if mean_q > mq {
                        continue;
                    }
                }
            }

            if args.name_only {
                if args.only_id {
                    out.write_all(rec.id())?;
                } else {
                    out.write_all(&rec.header)?;
                }
                out.write_all(b"\n")?;
                continue;
            }

            if args.qual_only {
                if args.reverse {
                    rec.qual.reverse();
                }
                out.write_all(&rec.qual)?;
                out.write_all(b"\n")?;
                continue;
            }

            if args.rna2dna {
                rna2dna_in_place(&mut rec.seq);
            }
            if args.dna2rna {
                dna2rna_in_place(&mut rec.seq);
            }
            if args.reverse {
                rec.seq.reverse();
                if rec.is_fastq {
                    rec.qual.reverse();
                }
            }
            if args.complement {
                complement_in_place(&mut rec.seq);
            }
            if args.upper_case {
                to_upper_in_place(&mut rec.seq);
            } else if args.lower_case {
                to_lower_in_place(&mut rec.seq);
            }

            if args.seq_only {
                write_wrapped(&mut out, &rec.seq, args.line_width)?;
            } else {
                write_record(&mut out, &rec, args.line_width)?;
            }
        }
    }

    out.finish()
}
