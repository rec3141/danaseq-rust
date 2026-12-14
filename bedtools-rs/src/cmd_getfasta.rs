//! `bedtools-rs getfasta`: indexed FASTA subsequence extractor with automatic `.fai` management.

use std::io::{self, Write};

use crate::fasta::IndexedFasta;
use crate::io_util::open_output;
use crate::record::{get_col, stream_feature_file, Format};

pub fn run(args: &[String]) -> io::Result<()> {
    let mut fi_path: Option<String> = None;
    let mut bed_path: Option<String> = None;
    let mut fo_path: Option<String> = None;
    let mut strand_rc = false;
    let mut use_name = false;
    let mut name_only = false;
    let mut tab_out = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-fi" => {
                i += 1;
                fi_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-fi requires path"))?
                        .clone(),
                );
            }
            "-bed" => {
                i += 1;
                bed_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-bed requires path"))?
                        .clone(),
                );
            }
            "-fo" => {
                i += 1;
                fo_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-fo requires path"))?
                        .clone(),
                );
            }
            "-s" => strand_rc = true,
            "-name" | "-name+" => use_name = true,
            "-nameOnly" => name_only = true,
            "-tab" => tab_out = true,
            "-fullHeader" | "-split" | "-rna" => {}
            "--threads" => {
                i += 1;
            }
            "-h" | "--help" => {
                print_help();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("getfasta: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let fasta_file = fi_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "getfasta: -fi <fasta> is required")
    })?;
    let bed_file = bed_path.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "getfasta: -bed <bed|gff|vcf> is required",
        )
    })?;

    let mut fasta = IndexedFasta::open(&fasta_file)?;
    let mut out = open_output(fo_path.as_deref())?;
    let mut seq_buf = Vec::with_capacity(4096);

    stream_feature_file(&bed_file, None, |fmt, line, chrom, start, end, strand| {
        let revcomp = strand_rc && strand == b'-';
        if !fasta.fetch(chrom, start, end, revcomp, &mut seq_buf)? {
            return Ok(());
        }

        if !tab_out {
            out.write_all(b">")?;
        }
        if name_only {
            let name = feature_name(line, fmt);
            out.write_all(name)?;
            if strand_rc {
                write!(out, "({})", strand as char)?;
            }
        } else if use_name {
            let name = feature_name(line, fmt);
            out.write_all(name)?;
            write!(out, "::{chrom}:{start}-{end}")?;
            if strand_rc {
                write!(out, "({})", strand as char)?;
            }
        } else {
            write!(out, "{chrom}:{start}-{end}")?;
            if strand_rc {
                write!(out, "({})", strand as char)?;
            }
        }

        if tab_out {
            out.write_all(b"\t")?;
        } else {
            out.write_all(b"\n")?;
        }
        out.write_all(&seq_buf)?;
        out.write_all(b"\n")?;
        Ok(())
    })?;

    out.flush()
}

#[inline]
fn feature_name(line: &[u8], fmt: Format) -> &[u8] {
    match fmt {
        Format::Bed => get_col(line, 4).unwrap_or(b"."),
        Format::Gff => get_col(line, 3).unwrap_or(b"."),
        Format::Vcf => get_col(line, 3).unwrap_or(b"."),
    }
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs getfasta [OPTIONS] -fi <fasta> -bed <bed|gff|vcf> [-fo <out.fa>]\n\
         Options:\n\
         \t-fi <fasta>   Input FASTA file (auto-builds/reuses .fai)\n\
         \t-bed <file>   Input BED/GFF/VCF intervals\n\
         \t-fo <file>    Output FASTA/tab file (default: stdout)\n\
         \t-s            Force strandedness (reverse-complement '-' features)\n\
         \t-name         Use feature name + coordinates as header\n\
         \t-nameOnly     Use only feature name as header\n\
         \t-tab          Write tab-separated header and sequence"
    );
}
