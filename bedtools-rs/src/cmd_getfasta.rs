//! `bedtools-rs getfasta`: indexed FASTA subsequence extractor with automatic `.fai` management.

use std::io::{self, Write};

use crate::fasta::{revcomp_in_place, IndexedFasta};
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
    let mut full_header = false;
    let mut split = false;
    let mut rna = false;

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
            "-fullHeader" => full_header = true,
            "-split" => split = true,
            "-rna" => rna = true,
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

    let mut fasta = IndexedFasta::open_with_options(&fasta_file, full_header)?;
    let mut out = open_output(fo_path.as_deref())?;
    let mut seq_buf = Vec::with_capacity(4096);
    let mut block_buf = Vec::with_capacity(1024);

    stream_feature_file(&bed_file, None, |fmt, line, chrom, start, end, strand| {
        let revcomp = strand_rc && strand == b'-';
        let fetched = if split && fmt == Format::Bed {
            if let Some(blocks) = parse_bed12_blocks(line, start)? {
                seq_buf.clear();
                let mut ok_any = false;
                for (bs, be) in blocks {
                    if fasta.fetch(chrom, bs, be, false, &mut block_buf)? {
                        seq_buf.extend_from_slice(&block_buf);
                        ok_any = true;
                    }
                }
                if ok_any && revcomp {
                    revcomp_in_place(&mut seq_buf, rna);
                }
                ok_any
            } else {
                let ok = fasta.fetch(chrom, start, end, false, &mut seq_buf)?;
                if ok && revcomp {
                    revcomp_in_place(&mut seq_buf, rna);
                }
                ok
            }
        } else {
            let ok = fasta.fetch(chrom, start, end, false, &mut seq_buf)?;
            if ok && revcomp {
                revcomp_in_place(&mut seq_buf, rna);
            }
            ok
        };
        if !fetched {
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

/// Parses BED12 exon blocks (columns 10, 11, 12) into absolute `[start, end)` genomic coordinates.
/// Returns `Ok(None)` for BED records with fewer than 12 columns.
fn parse_bed12_blocks(line: &[u8], chrom_start: u64) -> io::Result<Option<Vec<(u64, u64)>>> {
    let (Some(cnt_b), Some(sizes_b), Some(starts_b)) =
        (get_col(line, 10), get_col(line, 11), get_col(line, 12))
    else {
        return Ok(None);
    };
    let count: usize = std::str::from_utf8(cnt_b)
        .ok()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "getfasta -split: invalid BED12 blockCount")
        })?;
    let sizes_str = std::str::from_utf8(sizes_b).map_err(|_| {
        io::Error::new(io::ErrorKind::InvalidData, "getfasta -split: invalid UTF-8 in blockSizes")
    })?;
    let starts_str = std::str::from_utf8(starts_b).map_err(|_| {
        io::Error::new(io::ErrorKind::InvalidData, "getfasta -split: invalid UTF-8 in blockStarts")
    })?;
    let sizes: Vec<u64> = sizes_str
        .split(',')
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse::<u64>().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "getfasta -split: invalid blockSize")
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    let starts: Vec<u64> = starts_str
        .split(',')
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse::<u64>().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "getfasta -split: invalid blockStart")
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    if sizes.len() < count || starts.len() < count {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "getfasta -split: BED12 blockSizes/blockStarts shorter than blockCount",
        ));
    }
    let mut blocks = Vec::with_capacity(count);
    for idx in 0..count {
        let bs = chrom_start.saturating_add(starts[idx]);
        let be = bs.saturating_add(sizes[idx]);
        if bs < be {
            blocks.push((bs, be));
        }
    }
    Ok(Some(blocks))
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
