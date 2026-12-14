//! `bedtools-rs slop` & `bedtools-rs flank`: clamped interval expansion and promoter extraction.

use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{effective_span, stream_feature_events, write_with_coords, ChromTable, StreamEvent};

pub fn run_slop(args: &[String]) -> io::Result<()> {
    run_common(args, false)
}

pub fn run_flank(args: &[String]) -> io::Result<()> {
    run_common(args, true)
}

fn run_common(args: &[String], is_flank: bool) -> io::Result<()> {
    let cmd_name = if is_flank { "flank" } else { "slop" };
    let mut input: Option<String> = None;
    let mut genome: Option<String> = None;
    let mut both: Option<f64> = None;
    let mut left: Option<f64> = None;
    let mut right: Option<f64> = None;
    let mut strand_aware = false;
    let mut pct = false;
    let mut header = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" => {
                i += 1;
                input = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-i requires path"))?
                        .clone(),
                );
            }
            "-g" => {
                i += 1;
                genome = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-g requires path"))?
                        .clone(),
                );
            }
            "-b" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-b requires number"))?;
                both = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -b '{s}'"))
                })?);
            }
            "-l" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-l requires number"))?;
                left = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -l '{s}'"))
                })?);
            }
            "-r" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-r requires number"))?;
                right = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -r '{s}'"))
                })?);
            }
            "-s" => strand_aware = true,
            "-pct" => pct = true,
            "-header" => header = true,
            "-h" | "--help" => {
                print_help(cmd_name);
                return Ok(());
            }
            "--threads" => {
                i += 1;
            }
            s if !s.starts_with('-') && input.is_none() => {
                input = Some(s.to_owned());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("{cmd_name}: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let genome_path = genome.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{cmd_name}: -g <genome.fai> is required"),
        )
    })?;
    let (raw_l, raw_r) = if let Some(b) = both {
        (b, b)
    } else if left.is_some() || right.is_some() {
        (left.unwrap_or(0.0), right.unwrap_or(0.0))
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{cmd_name}: specify -b <n> or -l <left> -r <right>"),
        ));
    };

    let in_path = input.unwrap_or_else(|| "-".to_owned());
    let mut chroms = ChromTable::new();
    chroms.load_genome_file(&genome_path)?;

    let mut w = open_output(None)?;
    stream_feature_events(&in_path, header, |ev| match ev {
        StreamEvent::Header(h) => {
            w.write_all(h)?;
            w.write_all(b"\n")
        }
        StreamEvent::Record {
            fmt,
            line,
            chrom,
            start,
            end,
            strand,
        } => emit_slop_or_flank(
            &mut w,
            &chroms,
            fmt,
            line,
            chrom,
            start,
            end,
            strand,
            raw_l,
            raw_r,
            strand_aware,
            pct,
            is_flank,
        ),
    })?;
    w.flush()
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn emit_slop_or_flank(
    w: &mut impl Write,
    chroms: &ChromTable,
    fmt: crate::record::Format,
    line: &[u8],
    chrom: &str,
    start: u64,
    end: u64,
    strand: u8,
    raw_l: f64,
    raw_r: f64,
    strand_aware: bool,
    pct: bool,
    is_flank: bool,
) -> io::Result<()> {
    let Some(cid) = chroms.get_id(chrom) else {
        return Ok(());
    };
    let Some(chrom_len) = chroms.lengths[cid as usize] else {
        return Ok(());
    };
    let (l_val, r_val) = if strand_aware && strand == b'-' {
        (raw_r, raw_l)
    } else {
        (raw_l, raw_r)
    };
    let (base_start, base_end) = if is_flank {
        effective_span(start, end)
    } else {
        (start, end)
    };
    let feat_len = base_end.saturating_sub(base_start) as f64;
    let dl = if pct {
        (feat_len * l_val) as i64
    } else {
        l_val as i64
    };
    let dr = if pct {
        (feat_len * r_val) as i64
    } else {
        r_val as i64
    };

    if !is_flank {
        let ns = ((base_start as i64) - dl).clamp(0, chrom_len as i64) as u64;
        let ne = ((base_end as i64) + dr).clamp(0, chrom_len as i64) as u64;
        if ns <= ne {
            write_with_coords(w, line, fmt, ns, ne)?;
            w.write_all(b"\n")?;
        }
    } else {
        if dl > 0 {
            let fs = base_start.saturating_sub(dl as u64);
            let fe = base_start.min(chrom_len);
            if fs < fe {
                write_with_coords(w, line, fmt, fs, fe)?;
                w.write_all(b"\n")?;
            }
        }
        if dr > 0 {
            let fs = base_end.min(chrom_len);
            let fe = base_end.saturating_add(dr as u64).min(chrom_len);
            if fs < fe {
                write_with_coords(w, line, fmt, fs, fe)?;
                w.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

fn print_help(cmd_name: &str) {
    eprintln!(
        "Usage: bedtools-rs {cmd_name} [OPTIONS] -i <bed|gff|vcf> -g <genome.fai>\n\
         Options:\n\
         \t-i <file>   Input BED/GFF/VCF file (default: stdin)\n\
         \t-g <file>   Genome/.fai file defining chromosome lengths\n\
         \t-b <num>    Extend/flank both sides by <num> bp (or fraction with -pct)\n\
         \t-l <num>    Left (upstream with -s) size\n\
         \t-r <num>    Right (downstream with -s) size\n\
         \t-s          Strand-aware (swap -l and -r on '-' strand)\n\
         \t-pct        Interpret -b/-l/-r as fraction of feature length\n\
         \t-header     Preserve header lines"
    );
}
