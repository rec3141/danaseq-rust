//! `bedtools-rs subtract`: exact interval set difference `A \ B`.

use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{
    intervals_overlap, load_feature_table, overlap_fraction_passes, strand_matches,
    stream_feature_events, write_with_coords, ChromTable, IntervalIndex, StreamEvent,
};

pub fn run(args: &[String]) -> io::Result<()> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut remove_entire = false;
    let mut remove_entire_sum = false;
    let mut min_f_a: Option<f64> = None;
    let mut min_f_b: Option<f64> = None;
    let mut reciprocal = false;
    let mut either = false;
    let mut same_strand = false;
    let mut opp_strand = false;
    let mut header = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-a" => {
                i += 1;
                a_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-a requires path"))?
                        .clone(),
                );
            }
            "-b" => {
                i += 1;
                b_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-b requires path"))?
                        .clone(),
                );
            }
            "-A" => remove_entire = true,
            "-N" => remove_entire_sum = true,
            "-f" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-f requires float"))?;
                min_f_a = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -f '{s}'"))
                })?);
            }
            "-F" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-F requires float"))?;
                min_f_b = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -F '{s}'"))
                })?);
            }
            "-r" => reciprocal = true,
            "-e" => either = true,
            "-s" => same_strand = true,
            "-S" => opp_strand = true,
            "-sorted" | "-nobuf" | "-nonamecheck" => {}
            "-g" => {
                i += 1;
            }
            "-header" => header = true,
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
                    format!("subtract: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let a_file = a_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "subtract: -a <file> is required")
    })?;
    let b_file = b_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "subtract: -b <file> is required")
    })?;

    let mut chroms = ChromTable::new();
    let b_table = load_feature_table(&b_file, &mut chroms, false)?;
    let b_index = IntervalIndex::build(&b_table, chroms.len());

    let mut out = open_output(None)?;
    let mut clipped: Vec<(u64, u64)> = Vec::with_capacity(16);

    stream_feature_events(&a_file, header, |ev| {
        let (a_fmt, a_line, chrom, a_s, a_e, a_strand) = match ev {
            StreamEvent::Header(h) => {
                out.write_all(h)?;
                out.write_all(b"\n")?;
                return Ok(());
            }
            StreamEvent::Record {
                fmt,
                line,
                chrom,
                start,
                end,
                strand,
            } => (fmt, line, chrom, start, end, strand),
        };
        clipped.clear();
        let a_len = a_e.saturating_sub(a_s);

        if let Some(cid) = chroms.get_id(chrom) {
            b_index.query(cid, a_s, a_e, |b_ent| {
                if !strand_matches(a_strand, b_ent.strand, same_strand, opp_strand) {
                    return;
                }
                let (ov, _ov_len) = intervals_overlap(a_s, a_e, b_ent.start, b_ent.end);
                if !ov {
                    return;
                }
                if !remove_entire_sum
                    && !overlap_fraction_passes(
                        a_s,
                        a_e,
                        b_ent.start,
                        b_ent.end,
                        min_f_a,
                        min_f_b,
                        reciprocal,
                        either,
                    )
                {
                    return;
                }
                clipped.push((a_s.max(b_ent.start), a_e.min(b_ent.end)));
            });
        }

        if clipped.is_empty() {
            out.write_all(a_line)?;
            out.write_all(b"\n")?;
            return Ok(());
        }
        if remove_entire {
            return Ok(());
        }

        // Merge overlapping clipped B intervals in place.
        clipped.sort_unstable_by_key(|&(s, e)| (s, e));
        let mut merged_end = clipped[0].1;
        let mut merged_start = clipped[0].0;
        let mut merged: Vec<(u64, u64)> = Vec::with_capacity(clipped.len());
        let mut covered_bp = 0u64;
        for &(s, e) in &clipped[1..] {
            if s <= merged_end {
                if e > merged_end {
                    merged_end = e;
                }
            } else {
                covered_bp += merged_end - merged_start;
                merged.push((merged_start, merged_end));
                merged_start = s;
                merged_end = e;
            }
        }
        covered_bp += merged_end - merged_start;
        merged.push((merged_start, merged_end));

        if remove_entire_sum {
            let req = min_f_a.unwrap_or(1e-9);
            if a_len > 0 && (covered_bp as f64) / (a_len as f64) >= req {
                return Ok(());
            }
            out.write_all(a_line)?;
            out.write_all(b"\n")?;
            return Ok(());
        }

        // Emit remaining uncovered sub-intervals of [a_s, a_e).
        let mut cursor = a_s;
        for (bs, be) in merged {
            if bs > cursor {
                write_with_coords(&mut out, a_line, a_fmt, cursor, bs)?;
                out.write_all(b"\n")?;
            }
            if be > cursor {
                cursor = be;
            }
        }
        if cursor < a_e {
            write_with_coords(&mut out, a_line, a_fmt, cursor, a_e)?;
            out.write_all(b"\n")?;
        }
        Ok(())
    })?;

    out.flush()
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs subtract [OPTIONS] -a <bed|gff|vcf> -b <bed|gff|vcf>\n\
         Options:\n\
         \t-a <file>    Primary feature file A\n\
         \t-b <file>    Subtracted feature file B\n\
         \t-A           Remove entire feature A if any overlap exists\n\
         \t-N           Remove entire A if combined overlap fraction >= -f\n\
         \t-f <float>   Minimum overlap fraction of A\n\
         \t-F <float>   Minimum overlap fraction of B\n\
         \t-r           Reciprocal overlap fraction\n\
         \t-s / -S      Require same / opposite strand\n\
         \t-header      Preserve header lines from A"
    );
}
