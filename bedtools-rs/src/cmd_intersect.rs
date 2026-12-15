//! `bedtools-rs intersect`: fast per-chrom interval-index & sweep-line intersection.

use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{
    effective_span, intervals_overlap, load_feature_table, overlap_fraction_passes, strand_matches,
    stream_feature_events, write_null_record, write_with_coords, ChromTable, IndexedInterval,
    IntervalIndex, StreamEvent,
};

pub fn run(args: &[String]) -> io::Result<()> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut write_a = false;
    let mut write_b = false;
    let mut write_ov = false;
    let mut write_all_ov = false;
    let mut left_outer = false;
    let mut no_overlap = false;
    let mut unique_a = false;
    let mut count_ov = false;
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
            "-a" | "-abam" => {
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
            "-wa" => write_a = true,
            "-wb" => write_b = true,
            "-wo" => write_ov = true,
            "-wao" => write_all_ov = true,
            "-loj" => left_outer = true,
            "-v" => no_overlap = true,
            "-u" => unique_a = true,
            "-c" => count_ov = true,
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
                    format!("intersect: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let a_file = a_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "intersect: -a <file> is required")
    })?;
    let b_file = b_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "intersect: -b <file> is required")
    })?;

    let mut chroms = ChromTable::new();
    let b_table = load_feature_table(&b_file, &mut chroms, false)?;
    let b_index = IntervalIndex::build(&b_table, chroms.len());

    let mut out = open_output(None)?;
    let mut hits: Vec<(IndexedInterval, u64)> = Vec::with_capacity(16);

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
        hits.clear();

        if let Some(cid) = chroms.get_id(chrom) {
            b_index.query(cid, a_s, a_e, |b_ent| {
                if !strand_matches(a_strand, b_ent.strand, same_strand, opp_strand) {
                    return;
                }
                let b_rec = &b_table.records[b_ent.rec_idx as usize];
                let (ov, ov_len) = intervals_overlap(a_s, a_e, b_rec.start, b_rec.end);
                if !ov {
                    return;
                }
                if !overlap_fraction_passes(
                    a_s,
                    a_e,
                    b_rec.start,
                    b_rec.end,
                    min_f_a,
                    min_f_b,
                    reciprocal,
                    either,
                ) {
                    return;
                }
                hits.push((b_ent, ov_len));
            });
        }

        if no_overlap {
            if hits.is_empty() {
                out.write_all(a_line)?;
                out.write_all(b"\n")?;
            }
            return Ok(());
        }
        if count_ov {
            out.write_all(a_line)?;
            writeln!(out, "\t{}", hits.len())?;
            return Ok(());
        }
        if unique_a {
            if !hits.is_empty() {
                out.write_all(a_line)?;
                out.write_all(b"\n")?;
            }
            return Ok(());
        }
        if write_all_ov {
            if hits.is_empty() {
                out.write_all(a_line)?;
                out.write_all(b"\t")?;
                write_null_record(&mut out, b_table.format, b_table.num_cols)?;
                out.write_all(b"\t0\n")?;
            } else {
                for &(b_ent, ov_len) in &hits {
                    let b_line = b_table.line_bytes(&b_table.records[b_ent.rec_idx as usize]);
                    out.write_all(a_line)?;
                    out.write_all(b"\t")?;
                    out.write_all(b_line)?;
                    writeln!(out, "\t{ov_len}")?;
                }
            }
            return Ok(());
        }
        if left_outer {
            if hits.is_empty() {
                out.write_all(a_line)?;
                out.write_all(b"\t")?;
                write_null_record(&mut out, b_table.format, b_table.num_cols)?;
                out.write_all(b"\n")?;
            } else {
                for &(b_ent, _) in &hits {
                    let b_line = b_table.line_bytes(&b_table.records[b_ent.rec_idx as usize]);
                    out.write_all(a_line)?;
                    out.write_all(b"\t")?;
                    out.write_all(b_line)?;
                    out.write_all(b"\n")?;
                }
            }
            return Ok(());
        }
        if write_ov {
            for &(b_ent, ov_len) in &hits {
                let b_line = b_table.line_bytes(&b_table.records[b_ent.rec_idx as usize]);
                out.write_all(a_line)?;
                out.write_all(b"\t")?;
                out.write_all(b_line)?;
                writeln!(out, "\t{ov_len}")?;
            }
            return Ok(());
        }

        for &(b_ent, _) in &hits {
            if write_a {
                out.write_all(a_line)?;
            } else if a_s == a_e {
                write_with_coords(&mut out, a_line, a_fmt, a_s, a_e)?;
            } else {
                let (ea_s, ea_e) = effective_span(a_s, a_e);
                let ov_s = ea_s.max(b_ent.start);
                let ov_e = ea_e.min(b_ent.end);
                write_with_coords(&mut out, a_line, a_fmt, ov_s, ov_e)?;
            }
            if write_b {
                let b_line = b_table.line_bytes(&b_table.records[b_ent.rec_idx as usize]);
                out.write_all(b"\t")?;
                out.write_all(b_line)?;
            }
            out.write_all(b"\n")?;
        }
        Ok(())
    })?;

    out.flush()
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs intersect [OPTIONS] -a <bed|gff|vcf> -b <bed|gff|vcf>\n\
         Options:\n\
         \t-a <file>    Primary feature file A\n\
         \t-b <file>    Secondary feature file B\n\
         \t-wa          Write original A entry for each overlap\n\
         \t-wb          Write original B entry for each overlap\n\
         \t-wo          Write original A and B entries plus overlap bp\n\
         \t-wao         Like -wo, also report A entries with 0 overlap\n\
         \t-loj         Left outer join\n\
         \t-v           Only report A entries with no overlap in B\n\
         \t-u           Write original A once if any overlap exists\n\
         \t-c           Report number of overlapping B entries for each A\n\
         \t-f <float>   Minimum overlap fraction of A\n\
         \t-F <float>   Minimum overlap fraction of B\n\
         \t-r           Require reciprocal overlap fraction\n\
         \t-e           Require either -f or -F to be satisfied\n\
         \t-s / -S      Require same / opposite strand\n\
         \t-header      Preserve header lines from A"
    );
}
