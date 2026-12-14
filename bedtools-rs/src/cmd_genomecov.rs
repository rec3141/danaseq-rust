//! `bedtools-rs genomecov`: O(reads + len) difference-array genome coverage directly from BAM or BED.

use std::collections::BTreeMap;
use std::io::{self, Write};

use crate::bam::BamReader;
use crate::io_util::open_output;
use crate::record::{effective_span, stream_feature_file, ChromTable};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OutputMode {
    Histogram,
    BedGraph,
    BedGraphAll,
    PerBase1,
    PerBase0NonZero,
}

pub fn run(args: &[String], default_threads: usize) -> io::Result<()> {
    let mut ibam: Option<String> = None;
    let mut input: Option<String> = None;
    let mut genome: Option<String> = None;
    let mut mode = OutputMode::Histogram;
    let mut split = false;
    let mut ignore_d = false;
    let mut strand_filter: Option<u8> = None;
    let mut scale: Option<f64> = None;
    let mut max_depth: Option<u32> = None;
    let mut threads = default_threads;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-ibam" => {
                i += 1;
                ibam = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-ibam requires path"))?
                        .clone(),
                );
            }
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
            "-bg" => mode = OutputMode::BedGraph,
            "-bga" => mode = OutputMode::BedGraphAll,
            "-d" => mode = OutputMode::PerBase1,
            "-dz" => mode = OutputMode::PerBase0NonZero,
            "-split" => split = true,
            "-ignoreD" => ignore_d = true,
            "-strand" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-strand requires + or -"))?;
                strand_filter = match s.as_str() {
                    "+" => Some(b'+'),
                    "-" => Some(b'-'),
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("genomecov: -strand expects '+' or '-', got '{s}'"),
                        ))
                    }
                };
            }
            "-scale" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-scale requires float"))?;
                scale = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -scale '{s}'"))
                })?);
            }
            "-max" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-max requires int"))?;
                max_depth = Some(s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -max '{s}'"))
                })?);
            }
            "--threads" => {
                i += 1;
                let s = args.get(i).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "--threads requires int")
                })?;
                threads = s.parse().unwrap_or(1).max(1);
            }
            "-h" | "--help" => {
                print_help();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("genomecov: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let mut out = open_output(None)?;
    let mut genome_hist: BTreeMap<u32, u64> = BTreeMap::new();
    let mut total_genome_len = 0u64;

    if let Some(bam_path) = ibam {
        let mut bam = BamReader::open(&bam_path, threads)?;
        let refs = bam.refs.clone();
        let max_len = refs.iter().map(|r| r.len).max().unwrap_or(0) as usize;
        let mut diff: Vec<i32> = vec![0i32; max_len + 2];
        let mut blocks: Vec<(u64, u64)> = Vec::with_capacity(8);

        let mut cur_ref: Option<usize> = None;
        let mut next_to_emit = 0usize;

        while let Some(aln) = bam.next_alignment(split, !ignore_d, &mut blocks)? {
            if let Some(sf) = strand_filter {
                if aln.strand != sf {
                    continue;
                }
            }
            if cur_ref != Some(aln.ref_id) {
                if let Some(prev) = cur_ref {
                    if aln.ref_id < prev {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "genomecov: BAM input must be coordinate-sorted by reference",
                        ));
                    }
                    let clen = refs[prev].len as usize;
                    emit_chrom_coverage(
                        &mut out,
                        &refs[prev].name,
                        &diff[..clen],
                        clen as u64,
                        mode,
                        scale,
                        max_depth,
                        &mut genome_hist,
                    )?;
                    diff[..=clen].fill(0);
                    total_genome_len += refs[prev].len;
                    next_to_emit = prev + 1;
                }
                while next_to_emit < aln.ref_id {
                    emit_zero_chrom(
                        &mut out,
                        &refs[next_to_emit].name,
                        refs[next_to_emit].len,
                        mode,
                        scale,
                        &mut genome_hist,
                    )?;
                    total_genome_len += refs[next_to_emit].len;
                    next_to_emit += 1;
                }
                cur_ref = Some(aln.ref_id);
            }

            let clen = refs[aln.ref_id].len;
            for &(bs, be) in &blocks {
                let s = bs.min(clen) as usize;
                let e = be.min(clen) as usize;
                if s < e {
                    diff[s] += 1;
                    diff[e] -= 1;
                }
            }
        }

        if let Some(prev) = cur_ref {
            let clen = refs[prev].len as usize;
            emit_chrom_coverage(
                &mut out,
                &refs[prev].name,
                &diff[..clen],
                clen as u64,
                mode,
                scale,
                max_depth,
                &mut genome_hist,
            )?;
            total_genome_len += refs[prev].len;
            next_to_emit = prev + 1;
        }
        while next_to_emit < refs.len() {
            emit_zero_chrom(
                &mut out,
                &refs[next_to_emit].name,
                refs[next_to_emit].len,
                mode,
                scale,
                &mut genome_hist,
            )?;
            total_genome_len += refs[next_to_emit].len;
            next_to_emit += 1;
        }
    } else {
        let genome_path = genome.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "genomecov: -g <genome.fai> is required with -i",
            )
        })?;
        let in_path = input.unwrap_or_else(|| "-".to_owned());
        let mut chroms = ChromTable::new();
        let genome_order = chroms.load_genome_file(&genome_path)?;
        let mut per_chrom: Vec<Vec<(u64, u64)>> =
            (0..genome_order.len()).map(|_| Vec::new()).collect();

        stream_feature_file(&in_path, None, |_fmt, _line, chrom, start, end, strand| {
            if let Some(sf) = strand_filter {
                if strand != sf {
                    return Ok(());
                }
            }
            if let Some(cid) = chroms.get_id(chrom) {
                let idx = cid as usize;
                let (es, ee) = effective_span(start, end);
                if idx < per_chrom.len() && es < ee {
                    per_chrom[idx].push((es, ee));
                }
            }
            Ok(())
        })?;

        let max_len = genome_order.iter().map(|&(_, l)| l).max().unwrap_or(0) as usize;
        let mut diff: Vec<i32> = vec![0i32; max_len + 2];

        for &(cid, clen_u64) in &genome_order {
            let clen = clen_u64 as usize;
            let ivs = &per_chrom[cid as usize];
            total_genome_len += clen_u64;
            if ivs.is_empty() {
                emit_zero_chrom(
                    &mut out,
                    chroms.name(cid),
                    clen_u64,
                    mode,
                    scale,
                    &mut genome_hist,
                )?;
                continue;
            }
            for &(bs, be) in ivs {
                let s = bs.min(clen_u64) as usize;
                let e = be.min(clen_u64) as usize;
                if s < e {
                    diff[s] += 1;
                    diff[e] -= 1;
                }
            }
            emit_chrom_coverage(
                &mut out,
                chroms.name(cid),
                &diff[..clen],
                clen_u64,
                mode,
                scale,
                max_depth,
                &mut genome_hist,
            )?;
            diff[..=clen].fill(0);
        }
    }

    if mode == OutputMode::Histogram && total_genome_len > 0 {
        for (depth, count) in genome_hist {
            let frac = (count as f64) / (total_genome_len as f64);
            writeln!(
                out,
                "genome\t{depth}\t{count}\t{total_genome_len}\t{}",
                format_g6(frac)
            )?;
        }
    }

    out.flush()
}

fn emit_zero_chrom(
    out: &mut impl Write,
    chrom: &str,
    clen: u64,
    mode: OutputMode,
    scale: Option<f64>,
    genome_hist: &mut BTreeMap<u32, u64>,
) -> io::Result<()> {
    if clen == 0 {
        return Ok(());
    }
    match mode {
        OutputMode::BedGraph | OutputMode::PerBase0NonZero => Ok(()),
        OutputMode::BedGraphAll => {
            if scale.is_some() {
                writeln!(out, "{chrom}\t0\t{clen}\t0")
            } else {
                writeln!(out, "{chrom}\t0\t{clen}\t0")
            }
        }
        OutputMode::PerBase1 => {
            for pos in 1..=clen {
                writeln!(out, "{chrom}\t{pos}\t0")?;
            }
            Ok(())
        }
        OutputMode::Histogram => {
            *genome_hist.entry(0).or_insert(0) += clen;
            writeln!(out, "{chrom}\t0\t{clen}\t{clen}\t1")
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn emit_chrom_coverage(
    out: &mut impl Write,
    chrom: &str,
    diff: &[i32],
    clen: u64,
    mode: OutputMode,
    scale: Option<f64>,
    max_depth: Option<u32>,
    genome_hist: &mut BTreeMap<u32, u64>,
) -> io::Result<()> {
    let n = clen as usize;
    if n == 0 {
        return Ok(());
    }
    match mode {
        OutputMode::BedGraph | OutputMode::BedGraphAll => {
            let include_zero = mode == OutputMode::BedGraphAll;
            let mut cur_depth: i32 = diff[0];
            let mut run_start: usize = 0;
            for pos in 1..n {
                let d = diff[pos];
                if d != 0 {
                    if include_zero || cur_depth > 0 {
                        write_bg_row(out, chrom, run_start, pos, cur_depth.max(0) as u32, scale)?;
                    }
                    cur_depth += d;
                    run_start = pos;
                }
            }
            if include_zero || cur_depth > 0 {
                write_bg_row(out, chrom, run_start, n, cur_depth.max(0) as u32, scale)?;
            }
            Ok(())
        }
        OutputMode::PerBase1 => {
            let mut cur_depth: i32 = 0;
            for pos in 0..n {
                cur_depth += diff[pos];
                writeln!(out, "{chrom}\t{}\t{}", pos + 1, cur_depth.max(0))?;
            }
            Ok(())
        }
        OutputMode::PerBase0NonZero => {
            let mut cur_depth: i32 = 0;
            for pos in 0..n {
                cur_depth += diff[pos];
                if cur_depth > 0 {
                    writeln!(out, "{chrom}\t{pos}\t{cur_depth}")?;
                }
            }
            Ok(())
        }
        OutputMode::Histogram => {
            let mut cur_depth: i32 = 0;
            let mut chrom_hist: BTreeMap<u32, u64> = BTreeMap::new();
            let cap = max_depth.unwrap_or(u32::MAX);
            for &d in &diff[..n] {
                cur_depth += d;
                let bucket = (cur_depth.max(0) as u32).min(cap);
                *chrom_hist.entry(bucket).or_insert(0) += 1;
            }
            for (depth, count) in chrom_hist {
                *genome_hist.entry(depth).or_insert(0) += count;
                let frac = (count as f64) / (clen as f64);
                writeln!(out, "{chrom}\t{depth}\t{count}\t{clen}\t{}", format_g6(frac))?;
            }
            Ok(())
        }
    }
}

/// Formats a floating-point value using C `%.6g` (6 significant digits) matching `bedtools genomecov`.
pub fn format_g6(v: f64) -> String {
    if v.is_nan() {
        return "nan".to_owned();
    }
    if v.is_infinite() {
        return if v.is_sign_negative() { "-inf" } else { "inf" }.to_owned();
    }
    if v == 0.0 {
        return "0".to_owned();
    }
    let sign = if v.is_sign_negative() { "-" } else { "" };
    let abs = v.abs();
    let sci = format!("{abs:.5e}");
    let (mantissa_raw, exp_raw) = sci.split_once('e').unwrap();
    let exp: i32 = exp_raw.parse().unwrap();

    if (-4..6).contains(&exp) {
        let frac_digits = (5 - exp).max(0) as usize;
        let mut s = format!("{abs:.frac_digits$}");
        if s.contains('.') {
            while s.ends_with('0') {
                s.pop();
            }
            if s.ends_with('.') {
                s.pop();
            }
        }
        format!("{sign}{s}")
    } else {
        let mut mantissa = mantissa_raw.to_owned();
        if mantissa.contains('.') {
            while mantissa.ends_with('0') {
                mantissa.pop();
            }
            if mantissa.ends_with('.') {
                mantissa.pop();
            }
        }
        let exp_sign = if exp < 0 { '-' } else { '+' };
        let exp_abs = exp.unsigned_abs();
        format!("{sign}{mantissa}e{exp_sign}{exp_abs:02}")
    }
}

#[inline]
fn write_bg_row(
    out: &mut impl Write,
    chrom: &str,
    start: usize,
    end: usize,
    depth: u32,
    scale: Option<f64>,
) -> io::Result<()> {
    if let Some(sc) = scale {
        let v = (depth as f64) * sc;
        writeln!(
            out,
            "{chrom}\t{start}\t{end}\t{}",
            crate::cmd_merge::format_agg_num(v)
        )
    } else {
        writeln!(out, "{chrom}\t{start}\t{end}\t{depth}")
    }
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs genomecov [OPTIONS] (-ibam <bam> | -i <bed|gff> -g <genome.fai>)\n\
         Options:\n\
         \t-ibam <bam>    Input coordinate-sorted BAM file (pure-Rust BGZF/BAM)\n\
         \t-i <file>      Input BED/GFF/VCF file\n\
         \t-g <genome>    Genome/.fai file (required with -i)\n\
         \t-bg            Output non-zero bedGraph intervals\n\
         \t-bga           Output bedGraph including zero-coverage intervals\n\
         \t-d             Output 1-based per-base depth\n\
         \t-dz            Output 0-based non-zero per-base depth\n\
         \t-split         Split BAM alignments on CIGAR N and D operations\n\
         \t-ignoreD       Ignore CIGAR D operations in BAM alignments\n\
         \t-strand <+|->  Compute coverage for a single strand\n\
         \t-scale <float> Scale bedGraph depth values\n\
         \t-max <int>     Cap depth bucket in histogram mode\n\
         \t--threads <N>  Threads for parallel BGZF decompression"
    );
}
