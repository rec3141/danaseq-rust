//! `bedtools-rs merge`: linear sweep-line interval union and column aggregation.

use std::collections::HashSet;
use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{get_col, load_feature_table, stream_feature_events, ChromTable, FeatureTable, StreamEvent};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AggOp {
    Sum,
    Mean,
    Min,
    Max,
    Count,
    CountDistinct,
    Collapse,
    Distinct,
    First,
    Last,
    Median,
}

impl AggOp {
    fn parse(s: &str) -> io::Result<Self> {
        match s {
            "sum" => Ok(Self::Sum),
            "mean" => Ok(Self::Mean),
            "min" => Ok(Self::Min),
            "max" => Ok(Self::Max),
            "count" => Ok(Self::Count),
            "count_distinct" => Ok(Self::CountDistinct),
            "collapse" => Ok(Self::Collapse),
            "distinct" => Ok(Self::Distinct),
            "first" => Ok(Self::First),
            "last" => Ok(Self::Last),
            "median" => Ok(Self::Median),
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("merge: unsupported -o operation '{s}'"),
            )),
        }
    }
}

/// Formats a floating-point aggregate matching bedtools' 10-significant-digit `%g` output.
pub fn format_agg_num(v: f64) -> String {
    if !v.is_finite() {
        return "nan".to_owned();
    }
    if v == 0.0 {
        return "0".to_owned();
    }
    if v.fract() == 0.0 && v.abs() < 1e15 {
        return format!("{}", v as i64);
    }
    let abs = v.abs();
    let exp = abs.log10().floor() as i32;
    let prec = (9 - exp).clamp(0, 9) as usize;
    let mut s = format!("{v:.prec$}");
    if s.contains('.') {
        while s.ends_with('0') {
            s.pop();
        }
        if s.ends_with('.') {
            s.pop();
        }
    }
    s
}

struct ActiveCluster {
    chrom_id: u32,
    start: u64,
    end: u64,
    strand: u8,
    members: Vec<usize>,
}

pub fn run(args: &[String]) -> io::Result<()> {
    let mut input: Option<String> = None;
    let mut max_dist: i64 = 0;
    let mut strand_specific = false;
    let mut filter_strand: Option<u8> = None;
    let mut cols: Vec<usize> = Vec::new();
    let mut ops: Vec<AggOp> = Vec::new();
    let mut delim = ",".to_owned();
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
            "-d" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-d requires integer"))?;
                max_dist = s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -d '{s}'"))
                })?;
            }
            "-s" => strand_specific = true,
            "-S" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-S requires + or -"))?;
                match s.as_str() {
                    "+" => filter_strand = Some(b'+'),
                    "-" => filter_strand = Some(b'-'),
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("merge: -S expects '+' or '-', got '{s}'"),
                        ))
                    }
                }
            }
            "-c" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-c requires columns"))?;
                for part in s.split(',') {
                    let c: usize = part.trim().parse().map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidInput, format!("invalid column '{part}'"))
                    })?;
                    cols.push(c);
                }
            }
            "-o" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-o requires operations"))?;
                for part in s.split(',') {
                    ops.push(AggOp::parse(part.trim())?);
                }
            }
            "-delim" => {
                i += 1;
                delim = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-delim requires string"))?
                    .clone();
            }
            "-header" => header = true,
            "-h" | "--help" => {
                print_help();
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
                    format!("merge: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    if !cols.is_empty() && ops.is_empty() {
        ops = vec![AggOp::Sum; cols.len()];
    } else if cols.len() > 1 && ops.len() == 1 {
        ops = vec![ops[0]; cols.len()];
    } else if cols.len() == 1 && ops.len() > 1 {
        cols = vec![cols[0]; ops.len()];
    } else if cols.len() != ops.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "merge: number of -c columns must match number of -o operations",
        ));
    }

    let in_path = input.unwrap_or_else(|| "-".to_owned());

    // Lightweight path when no `-c/-o` column aggregation is requested: avoid storing raw lines.
    if cols.is_empty() {
        return run_lightweight_merge(
            &in_path,
            max_dist,
            strand_specific,
            filter_strand,
            header,
        );
    }

    let mut chroms = ChromTable::new();
    let table = load_feature_table(&in_path, &mut chroms, header)?;

    // Check whether input is already grouped by chromosome and sorted by start coordinate.
    let mut is_sorted = true;
    let mut seen_chrom = vec![false; chroms.len()];
    let mut prev_cid: Option<u32> = None;
    let mut prev_start = 0u64;
    for r in &table.records {
        if let Some(pc) = prev_cid {
            if r.chrom_id == pc {
                if r.start < prev_start {
                    is_sorted = false;
                    break;
                }
            } else {
                if seen_chrom[r.chrom_id as usize] {
                    is_sorted = false;
                    break;
                }
                seen_chrom[pc as usize] = true;
            }
        }
        prev_cid = Some(r.chrom_id);
        prev_start = r.start;
    }

    let mut order: Vec<usize> = Vec::with_capacity(table.records.len());
    for (idx, r) in table.records.iter().enumerate() {
        if let Some(fs) = filter_strand {
            if r.strand != fs {
                continue;
            }
        }
        order.push(idx);
    }

    if !is_sorted {
        // Sort lexicographically by chromosome name then (start, end) when input is unsorted.
        let mut c_ord: Vec<usize> = (0..chroms.len()).collect();
        c_ord.sort_by(|&a, &b| chroms.names[a].cmp(&chroms.names[b]));
        let mut c_rank = vec![0u32; chroms.len()];
        for (rk, cid) in c_ord.into_iter().enumerate() {
            c_rank[cid] = rk as u32;
        }
        order.sort_by(|&ia, &ib| {
            let a = &table.records[ia];
            let b = &table.records[ib];
            c_rank[a.chrom_id as usize]
                .cmp(&c_rank[b.chrom_id as usize])
                .then_with(|| a.start.cmp(&b.start))
                .then_with(|| a.end.cmp(&b.end))
        });
    }

    let mut out = open_output(None)?;
    if header {
        for h in &table.headers {
            out.write_all(h)?;
            out.write_all(b"\n")?;
        }
    }

    let need_members = !cols.is_empty();

    if !strand_specific {
        let mut cur: Option<ActiveCluster> = None;
        for idx in order {
            let r = &table.records[idx];
            let can_merge = if let Some(ref c) = cur {
                c.chrom_id == r.chrom_id && can_merge_intervals(c.end, r.start, max_dist)
            } else {
                false
            };
            if can_merge {
                let c = cur.as_mut().unwrap();
                if r.end > c.end {
                    c.end = r.end;
                }
                if need_members {
                    c.members.push(idx);
                }
            } else {
                if let Some(c) = cur.take() {
                    emit_cluster(&mut out, &chroms, &table, &c, &cols, &ops, &delim)?;
                }
                let mut members = Vec::new();
                if need_members {
                    members.push(idx);
                }
                cur = Some(ActiveCluster {
                    chrom_id: r.chrom_id,
                    start: r.start,
                    end: r.end,
                    strand: r.strand,
                    members,
                });
            }
        }
        if let Some(c) = cur {
            emit_cluster(&mut out, &chroms, &table, &c, &cols, &ops, &delim)?;
        }
    } else {
        // Track active strand clusters per chromosome and buffer closed clusters in `pending`
        // until no active cluster has an earlier or equal start, guaranteeing strict
        // (start, end, strand) output order per chromosome.
        let mut active: Vec<ActiveCluster> = Vec::new();
        let mut pending: Vec<ActiveCluster> = Vec::new();
        let mut cur_chrom: Option<u32> = None;

        for idx in order {
            let r = &table.records[idx];
            if cur_chrom != Some(r.chrom_id) {
                pending.append(&mut active);
                pending.sort_by_key(|c| (c.start, c.end, c.strand));
                for c in pending.drain(..) {
                    emit_cluster(&mut out, &chroms, &table, &c, &cols, &ops, &delim)?;
                }
                cur_chrom = Some(r.chrom_id);
            }

            // Move closed clusters into `pending` instead of emitting immediately.
            let mut kept: Vec<ActiveCluster> = Vec::with_capacity(active.len());
            for c in active.drain(..) {
                if !can_merge_intervals(c.end, r.start, max_dist) {
                    pending.push(c);
                } else {
                    kept.push(c);
                }
            }
            active = kept;

            if let Some(c) = active.iter_mut().find(|c| c.strand == r.strand) {
                if r.end > c.end {
                    c.end = r.end;
                }
                if need_members {
                    c.members.push(idx);
                }
            } else {
                let mut members = Vec::new();
                if need_members {
                    members.push(idx);
                }
                active.push(ActiveCluster {
                    chrom_id: r.chrom_id,
                    start: r.start,
                    end: r.end,
                    strand: r.strand,
                    members,
                });
            }

            if !pending.is_empty() {
                let min_active_start = active.iter().map(|a| a.start).min().unwrap_or(u64::MAX);
                let mut ready: Vec<ActiveCluster> = Vec::new();
                let mut hold: Vec<ActiveCluster> = Vec::new();
                for c in pending.drain(..) {
                    if c.start < min_active_start {
                        ready.push(c);
                    } else {
                        hold.push(c);
                    }
                }
                pending = hold;
                if !ready.is_empty() {
                    ready.sort_by_key(|c| (c.start, c.end, c.strand));
                    for c in ready {
                        emit_cluster(&mut out, &chroms, &table, &c, &cols, &ops, &delim)?;
                    }
                }
            }
        }
        pending.append(&mut active);
        pending.sort_by_key(|c| (c.start, c.end, c.strand));
        for c in pending {
            emit_cluster(&mut out, &chroms, &table, &c, &cols, &ops, &delim)?;
        }
    }

    out.flush()
}

#[inline]
fn can_merge_intervals(cur_end: u64, next_start: u64, max_dist: i64) -> bool {
    // Merge iff next_start <= cur_end + max_dist using signed arithmetic to handle negative -d.
    (next_start as i128) <= (cur_end as i128) + (max_dist as i128)
}

fn run_lightweight_merge(
    in_path: &str,
    max_dist: i64,
    strand_specific: bool,
    filter_strand: Option<u8>,
    header: bool,
) -> io::Result<()> {
    let mut chroms = ChromTable::new();
    let mut recs: Vec<(u32, u64, u64, u8)> = Vec::with_capacity(16384);
    let mut out = open_output(None)?;

    let mut is_sorted = true;
    let mut seen_chrom: Vec<bool> = Vec::new();
    let mut prev_cid: Option<u32> = None;
    let mut prev_start = 0u64;

    stream_feature_events(in_path, header, |ev| match ev {
        StreamEvent::Header(h) => {
            out.write_all(h)?;
            out.write_all(b"\n")
        }
        StreamEvent::Record {
            chrom,
            start,
            end,
            strand,
            ..
        } => {
            if let Some(fs) = filter_strand {
                if strand != fs {
                    return Ok(());
                }
            }
            let cid = chroms.intern(chrom);
            if seen_chrom.len() <= cid as usize {
                seen_chrom.resize(cid as usize + 1, false);
            }
            if is_sorted {
                if let Some(pc) = prev_cid {
                    if cid == pc {
                        if start < prev_start {
                            is_sorted = false;
                        }
                    } else {
                        if seen_chrom[cid as usize] {
                            is_sorted = false;
                        }
                        seen_chrom[pc as usize] = true;
                    }
                }
                prev_cid = Some(cid);
                prev_start = start;
            }
            recs.push((cid, start, end, strand));
            Ok(())
        }
    })?;

    if !is_sorted {
        let mut c_ord: Vec<usize> = (0..chroms.len()).collect();
        c_ord.sort_by(|&a, &b| chroms.names[a].cmp(&chroms.names[b]));
        let mut c_rank = vec![0u32; chroms.len()];
        for (rk, cid) in c_ord.into_iter().enumerate() {
            c_rank[cid] = rk as u32;
        }
        recs.sort_unstable_by(|a, b| {
            c_rank[a.0 as usize]
                .cmp(&c_rank[b.0 as usize])
                .then_with(|| a.1.cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });
    }

    if !strand_specific {
        let mut cur: Option<(u32, u64, u64)> = None;
        for (cid, s, e, _) in recs {
            if let Some((cc, cs, ce)) = cur {
                if cc == cid && can_merge_intervals(ce, s, max_dist) {
                    cur = Some((cc, cs, ce.max(e)));
                } else {
                    writeln!(out, "{}\t{cs}\t{ce}", chroms.name(cc))?;
                    cur = Some((cid, s, e));
                }
            } else {
                cur = Some((cid, s, e));
            }
        }
        if let Some((cc, cs, ce)) = cur {
            writeln!(out, "{}\t{cs}\t{ce}", chroms.name(cc))?;
        }
    } else {
        let mut active: Vec<(u32, u64, u64, u8)> = Vec::new();
        let mut pending: Vec<(u32, u64, u64, u8)> = Vec::new();
        let mut cur_chrom: Option<u32> = None;
        for (cid, s, e, strand) in recs {
            if cur_chrom != Some(cid) {
                pending.append(&mut active);
                pending.sort_by_key(|c| (c.1, c.2, c.3));
                for (cc, cs, ce, _) in pending.drain(..) {
                    writeln!(out, "{}\t{cs}\t{ce}", chroms.name(cc))?;
                }
                cur_chrom = Some(cid);
            }
            let mut kept = Vec::with_capacity(active.len());
            for c in active.drain(..) {
                if !can_merge_intervals(c.2, s, max_dist) {
                    pending.push(c);
                } else {
                    kept.push(c);
                }
            }
            active = kept;
            if let Some(c) = active.iter_mut().find(|c| c.3 == strand) {
                if e > c.2 {
                    c.2 = e;
                }
            } else {
                active.push((cid, s, e, strand));
            }
            if !pending.is_empty() {
                let min_active_start = active.iter().map(|a| a.1).min().unwrap_or(u64::MAX);
                let mut ready = Vec::new();
                let mut hold = Vec::new();
                for c in pending.drain(..) {
                    if c.1 < min_active_start {
                        ready.push(c);
                    } else {
                        hold.push(c);
                    }
                }
                pending = hold;
                if !ready.is_empty() {
                    ready.sort_by_key(|c| (c.1, c.2, c.3));
                    for (cc, cs, ce, _) in ready {
                        writeln!(out, "{}\t{cs}\t{ce}", chroms.name(cc))?;
                    }
                }
            }
        }
        pending.append(&mut active);
        pending.sort_by_key(|c| (c.1, c.2, c.3));
        for (cc, cs, ce, _) in pending {
            writeln!(out, "{}\t{cs}\t{ce}", chroms.name(cc))?;
        }
    }

    out.flush()
}

fn emit_cluster(
    out: &mut impl Write,
    chroms: &ChromTable,
    table: &FeatureTable,
    cluster: &ActiveCluster,
    cols: &[usize],
    ops: &[AggOp],
    delim: &str,
) -> io::Result<()> {
    write!(
        out,
        "{}\t{}\t{}",
        chroms.name(cluster.chrom_id),
        cluster.start,
        cluster.end
    )?;
    for (&col, &op) in cols.iter().zip(ops.iter()) {
        out.write_all(b"\t")?;
        write_agg(out, table, &cluster.members, col, op, delim)?;
    }
    out.write_all(b"\n")
}

fn write_agg(
    out: &mut impl Write,
    table: &FeatureTable,
    members: &[usize],
    col: usize,
    op: AggOp,
    delim: &str,
) -> io::Result<()> {
    match op {
        AggOp::Count => write!(out, "{}", members.len()),
        AggOp::First => {
            if let Some(&first) = members.first() {
                if let Some(val) = get_col(table.line_bytes(&table.records[first]), col) {
                    return out.write_all(val);
                }
            }
            out.write_all(b".")
        }
        AggOp::Last => {
            if let Some(&last) = members.last() {
                if let Some(val) = get_col(table.line_bytes(&table.records[last]), col) {
                    return out.write_all(val);
                }
            }
            out.write_all(b".")
        }
        AggOp::Collapse => {
            for (i, &idx) in members.iter().enumerate() {
                if i > 0 {
                    out.write_all(delim.as_bytes())?;
                }
                let val = get_col(table.line_bytes(&table.records[idx]), col).unwrap_or(b".");
                out.write_all(val)?;
            }
            Ok(())
        }
        AggOp::Distinct => {
            let mut vals: Vec<&[u8]> = Vec::with_capacity(members.len());
            for &idx in members {
                let val = get_col(table.line_bytes(&table.records[idx]), col).unwrap_or(b".");
                vals.push(val);
            }
            vals.sort_unstable();
            vals.dedup();
            for (i, val) in vals.iter().enumerate() {
                if i > 0 {
                    out.write_all(delim.as_bytes())?;
                }
                out.write_all(val)?;
            }
            Ok(())
        }
        AggOp::CountDistinct => {
            let mut set: HashSet<&[u8]> = HashSet::with_capacity(members.len());
            for &idx in members {
                let val = get_col(table.line_bytes(&table.records[idx]), col).unwrap_or(b".");
                set.insert(val);
            }
            write!(out, "{}", set.len())
        }
        AggOp::Sum | AggOp::Mean | AggOp::Min | AggOp::Max | AggOp::Median => {
            let mut nums: Vec<f64> = Vec::with_capacity(members.len());
            for &idx in members {
                if let Some(val) = get_col(table.line_bytes(&table.records[idx]), col) {
                    if let Ok(s) = std::str::from_utf8(val) {
                        if let Ok(v) = s.trim().parse::<f64>() {
                            nums.push(v);
                        }
                    }
                }
            }
            if nums.is_empty() {
                return out.write_all(b".");
            }
            let res = match op {
                AggOp::Sum => nums.iter().sum::<f64>(),
                AggOp::Mean => nums.iter().sum::<f64>() / (nums.len() as f64),
                AggOp::Min => nums.iter().copied().fold(f64::INFINITY, f64::min),
                AggOp::Max => nums.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                AggOp::Median => {
                    nums.sort_by(|a, b| a.total_cmp(b));
                    let m = nums.len();
                    if m % 2 == 1 {
                        nums[m / 2]
                    } else {
                        0.5 * (nums[m / 2 - 1] + nums[m / 2])
                    }
                }
                _ => unreachable!(),
            };
            out.write_all(format_agg_num(res).as_bytes())
        }
    }
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs merge [OPTIONS] -i <bed|gff|vcf>\n\
         Options:\n\
         \t-i <file>     Input BED/GFF/VCF file (default: stdin)\n\
         \t-d <int>      Maximum distance between features to merge (default: 0)\n\
         \t-s            Force strandedness (merge only same-strand features)\n\
         \t-S <+|->      Merge only features on the specified strand\n\
         \t-c <cols>     Comma-separated 1-based column indices to aggregate\n\
         \t-o <ops>      Operations: sum,mean,min,max,count,count_distinct,collapse,distinct,first,last,median\n\
         \t-delim <str>  Delimiter for collapse/distinct (default: ',')\n\
         \t-header       Preserve header lines"
    );
}
