//! `bedtools-rs closest`: O((A + B) log B) nearest-neighbor genomic feature finder.

use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{
    effective_span, load_feature_table, stream_feature_events, write_null_record, ChromTable,
    FeatureTable, IndexedInterval, StreamEvent,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TieMode {
    All,
    First,
    Last,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DistMode {
    None,
    Unsigned,
    SignedRef,
    SignedA,
    SignedB,
}

/// Dual-sorted per-chrom bucket supporting O(log B + #ties) closest-feature queries.
struct StrandBucket {
    by_start: Vec<IndexedInterval>,
    prefix_max_end: Vec<u64>,
    by_end: Vec<IndexedInterval>,
}

impl StrandBucket {
    fn build(mut entries: Vec<IndexedInterval>) -> Self {
        entries.sort_unstable_by_key(|e| (e.start, e.end, e.rec_idx));
        let mut prefix_max_end = Vec::with_capacity(entries.len());
        let mut cur_max = 0u64;
        for e in &entries {
            if e.end > cur_max {
                cur_max = e.end;
            }
            prefix_max_end.push(cur_max);
        }
        let mut by_end = entries.clone();
        by_end.sort_unstable_by_key(|e| (e.end, e.start, e.rec_idx));
        Self {
            by_start: entries,
            prefix_max_end,
            by_end,
        }
    }

    fn is_empty(&self) -> bool {
        self.by_start.is_empty()
    }

    fn collect_overlaps(&self, ea_s: u64, ea_e: u64, out: &mut Vec<IndexedInterval>) {
        if self.by_start.is_empty() {
            return;
        }
        let hi = self.by_start.partition_point(|e| e.start < ea_e);
        if hi == 0 {
            return;
        }
        let lo = self.prefix_max_end[..hi].partition_point(|&m| m <= ea_s);
        for &e in &self.by_start[lo..hi] {
            if e.end > ea_s {
                out.push(e);
            }
        }
    }

    /// Finds the closest strictly-left interval(s) (`b.end <= a_s`, distance `a_s - b.end + 1`).
    fn closest_left(&self, a_s: u64, out: &mut Vec<IndexedInterval>) -> Option<u64> {
        let pos = self.by_end.partition_point(|e| e.end <= a_s);
        if pos == 0 {
            return None;
        }
        let best_end = self.by_end[pos - 1].end;
        let dist = a_s - best_end + 1;
        let mut k = pos;
        while k > 0 && self.by_end[k - 1].end == best_end {
            k -= 1;
        }
        out.extend_from_slice(&self.by_end[k..pos]);
        Some(dist)
    }

    /// Finds the closest strictly-right interval(s) (`b.start >= a_e`, distance `b.start - a_e + 1`).
    fn closest_right(&self, a_e: u64, out: &mut Vec<IndexedInterval>) -> Option<u64> {
        let pos = self.by_start.partition_point(|e| e.start < a_e);
        if pos >= self.by_start.len() {
            return None;
        }
        let best_start = self.by_start[pos].start;
        let dist = best_start - a_e + 1;
        let mut k = pos;
        while k < self.by_start.len() && self.by_start[k].start == best_start {
            out.push(self.by_start[k]);
            k += 1;
        }
        Some(dist)
    }
}

struct ChromClosestIndex {
    all: StrandBucket,
    plus: StrandBucket,
    minus: StrandBucket,
    dot: StrandBucket,
}

impl ChromClosestIndex {
    fn build(table: &FeatureTable, num_chroms: usize, build_all: bool, build_strands: bool) -> Vec<Self> {
        let mut all_b: Vec<Vec<IndexedInterval>> = if build_all {
            (0..num_chroms).map(|_| Vec::new()).collect()
        } else {
            Vec::new()
        };
        let mut plus_b: Vec<Vec<IndexedInterval>> = if build_strands {
            (0..num_chroms).map(|_| Vec::new()).collect()
        } else {
            Vec::new()
        };
        let mut minus_b: Vec<Vec<IndexedInterval>> = if build_strands {
            (0..num_chroms).map(|_| Vec::new()).collect()
        } else {
            Vec::new()
        };
        let mut dot_b: Vec<Vec<IndexedInterval>> = if build_strands {
            (0..num_chroms).map(|_| Vec::new()).collect()
        } else {
            Vec::new()
        };

        for (idx, r) in table.records.iter().enumerate() {
            let (es, ee) = effective_span(r.start, r.end);
            let ent = IndexedInterval {
                start: es,
                end: ee,
                strand: r.strand,
                rec_idx: idx as u32,
            };
            let c = r.chrom_id as usize;
            if build_all {
                all_b[c].push(ent);
            }
            if build_strands {
                match r.strand {
                    b'+' => plus_b[c].push(ent),
                    b'-' => minus_b[c].push(ent),
                    _ => dot_b[c].push(ent),
                }
            }
        }

        let mut res = Vec::with_capacity(num_chroms);
        for c in 0..num_chroms {
            res.push(ChromClosestIndex {
                all: if build_all {
                    StrandBucket::build(std::mem::take(&mut all_b[c]))
                } else {
                    StrandBucket::build(Vec::new())
                },
                plus: if build_strands {
                    StrandBucket::build(std::mem::take(&mut plus_b[c]))
                } else {
                    StrandBucket::build(Vec::new())
                },
                minus: if build_strands {
                    StrandBucket::build(std::mem::take(&mut minus_b[c]))
                } else {
                    StrandBucket::build(Vec::new())
                },
                dot: if build_strands {
                    StrandBucket::build(std::mem::take(&mut dot_b[c]))
                } else {
                    StrandBucket::build(Vec::new())
                },
            });
        }
        res
    }

    #[inline]
    fn bucket(&self, a_strand: u8, same_strand: bool, opp_strand: bool) -> Option<&StrandBucket> {
        if !same_strand && !opp_strand {
            Some(&self.all)
        } else if same_strand {
            match a_strand {
                b'+' => Some(&self.plus),
                b'-' => Some(&self.minus),
                _ => Some(&self.dot),
            }
        } else {
            match a_strand {
                b'+' => Some(&self.minus),
                b'-' => Some(&self.plus),
                _ => None,
            }
        }
    }
}

pub fn run(args: &[String]) -> io::Result<()> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut dist_mode = DistMode::None;
    let mut ignore_overlaps = false;
    let mut ignore_upstream = false;
    let mut ignore_downstream = false;
    let mut same_strand = false;
    let mut opp_strand = false;
    let mut tie_mode = TieMode::All;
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
            "-d" => dist_mode = DistMode::Unsigned,
            "-D" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-D requires ref|a|b"))?;
                dist_mode = match s.as_str() {
                    "ref" => DistMode::SignedRef,
                    "a" => DistMode::SignedA,
                    "b" => DistMode::SignedB,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("closest: -D expects ref, a, or b; got '{s}'"),
                        ))
                    }
                };
            }
            "-io" => ignore_overlaps = true,
            "-iu" => ignore_upstream = true,
            "-id" => ignore_downstream = true,
            "-s" => same_strand = true,
            "-S" => opp_strand = true,
            "-t" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-t requires all|first|last"))?;
                tie_mode = match s.as_str() {
                    "all" => TieMode::All,
                    "first" => TieMode::First,
                    "last" => TieMode::Last,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("closest: -t expects all, first, or last; got '{s}'"),
                        ))
                    }
                };
            }
            "-header" => header = true,
            "-sorted" | "-nobuf" | "-nonamecheck" => {}
            "-g" => {
                i += 1;
            }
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
                    format!("closest: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let a_file = a_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "closest: -a <file> is required")
    })?;
    let b_file = b_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "closest: -b <file> is required")
    })?;

    let mut chroms = ChromTable::new();
    let b_table = load_feature_table(&b_file, &mut chroms, false)?;
    let filter_by_b_strand =
        dist_mode == DistMode::SignedB && (ignore_upstream || ignore_downstream);
    let build_all = !same_strand && !opp_strand;
    let build_strands = same_strand || opp_strand || filter_by_b_strand;
    let index = ChromClosestIndex::build(&b_table, chroms.len(), build_all, build_strands);

    let mut out = open_output(None)?;
    let mut ov_hits: Vec<IndexedInterval> = Vec::with_capacity(8);
    let mut left_hits: Vec<IndexedInterval> = Vec::with_capacity(8);
    let mut right_hits: Vec<IndexedInterval> = Vec::with_capacity(8);
    let mut tmp_hits: Vec<IndexedInterval> = Vec::with_capacity(8);
    let mut winners: Vec<(IndexedInterval, i64)> = Vec::with_capacity(8);

    stream_feature_events(&a_file, header, |ev| {
        let (_a_fmt, a_line, chrom, a_s, a_e, a_strand) = match ev {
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
        winners.clear();
        let (ea_s, ea_e) = effective_span(a_s, a_e);

        if let Some(cid) = chroms.get_id(chrom) {
            if let Some(bucket) = index[cid as usize].bucket(a_strand, same_strand, opp_strand) {
                if !bucket.is_empty() {
                    if !ignore_overlaps {
                        ov_hits.clear();
                        bucket.collect_overlaps(ea_s, ea_e, &mut ov_hits);
                        for &h in &ov_hits {
                            winners.push((h, 0));
                        }
                    }

                    if winners.is_empty() {
                        left_hits.clear();
                        right_hits.clear();
                        let side_allowed = |b_is_left: bool, b_strand: u8| -> bool {
                            if !ignore_upstream && !ignore_downstream {
                                return true;
                            }
                            let eff_mode = match dist_mode {
                                DistMode::None | DistMode::Unsigned => DistMode::SignedA,
                                other => other,
                            };
                            let is_upstream =
                                compute_signed_dist(eff_mode, 1, b_is_left, a_strand, b_strand) < 0;
                            !(ignore_upstream && is_upstream)
                                && !(ignore_downstream && !is_upstream)
                        };

                        let (d_left, d_right) = if filter_by_b_strand {
                            let ci = &index[cid as usize];
                            let candidates: [(&StrandBucket, u8); 3] =
                                [(&ci.plus, b'+'), (&ci.minus, b'-'), (&ci.dot, b'.')];
                            let mut best_l: Option<u64> = None;
                            let mut best_r: Option<u64> = None;
                            for (sb, bs) in candidates {
                                if sb.is_empty() {
                                    continue;
                                }
                                if same_strand && bs != a_strand {
                                    continue;
                                }
                                if opp_strand
                                    && !((a_strand == b'+' && bs == b'-')
                                        || (a_strand == b'-' && bs == b'+'))
                                {
                                    continue;
                                }
                                if side_allowed(true, bs) {
                                    tmp_hits.clear();
                                    if let Some(dl) = sb.closest_left(ea_s, &mut tmp_hits) {
                                        match best_l {
                                            None => {
                                                best_l = Some(dl);
                                                left_hits.extend_from_slice(&tmp_hits);
                                            }
                                            Some(cur) if dl < cur => {
                                                best_l = Some(dl);
                                                left_hits.clear();
                                                left_hits.extend_from_slice(&tmp_hits);
                                            }
                                            Some(cur) if dl == cur => {
                                                left_hits.extend_from_slice(&tmp_hits);
                                            }
                                            _ => {}
                                        }
                                    }
                                }
                                if side_allowed(false, bs) {
                                    tmp_hits.clear();
                                    if let Some(dr) = sb.closest_right(ea_e, &mut tmp_hits) {
                                        match best_r {
                                            None => {
                                                best_r = Some(dr);
                                                right_hits.extend_from_slice(&tmp_hits);
                                            }
                                            Some(cur) if dr < cur => {
                                                best_r = Some(dr);
                                                right_hits.clear();
                                                right_hits.extend_from_slice(&tmp_hits);
                                            }
                                            Some(cur) if dr == cur => {
                                                right_hits.extend_from_slice(&tmp_hits);
                                            }
                                            _ => {}
                                        }
                                    }
                                }
                            }
                            (best_l, best_r)
                        } else {
                            let check_left = side_allowed(true, b'+');
                            let check_right = side_allowed(false, b'+');
                            let dl = if check_left {
                                bucket.closest_left(ea_s, &mut left_hits)
                            } else {
                                None
                            };
                            let dr = if check_right {
                                bucket.closest_right(ea_e, &mut right_hits)
                            } else {
                                None
                            };
                            (dl, dr)
                        };

                        match (d_left, d_right) {
                            (Some(dl), Some(dr)) if dl < dr => {
                                for &h in &left_hits {
                                    winners.push((h, compute_signed_dist(dist_mode, dl, true, a_strand, h.strand)));
                                }
                            }
                            (Some(dl), Some(dr)) if dr < dl => {
                                for &h in &right_hits {
                                    winners.push((h, compute_signed_dist(dist_mode, dr, false, a_strand, h.strand)));
                                }
                            }
                            (Some(dl), Some(dr)) => {
                                for &h in &left_hits {
                                    winners.push((h, compute_signed_dist(dist_mode, dl, true, a_strand, h.strand)));
                                }
                                for &h in &right_hits {
                                    winners.push((h, compute_signed_dist(dist_mode, dr, false, a_strand, h.strand)));
                                }
                            }
                            (Some(dl), None) => {
                                for &h in &left_hits {
                                    winners.push((h, compute_signed_dist(dist_mode, dl, true, a_strand, h.strand)));
                                }
                            }
                            (None, Some(dr)) => {
                                for &h in &right_hits {
                                    winners.push((h, compute_signed_dist(dist_mode, dr, false, a_strand, h.strand)));
                                }
                            }
                            (None, None) => {}
                        }
                    }
                }
            }
        }

        if winners.is_empty() {
            out.write_all(a_line)?;
            out.write_all(b"\t")?;
            write_null_record(&mut out, b_table.format, b_table.num_cols)?;
            if dist_mode != DistMode::None {
                out.write_all(b"\t-1")?;
            }
            out.write_all(b"\n")?;
            return Ok(());
        }

        winners.sort_by_key(|(h, _)| {
            let rec = &b_table.records[h.rec_idx as usize];
            (rec.start, rec.end, h.rec_idx)
        });
        let slice: &[(IndexedInterval, i64)] = match tie_mode {
            TieMode::All => &winners,
            TieMode::First => &winners[..1],
            TieMode::Last => &winners[winners.len() - 1..],
        };
        for &(h, dist) in slice {
            let b_line = b_table.line_bytes(&b_table.records[h.rec_idx as usize]);
            out.write_all(a_line)?;
            out.write_all(b"\t")?;
            out.write_all(b_line)?;
            if dist_mode != DistMode::None {
                write!(out, "\t{dist}")?;
            }
            out.write_all(b"\n")?;
        }
        Ok(())
    })?;

    out.flush()
}

#[inline]
fn compute_signed_dist(
    mode: DistMode,
    unsigned_d: u64,
    b_is_left: bool,
    a_strand: u8,
    b_strand: u8,
) -> i64 {
    let d = unsigned_d as i64;
    match mode {
        DistMode::None | DistMode::Unsigned => d,
        DistMode::SignedRef => {
            if b_is_left {
                -d
            } else {
                d
            }
        }
        DistMode::SignedA => {
            let b_is_upstream = if a_strand == b'-' { !b_is_left } else { b_is_left };
            if b_is_upstream {
                -d
            } else {
                d
            }
        }
        DistMode::SignedB => {
            let a_is_left = !b_is_left;
            let a_is_upstream = if b_strand == b'-' { !a_is_left } else { a_is_left };
            if a_is_upstream {
                -d
            } else {
                d
            }
        }
    }
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs closest [OPTIONS] -a <bed|gff|vcf> -b <bed|gff|vcf>\n\
         Options:\n\
         \t-a <file>          Primary feature file A\n\
         \t-b <file>          Target feature file B\n\
         \t-d                 Report unsigned distance (0 for overlaps, gap+1 otherwise)\n\
         \t-D <ref|a|b>       Report signed distance relative to ref, A strand, or B strand\n\
         \t-io                Ignore overlapping B features\n\
         \t-iu / -id          Ignore upstream / downstream B features\n\
         \t-s / -S            Require same / opposite strand\n\
         \t-t <all|first|last> Tie-breaking mode (default: all)\n\
         \t-header            Preserve header lines from A"
    );
}
