//! `bedtools-rs coverage`: exact depth & breadth of BAM or BED/GFF features over intervals in A.

use std::collections::BTreeMap;
use std::io::{self, Write};

use crate::bam::BamReader;
use crate::io_util::{is_bam_path, open_output};
use crate::record::{
    fraction_passes, intervals_overlap, load_feature_table, strand_matches, stream_feature_file,
    ChromTable,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CovMode {
    Default,
    Counts,
    Mean,
    Hist,
    PerBase,
}

#[derive(Debug, Clone, Copy, Default)]
struct FeatureStats {
    overlaps: u64,
    cov_bases: u64,
    depth_sum: u64,
}

pub fn run(args: &[String], default_threads: usize) -> io::Result<()> {
    let mut a_path: Option<String> = None;
    let mut b_path: Option<String> = None;
    let mut mode = CovMode::Default;
    let mut same_strand = false;
    let mut opp_strand = false;
    let mut min_f_a: Option<f64> = None;
    let mut min_f_b: Option<f64> = None;
    let mut reciprocal = false;
    let mut either = false;
    let mut split = false;
    let mut header = false;
    let mut threads = default_threads;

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
            "-counts" => mode = CovMode::Counts,
            "-mean" => mode = CovMode::Mean,
            "-hist" => mode = CovMode::Hist,
            "-d" => mode = CovMode::PerBase,
            "-s" => same_strand = true,
            "-S" => opp_strand = true,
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
            "-split" => split = true,
            "-sorted" | "-nobuf" | "-nonamecheck" => {}
            "-g" => {
                i += 1;
            }
            "-header" => header = true,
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
                    format!("coverage: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let a_file = a_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "coverage: -a <file> is required")
    })?;
    let b_file = b_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "coverage: -b <file> is required")
    })?;

    let mut chroms = ChromTable::new();
    let a_table = load_feature_table(&a_file, &mut chroms, header)?;
    let n_chroms = chroms.len();
    let n_a = a_table.records.len();

    // Group A record indices by chrom and compute per-chrom coordinate bounds.
    let mut a_per_chrom: Vec<Vec<usize>> = (0..n_chroms).map(|_| Vec::new()).collect();
    let mut a_min_start = vec![u64::MAX; n_chroms];
    let mut a_max_end = vec![0u64; n_chroms];
    let mut has_zero_len_a = false;

    for (idx, r) in a_table.records.iter().enumerate() {
        let c = r.chrom_id as usize;
        a_per_chrom[c].push(idx);
        if r.start < a_min_start[c] {
            a_min_start[c] = r.start;
        }
        if r.end > a_max_end[c] {
            a_max_end[c] = r.end;
        }
        if r.start == r.end {
            has_zero_len_a = true;
        }
    }

    let b_is_bam = is_bam_path(&b_file);
    let simple_fast_path = !same_strand
        && !opp_strand
        && min_f_a.is_none()
        && min_f_b.is_none()
        && !split
        && !has_zero_len_a
        && matches!(mode, CovMode::Default | CovMode::Counts | CovMode::Mean);

    if simple_fast_path {
        // Collect only B intervals that overlap a chrom's [a_min_start, a_max_end) span.
        let mut b_per_chrom: Vec<Vec<(u64, u64)>> = (0..n_chroms).map(|_| Vec::new()).collect();
        if b_is_bam {
            let mut bam = BamReader::open(&b_file, threads)?;
            let ref_to_cid: Vec<Option<usize>> = bam
                .refs
                .iter()
                .map(|r| chroms.get_id(&r.name).map(|id| id as usize))
                .collect();
            let mut blocks = Vec::with_capacity(4);
            while let Some(aln) = bam.next_alignment(false, false, &mut blocks)? {
                if let Some(cid) = ref_to_cid[aln.ref_id] {
                    if aln.end > a_min_start[cid] && aln.start < a_max_end[cid] {
                        b_per_chrom[cid].push((aln.start, aln.end));
                    }
                }
            }
        } else {
            stream_feature_file(&b_file, None, |_fmt, _line, chrom, bs, be, _strand| {
                if let Some(cid_u32) = chroms.get_id(chrom) {
                    let cid = cid_u32 as usize;
                    if bs < be && be > a_min_start[cid] && bs < a_max_end[cid] {
                        b_per_chrom[cid].push((bs, be));
                    }
                }
                Ok(())
            })?;
        }

        let mut stats = vec![FeatureStats::default(); n_a];
        let mut diff: Vec<i32> = Vec::new();
        let mut start_cnt: Vec<u32> = Vec::new();
        let mut end_cnt: Vec<u32> = Vec::new();
        let mut cov_prefix: Vec<u32> = Vec::new();
        let mut depth_prefix: Vec<u64> = Vec::new();
        let mut starts_prefix: Vec<u64> = Vec::new();
        let mut ends_prefix: Vec<u64> = Vec::new();
        let need_depth_sum = mode == CovMode::Mean;

        for cid in 0..n_chroms {
            let b_ivs = &mut b_per_chrom[cid];
            if b_ivs.is_empty() || a_per_chrom[cid].is_empty() {
                continue;
            }
            let offset = a_min_start[cid];
            let span = (a_max_end[cid] - offset) as usize;

            if span <= 10_000_000 {
                // O(span + |B_c| + |A_c|) exact prefix-sum computation.
                diff.clear();
                diff.resize(span + 1, 0);
                start_cnt.clear();
                start_cnt.resize(span + 1, 0);
                end_cnt.clear();
                end_cnt.resize(span + 1, 0);

                for &(bs, be) in b_ivs.iter() {
                    let cs = (bs.max(offset) - offset) as usize;
                    let ce = (be.min(a_max_end[cid]) - offset) as usize;
                    if cs < ce {
                        diff[cs] += 1;
                        diff[ce] -= 1;
                        start_cnt[cs] += 1;
                        end_cnt[ce] += 1;
                    }
                }

                cov_prefix.clear();
                cov_prefix.resize(span + 1, 0);
                starts_prefix.clear();
                starts_prefix.resize(span + 1, 0);
                ends_prefix.clear();
                ends_prefix.resize(span + 1, 0);
                if need_depth_sum {
                    depth_prefix.clear();
                    depth_prefix.resize(span + 1, 0);
                }

                let mut cur_d: i32 = 0;
                let mut cur_cov: u32 = 0;
                let mut cur_dsum: u64 = 0;
                let mut cur_st: u64 = 0;
                for x in 0..span {
                    cur_d += diff[x];
                    if cur_d > 0 {
                        cur_cov += 1;
                        cur_dsum += cur_d as u64;
                    }
                    cur_st += start_cnt[x] as u64;
                    cov_prefix[x + 1] = cur_cov;
                    starts_prefix[x + 1] = cur_st;
                    if need_depth_sum {
                        depth_prefix[x + 1] = cur_dsum;
                    }
                }
                let mut en_le = 0u64;
                for x in 0..=span {
                    en_le += end_cnt[x] as u64;
                    ends_prefix[x] = en_le;
                }

                for &a_idx in &a_per_chrom[cid] {
                    let a = &a_table.records[a_idx];
                    let s = (a.start - offset) as usize;
                    let e = (a.end - offset) as usize;
                    stats[a_idx] = FeatureStats {
                        overlaps: starts_prefix[e] - ends_prefix[s],
                        cov_bases: (cov_prefix[e] - cov_prefix[s]) as u64,
                        depth_sum: if need_depth_sum {
                            depth_prefix[e] - depth_prefix[s]
                        } else {
                            0
                        },
                    };
                }
            } else {
                // Sweep-index fallback for very long chromosomes (>10 Mbp span).
                b_ivs.sort_unstable_by_key(|&(s, e)| (s, e));
                let mut pmax = Vec::with_capacity(b_ivs.len());
                let mut cm = 0u64;
                for &(_, e) in b_ivs.iter() {
                    if e > cm {
                        cm = e;
                    }
                    pmax.push(cm);
                }
                let mut clipped: Vec<(u64, u64)> = Vec::new();
                for &a_idx in &a_per_chrom[cid] {
                    let a = &a_table.records[a_idx];
                    let hi = b_ivs.partition_point(|&(bs, _)| bs < a.end);
                    let lo = pmax[..hi].partition_point(|&m| m <= a.start);
                    clipped.clear();
                    let mut cnt = 0u64;
                    let mut dsum = 0u64;
                    for &(bs, be) in &b_ivs[lo..hi] {
                        if be > a.start && bs < a.end {
                            cnt += 1;
                            let cs = bs.max(a.start);
                            let ce = be.min(a.end);
                            dsum += ce - cs;
                            clipped.push((cs, ce));
                        }
                    }
                    let cov = union_length(&mut clipped);
                    stats[a_idx] = FeatureStats {
                        overlaps: cnt,
                        cov_bases: cov,
                        depth_sum: dsum,
                    };
                }
            }
        }

        let mut out = open_output(None)?;
        if header {
            for h in &a_table.headers {
                out.write_all(h)?;
                out.write_all(b"\n")?;
            }
        }
        for (idx, a) in a_table.records.iter().enumerate() {
            let line = a_table.line_bytes(a);
            let st = stats[idx];
            let a_len = a.end.saturating_sub(a.start);
            out.write_all(line)?;
            match mode {
                CovMode::Default => {
                    let frac = if a_len == 0 {
                        0.0f32
                    } else {
                        (st.cov_bases as f32) / (a_len as f32)
                    };
                    writeln!(out, "\t{}\t{}\t{}\t{:.7}", st.overlaps, st.cov_bases, a_len, frac)?;
                }
                CovMode::Counts => {
                    writeln!(out, "\t{}", st.overlaps)?;
                }
                CovMode::Mean => {
                    let mean = if a_len == 0 {
                        0.0f32
                    } else {
                        (st.depth_sum as f32) / (a_len as f32)
                    };
                    writeln!(out, "\t{mean:.7}")?;
                }
                _ => unreachable!(),
            }
        }
        return out.flush();
    }

    // General exact path supporting -s/-S, -f/-F/-r/-e, -split, -hist, and -d.
    struct BFeature {
        start: u64,
        end: u64,
        strand: u8,
        blocks: Vec<(u64, u64)>,
    }

    let mut b_per_chrom: Vec<Vec<BFeature>> = (0..n_chroms).map(|_| Vec::new()).collect();
    if b_is_bam {
        let mut bam = BamReader::open(&b_file, threads)?;
        let ref_to_cid: Vec<Option<usize>> = bam
            .refs
            .iter()
            .map(|r| chroms.get_id(&r.name).map(|id| id as usize))
            .collect();
        let mut blocks = Vec::with_capacity(8);
        while let Some(aln) = bam.next_alignment(split, split, &mut blocks)? {
            if let Some(cid) = ref_to_cid[aln.ref_id] {
                if aln.end > a_min_start[cid] && aln.start < a_max_end[cid] {
                    b_per_chrom[cid].push(BFeature {
                        start: aln.start,
                        end: aln.end,
                        strand: aln.strand,
                        blocks: if split { blocks.clone() } else { Vec::new() },
                    });
                }
            }
        }
    } else {
        stream_feature_file(&b_file, None, |_fmt, _line, chrom, bs, be, strand| {
            if let Some(cid_u32) = chroms.get_id(chrom) {
                let cid = cid_u32 as usize;
                if be >= a_min_start[cid] && bs <= a_max_end[cid] {
                    b_per_chrom[cid].push(BFeature {
                        start: bs,
                        end: be,
                        strand,
                        blocks: Vec::new(),
                    });
                }
            }
            Ok(())
        })?;
    }

    let mut pmax_per_chrom: Vec<Vec<u64>> = Vec::with_capacity(n_chroms);
    for b_list in &mut b_per_chrom {
        b_list.sort_unstable_by_key(|b| (b.start, b.end));
        let mut pm = Vec::with_capacity(b_list.len());
        let mut cm = 0u64;
        for b in b_list.iter() {
            if b.end > cm {
                cm = b.end;
            }
            pm.push(cm);
        }
        pmax_per_chrom.push(pm);
    }

    let mut out = open_output(None)?;
    if header {
        for h in &a_table.headers {
            out.write_all(h)?;
            out.write_all(b"\n")?;
        }
    }

    let mut all_hist: BTreeMap<u32, u64> = BTreeMap::new();
    let mut total_a_bases = 0u64;
    let mut clipped: Vec<(u64, u64)> = Vec::new();
    let mut depth_diff: Vec<i32> = Vec::new();

    for a in &a_table.records {
        let cid = a.chrom_id as usize;
        let a_len = a.end.saturating_sub(a.start);
        total_a_bases += a_len;
        let line = a_table.line_bytes(a);
        let b_list = &b_per_chrom[cid];
        let pmax = &pmax_per_chrom[cid];

        clipped.clear();
        let mut overlaps = 0u64;

        if !b_list.is_empty() {
            let hi = if a.start < a.end {
                b_list.partition_point(|b| b.start < a.end)
            } else {
                b_list.partition_point(|b| b.start <= a.end)
            };
            let lo = if a.start < a.end {
                pmax[..hi].partition_point(|&m| m <= a.start)
            } else {
                pmax[..hi].partition_point(|&m| m < a.start)
            };
            for b in &b_list[lo..hi] {
                if !strand_matches(a.strand, b.strand, same_strand, opp_strand) {
                    continue;
                }
                if !split || b.blocks.is_empty() {
                    let (ov, ov_len) = intervals_overlap(a.start, a.end, b.start, b.end);
                    if !ov {
                        continue;
                    }
                    let b_len = b.end.saturating_sub(b.start);
                    if !fraction_passes(a_len, b_len, ov_len, min_f_a, min_f_b, reciprocal, either) {
                        continue;
                    }
                    overlaps += 1;
                    if ov_len > 0 {
                        clipped.push((a.start.max(b.start), a.end.min(b.end)));
                    }
                } else {
                    let mut ov_len = 0u64;
                    let mut b_len = 0u64;
                    let mut hit_any = false;
                    for &(bs, be) in &b.blocks {
                        b_len += be.saturating_sub(bs);
                        let (ov, len) = intervals_overlap(a.start, a.end, bs, be);
                        if ov {
                            hit_any = true;
                            ov_len += len;
                        }
                    }
                    if !hit_any {
                        continue;
                    }
                    if !fraction_passes(a_len, b_len, ov_len, min_f_a, min_f_b, reciprocal, either) {
                        continue;
                    }
                    overlaps += 1;
                    for &(bs, be) in &b.blocks {
                        let cs = a.start.max(bs);
                        let ce = a.end.min(be);
                        if cs < ce {
                            clipped.push((cs, ce));
                        }
                    }
                }
            }
        }

        match mode {
            CovMode::Default => {
                let cov = union_length(&mut clipped);
                let frac = if a_len == 0 {
                    0.0f32
                } else {
                    (cov as f32) / (a_len as f32)
                };
                out.write_all(line)?;
                writeln!(out, "\t{overlaps}\t{cov}\t{a_len}\t{frac:.7}")?;
            }
            CovMode::Counts => {
                out.write_all(line)?;
                writeln!(out, "\t{overlaps}")?;
            }
            CovMode::Mean => {
                let dsum: u64 = clipped.iter().map(|&(s, e)| e - s).sum();
                let mean = if a_len == 0 {
                    0.0f32
                } else {
                    (dsum as f32) / (a_len as f32)
                };
                out.write_all(line)?;
                writeln!(out, "\t{mean:.7}")?;
            }
            CovMode::Hist => {
                let len_u = a_len as usize;
                depth_diff.clear();
                depth_diff.resize(len_u + 1, 0);
                for &(s, e) in &clipped {
                    depth_diff[(s - a.start) as usize] += 1;
                    depth_diff[(e - a.start) as usize] -= 1;
                }
                let mut cur = 0i32;
                let mut h: BTreeMap<u32, u64> = BTreeMap::new();
                for &d in &depth_diff[..len_u] {
                    cur += d;
                    *h.entry(cur.max(0) as u32).or_insert(0) += 1;
                }
                for (depth, cnt) in h {
                    *all_hist.entry(depth).or_insert(0) += cnt;
                    let frac = if a_len == 0 {
                        0.0
                    } else {
                        (cnt as f64) / (a_len as f64)
                    };
                    out.write_all(line)?;
                    writeln!(out, "\t{depth}\t{cnt}\t{a_len}\t{frac:.7}")?;
                }
            }
            CovMode::PerBase => {
                let len_u = a_len as usize;
                depth_diff.clear();
                depth_diff.resize(len_u + 1, 0);
                for &(s, e) in &clipped {
                    depth_diff[(s - a.start) as usize] += 1;
                    depth_diff[(e - a.start) as usize] -= 1;
                }
                let mut cur = 0i32;
                for pos in 0..len_u {
                    cur += depth_diff[pos];
                    out.write_all(line)?;
                    writeln!(out, "\t{}\t{}", pos + 1, cur.max(0))?;
                }
            }
        }
    }

    if mode == CovMode::Hist && total_a_bases > 0 {
        for (depth, cnt) in all_hist {
            let frac = (cnt as f64) / (total_a_bases as f64);
            writeln!(out, "all\t{depth}\t{cnt}\t{total_a_bases}\t{frac:.7}")?;
        }
    }

    out.flush()
}

#[inline]
fn union_length(ivs: &mut [(u64, u64)]) -> u64 {
    if ivs.is_empty() {
        return 0;
    }
    ivs.sort_unstable_by_key(|&(s, e)| (s, e));
    let mut total = 0u64;
    let mut cur_s = ivs[0].0;
    let mut cur_e = ivs[0].1;
    for &(s, e) in &ivs[1..] {
        if s <= cur_e {
            if e > cur_e {
                cur_e = e;
            }
        } else {
            total += cur_e - cur_s;
            cur_s = s;
            cur_e = e;
        }
    }
    total + (cur_e - cur_s)
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs coverage [OPTIONS] -a <bed|gff|vcf> -b <bam|bed|gff|vcf>\n\
         Options:\n\
         \t-a <file>     Target intervals A (BED/GFF/VCF)\n\
         \t-b <file>     Source alignments or intervals B (BAM or BED/GFF/VCF)\n\
         \t-counts       Only report count of overlaps\n\
         \t-mean         Report mean depth across each A interval\n\
         \t-hist         Report depth histogram per A interval and overall\n\
         \t-d            Report 1-based per-base depth across each A interval\n\
         \t-s / -S       Require same / opposite strand\n\
         \t-f / -F / -r  Minimum overlap fraction constraints\n\
         \t-split        Split BAM CIGAR N/D blocks\n\
         \t-header       Preserve header lines from A\n\
         \t--threads <N> Threads for parallel BGZF BAM decompression"
    );
}
