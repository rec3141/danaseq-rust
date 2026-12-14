use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

use crate::bam::{
    BamRecordRef, BAM_FDUP, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FUNMAP,
};
use crate::sam::AlignmentReader;
use crate::{format_c_g, parse_flag_spec, parse_region_with_lookup};

#[derive(Clone, Debug)]
pub struct CoverageConfig {
    pub inputs: Vec<String>,
    pub output: Option<String>,
    pub region: Option<String>,
    pub min_read_len: usize,
    pub min_mq: u8,
    pub min_bq: u8,
    pub req_flags: u16,
    pub filter_flags: u16,
    pub max_depth: i32,
    pub no_header: bool,
    pub threads: usize,
}

impl Default for CoverageConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            output: None,
            region: None,
            min_read_len: 0,
            min_mq: 0,
            min_bq: 0,
            req_flags: 0,
            filter_flags: BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP,
            max_depth: 1_000_000,
            no_header: false,
            threads: 1,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ContigCoverage {
    pub rname: String,
    pub startpos: i32,
    pub endpos: i32,
    pub numreads: u64,
    pub covbases: u64,
    pub coverage: f64,
    pub meandepth: f64,
    pub meanbaseq: f64,
    pub meanmapq: f64,
}

impl ContigCoverage {
    pub fn write_row<W: Write>(&self, w: &mut W) -> io::Result<()> {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.rname,
            self.startpos,
            self.endpos,
            self.numreads,
            self.covbases,
            format_c_g(self.coverage, 6),
            format_c_g(self.meandepth, 6),
            format_c_g(self.meanbaseq, 3),
            format_c_g(self.meanmapq, 3),
        )
    }
}

pub fn parse_coverage_args(args: &[String]) -> io::Result<CoverageConfig> {
    let mut cfg = CoverageConfig::default();
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-H" | "--no-header" => cfg.no_header = true,
            "-o" | "--output" => {
                i += 1;
                cfg.output = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-o requires arg")
                        })?
                        .clone(),
                );
            }
            "-r" | "--region" => {
                i += 1;
                cfg.region = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-r requires arg")
                        })?
                        .clone(),
                );
            }
            "-l" | "--min-read-len" => {
                i += 1;
                cfg.min_read_len = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-l requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -l"))?;
            }
            "-q" | "--min-MQ" => {
                i += 1;
                cfg.min_mq = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-q requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -q"))?;
            }
            "-Q" | "--min-BQ" => {
                i += 1;
                cfg.min_bq = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-Q requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -Q"))?;
            }
            "--rf" => {
                i += 1;
                let s = args.get(i).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "--rf requires arg")
                })?;
                cfg.req_flags = parse_flag_spec(s)?;
            }
            "--ff" => {
                i += 1;
                let s = args.get(i).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "--ff requires arg")
                })?;
                cfg.filter_flags = parse_flag_spec(s)?;
            }
            "-d" | "--depth" => {
                i += 1;
                let d: i32 = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-d requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -d"))?;
                cfg.max_depth = if d <= 0 { i32::MAX } else { d };
            }
            "-b" | "--bam-list" => {
                i += 1;
                let list_path = args.get(i).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "-b requires arg")
                })?;
                let f = File::open(list_path)?;
                for line in BufReader::new(f).lines() {
                    let l = line?.trim().to_string();
                    if !l.is_empty() {
                        cfg.inputs.push(l);
                    }
                }
            }
            "-@" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-@ requires arg"))?
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            s if s.starts_with("-@") => {
                cfg.threads = s[2..]
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unrecognized coverage option '{}'", s),
                ));
            }
            s => cfg.inputs.push(s.to_string()),
        }
        i += 1;
    }
    Ok(cfg)
}

/// Computes exact per-contig coverage stats using O(max_contig_len) difference arrays.
pub fn compute_coverage(cfg: &CoverageConfig) -> io::Result<Vec<ContigCoverage>> {
    let input_path = cfg.inputs.first().map(|s| s.as_str());
    let mut reader = AlignmentReader::open(input_path, cfg.threads, None)?;
    let header = std::mem::replace(&mut reader.header, crate::bam::BamHeader::new(Vec::new(), Vec::new()));
    let n_ref = header.targets.len();

    let region_filter: Option<(usize, i32, i32)> = if let Some(ref reg) = cfg.region {
        let tmap = header.target_map();
        let (rname, beg_opt, end_opt) = parse_region_with_lookup(reg, |name| tmap.contains_key(name))?;
        let tid = *tmap.get(&rname).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("region contig '{}' not found in header", rname),
            )
        })? as usize;
        let clen = header.targets[tid].1 as i32;
        let beg = beg_opt.unwrap_or(0).clamp(0, clen);
        let end = end_opt.unwrap_or(clen).clamp(beg, clen);
        Some((tid, beg, end))
    } else {
        None
    };

    let max_len = match region_filter {
        Some((_, beg, end)) => (end - beg).max(0) as usize,
        None => header
            .targets
            .iter()
            .map(|(_, l)| *l as usize)
            .max()
            .unwrap_or(0),
    };

    let mut diff: Vec<i32> = vec![0i32; max_len + 1];
    let mut emitted = vec![false; n_ref];
    let mut results: Vec<ContigCoverage> = Vec::with_capacity(if region_filter.is_some() {
        1
    } else {
        n_ref
    });

    let mut cur_tid: Option<usize> = None;
    let mut cur_numreads: u64 = 0;
    let mut cur_sum_mapq: u64 = 0;
    let mut cur_sum_baseq: u64 = 0;
    let mut cur_raw_bases: u64 = 0;
    let mut touched_min: usize = usize::MAX;
    let mut touched_max: usize = 0;

    let finalize_contig = |tid: usize,
                           diff: &mut [i32],
                           numreads: u64,
                           sum_mapq: u64,
                           sum_baseq: u64,
                           raw_bases: u64,
                           t_min: usize,
                           t_max: usize,
                           use_diff: bool|
     -> ContigCoverage {
        let (rname, clen_u32) = &header.targets[tid];
        let (beg, end) = match region_filter {
            Some((_, rb, re)) => (rb, re),
            None => (0, *clen_u32 as i32),
        };
        let span_len = (end - beg).max(0) as usize;
        let mut covbases = 0u64;
        let mut total_depth = 0u64;
        let depth_cap = cfg.max_depth;

        if t_min < t_max {
            let hi = t_max.min(span_len);
            if use_diff {
                let mut cur_depth = 0i32;
                for slot in &mut diff[t_min..hi] {
                    cur_depth += *slot;
                    *slot = 0;
                    if cur_depth > 0 {
                        covbases += 1;
                        total_depth += cur_depth.min(depth_cap) as u64;
                    }
                }
                if hi < diff.len() {
                    diff[hi] = 0;
                }
            } else {
                for slot in &mut diff[t_min..hi] {
                    let d = *slot;
                    *slot = 0;
                    if d > 0 {
                        covbases += 1;
                        total_depth += d.min(depth_cap) as u64;
                    }
                }
            }
        }

        let span_f = span_len as f64;
        let coverage = if span_len > 0 {
            (covbases as f64) * 100.0 / span_f
        } else {
            0.0
        };
        let meandepth = if span_len > 0 {
            (total_depth as f64) / span_f
        } else {
            0.0
        };
        let meanbaseq = if raw_bases > 0 {
            (sum_baseq as f64) / (raw_bases as f64)
        } else {
            0.0
        };
        let meanmapq = if numreads > 0 {
            (sum_mapq as f64) / (numreads as f64)
        } else {
            0.0
        };

        ContigCoverage {
            rname: rname.clone(),
            startpos: beg + 1,
            endpos: end,
            numreads,
            covbases,
            coverage,
            meandepth,
            meanbaseq,
            meanmapq,
        }
    };

    let use_diff = cfg.min_bq == 0;
    let mut process_record = |rec: BamRecordRef<'_>| -> io::Result<()> {
        let flag = rec.flag();
        if (flag & cfg.filter_flags) != 0 {
            return Ok(());
        }
        if cfg.req_flags != 0 && (flag & cfg.req_flags) != cfg.req_flags {
            return Ok(());
        }
        let mapq = rec.mapq();
        if mapq < cfg.min_mq {
            return Ok(());
        }
        let tid_i = rec.ref_id();
        if tid_i < 0 || (tid_i as usize) >= n_ref {
            return Ok(());
        }
        let tid = tid_i as usize;
        let l_seq = rec.l_seq();
        if cfg.min_read_len > 0 && l_seq < cfg.min_read_len {
            return Ok(());
        }

        let (reg_beg, reg_end) = match region_filter {
            Some((rtid, rb, re)) => {
                if tid != rtid {
                    return Ok(());
                }
                (rb, re)
            }
            None => (0, header.targets[tid].1 as i32),
        };

        let pos = rec.pos();
        if pos >= reg_end {
            return Ok(());
        }
        if rec.end_pos() <= reg_beg {
            return Ok(());
        }

        if let Some(prev) = cur_tid {
            if tid != prev {
                if emitted[tid] {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "coverage requires coordinate-sorted BAM input",
                    ));
                }
                let row = finalize_contig(
                    prev,
                    &mut diff,
                    cur_numreads,
                    cur_sum_mapq,
                    cur_sum_baseq,
                    cur_raw_bases,
                    touched_min,
                    touched_max,
                    use_diff,
                );
                results.push(row);
                emitted[prev] = true;
                cur_numreads = 0;
                cur_sum_mapq = 0;
                cur_sum_baseq = 0;
                cur_raw_bases = 0;
                touched_min = usize::MAX;
                touched_max = 0;
                cur_tid = Some(tid);
            }
        } else {
            cur_tid = Some(tid);
        }

        cur_numreads += 1;
        cur_sum_mapq += mapq as u64;

        let cigar = rec.effective_cigar_bytes();
        let qual = rec.qual_bytes();
        let missing_qual = qual.is_empty() || qual[0] == 0xff;
        let mut rpos = pos;
        let mut qpos = 0usize;

        for ch in cigar.chunks_exact(4) {
            let v = u32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]);
            let op = v & 0xf;
            let op_len = (v >> 4) as i32;
            match op {
                0 | 7 | 8 => {
                    // M, =, X: consumes both reference and query.
                    let s = rpos.max(reg_beg);
                    let e = (rpos + op_len).min(reg_end);
                    if s < e {
                        let start_idx = (s - reg_beg) as usize;
                        let end_idx = (e - reg_beg) as usize;
                        let qs = qpos + (s - rpos) as usize;
                        let count = end_idx - start_idx;
                        if start_idx < touched_min {
                            touched_min = start_idx;
                        }
                        if end_idx > touched_max {
                            touched_max = end_idx;
                        }
                        if use_diff {
                            diff[start_idx] += 1;
                            diff[end_idx] -= 1;
                            cur_raw_bases += count as u64;
                            if missing_qual {
                                cur_sum_baseq += (count as u64) * 255;
                            } else if qs + count <= qual.len() {
                                let mut s_q = 0u64;
                                for &q in &qual[qs..qs + count] {
                                    s_q += q as u64;
                                }
                                cur_sum_baseq += s_q;
                            }
                        } else if missing_qual {
                            // 0xFF (255) >= min_bq
                            for k in 0..count {
                                diff[start_idx + k] += 1;
                            }
                            cur_raw_bases += count as u64;
                            cur_sum_baseq += (count as u64) * 255;
                        } else if qs + count <= qual.len() {
                            for (k, &q) in qual[qs..qs + count].iter().enumerate() {
                                if q >= cfg.min_bq {
                                    diff[start_idx + k] += 1;
                                    cur_raw_bases += 1;
                                    cur_sum_baseq += q as u64;
                                }
                            }
                        }
                    }
                    rpos += op_len;
                    qpos += op_len as usize;
                }
                1 | 4 => {
                    // I, S: consumes query only.
                    qpos += op_len as usize;
                }
                2 | 3 => {
                    // D, N: consumes reference only (not counted in coverage or baseq).
                    rpos += op_len;
                }
                _ => {
                    // H, P: consumes neither.
                }
            }
        }
        Ok(())
    };

    while let Some(rec) = reader.next_record()? {
        process_record(rec)?;
    }

    if let Some(prev) = cur_tid {
        let row = finalize_contig(
            prev,
            &mut diff,
            cur_numreads,
            cur_sum_mapq,
            cur_sum_baseq,
            cur_raw_bases,
            touched_min,
            touched_max,
            use_diff,
        );
        results.push(row);
        emitted[prev] = true;
    }

    // Emit untouched contigs in header order, matching `samtools coverage`.
    match region_filter {
        Some((rtid, rb, re)) => {
            if !emitted[rtid] {
                results.push(ContigCoverage {
                    rname: header.targets[rtid].0.clone(),
                    startpos: rb + 1,
                    endpos: re,
                    numreads: 0,
                    covbases: 0,
                    coverage: 0.0,
                    meandepth: 0.0,
                    meanbaseq: 0.0,
                    meanmapq: 0.0,
                });
            }
        }
        None => {
            for (tid, (name, len)) in header.targets.iter().enumerate() {
                if !emitted[tid] {
                    results.push(ContigCoverage {
                        rname: name.clone(),
                        startpos: 1,
                        endpos: *len as i32,
                        numreads: 0,
                        covbases: 0,
                        coverage: 0.0,
                        meandepth: 0.0,
                        meanbaseq: 0.0,
                        meanmapq: 0.0,
                    });
                }
            }
        }
    }

    Ok(results)
}

pub fn run_coverage(cfg: &CoverageConfig) -> io::Result<()> {
    let rows = compute_coverage(cfg)?;
    let raw_w: Box<dyn Write> = match cfg.output.as_deref() {
        None | Some("-") => Box::new(io::stdout()),
        Some(p) => Box::new(File::create(p)?),
    };
    let mut w = BufWriter::with_capacity(256 * 1024, raw_w);
    if !cfg.no_header {
        writeln!(
            w,
            "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
        )?;
    }
    for r in &rows {
        r.write_row(&mut w)?;
    }
    w.flush()
}
