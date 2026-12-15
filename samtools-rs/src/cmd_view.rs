use std::fs::File;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

use crate::bai::{find_bai_for_bam, BaiIndex};
use crate::bam::{BamHeader, BamRecordRef};
use crate::bgzf::{BgzfReader, BgzfWriter};
use crate::sam::{format_sam_record, AlignmentReader};
use crate::{parse_flag_spec, parse_region_with_lookup};

#[derive(Clone, Debug)]
pub struct ViewConfig {
    pub input: Option<String>,
    pub output: Option<String>,
    pub unselected: Option<String>,
    pub fai: Option<String>,
    pub regions: Vec<String>,
    pub bam_out: bool,
    pub compress_level: i32,
    pub with_header: bool,
    pub header_only: bool,
    pub count_only: bool,
    pub req_flags: u16,
    pub excl_flags: u16,
    pub excl_all_flags: u16,
    pub incl_any_flags: u16,
    pub min_mapq: u8,
    pub min_qlen: usize,
    pub threads: usize,
    pub no_pg: bool,
    pub pg_cl: Option<String>,
}

impl Default for ViewConfig {
    fn default() -> Self {
        Self {
            input: None,
            output: None,
            unselected: None,
            fai: None,
            regions: Vec::new(),
            bam_out: false,
            compress_level: 6,
            with_header: false,
            header_only: false,
            count_only: false,
            req_flags: 0,
            excl_flags: 0,
            excl_all_flags: 0,
            incl_any_flags: 0,
            min_mapq: 0,
            min_qlen: 0,
            threads: 1,
            no_pg: false,
            pg_cl: None,
        }
    }
}

impl ViewConfig {
    #[inline]
    pub fn matches(&self, rec: BamRecordRef<'_>) -> bool {
        let flag = rec.flag();
        if self.req_flags != 0 && (flag & self.req_flags) != self.req_flags {
            return false;
        }
        if self.excl_flags != 0 && (flag & self.excl_flags) != 0 {
            return false;
        }
        if self.excl_all_flags != 0 && (flag & self.excl_all_flags) == self.excl_all_flags {
            return false;
        }
        if self.incl_any_flags != 0 && (flag & self.incl_any_flags) == 0 {
            return false;
        }
        if self.min_mapq > 0 && rec.mapq() < self.min_mapq {
            return false;
        }
        if self.min_qlen > 0 && rec.query_len_cigar() < self.min_qlen {
            return false;
        }
        true
    }
}

enum RecordSink {
    Bam(BgzfWriter),
    Sam {
        writer: BufWriter<Box<dyn Write>>,
        line_buf: Vec<u8>,
    },
}

impl RecordSink {
    fn open(
        path: Option<&str>,
        bam_out: bool,
        with_header: bool,
        level: i32,
        threads: usize,
        header: &BamHeader,
    ) -> io::Result<Self> {
        let raw_w: Box<dyn Write + Send> = match path {
            None | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        if bam_out {
            let mut bw = BgzfWriter::new(raw_w, level, threads)?;
            header.write_bam(&mut bw)?;
            Ok(Self::Bam(bw))
        } else {
            let mut bw = BufWriter::with_capacity(256 * 1024, raw_w as Box<dyn Write>);
            if with_header {
                header.write_sam(&mut bw)?;
            }
            Ok(Self::Sam {
                writer: bw,
                line_buf: Vec::with_capacity(4096),
            })
        }
    }

    #[inline]
    fn write_record(&mut self, rec: BamRecordRef<'_>, header: &BamHeader) -> io::Result<()> {
        match self {
            RecordSink::Bam(bw) => bw.write_bam_record(rec.as_bytes()),
            RecordSink::Sam { writer, line_buf } => {
                format_sam_record(rec, header, line_buf);
                writer.write_all(line_buf)
            }
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            RecordSink::Bam(bw) => bw.finish(),
            RecordSink::Sam { mut writer, .. } => writer.flush(),
        }
    }
}

pub fn parse_view_args(args: &[String]) -> io::Result<ViewConfig> {
    let mut cfg = ViewConfig::default();
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-b" | "--bam" => cfg.bam_out = true,
            "-u" | "--uncompressed" => {
                cfg.bam_out = true;
                cfg.compress_level = 0;
            }
            "-1" | "--fast" => {
                cfg.bam_out = true;
                cfg.compress_level = 1;
            }
            "-h" | "--with-header" => cfg.with_header = true,
            "-H" | "--header-only" => cfg.header_only = true,
            "--no-header" => cfg.with_header = false,
            "--no-PG" => cfg.no_pg = true,
            "-c" | "--count" => cfg.count_only = true,
            "-l" => {
                i += 1;
                cfg.compress_level = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-l requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -l"))?;
            }
            "-f" | "--require-flags" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-f requires arg"))?;
                cfg.req_flags |= parse_flag_spec(s)?;
            }
            "-F" | "--exclude-flags" | "--excl-flags" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-F requires arg"))?;
                cfg.excl_flags |= parse_flag_spec(s)?;
            }
            "-G" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-G requires arg"))?;
                cfg.excl_all_flags |= parse_flag_spec(s)?;
            }
            "--rf" | "--incl-flags" | "--include-flags" => {
                i += 1;
                let s = args.get(i).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "--rf requires arg")
                })?;
                cfg.incl_any_flags |= parse_flag_spec(s)?;
            }
            "-q" | "--min-MQ" => {
                i += 1;
                cfg.min_mapq = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-q requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -q"))?;
            }
            "-m" | "--min-qlen" => {
                i += 1;
                cfg.min_qlen = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-m requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -m"))?;
            }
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
            "-U" | "--unoutput" | "--output-unselected" => {
                i += 1;
                cfg.unselected = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-U requires arg")
                        })?
                        .clone(),
                );
            }
            "-t" | "--fai-reference" => {
                i += 1;
                cfg.fai = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-t requires arg")
                        })?
                        .clone(),
                );
            }
            "-@" | "--threads" => {
                i += 1;
                let t: usize = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-@ requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?;
                cfg.threads = t.saturating_add(1);
            }
            "-S" => {
                // Accepted for compatibility with legacy samtools invocations (auto-detected).
            }
            s if s.starts_with('-') && s.len() > 1 => {
                // Support combined short flags like `-bh`, `-bS`, `-@2`, `-q20`, `-f2`, `-F4`.
                if let Some(rest) = s.strip_prefix("-@") {
                    cfg.threads = rest
                        .parse::<usize>()
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                        .saturating_add(1);
                } else if let Some(rest) = s.strip_prefix("-q") {
                    cfg.min_mapq = rest
                        .parse()
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -q"))?;
                } else if let Some(rest) = s.strip_prefix("-f") {
                    cfg.req_flags |= parse_flag_spec(rest)?;
                } else if let Some(rest) = s.strip_prefix("-F") {
                    cfg.excl_flags |= parse_flag_spec(rest)?;
                } else if let Some(rest) = s.strip_prefix("-o") {
                    cfg.output = Some(rest.to_string());
                } else if let Some(rest) = s.strip_prefix("-l") {
                    cfg.compress_level = rest
                        .parse()
                        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -l"))?;
                } else {
                    for ch in s[1..].chars() {
                        match ch {
                            'b' => cfg.bam_out = true,
                            'u' => {
                                cfg.bam_out = true;
                                cfg.compress_level = 0;
                            }
                            '1' => {
                                cfg.bam_out = true;
                                cfg.compress_level = 1;
                            }
                            'h' => cfg.with_header = true,
                            'H' => cfg.header_only = true,
                            'c' => cfg.count_only = true,
                            'S' => {}
                            _ => {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    format!("unrecognized view option '{}'", s),
                                ))
                            }
                        }
                    }
                }
            }
            _ => {
                if cfg.input.is_none() {
                    cfg.input = Some(arg.to_string());
                } else {
                    cfg.regions.push(arg.to_string());
                }
            }
        }
        i += 1;
    }
    cfg.pg_cl = Some(if args.is_empty() {
        "samtools-rs view".to_string()
    } else {
        format!("samtools-rs view {}", args.join(" "))
    });
    Ok(cfg)
}

fn pg_command_line(cfg: &ViewConfig) -> &str {
    cfg.pg_cl.as_deref().unwrap_or("samtools-rs view")
}

fn maybe_append_pg(cfg: &ViewConfig, header: &mut BamHeader) {
    if !cfg.no_pg {
        header.append_pg(
            "samtools-rs",
            "samtools-rs",
            env!("CARGO_PKG_VERSION"),
            pg_command_line(cfg),
        );
    }
}

pub fn run_view(cfg: &ViewConfig) -> io::Result<()> {
    // Indexed region query path when regions are requested on a BAM file.
    if !cfg.regions.is_empty() && !cfg.header_only {
        if let Some(in_path) = cfg.input.as_deref() {
            if in_path != "-" {
                let p = Path::new(in_path);
                if let Some(bai_path) = find_bai_for_bam(p) {
                    return run_view_indexed(cfg, p, &bai_path);
                }
            }
        }
    }

    // Fast path for BAM -> BAM filtering without regions: copies raw binary header verbatim
    // without allocating per-contig String tables.
    if cfg.bam_out && cfg.regions.is_empty() && !cfg.header_only && !cfg.count_only {
        if let Some(in_path) = cfg.input.as_deref() {
            if in_path != "-" {
                let mut f = File::open(in_path)?;
                let mut magic = [0u8; 2];
                if f.read(&mut magic)? == 2 && magic == [0x1f, 0x8b] {
                    f.seek(SeekFrom::Start(0))?;
                    let mut bgzf = BgzfReader::new(f, cfg.threads)?;
                    let mut raw_hdr = BamHeader::read_raw_bgzf_header(&mut bgzf)?;
                    if !cfg.no_pg {
                        raw_hdr = BamHeader::append_pg_to_raw_bam_header(
                            &raw_hdr,
                            "samtools-rs",
                            "samtools-rs",
                            env!("CARGO_PKG_VERSION"),
                            pg_command_line(cfg),
                        )?;
                    }
                    let raw_w: Box<dyn Write + Send> = match cfg.output.as_deref() {
                        None | Some("-") => Box::new(io::stdout()),
                        Some(p) => Box::new(File::create(p)?),
                    };
                    let mut out_bw = BgzfWriter::new(raw_w, cfg.compress_level, cfg.threads)?;
                    out_bw.write_all(&raw_hdr)?;
                    let mut unsel_bw = match cfg.unselected.as_deref() {
                        Some(p) => {
                            let mut u =
                                BgzfWriter::new(File::create(p)?, cfg.compress_level, cfg.threads)?;
                            u.write_all(&raw_hdr)?;
                            Some(u)
                        }
                        None => None,
                    };
                    let mut scratch = Vec::with_capacity(4096);
                    while let Some(raw) = bgzf.next_bam_record_raw(&mut scratch)? {
                        let rec = BamRecordRef::new(raw)?;
                        if cfg.matches(rec) {
                            out_bw.write_bam_record(raw)?;
                        } else if let Some(u) = unsel_bw.as_mut() {
                            u.write_bam_record(raw)?;
                        }
                    }
                    out_bw.finish()?;
                    if let Some(u) = unsel_bw {
                        u.finish()?;
                    }
                    return Ok(());
                }
            }
        }
    }

    // Fast path for count-only without regions: skip decoding header target strings on BAM inputs.
    if cfg.count_only && cfg.regions.is_empty() && !cfg.header_only {
        let mut reader =
            AlignmentReader::open_skip_bam_header(cfg.input.as_deref(), cfg.threads, cfg.fai.as_deref())?;
        let mut count = 0u64;
        while let Some(rec) = reader.next_record()? {
            if cfg.matches(rec) {
                count += 1;
            }
        }
        let mut out: Box<dyn Write> = match cfg.output.as_deref() {
            None | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        writeln!(out, "{}", count)?;
        out.flush()?;
        return Ok(());
    }

    let mut reader = AlignmentReader::open(cfg.input.as_deref(), cfg.threads, cfg.fai.as_deref())?;
    let mut header = reader.header.clone();
    maybe_append_pg(cfg, &mut header);

    if cfg.header_only {
        let mut out: Box<dyn Write> = match cfg.output.as_deref() {
            None | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        header.write_sam(&mut out)?;
        out.flush()?;
        return Ok(());
    }

    // Parse optional linear-scan region filters when no BAI is available.
    let target_map = if !cfg.regions.is_empty() {
        Some(header.target_map())
    } else {
        None
    };
    let parsed_regions = parse_regions_against_header(&cfg.regions, &header, target_map.as_ref())?;

    if cfg.count_only {
        let mut count = 0u64;
        while let Some(rec) = reader.next_record()? {
            if !parsed_regions.is_empty() && !record_in_regions(rec, &parsed_regions) {
                continue;
            }
            if cfg.matches(rec) {
                count += 1;
            }
        }
        let mut out: Box<dyn Write> = match cfg.output.as_deref() {
            None | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        writeln!(out, "{}", count)?;
        out.flush()?;
        return Ok(());
    }

    let mut sink = RecordSink::open(
        cfg.output.as_deref(),
        cfg.bam_out,
        cfg.with_header,
        cfg.compress_level,
        cfg.threads,
        &header,
    )?;
    let mut unsel_sink = match cfg.unselected.as_deref() {
        Some(p) => Some(RecordSink::open(
            Some(p),
            cfg.bam_out,
            cfg.with_header,
            cfg.compress_level,
            cfg.threads,
            &header,
        )?),
        None => None,
    };

    while let Some(rec) = reader.next_record()? {
        if !parsed_regions.is_empty() && !record_in_regions(rec, &parsed_regions) {
            continue;
        }
        if cfg.matches(rec) {
            sink.write_record(rec, &header)?;
        } else if let Some(u) = unsel_sink.as_mut() {
            u.write_record(rec, &header)?;
        }
    }

    sink.finish()?;
    if let Some(u) = unsel_sink {
        u.finish()?;
    }
    Ok(())
}

fn parse_regions_against_header(
    regions: &[String],
    header: &BamHeader,
    target_map: Option<&std::collections::HashMap<String, i32>>,
) -> io::Result<Vec<(i32, i32, i32)>> {
    let mut out = Vec::with_capacity(regions.len());
    for reg in regions {
        if reg == "*" {
            out.push((-1, -1, i32::MAX));
            continue;
        }
        let (rname, beg_opt, end_opt) =
            parse_region_with_lookup(reg, |name| target_map.is_some_and(|m| m.contains_key(name)))?;
        let tid = target_map
            .and_then(|m| m.get(&rname).copied())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("region contig '{}' not found in header", rname),
                )
            })?;
        let rlen = header.targets[tid as usize].1 as i32;
        let beg = beg_opt.unwrap_or(0);
        let end = end_opt.unwrap_or(rlen);
        out.push((tid, beg, end));
    }
    Ok(out)
}

#[inline]
fn record_in_regions(rec: BamRecordRef<'_>, regions: &[(i32, i32, i32)]) -> bool {
    let tid = rec.ref_id();
    let pos = rec.pos();
    let end = rec.end_pos();
    for &(rtid, rbeg, rend) in regions {
        if tid == rtid {
            if rtid < 0 {
                return true;
            }
            if pos < rend && end > rbeg {
                return true;
            }
        }
    }
    false
}

fn run_view_indexed(cfg: &ViewConfig, bam_path: &Path, bai_path: &Path) -> io::Result<()> {
    let file = File::open(bam_path)?;
    let mut bgzf = BgzfReader::from_seekable_file(file)?;
    let mut header = BamHeader::read_from(&mut bgzf)?;
    maybe_append_pg(cfg, &mut header);
    let header_end_voff = bgzf.virtual_offset();
    let bai = BaiIndex::read_from_path(bai_path)?;
    let tmap = header.target_map();
    let regions = parse_regions_against_header(&cfg.regions, &header, Some(&tmap))?;

    let mut count = 0u64;
    let mut sink = if cfg.count_only {
        None
    } else {
        Some(RecordSink::open(
            cfg.output.as_deref(),
            cfg.bam_out,
            cfg.with_header,
            cfg.compress_level,
            cfg.threads,
            &header,
        )?)
    };
    let mut unsel_sink = if cfg.count_only {
        None
    } else {
        match cfg.unselected.as_deref() {
            Some(p) => Some(RecordSink::open(
                Some(p),
                cfg.bam_out,
                cfg.with_header,
                cfg.compress_level,
                cfg.threads,
                &header,
            )?),
            None => None,
        }
    };

    let mut scratch = Vec::with_capacity(4096);
    for (tid, beg, end) in regions {
        if tid < 0 {
            let mut unplaced_start = header_end_voff;
            for rf in &bai.refs {
                if rf.ref_end > unplaced_start {
                    unplaced_start = rf.ref_end;
                }
                for chunks in rf.bins.values() {
                    for &(_, cend) in chunks {
                        if cend > unplaced_start {
                            unplaced_start = cend;
                        }
                    }
                }
            }
            bgzf.seek_virtual(unplaced_start)?;
            while let Some((_, _, raw)) = bgzf.next_bam_record(&mut scratch)? {
                let rec = BamRecordRef::new(raw)?;
                if rec.ref_id() >= 0 {
                    continue;
                }
                if cfg.matches(rec) {
                    if cfg.count_only {
                        count += 1;
                    } else if let Some(s) = sink.as_mut() {
                        s.write_record(rec, &header)?;
                    }
                } else if let Some(u) = unsel_sink.as_mut() {
                    u.write_record(rec, &header)?;
                }
            }
            continue;
        }
        let chunks = bai.query_chunks(tid as usize, beg, end);
        for (cbeg, cend) in chunks {
            bgzf.seek_virtual(cbeg)?;
            while bgzf.virtual_offset() < cend {
                let Some((_, _, raw)) = bgzf.next_bam_record(&mut scratch)? else {
                    break;
                };
                let rec = BamRecordRef::new(raw)?;
                let rtid = rec.ref_id();
                if rtid != tid {
                    if rtid > tid || rtid < 0 {
                        break;
                    }
                    continue;
                }
                let rpos = rec.pos();
                if rpos >= end {
                    break;
                }
                if rec.end_pos() <= beg {
                    continue;
                }
                if cfg.matches(rec) {
                    if cfg.count_only {
                        count += 1;
                    } else if let Some(s) = sink.as_mut() {
                        s.write_record(rec, &header)?;
                    }
                } else if let Some(u) = unsel_sink.as_mut() {
                    u.write_record(rec, &header)?;
                }
            }
        }
    }

    if cfg.count_only {
        let mut out: Box<dyn Write> = match cfg.output.as_deref() {
            None | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        writeln!(out, "{}", count)?;
        out.flush()?;
    } else {
        if let Some(s) = sink {
            s.finish()?;
        }
        if let Some(u) = unsel_sink {
            u.finish()?;
        }
    }
    Ok(())
}
