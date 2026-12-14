use std::fs::File;
use std::io::{self, BufWriter, Write};

use crate::bam::{
    BamRecordRef, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY,
    SEQ_NT16_STR,
};
use crate::bgzf::BgzfWriter;
use crate::parse_flag_spec;
use crate::sam::AlignmentReader;

/// Complement lookup table indexed directly by 4-bit BAM sequence code (`=ACMGRSVTWYHKDBN`).
const SEQ_NT16_COMP: [u8; 16] = *b"=TGKCYSBAWRDMHVN";

const fn make_pair_fwd_table() -> [[u8; 2]; 256] {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0usize;
    while i < 256 {
        t[i] = [SEQ_NT16_STR[i >> 4], SEQ_NT16_STR[i & 0xf]];
        i += 1;
    }
    t
}

const fn make_pair_rev_table() -> [[u8; 2]; 256] {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0usize;
    while i < 256 {
        t[i] = [SEQ_NT16_COMP[i & 0xf], SEQ_NT16_COMP[i >> 4]];
        i += 1;
    }
    t
}

static NT16_PAIR_FWD: [[u8; 2]; 256] = make_pair_fwd_table();
static NT16_PAIR_REV: [[u8; 2]; 256] = make_pair_rev_table();

#[derive(Clone, Debug)]
pub struct FastqConfig {
    pub input: Option<String>,
    pub out_1: Option<String>,
    pub out_2: Option<String>,
    pub out_0: Option<String>,
    pub out_s: Option<String>,
    pub out_interleaved: Option<String>,
    pub req_flags: u16,
    pub excl_flags: u16,
    pub excl_all_flags: u16,
    pub append_suffix: Option<bool>,
    pub default_qual: u8,
    pub compress_level: i32,
    pub threads: usize,
}

impl Default for FastqConfig {
    fn default() -> Self {
        Self {
            input: None,
            out_1: None,
            out_2: None,
            out_0: None,
            out_s: None,
            out_interleaved: None,
            req_flags: 0,
            excl_flags: BAM_FSECONDARY | BAM_FSUPPLEMENTARY,
            excl_all_flags: 0,
            append_suffix: None,
            default_qual: 1,
            compress_level: 1,
            threads: 1,
        }
    }
}

pub fn parse_fastq_args(args: &[String]) -> io::Result<FastqConfig> {
    let mut cfg = FastqConfig::default();
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-1" => {
                i += 1;
                cfg.out_1 = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-1 requires arg"))?
                        .clone(),
                );
            }
            "-2" => {
                i += 1;
                cfg.out_2 = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-2 requires arg"))?
                        .clone(),
                );
            }
            "-0" => {
                i += 1;
                cfg.out_0 = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-0 requires arg"))?
                        .clone(),
                );
            }
            "-s" => {
                i += 1;
                cfg.out_s = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-s requires arg"))?
                        .clone(),
                );
            }
            "-o" => {
                i += 1;
                cfg.out_interleaved = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-o requires arg"))?
                        .clone(),
                );
            }
            "-f" | "--require-flags" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-f requires arg"))?;
                cfg.req_flags = parse_flag_spec(s)?;
            }
            "-F" | "--exclude-flags" | "--excl-flags" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-F requires arg"))?;
                cfg.excl_flags = parse_flag_spec(s)?;
            }
            "-G" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-G requires arg"))?;
                cfg.excl_all_flags = parse_flag_spec(s)?;
            }
            "-n" => cfg.append_suffix = Some(false),
            "-N" => cfg.append_suffix = Some(true),
            "-v" => {
                i += 1;
                cfg.default_qual = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-v requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -v"))?;
            }
            "-c" => {
                i += 1;
                cfg.compress_level = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-c requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -c"))?;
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
                    format!("unrecognized fastq option '{}'", s),
                ));
            }
            s => cfg.input = Some(s.to_string()),
        }
        i += 1;
    }
    Ok(cfg)
}

enum FastqSink {
    Plain(BufWriter<Box<dyn Write>>),
    Gzip(BgzfWriter),
}

impl FastqSink {
    fn open(path: Option<&str>, level: i32, threads: usize) -> io::Result<Self> {
        match path {
            None | Some("-") => Ok(Self::Plain(BufWriter::with_capacity(
                1024 * 1024,
                Box::new(io::stdout()),
            ))),
            Some(p) => {
                let f = File::create(p)?;
                if p.ends_with(".gz") || p.ends_with(".bgz") {
                    Ok(Self::Gzip(BgzfWriter::new(f, level, threads)?))
                } else {
                    Ok(Self::Plain(BufWriter::with_capacity(
                        1024 * 1024,
                        Box::new(f),
                    )))
                }
            }
        }
    }

    fn write_all(&mut self, data: &[u8]) -> io::Result<()> {
        match self {
            FastqSink::Plain(w) => w.write_all(data),
            FastqSink::Gzip(w) => w.write_all(data),
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            FastqSink::Plain(mut w) => w.flush(),
            FastqSink::Gzip(w) => w.finish(),
        }
    }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum ReadSlot {
    Read1,
    Read2,
    Other,
}

/// Formats a BAM alignment record as a 4-line FASTQ entry directly into `out`,
/// reverse-complementing SEQ and reversing QUAL in one pass when flag `0x10` is set.
pub fn format_fastq_record(
    rec: BamRecordRef<'_>,
    append_suffix: bool,
    default_qual: u8,
    _seq_buf: &mut Vec<u8>,
    _qual_buf: &mut Vec<u8>,
    out: &mut Vec<u8>,
) {
    out.clear();
    let flag = rec.flag();
    let slot = match flag & (BAM_FREAD1 | BAM_FREAD2) {
        BAM_FREAD1 => ReadSlot::Read1,
        BAM_FREAD2 => ReadSlot::Read2,
        _ => ReadSlot::Other,
    };

    let qname = rec.qname_bytes();
    let l_seq = rec.l_seq();
    out.reserve(qname.len() + l_seq * 2 + 12);

    out.push(b'@');
    out.extend_from_slice(qname);
    if append_suffix {
        match slot {
            ReadSlot::Read1 => out.extend_from_slice(b"/1"),
            ReadSlot::Read2 => out.extend_from_slice(b"/2"),
            ReadSlot::Other => {}
        }
    }
    out.push(b'\n');

    let seq = rec.seq_bytes();
    let qual = rec.qual_bytes();
    let is_rev = (flag & BAM_FREVERSE) != 0;

    if !is_rev {
        let full_pairs = l_seq / 2;
        let seq_start = out.len();
        out.resize(seq_start + l_seq, 0);
        let dst_seq = &mut out[seq_start..seq_start + l_seq];
        for (pair_out, &b) in dst_seq.chunks_exact_mut(2).zip(&seq[..full_pairs]) {
            let p = NT16_PAIR_FWD[b as usize];
            pair_out[0] = p[0];
            pair_out[1] = p[1];
        }
        if l_seq & 1 == 1 {
            dst_seq[l_seq - 1] = SEQ_NT16_STR[(seq[full_pairs] >> 4) as usize];
        }
        out.extend_from_slice(b"\n+\n");
        let qual_start = out.len();
        if qual.is_empty() || qual[0] == 0xff {
            let qbyte = default_qual.saturating_add(33);
            out.resize(qual_start + l_seq, qbyte);
        } else {
            let qlen = l_seq.min(qual.len());
            out.resize(qual_start + qlen, 0);
            for (d, &q) in out[qual_start..qual_start + qlen].iter_mut().zip(&qual[..qlen]) {
                *d = q.saturating_add(33);
            }
        }
    } else {
        let seq_start = out.len();
        out.resize(seq_start + l_seq, 0);
        let dst_seq = &mut out[seq_start..seq_start + l_seq];
        if l_seq > 0 {
            let full_pairs = l_seq / 2;
            let mut off = 0usize;
            if l_seq & 1 == 1 {
                dst_seq[0] = SEQ_NT16_COMP[(seq[full_pairs] >> 4) as usize];
                off = 1;
            }
            for (pair_out, &b) in dst_seq[off..].chunks_exact_mut(2).zip(seq[..full_pairs].iter().rev()) {
                let p = NT16_PAIR_REV[b as usize];
                pair_out[0] = p[0];
                pair_out[1] = p[1];
            }
        }
        out.extend_from_slice(b"\n+\n");
        let qual_start = out.len();
        if qual.is_empty() || qual[0] == 0xff {
            let qbyte = default_qual.saturating_add(33);
            out.resize(qual_start + l_seq, qbyte);
        } else {
            let qlen = l_seq.min(qual.len());
            out.resize(qual_start + qlen, 0);
            for (d, &q) in out[qual_start..qual_start + qlen]
                .iter_mut()
                .zip(qual[..qlen].iter().rev())
            {
                *d = q.saturating_add(33);
            }
        }
    }
    out.push(b'\n');
}

pub fn run_fastq(cfg: &FastqConfig) -> io::Result<()> {
    let mut reader = AlignmentReader::open_skip_bam_header(cfg.input.as_deref(), cfg.threads, None)?;
    let split_paired = cfg.out_1.is_some() || cfg.out_2.is_some();
    let append_suffix = cfg.append_suffix.unwrap_or(!split_paired);

    let mut sink_1 = match cfg.out_1.as_deref() {
        Some(p) => Some(FastqSink::open(Some(p), cfg.compress_level, cfg.threads)?),
        None => None,
    };
    let mut sink_2 = match cfg.out_2.as_deref() {
        Some(p) => Some(FastqSink::open(Some(p), cfg.compress_level, cfg.threads)?),
        None => None,
    };
    let mut sink_0 = match cfg.out_0.as_deref() {
        Some(p) => Some(FastqSink::open(Some(p), cfg.compress_level, cfg.threads)?),
        None => None,
    };
    let mut sink_s = match cfg.out_s.as_deref() {
        Some(p) => Some(FastqSink::open(Some(p), cfg.compress_level, cfg.threads)?),
        None => None,
    };
    let mut sink_default = if !split_paired || cfg.out_interleaved.is_some() {
        Some(FastqSink::open(
            cfg.out_interleaved.as_deref(),
            cfg.compress_level,
            cfg.threads,
        )?)
    } else {
        None
    };

    let mut seq_buf = Vec::with_capacity(512);
    let mut qual_buf = Vec::with_capacity(512);
    let mut fq_buf = Vec::with_capacity(1024);

    // Reusable pair lookahead buffer: avoids per-record heap allocations while matching
    // samtools fastq READ1-before-READ2 emission and singleton routing (-s).
    let mut has_pending = false;
    let mut pend_qname = Vec::with_capacity(128);
    let mut pend_slot = ReadSlot::Other;
    let mut pend_fq = Vec::with_capacity(1024);

    let flush_single = |slot: ReadSlot,
                        fq: &[u8],
                        sink_1: &mut Option<FastqSink>,
                        sink_2: &mut Option<FastqSink>,
                        sink_s: &mut Option<FastqSink>,
                        sink_default: &mut Option<FastqSink>|
     -> io::Result<()> {
        if let Some(ss) = sink_s.as_mut() {
            if split_paired {
                return ss.write_all(fq);
            }
        }
        match slot {
            ReadSlot::Read1 => {
                if let Some(s1) = sink_1.as_mut() {
                    s1.write_all(fq)?;
                } else if let Some(sd) = sink_default.as_mut() {
                    sd.write_all(fq)?;
                }
            }
            ReadSlot::Read2 => {
                if let Some(s2) = sink_2.as_mut() {
                    s2.write_all(fq)?;
                } else if let Some(sd) = sink_default.as_mut() {
                    sd.write_all(fq)?;
                }
            }
            ReadSlot::Other => {}
        }
        Ok(())
    };

    while let Some(rec) = reader.next_record()? {
        let flag = rec.flag();
        if cfg.req_flags != 0 && (flag & cfg.req_flags) != cfg.req_flags {
            continue;
        }
        if cfg.excl_flags != 0 && (flag & cfg.excl_flags) != 0 {
            continue;
        }
        if cfg.excl_all_flags != 0 && (flag & cfg.excl_all_flags) == cfg.excl_all_flags {
            continue;
        }

        let slot = match flag & (BAM_FREAD1 | BAM_FREAD2) {
            BAM_FREAD1 => ReadSlot::Read1,
            BAM_FREAD2 => ReadSlot::Read2,
            _ => ReadSlot::Other,
        };
        format_fastq_record(
            rec,
            append_suffix,
            cfg.default_qual,
            &mut seq_buf,
            &mut qual_buf,
            &mut fq_buf,
        );

        if slot == ReadSlot::Other {
            if has_pending {
                has_pending = false;
                flush_single(
                    pend_slot,
                    &pend_fq,
                    &mut sink_1,
                    &mut sink_2,
                    &mut sink_s,
                    &mut sink_default,
                )?;
            }
            if let Some(s0) = sink_0.as_mut() {
                s0.write_all(&fq_buf)?;
            } else if let Some(sd) = sink_default.as_mut() {
                sd.write_all(&fq_buf)?;
            }
            continue;
        }

        let qname = rec.qname_bytes();
        if has_pending {
            has_pending = false;
            if pend_qname.as_slice() == qname && pend_slot != slot {
                let (r1_fq, r2_fq) = match pend_slot {
                    ReadSlot::Read1 => (pend_fq.as_slice(), fq_buf.as_slice()),
                    ReadSlot::Read2 => (fq_buf.as_slice(), pend_fq.as_slice()),
                    ReadSlot::Other => unreachable!(),
                };
                if split_paired {
                    if let Some(s1) = sink_1.as_mut() {
                        s1.write_all(r1_fq)?;
                    }
                    if let Some(s2) = sink_2.as_mut() {
                        s2.write_all(r2_fq)?;
                    }
                } else if let Some(sd) = sink_default.as_mut() {
                    sd.write_all(r1_fq)?;
                    sd.write_all(r2_fq)?;
                }
                continue;
            } else {
                flush_single(
                    pend_slot,
                    &pend_fq,
                    &mut sink_1,
                    &mut sink_2,
                    &mut sink_s,
                    &mut sink_default,
                )?;
            }
        }
        pend_qname.clear();
        pend_qname.extend_from_slice(qname);
        pend_slot = slot;
        std::mem::swap(&mut pend_fq, &mut fq_buf);
        has_pending = true;
    }

    if has_pending {
        flush_single(
            pend_slot,
            &pend_fq,
            &mut sink_1,
            &mut sink_2,
            &mut sink_s,
            &mut sink_default,
        )?;
    }

    if let Some(s) = sink_1 {
        s.finish()?;
    }
    if let Some(s) = sink_2 {
        s.finish()?;
    }
    if let Some(s) = sink_0 {
        s.finish()?;
    }
    if let Some(s) = sink_s {
        s.finish()?;
    }
    if let Some(s) = sink_default {
        s.finish()?;
    }
    Ok(())
}
