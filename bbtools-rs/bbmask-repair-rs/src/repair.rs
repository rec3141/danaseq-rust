//! Paired-end FASTQ/FASTA pair synchronizer and orphan separator (`repair.sh`).

use std::collections::HashMap;
use std::io::Write;
use std::time::Instant;

use crate::cli::{check_overwrite, parse_args, parse_bool, parse_threads, parse_usize, ArgItem};
use crate::io::{
    hash_bytes, normalize_pair_key, open_output_async, write_record, write_record_parts, SeqReader,
    SeqRecord,
};

#[derive(Debug, Clone)]
pub struct RepairConfig {
    pub in1: String,
    pub in2: String,
    pub out1: String,
    pub out2: String,
    pub outs: String,
    pub repair: bool,
    pub fint: bool,
    pub toss_broken_reads: bool,
    pub allow_identical_names: bool,
    pub qin: Option<i8>,
    pub qout: Option<i8>,
    pub fasta_wrap: usize,
    pub threads: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for RepairConfig {
    fn default() -> Self {
        Self {
            in1: String::new(),
            in2: String::new(),
            out1: String::new(),
            out2: String::new(),
            outs: String::new(),
            repair: true,
            fint: false,
            toss_broken_reads: false,
            allow_identical_names: false,
            qin: None,
            qout: Some(33),
            fasta_wrap: 70,
            threads: 2,
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct RepairStats {
    pub input_reads: u64,
    pub input_bases: u64,
    pub paired_reads: u64,
    pub paired_bases: u64,
    pub singleton_reads: u64,
    pub singleton_bases: u64,
    pub broken_reads: u64,
}

/// Compact record descriptor stored inside a flat byte arena.
struct ArenaRec {
    offset: usize,
    h_len: u32,
    s_len: u32,
    q_len: u32,
    has_qual: bool,
    mate: u8,
    paired: bool,
}

/// Flat-buffer record store with an intrusive hash-chain index for low-RSS linear-time pairing.
struct RecordArena {
    data: Vec<u8>,
    recs: Vec<ArenaRec>,
    heads: HashMap<u64, u32>,
    next: Vec<u32>,
}

impl RecordArena {
    fn new() -> Self {
        Self {
            data: Vec::with_capacity(4 * 1024 * 1024),
            recs: Vec::with_capacity(65536),
            heads: HashMap::with_capacity(65536),
            next: Vec::with_capacity(65536),
        }
    }

    fn push(&mut self, rec: &SeqRecord, key: &[u8], mate: u8) -> u32 {
        let idx = self.recs.len() as u32;
        let offset = self.data.len();
        self.data.extend_from_slice(&rec.header);
        self.data.extend_from_slice(&rec.seq);
        let (has_qual, q_len) = if let Some(ref q) = rec.qual {
            self.data.extend_from_slice(q);
            (true, q.len() as u32)
        } else {
            (false, 0)
        };
        self.recs.push(ArenaRec {
            offset,
            h_len: rec.header.len() as u32,
            s_len: rec.seq.len() as u32,
            q_len,
            has_qual,
            mate,
            paired: false,
        });
        let h = hash_bytes(key);
        let prev = self.heads.insert(h, idx).unwrap_or(u32::MAX);
        self.next.push(prev);
        idx
    }

    #[inline]
    fn header(&self, idx: usize) -> &[u8] {
        let r = &self.recs[idx];
        &self.data[r.offset..r.offset + r.h_len as usize]
    }

    #[inline]
    fn parts(&self, idx: usize) -> (&[u8], &[u8], Option<&[u8]>) {
        let r = &self.recs[idx];
        let h_end = r.offset + r.h_len as usize;
        let s_end = h_end + r.s_len as usize;
        let hdr = &self.data[r.offset..h_end];
        let seq = &self.data[h_end..s_end];
        let qual = if r.has_qual {
            Some(&self.data[s_end..s_end + r.q_len as usize])
        } else {
            None
        };
        (hdr, seq, qual)
    }

    /// Find an unpaired record whose normalized base name matches `key`.
    fn find_unpaired(&self, key: &[u8]) -> Option<usize> {
        let h = hash_bytes(key);
        let mut cur = *self.heads.get(&h)?;
        while cur != u32::MAX {
            let idx = cur as usize;
            if !self.recs[idx].paired {
                let (k, _) = normalize_pair_key(self.header(idx));
                if k == key {
                    return Some(idx);
                }
            }
            cur = self.next[idx];
        }
        None
    }

    /// Find an unpaired record matching `prefix` + `.1` without allocating.
    fn find_unpaired_dot1(&self, prefix: &[u8]) -> Option<usize> {
        let mut h: u64 = 0xcbf29ce484222325;
        for &b in prefix {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
        for &b in b".1" {
            h ^= b as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
        let mut cur = *self.heads.get(&h)?;
        while cur != u32::MAX {
            let idx = cur as usize;
            if !self.recs[idx].paired {
                let (k, _) = normalize_pair_key(self.header(idx));
                if k.len() == prefix.len() + 2
                    && k.ends_with(b".1")
                    && &k[..prefix.len()] == prefix
                {
                    return Some(idx);
                }
            }
            cur = self.next[idx];
        }
        None
    }

    /// Find an unpaired record compatible with an interleaved mate `(key, mate_hint)`.
    fn find_interleaved_mate(
        &self,
        key: &[u8],
        mate_hint: Option<u8>,
        allow_identical: bool,
    ) -> Option<usize> {
        let h = hash_bytes(key);
        let mut cur = *self.heads.get(&h)?;
        while cur != u32::MAX {
            let idx = cur as usize;
            let r = &self.recs[idx];
            if !r.paired {
                let (k, existing_mate) = normalize_pair_key(self.header(idx));
                if k == key && mates_compatible(existing_mate, mate_hint, allow_identical) {
                    return Some(idx);
                }
            }
            cur = self.next[idx];
        }
        None
    }
}

#[inline]
fn mates_compatible(m1: Option<u8>, m2: Option<u8>, allow_identical: bool) -> bool {
    match (m1, m2) {
        (Some(a), Some(b)) => a != b || allow_identical,
        (Some(_), None) | (None, Some(_)) => true,
        (None, None) => allow_identical,
    }
}

fn compute_q_shift(cfg: &RepairConfig) -> i8 {
    match (cfg.qin, cfg.qout) {
        (Some(qi), Some(qo)) => qo - qi,
        _ => 0,
    }
}

/// Public entry point for programmatic testing and CLI execution.
pub fn run_repair_config(cfg: &RepairConfig) -> Result<RepairStats, String> {
    if cfg.in1.is_empty() {
        return Err("repair requires in=<file> or in1=<file>".to_string());
    }
    if cfg.out1.is_empty() {
        return Err("repair requires out=<file> or out1=<file>".to_string());
    }
    check_overwrite(&cfg.out1, cfg.overwrite)?;
    if !cfg.out2.is_empty() {
        check_overwrite(&cfg.out2, cfg.overwrite)?;
    }
    if !cfg.outs.is_empty() {
        check_overwrite(&cfg.outs, cfg.overwrite)?;
    }

    let t0 = Instant::now();
    let q_shift = compute_q_shift(cfg);
    let async_gz = cfg.threads >= 2;

    let mut out1 = open_output_async(&cfg.out1, cfg.ziplevel, false, async_gz)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.out1))?;
    let mut out2 = if !cfg.out2.is_empty() {
        Some(
            open_output_async(&cfg.out2, cfg.ziplevel, false, async_gz)
                .map_err(|e| format!("failed opening '{}': {e}", cfg.out2))?,
        )
    } else {
        None
    };
    let mut outs = if !cfg.outs.is_empty() {
        Some(
            open_output_async(&cfg.outs, cfg.ziplevel, false, async_gz)
                .map_err(|e| format!("failed opening '{}': {e}", cfg.outs))?,
        )
    } else {
        None
    };

    let out2_ref: Option<&mut dyn Write> = out2.as_mut().map(|b| &mut **b as &mut dyn Write);
    let outs_ref: Option<&mut dyn Write> = outs.as_mut().map(|b| &mut **b as &mut dyn Write);

    let stats = if !cfg.in2.is_empty() {
        run_twin_files(cfg, q_shift, &mut *out1, out2_ref, outs_ref)?
    } else if cfg.fint {
        run_fint(cfg, q_shift, &mut *out1, out2_ref, outs_ref)?
    } else {
        run_interleaved_repair(cfg, q_shift, &mut *out1, out2_ref, outs_ref)?
    };

    out1.flush().map_err(|e| format!("flush error: {e}"))?;
    if let Some(ref mut w) = out2 {
        w.flush().map_err(|e| format!("flush error: {e}"))?;
    }
    if let Some(ref mut w) = outs {
        w.flush().map_err(|e| format!("flush error: {e}"))?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "repair-rs: input={} paired={} singletons={} broken={} time={:.3}s",
        stats.input_reads,
        stats.paired_reads,
        stats.singleton_reads,
        stats.broken_reads,
        elapsed
    );

    Ok(stats)
}

fn run_twin_files(
    cfg: &RepairConfig,
    q_shift: i8,
    out1: &mut dyn Write,
    mut out2: Option<&mut dyn Write>,
    mut outs: Option<&mut dyn Write>,
) -> Result<RepairStats, String> {
    let mut stats = RepairStats::default();
    let mut arena = RecordArena::new();
    let mut r1_has_dot2 = false;

    let mut r1_reader = SeqReader::open_with_qshift(&cfg.in1, q_shift)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.in1))?;
    let mut rec = SeqRecord {
        header: Vec::new(),
        seq: Vec::new(),
        qual: None,
    };
    while r1_reader
        .next_record(&mut rec)
        .map_err(|e| format!("read error in '{}': {e}", cfg.in1))?
    {
        stats.input_reads += 1;
        stats.input_bases += rec.seq.len() as u64;
        if rec.is_broken() {
            stats.broken_reads += 1;
            if cfg.toss_broken_reads {
                continue;
            }
        }
        let (key, mate) = normalize_pair_key(&rec.header);
        if key.ends_with(b".2") {
            r1_has_dot2 = true;
        }
        arena.push(&rec, key, mate.unwrap_or(1));
    }

    let mut r2_reader = SeqReader::open_with_qshift(&cfg.in2, q_shift)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.in2))?;
    while r2_reader
        .next_record(&mut rec)
        .map_err(|e| format!("read error in '{}': {e}", cfg.in2))?
    {
        stats.input_reads += 1;
        stats.input_bases += rec.seq.len() as u64;
        if rec.is_broken() {
            stats.broken_reads += 1;
            if cfg.toss_broken_reads {
                continue;
            }
        }
        let (key, _) = normalize_pair_key(&rec.header);
        let matched_idx = arena.find_unpaired(key).or_else(|| {
            if !r1_has_dot2 && key.ends_with(b".2") && key.len() > 2 {
                arena.find_unpaired_dot1(&key[..key.len() - 2])
            } else {
                None
            }
        });

        if let Some(idx) = matched_idx {
            arena.recs[idx].paired = true;
            let (h1, s1, q1) = arena.parts(idx);
            write_record_parts(out1, h1, s1, q1, cfg.fasta_wrap)
                .map_err(|e| format!("write error: {e}"))?;
            if let Some(ref mut w2) = out2 {
                write_record(&mut **w2, &rec, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            } else {
                write_record(out1, &rec, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            }
            stats.paired_reads += 2;
            stats.paired_bases += s1.len() as u64 + rec.seq.len() as u64;
        } else {
            stats.singleton_reads += 1;
            stats.singleton_bases += rec.seq.len() as u64;
            if let Some(ref mut ws) = outs {
                write_record(&mut **ws, &rec, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            }
        }
    }

    // Emit unpaired R1 reads as singletons in original input order.
    for idx in 0..arena.recs.len() {
        if !arena.recs[idx].paired {
            let (h1, s1, q1) = arena.parts(idx);
            stats.singleton_reads += 1;
            stats.singleton_bases += s1.len() as u64;
            if let Some(ref mut ws) = outs {
                write_record_parts(&mut **ws, h1, s1, q1, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            }
        }
    }

    Ok(stats)
}

fn run_fint(
    cfg: &RepairConfig,
    q_shift: i8,
    out1: &mut dyn Write,
    mut out2: Option<&mut dyn Write>,
    mut outs: Option<&mut dyn Write>,
) -> Result<RepairStats, String> {
    let mut stats = RepairStats::default();
    let mut reader = SeqReader::open_with_qshift(&cfg.in1, q_shift)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.in1))?;
    let mut prev: Option<SeqRecord> = None;

    loop {
        let mut rec = SeqRecord {
            header: Vec::new(),
            seq: Vec::new(),
            qual: None,
        };
        if !reader
            .next_record(&mut rec)
            .map_err(|e| format!("read error: {e}"))?
        {
            break;
        }
        stats.input_reads += 1;
        stats.input_bases += rec.seq.len() as u64;
        if rec.is_broken() {
            stats.broken_reads += 1;
            if cfg.toss_broken_reads {
                continue;
            }
        }

        if let Some(p) = prev.take() {
            let (k1, m1) = normalize_pair_key(&p.header);
            let (k2, m2) = normalize_pair_key(&rec.header);
            let dot_pair = (k1.ends_with(b".1")
                && k2.ends_with(b".2")
                && k1[..k1.len() - 2] == k2[..k2.len() - 2])
                || (k1.ends_with(b".2")
                    && k2.ends_with(b".1")
                    && k1[..k1.len() - 2] == k2[..k2.len() - 2]);
            let is_pair = (k1 == k2 && mates_compatible(m1, m2, cfg.allow_identical_names))
                || dot_pair;

            if is_pair {
                let swap = m1 == Some(2) && m2 == Some(1)
                    || (dot_pair && k1.ends_with(b".2") && k2.ends_with(b".1"));
                let (r1, r2) = if swap { (&rec, &p) } else { (&p, &rec) };
                write_record(out1, r1, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
                if let Some(ref mut w2) = out2 {
                    write_record(&mut **w2, r2, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                } else {
                    write_record(out1, r2, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                }
                stats.paired_reads += 2;
                stats.paired_bases += r1.seq.len() as u64 + r2.seq.len() as u64;
            } else {
                stats.singleton_reads += 1;
                stats.singleton_bases += p.seq.len() as u64;
                if let Some(ref mut ws) = outs {
                    write_record(&mut **ws, &p, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                }
                prev = Some(rec);
            }
        } else {
            prev = Some(rec);
        }
    }

    if let Some(p) = prev {
        stats.singleton_reads += 1;
        stats.singleton_bases += p.seq.len() as u64;
        if let Some(ref mut ws) = outs {
            write_record(&mut **ws, &p, cfg.fasta_wrap)
                .map_err(|e| format!("write error: {e}"))?;
        }
    }

    Ok(stats)
}

fn run_interleaved_repair(
    cfg: &RepairConfig,
    q_shift: i8,
    out1: &mut dyn Write,
    mut out2: Option<&mut dyn Write>,
    mut outs: Option<&mut dyn Write>,
) -> Result<RepairStats, String> {
    let mut stats = RepairStats::default();
    let mut arena = RecordArena::new();
    let mut reader = SeqReader::open_with_qshift(&cfg.in1, q_shift)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.in1))?;
    let mut rec = SeqRecord {
        header: Vec::new(),
        seq: Vec::new(),
        qual: None,
    };

    while reader
        .next_record(&mut rec)
        .map_err(|e| format!("read error: {e}"))?
    {
        stats.input_reads += 1;
        stats.input_bases += rec.seq.len() as u64;
        if rec.is_broken() {
            stats.broken_reads += 1;
            if cfg.toss_broken_reads {
                continue;
            }
        }
        let (key, mate_hint) = normalize_pair_key(&rec.header);
        if let Some(idx) = arena.find_interleaved_mate(key, mate_hint, cfg.allow_identical_names) {
            arena.recs[idx].paired = true;
            let prev_mate = arena.recs[idx].mate;
            let (h_prev, s_prev, q_prev) = arena.parts(idx);
            let cur_is_r1 = mate_hint == Some(1) && prev_mate == 2;
            if cur_is_r1 {
                write_record(out1, &rec, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
                if let Some(ref mut w2) = out2 {
                    write_record_parts(&mut **w2, h_prev, s_prev, q_prev, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                } else {
                    write_record_parts(out1, h_prev, s_prev, q_prev, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                }
            } else {
                write_record_parts(out1, h_prev, s_prev, q_prev, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
                if let Some(ref mut w2) = out2 {
                    write_record(&mut **w2, &rec, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                } else {
                    write_record(out1, &rec, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                }
            }
            stats.paired_reads += 2;
            stats.paired_bases += s_prev.len() as u64 + rec.seq.len() as u64;
        } else {
            arena.push(&rec, key, mate_hint.unwrap_or(0));
        }
    }

    for idx in 0..arena.recs.len() {
        if !arena.recs[idx].paired {
            let (h, s, q) = arena.parts(idx);
            stats.singleton_reads += 1;
            stats.singleton_bases += s.len() as u64;
            if let Some(ref mut ws) = outs {
                write_record_parts(&mut **ws, h, s, q, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            }
        }
    }

    Ok(stats)
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = RepairConfig::default();

    for item in parse_args(args) {
        match item {
            ArgItem::Flag(f) => match f.as_str() {
                "help" => {
                    print_help();
                    return Ok(());
                }
                _ => return Err(format!("unknown repair flag: --{f}")),
            },
            ArgItem::Kv { key, val } => match key.as_str() {
                "in" | "in1" => cfg.in1 = val,
                "in2" => cfg.in2 = val,
                "out" | "out1" => cfg.out1 = val,
                "out2" => cfg.out2 = val,
                "outs" | "outsingle" => cfg.outs = val,
                "repair" | "rp" => cfg.repair = parse_bool(&val)?,
                "fint" | "fixinterleaving" => cfg.fint = parse_bool(&val)?,
                "tossbrokenreads" | "tbr" => cfg.toss_broken_reads = parse_bool(&val)?,
                "ain" | "allowidenticalnames" => cfg.allow_identical_names = parse_bool(&val)?,
                "qin" => {
                    cfg.qin = if val.eq_ignore_ascii_case("auto") {
                        None
                    } else {
                        Some(parse_usize(&val, "qin")? as i8)
                    };
                }
                "qout" => {
                    cfg.qout = if val.eq_ignore_ascii_case("auto") {
                        None
                    } else {
                        Some(parse_usize(&val, "qout")? as i8)
                    };
                }
                "fastawrap" => cfg.fasta_wrap = parse_usize(&val, "fastawrap")?,
                "overwrite" | "ow" => cfg.overwrite = parse_bool(&val)?,
                "ziplevel" | "zl" => cfg.ziplevel = parse_usize(&val, "ziplevel")? as i32,
                "threads" | "t" => cfg.threads = parse_threads(&val)?,
                "showspeed" | "ss" | "pigz" | "unpigz" | "int" => {}
                _ => return Err(format!("unknown repair parameter: {key}={val}")),
            },
            ArgItem::Positional(p) => {
                if p.eq_ignore_ascii_case("rp") || p.eq_ignore_ascii_case("repair") {
                    cfg.repair = true;
                } else if p.eq_ignore_ascii_case("fint") {
                    cfg.fint = true;
                } else if cfg.in1.is_empty() {
                    cfg.in1 = p;
                } else if cfg.out1.is_empty() {
                    cfg.out1 = p;
                } else {
                    return Err(format!("unexpected positional argument: {p}"));
                }
            }
        }
    }

    run_repair_config(&cfg).map(|_| ())
}

fn print_help() {
    eprintln!(
        "Usage: repair in1=<r1.fq[.gz]> in2=<r2.fq[.gz]> out1=<o1.fq[.gz]> out2=<o2.fq[.gz]> outs=<singletons.fq[.gz]>\n\
         \n\
         Options:\n\
           repair=t (rp)         Full out-of-order pair synchronization by normalized read name\n\
           fint=f                Fix interleaved single-file stream in O(1) memory\n\
           tossbrokenreads=f     Skip FASTQ records with mismatched base/quality lengths\n\
           ain=f                 Allow identical read names without /1 /2 or 1: 2: hints\n\
           qout=33               Output quality offset (33, 64, or auto)\n\
           ow=t, zl=2            Overwrite output, gzip compression level"
    );
}
