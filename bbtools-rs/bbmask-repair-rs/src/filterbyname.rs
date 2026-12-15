//! Streaming exact, prefix, and substring sequence subsetting and exclusion (`filterbyname.sh`).

use std::collections::HashSet;
use std::io::{BufRead, Write};
use std::path::Path;
use std::time::Instant;

use crate::cli::{
    check_overwrite, parse_args, parse_bool, parse_isize, parse_usize, ArgItem,
};
use crate::io::{
    first_token, normalize_pair_key, open_input, open_output, write_record_parts, SeqReader,
    SeqRecord,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubstringMode {
    Off,
    Bidirectional,
    NameInHeader,
    HeaderInName,
}

#[derive(Debug, Clone)]
pub struct FilterByNameConfig {
    pub in1: String,
    pub in2: String,
    pub out1: String,
    pub out2: String,
    pub names_spec: Vec<String>,
    pub include: bool,
    pub substring: SubstringMode,
    pub prefix: bool,
    pub case_sensitive: bool,
    pub ignore_junk: bool,
    pub truncate_header_symbol: bool,
    pub truncate_whitespace: bool,
    pub interleaved: bool,
    pub min_len: usize,
    pub from: isize,
    pub to: isize,
    pub fasta_wrap: usize,
    pub overwrite: bool,
    pub append: bool,
    pub ziplevel: i32,
}

impl Default for FilterByNameConfig {
    fn default() -> Self {
        Self {
            in1: String::new(),
            in2: String::new(),
            out1: String::new(),
            out2: String::new(),
            names_spec: Vec::new(),
            include: false,
            substring: SubstringMode::Off,
            prefix: false,
            case_sensitive: true,
            ignore_junk: true,
            truncate_header_symbol: false,
            truncate_whitespace: false,
            interleaved: false,
            min_len: 0,
            from: -1,
            to: -1,
            fasta_wrap: 70,
            overwrite: true,
            append: false,
            ziplevel: 4,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct FilterByNameStats {
    pub reads_in: u64,
    pub bases_in: u64,
    pub reads_out: u64,
    pub bases_out: u64,
    pub names_loaded: usize,
}

struct NameMatcher {
    exact_set: HashSet<Vec<u8>>,
    prefixes: Vec<Vec<u8>>,
    patterns: Vec<Vec<u8>>,
    substring: SubstringMode,
    prefix: bool,
    case_sensitive: bool,
    ignore_junk: bool,
}

impl NameMatcher {
    fn build(cfg: &FilterByNameConfig) -> Result<Self, String> {
        let mut raw_names: Vec<Vec<u8>> = Vec::new();
        for spec in &cfg.names_spec {
            if spec.is_empty() {
                continue;
            }
            if Path::new(spec).is_file() {
                load_names_file(spec, cfg, &mut raw_names)?;
            } else {
                let mut v = spec.as_bytes().to_vec();
                clean_name(&mut v, cfg);
                if !v.is_empty() {
                    raw_names.push(v);
                }
            }
        }

        let mut exact_set = HashSet::with_capacity(raw_names.len() * 2);
        let mut patterns = Vec::with_capacity(raw_names.len());
        let mut prefixes = Vec::new();

        for mut name in raw_names {
            if !cfg.case_sensitive {
                name.make_ascii_lowercase();
            }
            if cfg.substring != SubstringMode::Off {
                patterns.push(name.clone());
            }
            if cfg.prefix {
                prefixes.push(name.clone());
            }
            if cfg.ignore_junk {
                let tok = first_token(&name).to_vec();
                let (base, _) = normalize_pair_key(&name);
                if base.len() != tok.len() {
                    exact_set.insert(base.to_vec());
                }
                if tok.len() != name.len() {
                    exact_set.insert(tok);
                }
            }
            exact_set.insert(name);
        }

        if cfg.prefix {
            prefixes.sort();
            prefixes.dedup();
            // Prune redundant longer prefixes already covered by a shorter prefix.
            let mut pruned: Vec<Vec<u8>> = Vec::with_capacity(prefixes.len());
            for p in prefixes {
                if let Some(prev) = pruned.last() {
                    if p.starts_with(prev) {
                        continue;
                    }
                }
                pruned.push(p);
            }
            prefixes = pruned;
        }

        Ok(Self {
            exact_set,
            prefixes,
            patterns,
            substring: cfg.substring,
            prefix: cfg.prefix,
            case_sensitive: cfg.case_sensitive,
            ignore_junk: cfg.ignore_junk,
        })
    }

    fn count(&self) -> usize {
        if self.substring != SubstringMode::Off {
            self.patterns.len()
        } else if self.prefix {
            self.prefixes.len()
        } else {
            self.exact_set.len()
        }
    }

    fn matches(&self, header: &[u8], scratch: &mut Vec<u8>) -> bool {
        let h_slice: &[u8] = if self.case_sensitive {
            header
        } else {
            scratch.clear();
            scratch.extend_from_slice(header);
            scratch.make_ascii_lowercase();
            scratch.as_slice()
        };

        if self.substring != SubstringMode::Off {
            let tok = if self.ignore_junk {
                first_token(h_slice)
            } else {
                h_slice
            };
            for pat in &self.patterns {
                let hit = match self.substring {
                    SubstringMode::NameInHeader => contains_subslice(h_slice, pat),
                    SubstringMode::HeaderInName => {
                        contains_subslice(pat, h_slice) || contains_subslice(pat, tok)
                    }
                    SubstringMode::Bidirectional => {
                        contains_subslice(h_slice, pat)
                            || contains_subslice(pat, h_slice)
                            || contains_subslice(pat, tok)
                    }
                    SubstringMode::Off => false,
                };
                if hit {
                    return true;
                }
            }
            return false;
        }

        if self.prefix {
            // Binary search for the largest prefix <= h_slice.
            let idx = self.prefixes.partition_point(|p| p.as_slice() <= h_slice);
            if idx > 0 && h_slice.starts_with(&self.prefixes[idx - 1]) {
                return true;
            }
            return false;
        }

        if self.exact_set.contains(h_slice) {
            return true;
        }
        if self.ignore_junk {
            let tok = first_token(h_slice);
            if tok.len() != h_slice.len() && self.exact_set.contains(tok) {
                return true;
            }
            let (base, _) = normalize_pair_key(h_slice);
            if base.len() != tok.len() && self.exact_set.contains(base) {
                return true;
            }
        }
        false
    }
}

#[inline]
fn contains_subslice(haystack: &[u8], needle: &[u8]) -> bool {
    if needle.is_empty() {
        return true;
    }
    if needle.len() > haystack.len() {
        return false;
    }
    let first = needle[0];
    let last_start = haystack.len() - needle.len();
    let mut i = 0usize;
    while i <= last_start {
        if haystack[i] == first && &haystack[i..i + needle.len()] == needle {
            return true;
        }
        i += 1;
    }
    false
}

fn clean_name(v: &mut Vec<u8>, cfg: &FilterByNameConfig) {
    while matches!(v.last(), Some(b'\n' | b'\r')) {
        v.pop();
    }
    if cfg.ignore_junk || cfg.truncate_whitespace {
        while matches!(v.last(), Some(b' ' | b'\t')) {
            v.pop();
        }
        let lead = v.iter().take_while(|&&b| b == b' ' || b == b'\t').count();
        if lead > 0 {
            v.drain(..lead);
        }
    }
    if (cfg.ignore_junk || cfg.truncate_header_symbol)
        && matches!(v.first(), Some(b'>' | b'@'))
    {
        v.remove(0);
    }
}

fn load_names_file(
    path: &str,
    cfg: &FilterByNameConfig,
    out: &mut Vec<Vec<u8>>,
) -> Result<(), String> {
    let mut reader = open_input(path).map_err(|e| format!("failed opening names '{path}': {e}"))?;
    let mut lines: Vec<Vec<u8>> = Vec::new();
    let mut buf = Vec::with_capacity(256);
    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("failed reading names '{path}': {e}"))?;
        if n == 0 {
            break;
        }
        while matches!(buf.last(), Some(b'\n' | b'\r')) {
            buf.pop();
        }
        if !buf.is_empty() {
            lines.push(buf.clone());
        }
    }
    if lines.is_empty() {
        return Ok(());
    }

    // Detect FASTA / FASTQ names files automatically.
    let lower = path.to_ascii_lowercase();
    let is_fasta_file = lines[0][0] == b'>'
        && (lower.ends_with(".fa")
            || lower.ends_with(".fasta")
            || lower.ends_with(".fna")
            || lower.ends_with(".fa.gz")
            || lower.ends_with(".fasta.gz"));
    let is_fastq_file = lines[0][0] == b'@'
        && (lower.ends_with(".fq")
            || lower.ends_with(".fastq")
            || lower.ends_with(".fq.gz")
            || lower.ends_with(".fastq.gz"));

    if is_fasta_file {
        for mut l in lines {
            if l.first() == Some(&b'>') {
                l.remove(0);
                clean_name(&mut l, cfg);
                if !l.is_empty() {
                    out.push(l);
                }
            }
        }
    } else if is_fastq_file {
        for (idx, mut l) in lines.into_iter().enumerate() {
            if idx % 4 == 0 && l.first() == Some(&b'@') {
                l.remove(0);
                clean_name(&mut l, cfg);
                if !l.is_empty() {
                    out.push(l);
                }
            }
        }
    } else {
        for mut l in lines {
            clean_name(&mut l, cfg);
            if !l.is_empty() {
                out.push(l);
            }
        }
    }
    Ok(())
}

fn slice_record<'a>(
    rec: &'a SeqRecord,
    cfg: &FilterByNameConfig,
) -> (&'a [u8], Option<&'a [u8]>) {
    if cfg.from < 0 && cfg.to < 0 {
        return (&rec.seq, rec.qual.as_deref());
    }
    let len = rec.seq.len();
    let s = if cfg.from >= 0 {
        (cfg.from as usize).min(len)
    } else {
        0
    };
    let e = if cfg.to >= 0 {
        ((cfg.to as usize) + 1).min(len)
    } else {
        len
    };
    if s >= e {
        return (&[], rec.qual.as_ref().map(|_| &[][..]));
    }
    (&rec.seq[s..e], rec.qual.as_ref().map(|q| &q[s..e]))
}

pub fn run_filterbyname_config(cfg: &FilterByNameConfig) -> Result<FilterByNameStats, String> {
    if cfg.in1.is_empty() {
        return Err("filterbyname requires in=<file>".to_string());
    }
    if cfg.out1.is_empty() {
        return Err("filterbyname requires out=<file>".to_string());
    }
    if !cfg.append {
        check_overwrite(&cfg.out1, cfg.overwrite)?;
        if !cfg.out2.is_empty() {
            check_overwrite(&cfg.out2, cfg.overwrite)?;
        }
    }

    let t0 = Instant::now();
    let matcher = NameMatcher::build(cfg)?;
    let mut stats = FilterByNameStats {
        names_loaded: matcher.count(),
        ..Default::default()
    };

    let mut r1 = SeqReader::open(&cfg.in1)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.in1))?;
    let mut r2 = if !cfg.in2.is_empty() {
        Some(
            SeqReader::open(&cfg.in2)
                .map_err(|e| format!("failed opening '{}': {e}", cfg.in2))?,
        )
    } else {
        None
    };

    let mut w1 = open_output(&cfg.out1, cfg.ziplevel, cfg.append)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.out1))?;
    let mut w2 = if !cfg.out2.is_empty() {
        Some(
            open_output(&cfg.out2, cfg.ziplevel, cfg.append)
                .map_err(|e| format!("failed opening '{}': {e}", cfg.out2))?,
        )
    } else {
        None
    };

    let mut rec1 = SeqRecord {
        header: Vec::new(),
        seq: Vec::new(),
        qual: None,
    };
    let mut rec2 = SeqRecord {
        header: Vec::new(),
        seq: Vec::new(),
        qual: None,
    };
    let mut scratch = Vec::with_capacity(256);

    if let Some(ref mut reader2) = r2 {
        loop {
            let has1 = r1
                .next_record(&mut rec1)
                .map_err(|e| format!("read error in '{}': {e}", cfg.in1))?;
            let has2 = reader2
                .next_record(&mut rec2)
                .map_err(|e| format!("read error in '{}': {e}", cfg.in2))?;
            if !has1 && !has2 {
                break;
            }
            if !has1 || !has2 {
                return Err("paired inputs in1 and in2 have different record counts".to_string());
            }
            stats.reads_in += 2;
            stats.bases_in += rec1.seq.len() as u64 + rec2.seq.len() as u64;

            let hit = matcher.matches(&rec1.header, &mut scratch)
                || matcher.matches(&rec2.header, &mut scratch);
            let keep = if cfg.include { hit } else { !hit };
            let len_ok = rec1.seq.len() >= cfg.min_len || rec2.seq.len() >= cfg.min_len;
            if keep && len_ok {
                let (s1, q1) = slice_record(&rec1, cfg);
                let (s2, q2) = slice_record(&rec2, cfg);
                write_record_parts(&mut *w1, &rec1.header, s1, q1, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
                if let Some(ref mut writer2) = w2 {
                    write_record_parts(&mut **writer2, &rec2.header, s2, q2, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                } else {
                    write_record_parts(&mut *w1, &rec2.header, s2, q2, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                }
                stats.reads_out += 2;
                stats.bases_out += s1.len() as u64 + s2.len() as u64;
            }
        }
    } else if cfg.interleaved {
        while r1
            .next_record(&mut rec1)
            .map_err(|e| format!("read error: {e}"))?
        {
            let has2 = r1
                .next_record(&mut rec2)
                .map_err(|e| format!("read error: {e}"))?;
            stats.reads_in += 1 + u64::from(has2);
            stats.bases_in += rec1.seq.len() as u64 + if has2 { rec2.seq.len() as u64 } else { 0 };
            let hit = matcher.matches(&rec1.header, &mut scratch)
                || (has2 && matcher.matches(&rec2.header, &mut scratch));
            let keep = if cfg.include { hit } else { !hit };
            if keep {
                if has2 {
                    // Keep or drop both mates together so interleaved output stays synchronized.
                    let len_ok = rec1.seq.len() >= cfg.min_len || rec2.seq.len() >= cfg.min_len;
                    if len_ok {
                        let (s1, q1) = slice_record(&rec1, cfg);
                        let (s2, q2) = slice_record(&rec2, cfg);
                        write_record_parts(&mut *w1, &rec1.header, s1, q1, cfg.fasta_wrap)
                            .map_err(|e| format!("write error: {e}"))?;
                        if let Some(ref mut writer2) = w2 {
                            write_record_parts(&mut **writer2, &rec2.header, s2, q2, cfg.fasta_wrap)
                                .map_err(|e| format!("write error: {e}"))?;
                        } else {
                            write_record_parts(&mut *w1, &rec2.header, s2, q2, cfg.fasta_wrap)
                                .map_err(|e| format!("write error: {e}"))?;
                        }
                        stats.reads_out += 2;
                        stats.bases_out += s1.len() as u64 + s2.len() as u64;
                    }
                } else if rec1.seq.len() >= cfg.min_len {
                    let (s1, q1) = slice_record(&rec1, cfg);
                    write_record_parts(&mut *w1, &rec1.header, s1, q1, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                    stats.reads_out += 1;
                    stats.bases_out += s1.len() as u64;
                }
            }
        }
    } else {
        while r1
            .next_record(&mut rec1)
            .map_err(|e| format!("read error: {e}"))?
        {
            stats.reads_in += 1;
            stats.bases_in += rec1.seq.len() as u64;
            let hit = matcher.matches(&rec1.header, &mut scratch);
            let keep = if cfg.include { hit } else { !hit };
            if keep && rec1.seq.len() >= cfg.min_len {
                let (s1, q1) = slice_record(&rec1, cfg);
                write_record_parts(&mut *w1, &rec1.header, s1, q1, cfg.fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
                stats.reads_out += 1;
                stats.bases_out += s1.len() as u64;
            }
        }
    }

    w1.flush().map_err(|e| format!("flush error: {e}"))?;
    if let Some(ref mut writer2) = w2 {
        writer2.flush().map_err(|e| format!("flush error: {e}"))?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "filterbyname-rs: in={} out={} names={} include={} time={:.3}s",
        stats.reads_in, stats.reads_out, stats.names_loaded, cfg.include, elapsed
    );

    Ok(stats)
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = FilterByNameConfig::default();

    for item in parse_args(args) {
        match item {
            ArgItem::Flag(f) => match f.as_str() {
                "help" => {
                    print_help();
                    return Ok(());
                }
                "include" => cfg.include = true,
                "prefix" => cfg.prefix = true,
                _ => return Err(format!("unknown filterbyname flag: --{f}")),
            },
            ArgItem::Kv { key, val } => match key.as_str() {
                "in" | "in1" => cfg.in1 = val,
                "in2" => cfg.in2 = val,
                "out" | "out1" => cfg.out1 = val,
                "out2" => cfg.out2 = val,
                "names" => {
                    for s in val.split(',') {
                        if !s.is_empty() {
                            cfg.names_spec.push(s.to_string());
                        }
                    }
                }
                "include" => cfg.include = parse_bool(&val)?,
                "substring" => {
                    cfg.substring = match val.to_ascii_lowercase().as_str() {
                        "f" | "false" | "0" => SubstringMode::Off,
                        "t" | "true" | "1" => SubstringMode::Bidirectional,
                        "name" => SubstringMode::NameInHeader,
                        "header" => SubstringMode::HeaderInName,
                        _ => return Err(format!("invalid substring mode: '{val}'")),
                    };
                }
                "prefix" => cfg.prefix = parse_bool(&val)?,
                "case" | "casesensitive" => cfg.case_sensitive = parse_bool(&val)?,
                "ignorejunk" => cfg.ignore_junk = parse_bool(&val)?,
                "ths" | "truncateheadersymbol" => cfg.truncate_header_symbol = parse_bool(&val)?,
                "tws" | "truncatewhitespace" => cfg.truncate_whitespace = parse_bool(&val)?,
                "truncate" => {
                    let b = parse_bool(&val)?;
                    cfg.truncate_header_symbol = b;
                    cfg.truncate_whitespace = b;
                }
                "int" | "interleaved" => cfg.interleaved = parse_bool(&val)?,
                "minlen" => cfg.min_len = parse_usize(&val, "minlen")?,
                "from" => cfg.from = parse_isize(&val, "from")?,
                "to" => cfg.to = parse_isize(&val, "to")?,
                "range" => {
                    if let Some((a, b)) = val.split_once('-').or_else(|| val.split_once(':')) {
                        cfg.from = parse_isize(a, "range.from")?;
                        cfg.to = parse_isize(b, "range.to")?;
                    } else {
                        return Err(format!("invalid range format: '{val}'"));
                    }
                }
                "fastawrap" => cfg.fasta_wrap = parse_usize(&val, "fastawrap")?,
                "overwrite" | "ow" => cfg.overwrite = parse_bool(&val)?,
                "app" | "append" => cfg.append = parse_bool(&val)?,
                "ziplevel" | "zl" => cfg.ziplevel = parse_usize(&val, "ziplevel")? as i32,
                "threads" | "t" | "pigz" | "unpigz" => {}
                _ => return Err(format!("unknown filterbyname parameter: {key}={val}")),
            },
            ArgItem::Positional(p) => {
                if cfg.in1.is_empty() {
                    cfg.in1 = p;
                } else if cfg.out1.is_empty() {
                    cfg.out1 = p;
                } else {
                    return Err(format!("unexpected positional argument: {p}"));
                }
            }
        }
    }

    run_filterbyname_config(&cfg).map(|_| ())
}

fn print_help() {
    eprintln!(
        "Usage: filterbyname in=<file> [in2=<file2>] out=<out> [out2=<out2>] names=<file_or_list> include=<t|f>\n\
         \n\
         Options:\n\
           names=<file|a,b,c>    Names file or comma-separated list\n\
           include=f             Keep matching reads (t) or exclude them (f)\n\
           substring=f           Match mode: f, t, name, or header\n\
           prefix=f              Match names as header prefixes\n\
           ignorejunk=t          Strip leading @/> and match first whitespace token\n\
           case=t                Case-sensitive matching\n\
           ow=t, zl=4            Overwrite output, gzip compression level"
    );
}
