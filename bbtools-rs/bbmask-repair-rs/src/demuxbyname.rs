//! High-throughput barcode, prefix, suffix, and header-token demultiplexer (`demuxbyname.sh`).

use std::collections::{HashMap, HashSet, VecDeque};
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::{Component, Path, PathBuf};
use std::time::Instant;

use crate::cli::{
    check_overwrite, is_stdout_spec, parse_args, parse_bool, parse_delimiter, parse_isize,
    parse_usize, ArgItem, Delimiter,
};
use crate::io::{
    hash_bytes, open_input, open_output, write_record, OutputWriter, SeqReader, SeqRecord,
};

const MAX_OPEN_WRITERS: usize = 96;

#[derive(Debug, Clone)]
pub struct DemuxConfig {
    pub in1: String,
    pub in2: String,
    pub out1: String,
    pub out2: String,
    pub outu1: String,
    pub outu2: String,
    pub stats_path: String,
    pub names_spec: Vec<String>,
    pub prefix_mode: bool,
    pub barcode_mode: bool,
    pub header_mode: bool,
    pub substring_mode: bool,
    pub delimiter: Option<Delimiter>,
    pub column: isize,
    pub length: usize,
    pub hdist: usize,
    pub fasta_wrap: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for DemuxConfig {
    fn default() -> Self {
        Self {
            in1: String::new(),
            in2: String::new(),
            out1: String::new(),
            out2: String::new(),
            outu1: String::new(),
            outu2: String::new(),
            stats_path: String::new(),
            names_spec: Vec::new(),
            prefix_mode: true,
            barcode_mode: false,
            header_mode: false,
            substring_mode: false,
            delimiter: None,
            column: -1,
            length: 0,
            hdist: 0,
            fasta_wrap: 70,
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct DemuxStats {
    pub total_reads: u64,
    pub total_bases: u64,
    pub matched_reads: u64,
    pub matched_bases: u64,
    pub unmatched_reads: u64,
    pub unmatched_bases: u64,
    pub bin_counts: Vec<(String, u64, u64)>,
}

struct BinMatcher {
    fixed_names: bool,
    names: Vec<String>,
    used_sanitized: HashSet<String>,
    exact_map: HashMap<Vec<u8>, usize>,
    h1_map: HashMap<Vec<u8>, Option<usize>>,
    name_lengths: Vec<usize>,
    hdist: usize,
}

impl BinMatcher {
    fn alloc_unique_sanitized(used: &mut HashSet<String>, key: &[u8]) -> String {
        let base = sanitize_bin_name(key);
        if used.insert(base.clone()) {
            return base;
        }
        let h = hash_bytes(key) & 0xffff_ffff;
        let cand = format!("{base}_{h:08x}");
        if used.insert(cand.clone()) {
            return cand;
        }
        let mut suffix = 2u32;
        loop {
            let next = format!("{base}_{h:08x}_{suffix}");
            if used.insert(next.clone()) {
                return next;
            }
            suffix += 1;
        }
    }

    fn new(raw_names: Vec<String>, hdist: usize) -> Self {
        let fixed_names = !raw_names.is_empty();
        let mut exact_map = HashMap::with_capacity(raw_names.len() * 2);
        let mut len_set = Vec::new();
        let mut used_sanitized = HashSet::with_capacity(raw_names.len() * 2);
        let mut names = Vec::with_capacity(raw_names.len());
        for (idx, name) in raw_names.iter().enumerate() {
            let b = name.as_bytes().to_vec();
            if !len_set.contains(&b.len()) {
                len_set.push(b.len());
            }
            exact_map.entry(b).or_insert(idx);
            names.push(Self::alloc_unique_sanitized(&mut used_sanitized, name.as_bytes()));
        }
        // Sort descending so longest prefix/suffix wins first.
        len_set.sort_by(|a, b| b.cmp(a));

        let mut h1_map: HashMap<Vec<u8>, Option<usize>> = HashMap::new();
        if fixed_names && hdist >= 1 {
            // Generate all single-substitution Hamming-1 neighbors with ambiguity detection.
            let alphabet_dna = b"ACGTN";
            for (idx, name) in raw_names.iter().enumerate() {
                let orig = name.as_bytes();
                let is_dna = orig.iter().all(|c| {
                    matches!(
                        c,
                        b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' | b'+'
                            | b'-'
                    )
                });
                let mut variant = orig.to_vec();
                for pos in 0..orig.len() {
                    let orig_c = orig[pos];
                    if orig_c == b'+' || orig_c == b'-' {
                        continue;
                    }
                    let candidates: &[u8] = if is_dna {
                        alphabet_dna
                    } else {
                        b"ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz_-"
                    };
                    for &sub in candidates {
                        if sub == orig_c {
                            continue;
                        }
                        variant[pos] = sub;
                        if exact_map.contains_key(&variant) {
                            continue;
                        }
                        h1_map
                            .entry(variant.clone())
                            .and_modify(|slot| {
                                if *slot != Some(idx) {
                                    *slot = None;
                                }
                            })
                            .or_insert(Some(idx));
                    }
                    variant[pos] = orig_c;
                }
            }
        }

        Self {
            fixed_names,
            names,
            used_sanitized,
            exact_map,
            h1_map,
            name_lengths: len_set,
            hdist,
        }
    }

    fn lookup_exact_or_h1(&self, key: &[u8]) -> Option<usize> {
        if let Some(&idx) = self.exact_map.get(key) {
            return Some(idx);
        }
        if self.hdist >= 1 {
            if let Some(&Some(idx)) = self.h1_map.get(key) {
                return Some(idx);
            }
        }
        None
    }

    fn match_or_register(&mut self, key: &[u8]) -> Option<usize> {
        if self.fixed_names {
            self.lookup_exact_or_h1(key)
        } else {
            if key.is_empty() {
                return None;
            }
            if let Some(&idx) = self.exact_map.get(key) {
                return Some(idx);
            }
            let idx = self.names.len();
            let s = Self::alloc_unique_sanitized(&mut self.used_sanitized, key);
            self.names.push(s);
            self.exact_map.insert(key.to_vec(), idx);
            Some(idx)
        }
    }
}

fn sanitize_bin_name(key: &[u8]) -> String {
    let mut s = String::with_capacity(key.len());
    for &b in key {
        if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.' | b'+') {
            s.push(b as char);
        } else {
            s.push('_');
        }
    }
    if s.is_empty() {
        "empty".to_string()
    } else {
        s
    }
}

/// Extract demux key token from a read header according to CLI mode.
fn extract_key<'a>(header: &'a [u8], cfg: &DemuxConfig) -> Option<&'a [u8]> {
    if cfg.barcode_mode {
        // Illumina header: `@INST:...:TILE:X:Y 1:N:0:ACGTTGGT+TGACGCAT`
        let last_colon = header.iter().rposition(|&b| b == b':')?;
        let bc = &header[last_colon + 1..];
        if bc.is_empty() {
            return None;
        }
        return Some(if cfg.length > 0 && bc.len() > cfg.length {
            if cfg.prefix_mode {
                &bc[..cfg.length]
            } else {
                &bc[bc.len() - cfg.length..]
            }
        } else {
            bc
        });
    }

    if cfg.header_mode {
        return Some(header);
    }

    if let Some(ref delim) = cfg.delimiter {
        let tok = split_select(header, delim, cfg.column, cfg.prefix_mode)?;
        if cfg.length > 0 {
            if tok.len() < cfg.length {
                return None;
            }
            return Some(if cfg.prefix_mode {
                &tok[..cfg.length]
            } else {
                &tok[tok.len() - cfg.length..]
            });
        }
        return Some(tok);
    }

    if cfg.length > 0 {
        if header.len() < cfg.length {
            return None;
        }
        return Some(if cfg.prefix_mode {
            &header[..cfg.length]
        } else {
            &header[header.len() - cfg.length..]
        });
    }

    None
}

fn split_select<'a>(
    header: &'a [u8],
    delim: &Delimiter,
    column: isize,
    prefix_mode: bool,
) -> Option<&'a [u8]> {
    match delim {
        Delimiter::Whitespace => {
            if column > 0 {
                let target = (column - 1) as usize;
                let mut idx = 0usize;
                let mut i = 0usize;
                let n = header.len();
                while i < n {
                    while i < n && (header[i] == b' ' || header[i] == b'\t') {
                        i += 1;
                    }
                    if i >= n {
                        break;
                    }
                    let start = i;
                    while i < n && header[i] != b' ' && header[i] != b'\t' {
                        i += 1;
                    }
                    if idx == target {
                        return Some(&header[start..i]);
                    }
                    idx += 1;
                }
                None
            } else if prefix_mode {
                let mut i = 0usize;
                while i < header.len() && (header[i] == b' ' || header[i] == b'\t') {
                    i += 1;
                }
                let start = i;
                while i < header.len() && header[i] != b' ' && header[i] != b'\t' {
                    i += 1;
                }
                if i > start {
                    Some(&header[start..i])
                } else {
                    None
                }
            } else {
                let mut end = header.len();
                while end > 0 && (header[end - 1] == b' ' || header[end - 1] == b'\t') {
                    end -= 1;
                }
                let mut start = end;
                while start > 0 && header[start - 1] != b' ' && header[start - 1] != b'\t' {
                    start -= 1;
                }
                if end > start {
                    Some(&header[start..end])
                } else {
                    None
                }
            }
        }
        Delimiter::Literal(pat) => {
            if pat.is_empty() {
                return Some(header);
            }
            if column > 0 {
                let target = (column - 1) as usize;
                let mut cur_col = 0usize;
                let mut start = 0usize;
                let mut i = 0usize;
                while i + pat.len() <= header.len() {
                    if &header[i..i + pat.len()] == pat.as_slice() {
                        if cur_col == target {
                            return Some(&header[start..i]);
                        }
                        cur_col += 1;
                        i += pat.len();
                        start = i;
                    } else {
                        i += 1;
                    }
                }
                if cur_col == target {
                    Some(&header[start..])
                } else {
                    None
                }
            } else if prefix_mode {
                for i in 0..=header.len().saturating_sub(pat.len()) {
                    if &header[i..i + pat.len()] == pat.as_slice() {
                        return Some(&header[..i]);
                    }
                }
                Some(header)
            } else {
                let mut last: Option<usize> = None;
                for i in 0..=header.len().saturating_sub(pat.len()) {
                    if &header[i..i + pat.len()] == pat.as_slice() {
                        last = Some(i + pat.len());
                    }
                }
                Some(match last {
                    Some(pos) => &header[pos..],
                    None => header,
                })
            }
        }
    }
}

fn match_header_to_bin(header: &[u8], cfg: &DemuxConfig, matcher: &mut BinMatcher) -> Option<usize> {
    if cfg.substring_mode && matcher.fixed_names {
        for (idx, name) in matcher.names.iter().enumerate() {
            let nb = name.as_bytes();
            if !nb.is_empty() && nb.len() <= header.len() {
                if header.windows(nb.len()).any(|w| w == nb) {
                    return Some(idx);
                }
            }
        }
        return None;
    }

    if let Some(key) = extract_key(header, cfg) {
        return matcher.match_or_register(key);
    }

    if matcher.fixed_names {
        // Direct prefix or suffix matching against fixed names (exact pass first, then hdist=1).
        for &len in &matcher.name_lengths {
            if header.len() >= len {
                let slice = if cfg.prefix_mode {
                    &header[..len]
                } else {
                    &header[header.len() - len..]
                };
                if let Some(&idx) = matcher.exact_map.get(slice) {
                    return Some(idx);
                }
            }
        }
        if matcher.hdist >= 1 {
            for &len in &matcher.name_lengths {
                if header.len() >= len {
                    let slice = if cfg.prefix_mode {
                        &header[..len]
                    } else {
                        &header[header.len() - len..]
                    };
                    if let Some(&Some(idx)) = matcher.h1_map.get(slice) {
                        return Some(idx);
                    }
                }
            }
        }
    }

    None
}

/// Canonicalizes an output path (or its nearest existing ancestor) for collision detection.
fn normalize_path_key(path: &str) -> String {
    if is_stdout_spec(path) {
        return "<stdout>".to_string();
    }
    let p = Path::new(path);
    if let Ok(canon) = std::fs::canonicalize(p) {
        return canon.to_string_lossy().into_owned();
    }
    let mut abs = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(p)
    };
    let mut clean = PathBuf::new();
    for comp in abs.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                clean.pop();
            }
            other => clean.push(other.as_os_str()),
        }
    }
    abs = clean;
    let mut tail = Vec::new();
    let mut cur = abs.as_path();
    while let Some(parent) = cur.parent() {
        if let Some(name) = cur.file_name() {
            tail.push(name.to_os_string());
        }
        if let Ok(canon_parent) = std::fs::canonicalize(parent) {
            let mut out = canon_parent;
            for part in tail.into_iter().rev() {
                out.push(part);
            }
            return out.to_string_lossy().into_owned();
        }
        cur = parent;
    }
    abs.to_string_lossy().into_owned()
}

/// Bounded-handle pool for writing to arbitrarily many demux output files.
struct WriterPool {
    out1_tmpl: String,
    out2_tmpl: String,
    paired_twin: bool,
    ziplevel: i32,
    overwrite: bool,
    created: HashSet<(String, Option<String>)>,
    path_owners: HashMap<String, String>,
    open_order: VecDeque<(String, Option<String>)>,
    open_writers: HashMap<(String, Option<String>), (OutputWriter, Option<OutputWriter>)>,
}

impl WriterPool {
    fn new(cfg: &DemuxConfig, has_in2: bool, reserved_paths: HashMap<String, String>) -> Self {
        let has_hash = cfg.out1.contains('#');
        let paired_twin = has_in2 && (has_hash || !cfg.out2.is_empty());
        Self {
            out1_tmpl: cfg.out1.clone(),
            out2_tmpl: cfg.out2.clone(),
            paired_twin,
            ziplevel: cfg.ziplevel,
            overwrite: cfg.overwrite,
            created: HashSet::new(),
            path_owners: reserved_paths,
            open_order: VecDeque::new(),
            open_writers: HashMap::new(),
        }
    }

    fn resolve_paths(&self, bin_name: &str) -> (String, Option<String>) {
        let p1 = if self.out1_tmpl.contains('#') {
            self.out1_tmpl
                .replace('%', bin_name)
                .replace('#', "1")
        } else {
            self.out1_tmpl.replace('%', bin_name)
        };
        let p2 = if !self.paired_twin {
            None
        } else if !self.out2_tmpl.is_empty() {
            Some(self.out2_tmpl.replace('%', bin_name))
        } else {
            Some(
                self.out1_tmpl
                    .replace('%', bin_name)
                    .replace('#', "2"),
            )
        };
        (p1, p2)
    }

    fn write_bin(
        &mut self,
        _bin_idx: usize,
        bin_name: &str,
        r1: &SeqRecord,
        r2: Option<&SeqRecord>,
        fasta_wrap: usize,
    ) -> Result<(), String> {
        let path_key = self.resolve_paths(bin_name);
        if !self.open_writers.contains_key(&path_key) {
            let (ref p1, ref p2) = path_key;
            let k1 = normalize_path_key(p1);
            let k2 = p2.as_deref().map(normalize_path_key);
            if k2.as_deref() == Some(k1.as_str()) {
                return Err(format!(
                    "demuxbyname output collision: out1 and out2 both resolve to '{p1}'"
                ));
            }
            if let Some(owner) = self.path_owners.get(&k1) {
                if owner != bin_name {
                    return Err(format!(
                        "demuxbyname output collision: '{p1}' is already assigned to '{owner}'"
                    ));
                }
            }
            if let Some(ref k2s) = k2 {
                if let Some(owner) = self.path_owners.get(k2s) {
                    if owner != bin_name {
                        let p2s = p2.as_deref().unwrap_or("");
                        return Err(format!(
                            "demuxbyname output collision: '{p2s}' is already assigned to '{owner}'"
                        ));
                    }
                }
            }

            let max_slots = if self.paired_twin {
                MAX_OPEN_WRITERS / 2
            } else {
                MAX_OPEN_WRITERS
            };
            while self.open_writers.len() >= max_slots {
                if let Some(evict) = self.open_order.pop_front() {
                    if let Some((mut w1, w2)) = self.open_writers.remove(&evict) {
                        w1.finish().map_err(|e| format!("flush error: {e}"))?;
                        if let Some(mut w2) = w2 {
                            w2.finish().map_err(|e| format!("flush error: {e}"))?;
                        }
                    }
                }
            }
            let append = self.created.contains(&path_key);
            if !append {
                check_overwrite(p1, self.overwrite)?;
                if let Some(ref p2s) = p2 {
                    check_overwrite(p2s, self.overwrite)?;
                }
            }
            let w1 = open_output(p1, self.ziplevel, append)
                .map_err(|e| format!("failed opening demux output '{p1}': {e}"))?;
            let w2 = match p2 {
                Some(ref p2s) => Some(
                    open_output(p2s, self.ziplevel, append)
                        .map_err(|e| format!("failed opening demux output '{p2s}': {e}"))?,
                ),
                None => None,
            };
            self.path_owners.insert(k1, bin_name.to_string());
            if let Some(k2s) = k2 {
                self.path_owners.insert(k2s, bin_name.to_string());
            }
            self.created.insert(path_key.clone());
            self.open_order.push_back(path_key.clone());
            self.open_writers.insert(path_key.clone(), (w1, w2));
        }

        let (w1, w2) = self.open_writers.get_mut(&path_key).unwrap();
        write_record(w1, r1, fasta_wrap).map_err(|e| format!("write error: {e}"))?;
        if let Some(rec2) = r2 {
            if let Some(ref mut writer2) = w2 {
                write_record(writer2, rec2, fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            } else {
                write_record(w1, rec2, fasta_wrap)
                    .map_err(|e| format!("write error: {e}"))?;
            }
        }
        Ok(())
    }

    fn flush_all(&mut self) -> Result<(), String> {
        for (_, (mut w1, w2)) in self.open_writers.drain() {
            w1.finish().map_err(|e| format!("flush error: {e}"))?;
            if let Some(mut w2) = w2 {
                w2.finish().map_err(|e| format!("flush error: {e}"))?;
            }
        }
        Ok(())
    }
}

fn load_names_spec(specs: &[String]) -> Result<Vec<String>, String> {
    let mut names = Vec::new();
    for spec in specs {
        if spec.is_empty() {
            continue;
        }
        if Path::new(spec).is_file() {
            let mut r = open_input(spec)
                .map_err(|e| format!("failed opening names file '{spec}': {e}"))?;
            let mut line = String::new();
            loop {
                line.clear();
                let n = r
                    .read_line(&mut line)
                    .map_err(|e| format!("failed reading '{spec}': {e}"))?;
                if n == 0 {
                    break;
                }
                let trimmed = line.trim();
                if !trimmed.is_empty() && !trimmed.starts_with('#') {
                    names.push(trimmed.to_string());
                }
            }
        } else {
            names.push(spec.clone());
        }
    }
    Ok(names)
}

pub fn run_demux_config(cfg: &DemuxConfig) -> Result<DemuxStats, String> {
    if cfg.in1.is_empty() {
        return Err("demuxbyname requires in=<file>".to_string());
    }
    if cfg.out1.is_empty() {
        return Err("demuxbyname requires out=<pattern_with_%>".to_string());
    }
    if !cfg.out1.contains('%') {
        return Err(format!(
            "demuxbyname out='{}' must contain '%' placeholder",
            cfg.out1
        ));
    }
    if !cfg.out2.is_empty() && !cfg.out2.contains('%') {
        return Err(format!(
            "demuxbyname out2='{}' must contain '%' placeholder",
            cfg.out2
        ));
    }
    if !cfg.out2.is_empty() && cfg.out1 == cfg.out2 {
        return Err(format!(
            "demuxbyname output collision: out1 and out2 share template '{}'",
            cfg.out1
        ));
    }

    let t0 = Instant::now();
    let names = load_names_spec(&cfg.names_spec)?;
    let mut matcher = BinMatcher::new(names, cfg.hdist);
    let mut bin_reads: Vec<u64> = vec![0; matcher.names.len()];
    let mut bin_bases: Vec<u64> = vec![0; matcher.names.len()];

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

    let has_in2 = r2.is_some();
    let mut reserved_paths: HashMap<String, String> = HashMap::new();
    let mut reserve_path = |path: &str, label: &str| -> Result<(), String> {
        let key = normalize_path_key(path);
        if let Some(prev) = reserved_paths.insert(key, label.to_string()) {
            return Err(format!(
                "demuxbyname output collision: '{path}' is used by both {prev} and {label}"
            ));
        }
        Ok(())
    };
    if !cfg.stats_path.is_empty() {
        reserve_path(&cfg.stats_path, "stats")?;
    }

    let (mut outu1, mut outu2) = if !cfg.outu1.is_empty() {
        if cfg.outu1.contains('#') && has_in2 {
            let p1 = cfg.outu1.replace('#', "1");
            let p2 = cfg.outu1.replace('#', "2");
            reserve_path(&p1, "outu1")?;
            reserve_path(&p2, "outu2")?;
            check_overwrite(&p1, cfg.overwrite)?;
            check_overwrite(&p2, cfg.overwrite)?;
            (
                Some(open_output(&p1, cfg.ziplevel, false).map_err(|e| format!("{e}"))?),
                Some(open_output(&p2, cfg.ziplevel, false).map_err(|e| format!("{e}"))?),
            )
        } else {
            reserve_path(&cfg.outu1, "outu1")?;
            check_overwrite(&cfg.outu1, cfg.overwrite)?;
            let w1 = open_output(&cfg.outu1, cfg.ziplevel, false).map_err(|e| format!("{e}"))?;
            let w2 = if !cfg.outu2.is_empty() {
                reserve_path(&cfg.outu2, "outu2")?;
                check_overwrite(&cfg.outu2, cfg.overwrite)?;
                Some(open_output(&cfg.outu2, cfg.ziplevel, false).map_err(|e| format!("{e}"))?)
            } else {
                None
            };
            (Some(w1), w2)
        }
    } else {
        (None, None)
    };
    let mut pool = WriterPool::new(cfg, has_in2, reserved_paths);

    let mut stats = DemuxStats::default();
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

    loop {
        let has1 = r1
            .next_record(&mut rec1)
            .map_err(|e| format!("read error: {e}"))?;
        if let Some(ref mut reader2) = r2 {
            let has2 = reader2
                .next_record(&mut rec2)
                .map_err(|e| format!("read error: {e}"))?;
            if !has1 && !has2 {
                break;
            }
            if !has1 || !has2 {
                return Err("paired inputs in1 and in2 have different record counts".to_string());
            }
            let bases = rec1.seq.len() as u64 + rec2.seq.len() as u64;
            stats.total_reads += 2;
            stats.total_bases += bases;
            if let Some(bin_idx) = match_header_to_bin(&rec1.header, cfg, &mut matcher) {
                if bin_idx >= bin_reads.len() {
                    bin_reads.resize(bin_idx + 1, 0);
                    bin_bases.resize(bin_idx + 1, 0);
                }
                bin_reads[bin_idx] += 2;
                bin_bases[bin_idx] += bases;
                stats.matched_reads += 2;
                stats.matched_bases += bases;
                let bin_name = matcher.names[bin_idx].as_str();
                pool.write_bin(bin_idx, bin_name, &rec1, Some(&rec2), cfg.fasta_wrap)?;
            } else {
                stats.unmatched_reads += 2;
                stats.unmatched_bases += bases;
                if let Some(ref mut wu1) = outu1 {
                    write_record(wu1, &rec1, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                    if let Some(ref mut wu2) = outu2 {
                        write_record(wu2, &rec2, cfg.fasta_wrap)
                            .map_err(|e| format!("write error: {e}"))?;
                    } else {
                        write_record(wu1, &rec2, cfg.fasta_wrap)
                            .map_err(|e| format!("write error: {e}"))?;
                    }
                }
            }
        } else {
            if !has1 {
                break;
            }
            let bases = rec1.seq.len() as u64;
            stats.total_reads += 1;
            stats.total_bases += bases;
            if let Some(bin_idx) = match_header_to_bin(&rec1.header, cfg, &mut matcher) {
                if bin_idx >= bin_reads.len() {
                    bin_reads.resize(bin_idx + 1, 0);
                    bin_bases.resize(bin_idx + 1, 0);
                }
                bin_reads[bin_idx] += 1;
                bin_bases[bin_idx] += bases;
                stats.matched_reads += 1;
                stats.matched_bases += bases;
                let bin_name = matcher.names[bin_idx].as_str();
                pool.write_bin(bin_idx, bin_name, &rec1, None, cfg.fasta_wrap)?;
            } else {
                stats.unmatched_reads += 1;
                stats.unmatched_bases += bases;
                if let Some(ref mut wu1) = outu1 {
                    write_record(wu1, &rec1, cfg.fasta_wrap)
                        .map_err(|e| format!("write error: {e}"))?;
                }
            }
        }
    }

    pool.flush_all()?;
    if let Some(ref mut w) = outu1 {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }
    if let Some(ref mut w) = outu2 {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }

    let mut counts: Vec<(String, u64, u64)> = matcher
        .names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.clone(), bin_reads[i], bin_bases[i]))
        .collect();
    counts.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    stats.bin_counts = counts;

    if !cfg.stats_path.is_empty() {
        write_stats_tsv(&cfg.stats_path, &cfg.in1, &stats)?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "demuxbyname-rs: total={} matched={} unmatched={} bins={} time={:.3}s",
        stats.total_reads,
        stats.matched_reads,
        stats.unmatched_reads,
        stats.bin_counts.len(),
        elapsed
    );

    Ok(stats)
}

fn write_stats_tsv(path: &str, in_file: &str, stats: &DemuxStats) -> Result<(), String> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| format!("{e}"))?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed creating stats '{path}': {e}"))?;
    let mut w = BufWriter::new(f);
    let tr = stats.total_reads.max(1) as f64;
    let tb = stats.total_bases.max(1) as f64;
    writeln!(w, "#File\t{in_file}").map_err(|e| format!("{e}"))?;
    writeln!(w, "#Total\t{}\t{}", stats.total_reads, stats.total_bases)
        .map_err(|e| format!("{e}"))?;
    writeln!(
        w,
        "#Matched\t{}\t{:.5}%",
        stats.matched_reads,
        100.0 * stats.matched_reads as f64 / tr
    )
    .map_err(|e| format!("{e}"))?;
    writeln!(
        w,
        "#Unmatched\t{}\t{:.5}%",
        stats.unmatched_reads,
        100.0 * stats.unmatched_reads as f64 / tr
    )
    .map_err(|e| format!("{e}"))?;
    writeln!(w, "#Name\tReads\tReadsPct\tBases\tBasesPct").map_err(|e| format!("{e}"))?;
    for (name, r, b) in &stats.bin_counts {
        writeln!(
            w,
            "{}\t{}\t{:.5}%\t{}\t{:.5}%",
            name,
            r,
            100.0 * (*r as f64) / tr,
            b,
            100.0 * (*b as f64) / tb
        )
        .map_err(|e| format!("{e}"))?;
    }
    w.flush().map_err(|e| format!("{e}"))
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = DemuxConfig::default();

    for item in parse_args(args) {
        match item {
            ArgItem::Flag(f) => match f.as_str() {
                "help" => {
                    print_help();
                    return Ok(());
                }
                "barcode" => cfg.barcode_mode = true,
                "prefixmode" | "pm" => cfg.prefix_mode = true,
                "suffixmode" => cfg.prefix_mode = false,
                _ => return Err(format!("unknown demuxbyname flag: --{f}")),
            },
            ArgItem::Kv { key, val } => match key.as_str() {
                "in" | "in1" => cfg.in1 = val,
                "in2" => cfg.in2 = val,
                "out" | "out1" => cfg.out1 = val,
                "out2" => cfg.out2 = val,
                "outu" | "outu1" => cfg.outu1 = val,
                "outu2" => cfg.outu2 = val,
                "stats" => cfg.stats_path = val,
                "names" => {
                    for s in val.split(',') {
                        if !s.is_empty() {
                            cfg.names_spec.push(s.to_string());
                        }
                    }
                }
                "prefixmode" | "pm" => cfg.prefix_mode = parse_bool(&val)?,
                "suffixmode" => cfg.prefix_mode = !parse_bool(&val)?,
                "barcode" => cfg.barcode_mode = parse_bool(&val)?,
                "header" => cfg.header_mode = parse_bool(&val)?,
                "substring" => cfg.substring_mode = parse_bool(&val)?,
                "delimiter" => cfg.delimiter = Some(parse_delimiter(&val)),
                "column" => cfg.column = parse_isize(&val, "column")?,
                "length" => cfg.length = parse_usize(&val, "length")?,
                "hdist" => cfg.hdist = parse_usize(&val, "hdist")?,
                "fastawrap" => cfg.fasta_wrap = parse_usize(&val, "fastawrap")?,
                "overwrite" | "ow" => cfg.overwrite = parse_bool(&val)?,
                "ziplevel" | "zl" => cfg.ziplevel = parse_usize(&val, "ziplevel")? as i32,
                "threads" | "t" | "pigz" | "unpigz" | "int" => {}
                _ => return Err(format!("unknown demuxbyname parameter: {key}={val}")),
            },
            ArgItem::Positional(p) => {
                if p.eq_ignore_ascii_case("barcode") {
                    cfg.barcode_mode = true;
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

    run_demux_config(&cfg).map(|_| ())
}

fn print_help() {
    eprintln!(
        "Usage: demuxbyname in=<file> [in2=<file2>] out=<dir/out_%.fq.gz> [outu=<unmatched.fq.gz>] [options]\n\
         \n\
         Options:\n\
           names=<file|a,b>      Barcodes or prefixes to demultiplex (optional)\n\
           prefixmode=t (pm)     Match prefix (t) or suffix (f)\n\
           barcode=f             Parse Illumina barcode after final ':'\n\
           delimiter=<str>       Split header on delimiter (literal or BBTools symbol)\n\
           column=-1             1-based column index when splitting by delimiter\n\
           length=0              Fixed prefix/suffix length to extract\n\
           hdist=0               Allowed Hamming distance for barcode matching (0 or 1)\n\
           stats=<file.tsv>      Write per-bin read/base statistics\n\
           ow=t, zl=2            Overwrite output, gzip compression level"
    );
}
