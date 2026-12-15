//! Genomic interval records (BED, GFF/GFF3/GTF, VCF), compact line arena, and chromosome table.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};

use crate::io_util::open_input;

/// Supported text interval formats.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Bed,
    Gff,
    Vcf,
}

/// Chromosome intern table preserving insertion or genome-file order.
#[derive(Debug, Default, Clone)]
pub struct ChromTable {
    pub names: Vec<String>,
    pub lengths: Vec<Option<u64>>,
    map: HashMap<String, u32>,
}

impl ChromTable {
    pub fn new() -> Self {
        Self::default()
    }

    /// Returns existing ID for `name` or inserts a new chromosome entry.
    pub fn intern(&mut self, name: &str) -> u32 {
        if let Some(&id) = self.map.get(name) {
            return id;
        }
        let id = self.names.len() as u32;
        let owned = name.to_owned();
        self.names.push(owned.clone());
        self.lengths.push(None);
        self.map.insert(owned, id);
        id
    }

    /// Looks up chromosome ID without inserting.
    pub fn get_id(&self, name: &str) -> Option<u32> {
        self.map.get(name).copied()
    }

    pub fn name(&self, id: u32) -> &str {
        &self.names[id as usize]
    }

    pub fn len(&self) -> usize {
        self.names.len()
    }

    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// Loads a 2-column `.genome` or 5-column `.fai` file into the chromosome table.
    pub fn load_genome_file(&mut self, path: &str) -> io::Result<Vec<(u32, u64)>> {
        let mut reader = open_input(path)?;
        let mut line = String::new();
        let mut order = Vec::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let mut it = trimmed.split('\t');
            let Some(chrom) = it.next() else {
                continue;
            };
            let Some(len_str) = it.next() else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("genome file missing length column on line: {trimmed}"),
                ));
            };
            let length: u64 = len_str.trim().parse().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid chromosome length '{len_str}' in genome file"),
                )
            })?;
            let id = self.intern(chrom);
            self.lengths[id as usize] = Some(length);
            order.push((id, length));
        }
        Ok(order)
    }
}

/// Compact genomic feature pointing into a `FeatureTable`'s contiguous line arena.
#[derive(Debug, Clone, Copy)]
pub struct FeatRec {
    pub chrom_id: u32,
    pub start: u64,
    pub end: u64,
    pub line_off: u64,
    pub line_len: u32,
    pub strand: u8,
}

/// Contiguous collection of parsed interval records and raw source lines.
pub struct FeatureTable {
    pub format: Format,
    pub arena: Vec<u8>,
    pub records: Vec<FeatRec>,
    pub headers: Vec<Vec<u8>>,
    pub num_cols: usize,
}

impl FeatureTable {
    pub fn line_bytes(&self, rec: &FeatRec) -> &[u8] {
        let off = rec.line_off as usize;
        &self.arena[off..off + rec.line_len as usize]
    }
}

/// Fast ASCII unsigned integer parser.
#[inline]
pub fn parse_u64_bytes(b: &[u8]) -> Option<u64> {
    if b.is_empty() {
        return None;
    }
    let mut val = 0u64;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add((c - b'0') as u64)?;
    }
    Some(val)
}

/// Returns a slice of the `col_1based`-th tab-separated field (1-based).
#[inline]
pub fn get_col(line: &[u8], col_1based: usize) -> Option<&[u8]> {
    if col_1based == 0 {
        return None;
    }
    let mut cur = 1usize;
    let mut start = 0usize;
    for (i, &b) in line.iter().enumerate() {
        if b == b'\t' {
            if cur == col_1based {
                return Some(&line[start..i]);
            }
            cur += 1;
            start = i + 1;
        }
    }
    if cur == col_1based {
        Some(&line[start..])
    } else {
        None
    }
}

/// Counts tab-separated columns in a line.
#[inline]
pub fn count_cols(line: &[u8]) -> usize {
    if line.is_empty() {
        return 0;
    }
    line.iter().filter(|&&b| b == b'\t').count() + 1
}

/// Detects format from file path extension (ignoring a trailing `.gz`).
pub fn format_from_path(path: &str) -> Option<Format> {
    let lower = path.to_ascii_lowercase();
    let base = lower.strip_suffix(".gz").unwrap_or(&lower);
    if base.ends_with(".gff") || base.ends_with(".gff3") || base.ends_with(".gtf") {
        Some(Format::Gff)
    } else if base.ends_with(".vcf") {
        Some(Format::Vcf)
    } else if base.ends_with(".bed")
        || base.ends_with(".bedgraph")
        || base.ends_with(".bg")
        || base.ends_with(".narrowpeak")
        || base.ends_with(".broadpeak")
    {
        Some(Format::Bed)
    } else {
        None
    }
}

/// Sniffs format from the first data line when path extension is absent or stdin.
pub fn sniff_format(line: &[u8], header_hint: Option<Format>) -> Format {
    if let Some(h) = header_hint {
        return h;
    }
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    if cols.len() >= 9 && parse_u64_bytes(cols[1]).is_none() {
        if parse_u64_bytes(cols[3]).is_some() && parse_u64_bytes(cols[4]).is_some() {
            return Format::Gff;
        }
    }
    if cols.len() >= 8
        && parse_u64_bytes(cols[1]).is_some()
        && parse_u64_bytes(cols[2]).is_none()
    {
        return Format::Vcf;
    }
    Format::Bed
}

/// Parses a single trimmed data line into `(chrom, start_0based, end_0based, strand)`.
#[inline]
pub fn parse_interval_line(line: &[u8], fmt: Format) -> io::Result<(&str, u64, u64, u8)> {
    let mut parts = line.split(|&b| b == b'\t');
    let chrom_b = parts.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "empty interval record")
    })?;
    let chrom = std::str::from_utf8(chrom_b)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 chromosome name"))?;

    match fmt {
        Format::Bed => {
            let s_b = parts.next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "BED record missing start")
            })?;
            let e_b = parts.next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "BED record missing end")
            })?;
            let start = parse_u64_bytes(s_b).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid BED start coordinate")
            })?;
            let end = parse_u64_bytes(e_b).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid BED end coordinate")
            })?;
            if start > end {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("BED interval start ({start}) > end ({end})"),
                ));
            }
            let _name = parts.next();
            let _score = parts.next();
            let strand = match parts.next() {
                Some(b"+") => b'+',
                Some(b"-") => b'-',
                _ => b'.',
            };
            Ok((chrom, start, end, strand))
        }
        Format::Gff => {
            let _source = parts.next();
            let _ftype = parts.next();
            let s_b = parts.next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "GFF record missing start")
            })?;
            let e_b = parts.next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "GFF record missing end")
            })?;
            let start_1 = parse_u64_bytes(s_b).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid GFF start coordinate")
            })?;
            let end = parse_u64_bytes(e_b).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid GFF end coordinate")
            })?;
            if start_1 > end {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("GFF interval start ({start_1}) > end ({end})"),
                ));
            }
            let _score = parts.next();
            let strand = match parts.next() {
                Some(b"+") => b'+',
                Some(b"-") => b'-',
                _ => b'.',
            };
            Ok((chrom, start_1.saturating_sub(1), end, strand))
        }
        Format::Vcf => {
            let pos_b = parts.next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "VCF record missing POS")
            })?;
            let _id = parts.next();
            let ref_b = parts.next().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "VCF record missing REF")
            })?;
            let pos_1 = parse_u64_bytes(pos_b).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid VCF POS")
            })?;
            let start = pos_1.saturating_sub(1);
            let end = start + ref_b.len().max(1) as u64;
            Ok((chrom, start, end, b'.'))
        }
    }
}

/// Returns true if a line is a BED/GFF/VCF comment or browser/track header line.
#[inline]
pub fn is_header_line(line: &[u8]) -> bool {
    line.starts_with(b"#")
        || line.starts_with(b"track ")
        || line.starts_with(b"track\t")
        || line.starts_with(b"browser ")
        || line.starts_with(b"browser\t")
}

/// Loads all interval records from a BED/GFF/VCF file into a compact `FeatureTable`.
pub fn load_feature_table(
    path: &str,
    chroms: &mut ChromTable,
    keep_headers: bool,
) -> io::Result<FeatureTable> {
    let mut reader = open_input(path)?;
    let mut fmt = format_from_path(path);
    let mut header_hint = None;
    let mut arena = Vec::with_capacity(1 << 20);
    let mut records = Vec::with_capacity(16384);
    let mut headers = Vec::new();
    let mut num_cols = 0usize;
    let mut buf = Vec::with_capacity(512);

    loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf)?;
        if n == 0 {
            break;
        }
        while buf.last() == Some(&b'\n') || buf.last() == Some(&b'\r') {
            buf.pop();
        }
        if buf.is_empty() {
            continue;
        }
        if buf == b"##FASTA" || buf.starts_with(b"##FASTA\t") || buf.starts_with(b"##FASTA ") {
            break;
        }
        if is_header_line(&buf) {
            if buf.starts_with(b"##gff-version") {
                header_hint = Some(Format::Gff);
            } else if buf.starts_with(b"##fileformat=VCF") {
                header_hint = Some(Format::Vcf);
            }
            if keep_headers {
                headers.push(buf.clone());
            }
            continue;
        }
        let resolved_fmt = match fmt {
            Some(f) => f,
            None => {
                let f = sniff_format(&buf, header_hint);
                fmt = Some(f);
                f
            }
        };
        if num_cols == 0 {
            num_cols = count_cols(&buf);
        }
        let (chrom, start, end, strand) = parse_interval_line(&buf, resolved_fmt)?;
        let chrom_id = chroms.intern(chrom);
        let line_off = arena.len() as u64;
        let line_len = buf.len() as u32;
        arena.extend_from_slice(&buf);
        records.push(FeatRec {
            chrom_id,
            start,
            end,
            line_off,
            line_len,
            strand,
        });
    }

    Ok(FeatureTable {
        format: fmt.unwrap_or(Format::Bed),
        arena,
        records,
        headers,
        num_cols,
    })
}

/// Event yielded by `stream_feature_events`.
pub enum StreamEvent<'a> {
    Header(&'a [u8]),
    Record {
        fmt: Format,
        line: &'a [u8],
        chrom: &'a str,
        start: u64,
        end: u64,
        strand: u8,
    },
}

/// Streams header and interval records without retaining an arena.
pub fn stream_feature_events<F>(path: &str, emit_headers: bool, mut cb: F) -> io::Result<Format>
where
    F: FnMut(StreamEvent<'_>) -> io::Result<()>,
{
    let mut reader = open_input(path)?;
    let mut fmt = format_from_path(path);
    let mut header_hint = None;
    let mut buf = Vec::with_capacity(512);

    loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf)?;
        if n == 0 {
            break;
        }
        while buf.last() == Some(&b'\n') || buf.last() == Some(&b'\r') {
            buf.pop();
        }
        if buf.is_empty() {
            continue;
        }
        if buf == b"##FASTA" || buf.starts_with(b"##FASTA\t") || buf.starts_with(b"##FASTA ") {
            break;
        }
        if is_header_line(&buf) {
            if buf.starts_with(b"##gff-version") {
                header_hint = Some(Format::Gff);
            } else if buf.starts_with(b"##fileformat=VCF") {
                header_hint = Some(Format::Vcf);
            }
            if emit_headers {
                cb(StreamEvent::Header(&buf))?;
            }
            continue;
        }
        let resolved_fmt = match fmt {
            Some(f) => f,
            None => {
                let f = sniff_format(&buf, header_hint);
                fmt = Some(f);
                f
            }
        };
        let (chrom, start, end, strand) = parse_interval_line(&buf, resolved_fmt)?;
        cb(StreamEvent::Record {
            fmt: resolved_fmt,
            line: &buf,
            chrom,
            start,
            end,
            strand,
        })?;
    }

    Ok(fmt.unwrap_or(Format::Bed))
}

/// Streams interval records one by one without retaining an arena (ignoring headers).
pub fn stream_feature_file<F>(path: &str, _unused: Option<()>, mut cb: F) -> io::Result<Format>
where
    F: FnMut(Format, &[u8], &str, u64, u64, u8) -> io::Result<()>,
{
    stream_feature_events(path, false, |ev| {
        if let StreamEvent::Record {
            fmt,
            line,
            chrom,
            start,
            end,
            strand,
        } = ev
        {
            cb(fmt, line, chrom, start, end, strand)?;
        }
        Ok(())
    })
}

/// Writes `line` with updated 0-based `[new_start, new_end)` coordinates in its native format.
pub fn write_with_coords(
    out: &mut impl Write,
    line: &[u8],
    fmt: Format,
    new_start: u64,
    new_end: u64,
) -> io::Result<()> {
    match fmt {
        Format::Bed => {
            let mut tabs = [0usize; 3];
            let mut found = 0usize;
            for (i, &b) in line.iter().enumerate() {
                if b == b'\t' {
                    tabs[found] = i;
                    found += 1;
                    if found == 3 {
                        break;
                    }
                }
            }
            if found >= 2 {
                out.write_all(&line[..tabs[0]])?;
                write!(out, "\t{new_start}\t{new_end}")?;
                if found == 3 {
                    out.write_all(&line[tabs[2]..])?;
                }
                Ok(())
            } else {
                out.write_all(line)
            }
        }
        Format::Gff => {
            let mut tabs = [0usize; 5];
            let mut found = 0usize;
            for (i, &b) in line.iter().enumerate() {
                if b == b'\t' {
                    tabs[found] = i;
                    found += 1;
                    if found == 5 {
                        break;
                    }
                }
            }
            if found >= 4 {
                out.write_all(&line[..tabs[2]])?;
                write!(out, "\t{}\t{new_end}", new_start + 1)?;
                if found == 5 {
                    out.write_all(&line[tabs[4]..])?;
                }
                Ok(())
            } else {
                out.write_all(line)
            }
        }
        Format::Vcf => {
            let mut tabs = [0usize; 2];
            let mut found = 0usize;
            for (i, &b) in line.iter().enumerate() {
                if b == b'\t' {
                    tabs[found] = i;
                    found += 1;
                    if found == 2 {
                        break;
                    }
                }
            }
            if found == 2 {
                out.write_all(&line[..tabs[0]])?;
                write!(out, "\t{}", new_start + 1)?;
                out.write_all(&line[tabs[1]..])?;
                Ok(())
            } else {
                out.write_all(line)
            }
        }
    }
}

/// Writes an empty placeholder B record matching bedtools `-loj`/`closest` null-hit convention.
pub fn write_null_record(out: &mut impl Write, fmt: Format, num_cols: usize) -> io::Result<()> {
    let cols = num_cols.max(3);
    match fmt {
        Format::Bed => {
            for i in 0..cols {
                if i > 0 {
                    out.write_all(b"\t")?;
                }
                match i {
                    1 | 2 | 4 => out.write_all(b"-1")?,
                    _ => out.write_all(b".")?,
                }
            }
        }
        Format::Gff => {
            for i in 0..cols {
                if i > 0 {
                    out.write_all(b"\t")?;
                }
                match i {
                    3 | 4 => out.write_all(b"-1")?,
                    _ => out.write_all(b".")?,
                }
            }
        }
        Format::Vcf => {
            for i in 0..cols {
                if i > 0 {
                    out.write_all(b"\t")?;
                }
                match i {
                    1 => out.write_all(b"-1")?,
                    _ => out.write_all(b".")?,
                }
            }
        }
    }
    Ok(())
}

/// Checks strand compatibility for `-s` (same strand) and `-S` (opposite strand).
#[inline]
pub fn strand_matches(a: u8, b: u8, same_strand: bool, opp_strand: bool) -> bool {
    if same_strand {
        a == b
    } else if opp_strand {
        (a == b'+' && b == b'-') || (a == b'-' && b == b'+')
    } else {
        true
    }
}

/// Returns the effective half-open span for overlap, coverage, flank, and mask operations.
/// Zero-length BED features (`start == end`) are widened to `[start.saturating_sub(1), end + 1)`,
/// matching bedtools' 2-bp zero-length window.
#[inline]
pub fn effective_span(start: u64, end: u64) -> (u64, u64) {
    if start == end {
        (start.saturating_sub(1), end.saturating_add(1))
    } else {
        (start, end)
    }
}

/// Returns whether `[a_s, a_e)` overlaps `[b_s, b_e)` and the overlap length in bp under bedtools rules.
/// Zero-length features are evaluated using their widened 2-bp `[start-1, end+1)` span.
#[inline]
pub fn intervals_overlap(a_s: u64, a_e: u64, b_s: u64, b_e: u64) -> (bool, u64) {
    let (ea_s, ea_e) = effective_span(a_s, a_e);
    let (eb_s, eb_e) = effective_span(b_s, b_e);
    let s = ea_s.max(eb_s);
    let e = ea_e.min(eb_e);
    if s < e {
        let ov_len = if a_s == a_e || b_s == b_e { 0 } else { e - s };
        (true, ov_len)
    } else {
        (false, 0)
    }
}

/// Evaluates minimum overlap fraction constraints (`-f`, `-F`, `-r`, `-e`).
#[inline]
pub fn fraction_passes(
    a_len: u64,
    b_len: u64,
    ov_len: u64,
    min_f_a: Option<f64>,
    min_f_b: Option<f64>,
    reciprocal: bool,
    either: bool,
) -> bool {
    if min_f_a.is_none() && min_f_b.is_none() {
        return true;
    }
    let req_a = min_f_a.or(if reciprocal { min_f_b } else { None });
    let req_b = min_f_b.or(if reciprocal { min_f_a } else { None });

    let pass_a = match req_a {
        None => true,
        Some(f) => {
            if a_len == 0 {
                true
            } else {
                (ov_len as f64) / (a_len as f64) >= f
            }
        }
    };
    let pass_b = match req_b {
        None => true,
        Some(f) => {
            if b_len == 0 {
                true
            } else {
                (ov_len as f64) / (b_len as f64) >= f
            }
        }
    };
    if either {
        pass_a || pass_b
    } else {
        pass_a && pass_b
    }
}

/// Evaluates minimum overlap fraction constraints (`-f`, `-F`, `-r`, `-e`) using the widened
/// `effective_span` for zero-length features, keeping filter decisions consistent across commands.
#[inline]
pub fn overlap_fraction_passes(
    a_s: u64,
    a_e: u64,
    b_s: u64,
    b_e: u64,
    min_f_a: Option<f64>,
    min_f_b: Option<f64>,
    reciprocal: bool,
    either: bool,
) -> bool {
    if min_f_a.is_none() && min_f_b.is_none() {
        return true;
    }
    let (ea_s, ea_e) = effective_span(a_s, a_e);
    let (eb_s, eb_e) = effective_span(b_s, b_e);
    let eff_ov = ea_e.min(eb_e).saturating_sub(ea_s.max(eb_s));
    fraction_passes(
        ea_e.saturating_sub(ea_s),
        eb_e.saturating_sub(eb_s),
        eff_ov,
        min_f_a,
        min_f_b,
        reciprocal,
        either,
    )
}

/// Per-chromosome sorted interval index with prefix `max_end` for O(log N + k) range queries.
pub struct ChromIndex {
    /// Sorted record indices into `FeatureTable::records`.
    pub entries: Vec<IndexedInterval>,
    /// `prefix_max_end[i] = max_{j <= i} entries[j].end`.
    pub prefix_max_end: Vec<u64>,
}

#[derive(Debug, Clone, Copy)]
pub struct IndexedInterval {
    pub start: u64,
    pub end: u64,
    pub strand: u8,
    pub rec_idx: u32,
}

pub struct IntervalIndex {
    pub per_chrom: Vec<ChromIndex>,
}

impl IntervalIndex {
    /// Builds a per-chromosome sorted interval index from a `FeatureTable`.
    pub fn build(table: &FeatureTable, num_chroms: usize) -> Self {
        let mut buckets: Vec<Vec<IndexedInterval>> = (0..num_chroms).map(|_| Vec::new()).collect();
        for (idx, r) in table.records.iter().enumerate() {
            let (es, ee) = effective_span(r.start, r.end);
            buckets[r.chrom_id as usize].push(IndexedInterval {
                start: es,
                end: ee,
                strand: r.strand,
                rec_idx: idx as u32,
            });
        }
        let mut per_chrom = Vec::with_capacity(num_chroms);
        for mut b in buckets {
            b.sort_unstable_by_key(|e| (e.start, e.end, e.rec_idx));
            let mut prefix_max_end = Vec::with_capacity(b.len());
            let mut cur_max = 0u64;
            for e in &b {
                if e.end > cur_max {
                    cur_max = e.end;
                }
                prefix_max_end.push(cur_max);
            }
            per_chrom.push(ChromIndex {
                entries: b,
                prefix_max_end,
            });
        }
        Self { per_chrom }
    }

    /// Queries all indexed intervals on `chrom_id` overlapping `[start, end)`.
    /// Calls `cb` for each overlapping `IndexedInterval` in sorted `(start, end)` order.
    #[inline]
    pub fn query<F>(&self, chrom_id: u32, start: u64, end: u64, mut cb: F)
    where
        F: FnMut(IndexedInterval),
    {
        let Some(ci) = self.per_chrom.get(chrom_id as usize) else {
            return;
        };
        if ci.entries.is_empty() {
            return;
        }
        let (q_s, q_e) = effective_span(start, end);
        let hi = ci.entries.partition_point(|e| e.start < q_e);
        if hi == 0 {
            return;
        }
        let lo = ci.prefix_max_end[..hi].partition_point(|&m| m <= q_s);
        for &e in &ci.entries[lo..hi] {
            if e.start < q_e && e.end > q_s {
                cb(e);
            }
        }
    }
}
