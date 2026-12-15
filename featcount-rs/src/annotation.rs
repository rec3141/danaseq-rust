use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::zlib::open_maybe_gz;

/// Feature strand orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Strand {
    Plus,
    Minus,
    Unknown,
}

impl Strand {
    #[inline]
    pub fn from_byte(b: u8) -> Self {
        match b {
            b'+' => Strand::Plus,
            b'-' => Strand::Minus,
            _ => Strand::Unknown,
        }
    }

    #[inline]
    pub fn as_char(self) -> char {
        match self {
            Strand::Plus => '+',
            Strand::Minus => '-',
            Strand::Unknown => '.',
        }
    }
}

/// Aggregated metadata for one quantifiable gene or feature.
#[derive(Debug, Clone)]
pub struct Gene {
    pub id: String,
    /// Semicolon-delimited contig name(s) in canonical order (single name for standard single-contig genes).
    pub contig: String,
    pub contig_id: usize,
    /// 1-based inclusive start on the first contig (minimum across member intervals).
    pub start: u32,
    /// 1-based inclusive end on the first contig (maximum across member intervals).
    pub end: u32,
    pub strand: Strand,
    /// Merged non-overlapping length in bp summed across all contigs.
    pub length: u32,
    pub feature_type: String,
    /// 0-based half-open merged intervals belonging to this gene on `contig_id`.
    pub intervals: Vec<(u32, u32)>,
    /// Per-contig 0-based half-open merged intervals `(contig_id, intervals)` across all contigs.
    pub contig_intervals: Vec<(usize, Vec<(u32, u32)>)>,
    /// Canonical 1-based inclusive per-segment metadata `(contig_name, start_1, end_1, strand)`.
    pub segments: Vec<(String, u32, u32, Strand)>,
}

impl Gene {
    /// Returns the merged 0-based half-open intervals of this gene on `cid`, if any.
    #[inline]
    pub fn intervals_on(&self, cid: usize) -> &[(u32, u32)] {
        if self.contig_intervals.len() == 1 && self.contig_id == cid {
            return &self.intervals;
        }
        for (c, ivs) in &self.contig_intervals {
            if *c == cid {
                return ivs.as_slice();
            }
        }
        &[]
    }
}

/// One indexed 0-based half-open interval pointing to its owning gene.
#[derive(Debug, Clone, Copy)]
pub struct IndexedInterval {
    pub start: u32,
    pub end: u32,
    pub gene_idx: u32,
    pub strand: Strand,
}

/// Sorted interval index for a single contig with prefix-max-end bounds.
#[derive(Debug, Clone, Default)]
pub struct ContigIndex {
    pub intervals: Vec<IndexedInterval>,
    pub prefix_max_end: Vec<u32>,
}

impl ContigIndex {
    /// Builds a sorted interval index with `prefix_max_end` from unsorted intervals.
    pub fn build(mut intervals: Vec<IndexedInterval>) -> Self {
        intervals.sort_unstable_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));
        let mut prefix_max_end = Vec::with_capacity(intervals.len());
        let mut running_max = 0u32;
        for iv in &intervals {
            if iv.end > running_max {
                running_max = iv.end;
            }
            prefix_max_end.push(running_max);
        }
        Self {
            intervals,
            prefix_max_end,
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.intervals.is_empty()
    }

    /// Appends `(gene_idx, overlap_bp)` for every interval overlapping `[q_start, q_end)`.
    ///
    /// Uses `O(log G + k)` binary search over sorted starts and `prefix_max_end`.
    #[inline]
    pub fn query_overlaps(
        &self,
        q_start: u32,
        q_end: u32,
        required_strand: Option<Strand>,
        out: &mut Vec<(u32, u32)>,
    ) {
        if q_start >= q_end || self.intervals.is_empty() {
            return;
        }
        let hi = self.intervals.partition_point(|iv| iv.start < q_end);
        if hi == 0 {
            return;
        }
        let lo = self.prefix_max_end[..hi].partition_point(|&m| m <= q_start);
        for iv in &self.intervals[lo..hi] {
            if iv.end > q_start {
                if let Some(req) = required_strand {
                    if iv.strand != req {
                        continue;
                    }
                }
                let ov = iv.end.min(q_end) - iv.start.max(q_start);
                out.push((iv.gene_idx, ov));
            }
        }
    }

    /// Sweep-line query using a monotonic cursor for coordinate-sorted streams.
    ///
    /// Falls back to binary search automatically if `q_start < *last_q_start`.
    #[inline]
    pub fn query_overlaps_sweep(
        &self,
        cursor: &mut usize,
        last_q_start: &mut u32,
        q_start: u32,
        q_end: u32,
        required_strand: Option<Strand>,
        out: &mut Vec<(u32, u32)>,
    ) {
        if q_start >= q_end || self.intervals.is_empty() {
            return;
        }
        if q_start < *last_q_start {
            self.query_overlaps(q_start, q_end, required_strand, out);
            return;
        }
        *last_q_start = q_start;
        let len = self.intervals.len();
        let mut c = *cursor;
        if c < len && self.prefix_max_end[c] <= q_start {
            // Advance linearly for nearby intervals, or jump via binary search if far.
            let mut steps = 0usize;
            while c < len && self.prefix_max_end[c] <= q_start && steps < 16 {
                c += 1;
                steps += 1;
            }
            if c < len && self.prefix_max_end[c] <= q_start {
                c += self.prefix_max_end[c..].partition_point(|&m| m <= q_start);
            }
            *cursor = c;
        }
        let mut i = c;
        while i < len && self.intervals[i].start < q_end {
            let iv = &self.intervals[i];
            if iv.end > q_start {
                let strand_ok = match required_strand {
                    Some(req) => iv.strand == req,
                    None => true,
                };
                if strand_ok {
                    let ov = iv.end.min(q_end) - iv.start.max(q_start);
                    out.push((iv.gene_idx, ov));
                }
            }
            i += 1;
        }
    }

    /// Calls `f(gene_idx)` for each interval overlapping `[q_start, q_end)` using sweep-line state.
    #[inline]
    pub fn for_each_overlapping_sweep<F>(
        &self,
        cursor: &mut usize,
        last_q_start: &mut u32,
        q_start: u32,
        q_end: u32,
        mut f: F,
    ) where
        F: FnMut(u32),
    {
        if q_start >= q_end || self.intervals.is_empty() {
            return;
        }
        let len = self.intervals.len();
        if q_start < *last_q_start {
            let hi = self.intervals.partition_point(|iv| iv.start < q_end);
            if hi == 0 {
                return;
            }
            let lo = self.prefix_max_end[..hi].partition_point(|&m| m <= q_start);
            for iv in &self.intervals[lo..hi] {
                if iv.end > q_start {
                    f(iv.gene_idx);
                }
            }
            return;
        }
        *last_q_start = q_start;
        let mut c = *cursor;
        if c < len && self.prefix_max_end[c] <= q_start {
            let mut steps = 0usize;
            while c < len && self.prefix_max_end[c] <= q_start && steps < 16 {
                c += 1;
                steps += 1;
            }
            if c < len && self.prefix_max_end[c] <= q_start {
                c += self.prefix_max_end[c..].partition_point(|&m| m <= q_start);
            }
            *cursor = c;
        }
        let mut i = c;
        while i < len && self.intervals[i].start < q_end {
            let iv = &self.intervals[i];
            if iv.end > q_start {
                f(iv.gene_idx);
            }
            i += 1;
        }
    }
}

/// Indexed annotation database parsed from GFF3, GTF, or SAF.
#[derive(Debug, Clone)]
pub struct Annotation {
    pub genes: Vec<Gene>,
    pub contig_names: Vec<String>,
    pub contig_name_to_id: HashMap<String, usize>,
    pub contig_indices: Vec<ContigIndex>,
}

/// Options controlling annotation parsing.
#[derive(Debug, Clone)]
pub struct AnnotationConfig {
    /// Allowed feature types (empty or contains `*`/`all` means accept all types).
    pub feature_types: HashSet<String>,
    /// Primary attribute key (e.g. `locus_tag`, `ID`, `gene_id`).
    pub attr_id: String,
    /// Fallback attribute keys tried when `attr_id` is absent.
    pub fallback_attrs: Vec<String>,
}

impl AnnotationConfig {
    pub fn for_count(types_csv: &str, attr_id: &str) -> Self {
        let feature_types = parse_types_csv(types_csv);
        let fallback_attrs = default_fallbacks(attr_id);
        Self {
            feature_types,
            attr_id: attr_id.to_string(),
            fallback_attrs,
        }
    }

    pub fn for_gene_depths(types_csv: &str, attr_id: &str) -> Self {
        let feature_types = parse_types_csv(types_csv);
        let fallback_attrs = default_fallbacks(attr_id);
        Self {
            feature_types,
            attr_id: attr_id.to_string(),
            fallback_attrs,
        }
    }
}

fn parse_types_csv(csv: &str) -> HashSet<String> {
    let mut set = HashSet::new();
    for part in csv.split(',') {
        let t = part.trim();
        if t.is_empty() {
            continue;
        }
        if t == "*" || t.eq_ignore_ascii_case("all") {
            set.clear();
            return set;
        }
        set.insert(t.to_string());
    }
    set
}

fn default_fallbacks(attr_id: &str) -> Vec<String> {
    match attr_id {
        "locus_tag" => vec!["ID".to_string(), "gene_id".to_string()],
        "gene_id" => vec!["ID".to_string(), "locus_tag".to_string()],
        "ID" => vec!["locus_tag".to_string(), "gene_id".to_string()],
        _ => Vec::new(),
    }
}

/// Percent-decodes GFF3 attribute values (`%XX`).
fn percent_decode(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            if let (Some(h), Some(l)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2])) {
                out.push((h << 4) | l);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

#[inline]
fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

/// Extracts an attribute value from a GFF3 (`key=val;`) or GTF (`key "val";`) column.
pub fn extract_attr(attr_col: &str, key: &str) -> Option<String> {
    for raw_part in attr_col.split(';') {
        let part = raw_part.trim();
        if part.is_empty() {
            continue;
        }
        // GFF3 style: key=value
        if let Some((k, v)) = part.split_once('=') {
            if k.trim() == key {
                let val = v.trim();
                if !val.is_empty() {
                    return Some(percent_decode(val));
                }
            }
            continue;
        }
        // GTF style: key "value" or key value
        let mut split_idx = None;
        for (idx, ch) in part.char_indices() {
            if ch.is_ascii_whitespace() {
                split_idx = Some(idx);
                break;
            }
        }
        if let Some(idx) = split_idx {
            let k = &part[..idx];
            if k == key {
                let mut val = part[idx..].trim();
                if val.len() >= 2 && val.starts_with('"') && val.ends_with('"') {
                    val = &val[1..val.len() - 1];
                }
                if !val.is_empty() {
                    return Some(val.to_string());
                }
            }
        }
    }
    None
}

fn extract_gene_id(attr_col: &str, cfg: &AnnotationConfig) -> Option<String> {
    if let Some(v) = extract_attr(attr_col, &cfg.attr_id) {
        return Some(v);
    }
    for fb in &cfg.fallback_attrs {
        if let Some(v) = extract_attr(attr_col, fb) {
            return Some(v);
        }
    }
    None
}

/// Merges overlapping or adjacent 0-based half-open intervals in place and returns total bp length.
fn merge_intervals(ivs: &mut Vec<(u32, u32)>) -> u32 {
    if ivs.is_empty() {
        return 0;
    }
    ivs.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let mut write = 0usize;
    for i in 1..ivs.len() {
        if ivs[i].0 <= ivs[write].1 {
            if ivs[i].1 > ivs[write].1 {
                ivs[write].1 = ivs[i].1;
            }
        } else {
            write += 1;
            ivs[write] = ivs[i];
        }
    }
    ivs.truncate(write + 1);
    ivs.iter().map(|&(s, e)| e - s).sum()
}

struct PendingGene {
    id: String,
    feature_type: String,
    /// Per-contig interval groups: `(contig_id, contig_name, intervals_with_strand)`.
    by_contig: Vec<(usize, String, Vec<(u32, u32, Strand)>)>,
}

/// Loads a GFF3, GTF, or SAF annotation file (plain or `.gz`) and constructs per-contig interval indices.
pub fn load_annotation(path: &Path, cfg: &AnnotationConfig) -> io::Result<Annotation> {
    let reader = open_maybe_gz(path)?;
    let is_saf_ext = path
        .to_str()
        .map(|s| s.ends_with(".saf") || s.ends_with(".saf.gz"))
        .unwrap_or(false);
    parse_annotation_reader(BufReader::new(reader), cfg, is_saf_ext)
}

/// Parses GFF3, GTF, or SAF records from any `BufRead` source.
pub fn parse_annotation_reader<R: BufRead>(
    reader: R,
    cfg: &AnnotationConfig,
    hint_saf: bool,
) -> io::Result<Annotation> {
    let mut contig_names: Vec<String> = Vec::new();
    let mut contig_name_to_id: HashMap<String, usize> = HashMap::new();
    let mut pending_genes: Vec<PendingGene> = Vec::new();
    let mut gene_id_to_idx: HashMap<String, usize> = HashMap::new();

    let mut is_saf = hint_saf;
    let mut saw_first_data = false;

    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with("##FASTA") {
            break;
        }
        if trimmed.starts_with('#') {
            continue;
        }

        if !saw_first_data {
            saw_first_data = true;
            if trimmed.starts_with("GeneID\tChr\tStart\tEnd")
                || trimmed.starts_with("Geneid\tChr\tStart\tEnd")
            {
                is_saf = true;
                continue;
            }
        }

        if is_saf {
            let mut cols = trimmed.split('\t');
            let gid = match cols.next() {
                Some(v) if !v.is_empty() => v,
                _ => continue,
            };
            let seqid = match cols.next() {
                Some(v) if !v.is_empty() => v.split_whitespace().next().unwrap_or(v),
                _ => continue,
            };
            let start_1: u32 = match cols.next().and_then(|s| s.parse().ok()) {
                Some(v) => v,
                None => continue,
            };
            let end_1: u32 = match cols.next().and_then(|s| s.parse().ok()) {
                Some(v) => v,
                None => continue,
            };
            let strand_byte = cols
                .next()
                .and_then(|s| s.as_bytes().first().copied())
                .unwrap_or(b'+');
            if end_1 < start_1 || end_1 == 0 {
                continue;
            }
            let start_0 = start_1.saturating_sub(1);
            let end_0 = end_1;
            add_feature(
                gid.to_string(),
                seqid,
                start_0,
                end_0,
                Strand::from_byte(strand_byte),
                "SAF",
                &mut contig_names,
                &mut contig_name_to_id,
                &mut pending_genes,
                &mut gene_id_to_idx,
            );
            continue;
        }

        let mut cols = trimmed.split('\t');
        let seqid_raw = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _source = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let ftype = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        if !cfg.feature_types.is_empty() && !cfg.feature_types.contains(ftype) {
            continue;
        }
        let start_1: u32 = match cols.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let end_1: u32 = match cols.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let _score = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let strand_str = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _phase = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let attrs = match cols.next() {
            Some(v) => v,
            None => continue,
        };

        if end_1 < start_1 || end_1 == 0 {
            continue;
        }
        let gid = match extract_gene_id(attrs, cfg) {
            Some(id) => id,
            None => continue,
        };
        let seqid = seqid_raw.split_whitespace().next().unwrap_or(seqid_raw);
        let start_0 = start_1.saturating_sub(1);
        let end_0 = end_1;
        let strand_byte = strand_str.as_bytes().first().copied().unwrap_or(b'.');

        add_feature(
            gid,
            seqid,
            start_0,
            end_0,
            Strand::from_byte(strand_byte),
            ftype,
            &mut contig_names,
            &mut contig_name_to_id,
            &mut pending_genes,
            &mut gene_id_to_idx,
        );
    }

    if pending_genes.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no usable features were loaded from annotation",
        ));
    }

    let mut per_contig_ivs: Vec<Vec<IndexedInterval>> = vec![Vec::new(); contig_names.len()];
    let mut genes = Vec::with_capacity(pending_genes.len());

    for (gene_idx, mut pg) in pending_genes.into_iter().enumerate() {
        // Canonicalize contig order within each feature so metadata and indexing are independent of row order.
        pg.by_contig.sort_unstable_by(|a, b| a.1.cmp(&b.1));

        let mut total_length = 0u32;
        let mut contig_label = String::new();
        let mut contig_intervals = Vec::with_capacity(pg.by_contig.len());
        let mut segments: Vec<(String, u32, u32, Strand)> = Vec::new();
        let first_cid = pg.by_contig[0].0;

        for (ci, (cid, cname, strand_ivs)) in pg.by_contig.into_iter().enumerate() {
            if ci > 0 {
                contig_label.push(';');
            }
            contig_label.push_str(&cname);

            let mut all_ivs: Vec<(u32, u32)> = strand_ivs.iter().map(|&(s, e, _)| (s, e)).collect();
            total_length = total_length.saturating_add(merge_intervals(&mut all_ivs));
            contig_intervals.push((cid, all_ivs));

            for target_strand in [Strand::Plus, Strand::Minus, Strand::Unknown] {
                let mut s_ivs: Vec<(u32, u32)> = strand_ivs
                    .iter()
                    .filter(|&&(_, _, st)| st == target_strand)
                    .map(|&(s, e, _)| (s, e))
                    .collect();
                if s_ivs.is_empty() {
                    continue;
                }
                merge_intervals(&mut s_ivs);
                for &(s, e) in &s_ivs {
                    per_contig_ivs[cid].push(IndexedInterval {
                        start: s,
                        end: e,
                        gene_idx: gene_idx as u32,
                        strand: target_strand,
                    });
                    segments.push((cname.clone(), s + 1, e, target_strand));
                }
            }
        }

        segments.sort_unstable_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
                .then_with(|| a.3.cmp(&b.3))
        });

        let primary_ivs = contig_intervals[0].1.clone();
        let start_1 = primary_ivs.first().map(|&(s, _)| s + 1).unwrap_or(1);
        let end_1 = primary_ivs.last().map(|&(_, e)| e).unwrap_or(start_1);
        let primary_strand = segments.first().map(|s| s.3).unwrap_or(Strand::Unknown);

        genes.push(Gene {
            id: pg.id,
            contig: contig_label,
            contig_id: first_cid,
            start: start_1,
            end: end_1,
            strand: primary_strand,
            length: total_length,
            feature_type: pg.feature_type,
            intervals: primary_ivs,
            contig_intervals,
            segments,
        });
    }

    let contig_indices = per_contig_ivs
        .into_iter()
        .map(ContigIndex::build)
        .collect();

    Ok(Annotation {
        genes,
        contig_names,
        contig_name_to_id,
        contig_indices,
    })
}

#[allow(clippy::too_many_arguments)]
fn add_feature(
    gid: String,
    seqid: &str,
    start_0: u32,
    end_0: u32,
    strand: Strand,
    ftype: &str,
    contig_names: &mut Vec<String>,
    contig_name_to_id: &mut HashMap<String, usize>,
    pending_genes: &mut Vec<PendingGene>,
    gene_id_to_idx: &mut HashMap<String, usize>,
) {
    let contig_id = match contig_name_to_id.get(seqid) {
        Some(&cid) => cid,
        None => {
            let cid = contig_names.len();
            contig_names.push(seqid.to_string());
            contig_name_to_id.insert(seqid.to_string(), cid);
            cid
        }
    };

    if let Some(&gidx) = gene_id_to_idx.get(&gid) {
        let g = &mut pending_genes[gidx];
        if let Some((_, _, ivs)) = g.by_contig.iter_mut().find(|(cid, _, _)| *cid == contig_id) {
            ivs.push((start_0, end_0, strand));
        } else {
            g.by_contig
                .push((contig_id, seqid.to_string(), vec![(start_0, end_0, strand)]));
        }
    } else {
        let gidx = pending_genes.len();
        gene_id_to_idx.insert(gid.clone(), gidx);
        pending_genes.push(PendingGene {
            id: gid,
            feature_type: ftype.to_string(),
            by_contig: vec![(contig_id, seqid.to_string(), vec![(start_0, end_0, strand)])],
        });
    }
}
