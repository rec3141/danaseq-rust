//! Bidirected GFA v1.0/v1.1 assembly graph parser, path index, and exact CIGAR overlap trimmer.

use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::zlib::open_maybe_gz;

/// Segment orientation in a bidirected assembly graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Orient {
    Plus = 0,
    Minus = 1,
}

impl Orient {
    #[inline]
    pub fn flip(self) -> Self {
        match self {
            Orient::Plus => Orient::Minus,
            Orient::Minus => Orient::Plus,
        }
    }

    #[inline]
    pub fn as_char(self) -> char {
        match self {
            Orient::Plus => '+',
            Orient::Minus => '-',
        }
    }

    #[inline]
    pub fn from_char(c: u8) -> Option<Self> {
        match c {
            b'+' => Some(Orient::Plus),
            b'-' => Some(Orient::Minus),
            _ => None,
        }
    }
}

/// An oriented segment node `(seg_id, orient)` in the bidirected graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct OrientedSeg {
    pub id: usize,
    pub orient: Orient,
}

impl OrientedSeg {
    #[inline]
    pub fn new(id: usize, orient: Orient) -> Self {
        Self { id, orient }
    }

    #[inline]
    pub fn rev(self) -> Self {
        Self {
            id: self.id,
            orient: self.orient.flip(),
        }
    }

    /// Dense index `2 * id + orient` into adjacency arrays.
    #[inline]
    pub fn node_idx(self) -> usize {
        (self.id << 1) | (self.orient as usize)
    }

    #[inline]
    pub fn from_node_idx(idx: usize) -> Self {
        Self {
            id: idx >> 1,
            orient: if (idx & 1) == 0 {
                Orient::Plus
            } else {
                Orient::Minus
            },
        }
    }
}

/// A GFA `S` segment record.
#[derive(Debug, Clone)]
pub struct Segment {
    pub id: usize,
    pub name: String,
    pub seq: Vec<u8>,
    pub len: usize,
    pub dp: Option<f64>,
    pub kc: Option<u64>,
    pub rc: Option<u64>,
    pub gc_frac: Option<f64>,
}

impl Segment {
    /// Returns the best available segment coverage depth from GFA tags (`dp`, `KC/len`, or `0.0`).
    pub fn gfa_depth(&self) -> f64 {
        if let Some(d) = self.dp {
            return d;
        }
        if let Some(kc) = self.kc {
            if self.len > 0 {
                return kc as f64 / self.len as f64;
            }
        }
        0.0
    }
}

/// Directed link from an oriented source segment to an oriented target segment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LinkEdge {
    pub to: OrientedSeg,
    /// Overlap bases consumed on the 3' suffix of the source oriented segment.
    pub ov_from: usize,
    /// Overlap bases consumed on the 5' prefix of the target oriented segment.
    pub ov_to: usize,
    /// Optional read/edge support count parsed from GFA `RC:i:`/`EC:i:`/`SC:i:` tags.
    pub gfa_rc: Option<u64>,
}

/// Original oriented GFA `L` record preserving exact CIGAR overlap geometry and tags.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawLink {
    pub from: OrientedSeg,
    pub to: OrientedSeg,
    pub cigar: String,
    pub gfa_rc: Option<u64>,
    pub raw_tags: Vec<String>,
}

/// A single segment placement along a GFA `P` or `W` path.
#[derive(Debug, Clone, Copy)]
pub struct PathStep {
    pub seg: OrientedSeg,
    /// 0-based start offset of this segment along the assembled path sequence.
    pub path_start: usize,
    /// 0-based exclusive end offset of this segment along the assembled path sequence.
    pub path_end: usize,
    /// Overlap trimmed from the 5' prefix of this segment relative to the previous step.
    pub left_ov: usize,
}

/// A parsed GFA `P` (path) or `W` (walk) record.
#[derive(Debug, Clone)]
pub struct GfaPath {
    pub name: String,
    pub steps: Vec<PathStep>,
    pub total_len: usize,
}

/// Complete bidirected GFA v1.0/v1.1 assembly graph.
#[derive(Debug, Clone)]
pub struct GfaGraph {
    pub segments: Vec<Segment>,
    pub seg_by_name: HashMap<String, usize>,
    /// Outgoing adjacency list indexed by `OrientedSeg::node_idx()`.
    pub out_adj: Vec<Vec<LinkEdge>>,
    /// Incoming adjacency list indexed by `OrientedSeg::node_idx()`.
    pub in_adj: Vec<Vec<OrientedSeg>>,
    pub paths: Vec<GfaPath>,
    pub path_by_name: HashMap<String, usize>,
    /// Lookup names that matched multiple distinct `P`/`W` records and are therefore ambiguous.
    pub ambiguous_path_names: HashSet<String>,
    /// Maps each `seg_id` to the indices of `P`/`W` paths that traverse it.
    pub seg_to_paths: Vec<Vec<usize>>,
    /// Number of raw `L` lines parsed from the input GFA.
    pub raw_link_lines: usize,
    /// Resolved input `L` records preserving original orientation, CIGAR overlap, and tags.
    pub raw_links: Vec<RawLink>,
    /// Indices into `raw_links` grouped by `link.from.id`.
    pub raw_links_by_from: Vec<Vec<usize>>,
}

/// Reverse complement of a DNA sequence supporting IUPAC ambiguity codes.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'R' | b'r' => b'Y',
            b'Y' | b'y' => b'R',
            b'S' | b's' => b'S',
            b'W' | b'w' => b'W',
            b'K' | b'k' => b'M',
            b'M' | b'm' => b'K',
            b'B' | b'b' => b'V',
            b'V' | b'v' => b'B',
            b'D' | b'd' => b'H',
            b'H' | b'h' => b'D',
            _ => b'N',
        });
    }
    out
}

/// Parses a GFA v1.0 CIGAR overlap field into `(ov_from, ov_to)`.
///
/// For standard exact overlaps (`55M`), returns `(55, 55)`. For gapped CIGAR overlaps,
/// `M`/`=`/`X` consume both segments, `D`/`N` consume the source suffix, and `I` consumes
/// the target prefix. Wildcard `*` yields `(0, 0)`.
pub fn parse_gfa_cigar(cigar: &str) -> (usize, usize) {
    if cigar.is_empty() || cigar == "*" {
        return (0, 0);
    }
    let mut ov_from = 0usize;
    let mut ov_to = 0usize;
    let mut num = 0usize;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            match b {
                b'M' | b'=' | b'X' => {
                    ov_from += num;
                    ov_to += num;
                }
                b'D' | b'N' => {
                    ov_from += num;
                }
                b'I' => {
                    ov_to += num;
                }
                _ => {}
            }
            num = 0;
        }
    }
    (ov_from, ov_to)
}

/// Canonical undirected key for a bidirected link `(u -> v) ~ (v.rev() -> u.rev())`.
#[inline]
pub fn canonical_link_key(u: OrientedSeg, v: OrientedSeg) -> (OrientedSeg, OrientedSeg) {
    let fwd = (u, v);
    let rev = (v.rev(), u.rev());
    if fwd <= rev {
        fwd
    } else {
        rev
    }
}

fn compute_gc_frac(seq: &[u8]) -> Option<f64> {
    if seq.is_empty() {
        return None;
    }
    let mut gc = 0usize;
    let mut acgt = 0usize;
    for &b in seq {
        match b {
            b'G' | b'C' | b'g' | b'c' => {
                gc += 1;
                acgt += 1;
            }
            b'A' | b'T' | b'a' | b't' => {
                acgt += 1;
            }
            _ => {}
        }
    }
    if acgt == 0 {
        None
    } else {
        Some(gc as f64 / acgt as f64)
    }
}

impl GfaGraph {
    /// Parses a GFA v1.0/v1.1 file (plain or gzip-compressed).
    pub fn from_file<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let reader = BufReader::with_capacity(262_144, open_maybe_gz(path)?);
        Self::from_reader(reader)
    }

    /// Parses a GFA v1.0/v1.1 stream from any buffered reader.
    pub fn from_reader<R: BufRead>(reader: R) -> io::Result<Self> {
        struct PendingLink {
            from_name: String,
            from_or: Orient,
            to_name: String,
            to_or: Orient,
            cigar: String,
            ov_from: usize,
            ov_to: usize,
            rc_opt: Option<u64>,
            raw_tags: Vec<String>,
        }
        struct PendingPath {
            bare_name: Option<String>,
            qualified_name: String,
            interval_name: Option<String>,
            steps: Vec<(String, Orient)>,
            ovs: Vec<usize>,
            syntax_valid: bool,
        }
        let mut segments: Vec<Segment> = Vec::new();
        let mut seg_by_name: HashMap<String, usize> = HashMap::new();
        let mut raw_links: Vec<PendingLink> = Vec::new();
        let mut raw_paths: Vec<PendingPath> = Vec::new();

        for line_res in reader.lines() {
            let line = line_res?;
            let line = line.trim_end_matches(&['\r', '\n'][..]);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut fields = line.split('\t');
            let rec_type = match fields.next() {
                Some(t) => t,
                None => continue,
            };

            match rec_type {
                "S" => {
                    let name = match fields.next() {
                        Some(n) if !n.is_empty() => n.to_string(),
                        _ => continue,
                    };
                    let seq_field = fields.next().unwrap_or("*");
                    let mut ln_tag: Option<usize> = None;
                    let mut kc_tag: Option<u64> = None;
                    let mut dp_tag: Option<f64> = None;
                    let mut rc_tag: Option<u64> = None;

                    for tok in fields {
                        if let Some(rest) = tok.strip_prefix("LN:i:") {
                            if let Ok(v) = rest.parse::<usize>() {
                                ln_tag = Some(v);
                            }
                        } else if let Some(rest) = tok.strip_prefix("KC:i:") {
                            if let Ok(v) = rest.parse::<u64>() {
                                kc_tag = Some(v);
                            }
                        } else if let Some(rest) = tok.strip_prefix("dp:f:") {
                            if let Ok(v) = rest.parse::<f64>() {
                                dp_tag = Some(v);
                            }
                        } else if let Some(rest) = tok.strip_prefix("dp:i:") {
                            if let Ok(v) = rest.parse::<f64>() {
                                dp_tag = Some(v);
                            }
                        } else if let Some(rest) =
                            tok.strip_prefix("rc:i:").or_else(|| tok.strip_prefix("RC:i:"))
                        {
                            if let Ok(v) = rest.parse::<u64>() {
                                rc_tag = Some(v);
                            }
                        }
                    }

                    let (seq, len) = if seq_field == "*" || seq_field.is_empty() {
                        (Vec::new(), ln_tag.unwrap_or(0))
                    } else if seq_field.bytes().all(|b| b.is_ascii_digit()) {
                        // Sequence-stripped GFA encodes segment length directly in column 3.
                        let parsed_len = seq_field.parse::<usize>().unwrap_or(0);
                        (Vec::new(), ln_tag.unwrap_or(parsed_len))
                    } else {
                        let mut s = seq_field.as_bytes().to_vec();
                        for b in &mut s {
                            if b.is_ascii_lowercase() {
                                *b = b.to_ascii_uppercase();
                            }
                        }
                        let slen = s.len();
                        if let Some(ln) = ln_tag {
                            if ln != slen {
                                eprintln!(
                                    "[graph-close-rs] warning: segment '{}' LN:i:{} disagrees with sequence length {}; using sequence length",
                                    name, ln, slen
                                );
                            }
                        }
                        (s, slen)
                    };

                    let gc_frac = compute_gc_frac(&seq);
                    if let Some(&existing_id) = seg_by_name.get(&name) {
                        let seg = &mut segments[existing_id];
                        if !seq.is_empty() {
                            seg.len = seq.len();
                            seg.seq = seq;
                            seg.gc_frac = gc_frac;
                        } else if seg.seq.is_empty() && len > 0 {
                            seg.len = len;
                        }
                        if dp_tag.is_some() {
                            seg.dp = dp_tag;
                        }
                        if kc_tag.is_some() {
                            seg.kc = kc_tag;
                        }
                        if rc_tag.is_some() {
                            seg.rc = rc_tag;
                        }
                    } else {
                        let id = segments.len();
                        seg_by_name.insert(name.clone(), id);
                        segments.push(Segment {
                            id,
                            name,
                            seq,
                            len,
                            dp: dp_tag,
                            kc: kc_tag,
                            rc: rc_tag,
                            gc_frac,
                        });
                    }
                }
                "L" => {
                    let from_name = match fields.next() {
                        Some(s) => s.to_string(),
                        None => continue,
                    };
                    let from_or = match fields
                        .next()
                        .and_then(|s| s.as_bytes().first().copied())
                        .and_then(Orient::from_char)
                    {
                        Some(o) => o,
                        None => continue,
                    };
                    let to_name = match fields.next() {
                        Some(s) => s.to_string(),
                        None => continue,
                    };
                    let to_or = match fields
                        .next()
                        .and_then(|s| s.as_bytes().first().copied())
                        .and_then(Orient::from_char)
                    {
                        Some(o) => o,
                        None => continue,
                    };
                    let cigar = fields.next().unwrap_or("0M").to_string();
                    let (ov_from, ov_to) = parse_gfa_cigar(&cigar);
                    let mut rc_opt: Option<u64> = None;
                    let mut raw_tags = Vec::new();
                    for tok in fields {
                        if tok.is_empty() {
                            continue;
                        }
                        if let Some(rest) = tok
                            .strip_prefix("RC:i:")
                            .or_else(|| tok.strip_prefix("rc:i:"))
                            .or_else(|| tok.strip_prefix("EC:i:"))
                            .or_else(|| tok.strip_prefix("SC:i:"))
                        {
                            if let Ok(v) = rest.parse::<u64>() {
                                rc_opt = Some(v);
                            }
                        }
                        raw_tags.push(tok.to_string());
                    }
                    raw_links.push(PendingLink {
                        from_name,
                        from_or,
                        to_name,
                        to_or,
                        cigar,
                        ov_from,
                        ov_to,
                        rc_opt,
                        raw_tags,
                    });
                }
                "P" => {
                    let pname = match fields.next() {
                        Some(s) if !s.is_empty() => s.to_string(),
                        _ => continue,
                    };
                    let segs_str = match fields.next() {
                        Some(s) => s,
                        None => continue,
                    };
                    let ovs_str = fields.next().unwrap_or("*");
                    let mut parsed_steps = Vec::new();
                    let mut syntax_valid = true;
                    for item in segs_str.split(',') {
                        let item = item.trim();
                        if item.len() < 2 {
                            syntax_valid = false;
                            break;
                        }
                        let last = item.as_bytes()[item.len() - 1];
                        if let Some(o) = Orient::from_char(last) {
                            parsed_steps.push((item[..item.len() - 1].to_string(), o));
                        } else {
                            syntax_valid = false;
                            break;
                        }
                    }
                    let mut parsed_ovs = Vec::new();
                    if ovs_str != "*" && !ovs_str.is_empty() {
                        for ov in ovs_str.split(',') {
                            let (_, ov_to) = parse_gfa_cigar(ov.trim());
                            parsed_ovs.push(ov_to);
                        }
                    }
                    if syntax_valid && !parsed_steps.is_empty() {
                        raw_paths.push(PendingPath {
                            bare_name: Some(pname.clone()),
                            qualified_name: pname,
                            interval_name: None,
                            steps: parsed_steps,
                            ovs: parsed_ovs,
                            syntax_valid: true,
                        });
                    }
                }
                "W" => {
                    // GFA v1.1 Walk: W <sample> <hap> <seq_id> <start> <end> <walk>
                    let sample = fields.next().unwrap_or("");
                    let hap = fields.next().unwrap_or("0");
                    let seq_id = fields.next().unwrap_or("");
                    let start = fields.next().unwrap_or("");
                    let end = fields.next().unwrap_or("");
                    let walk = match fields.next() {
                        Some(w) => w,
                        None => continue,
                    };
                    let (bare_name, qualified_name) = if !seq_id.is_empty() && seq_id != "*" {
                        (
                            Some(seq_id.to_string()),
                            format!("{sample}#{hap}#{seq_id}"),
                        )
                    } else {
                        (None, format!("{sample}#{hap}"))
                    };
                    let interval_name = if !start.is_empty()
                        && start != "*"
                        && !end.is_empty()
                        && end != "*"
                    {
                        Some(format!("{qualified_name}:{start}-{end}"))
                    } else {
                        None
                    };
                    let mut parsed_steps = Vec::new();
                    let mut syntax_valid = true;
                    let bytes = walk.as_bytes();
                    let mut i = 0usize;
                    while i < bytes.len() {
                        let orient = match bytes[i] {
                            b'>' => Orient::Plus,
                            b'<' => Orient::Minus,
                            _ => {
                                syntax_valid = false;
                                break;
                            }
                        };
                        i += 1;
                        let seg_start = i;
                        while i < bytes.len() && bytes[i] != b'>' && bytes[i] != b'<' {
                            i += 1;
                        }
                        if i == seg_start {
                            syntax_valid = false;
                            break;
                        }
                        parsed_steps.push((walk[seg_start..i].to_string(), orient));
                    }
                    if syntax_valid && !parsed_steps.is_empty() {
                        raw_paths.push(PendingPath {
                            bare_name,
                            qualified_name,
                            interval_name,
                            steps: parsed_steps,
                            ovs: Vec::new(),
                            syntax_valid: true,
                        });
                    }
                }
                _ => {}
            }
        }

        let n_nodes = segments.len() * 2;
        let mut out_adj: Vec<Vec<LinkEdge>> = vec![Vec::new(); n_nodes];
        let mut in_adj: Vec<Vec<OrientedSeg>> = vec![Vec::new(); n_nodes];
        let raw_link_lines = raw_links.len();

        let add_directed = |out_adj: &mut [Vec<LinkEdge>],
                            in_adj: &mut [Vec<OrientedSeg>],
                            u: OrientedSeg,
                            v: OrientedSeg,
                            ov_from: usize,
                            ov_to: usize,
                            rc_opt: Option<u64>| {
            let ui = u.node_idx();
            let vi = v.node_idx();
            if let Some(existing) = out_adj[ui].iter_mut().find(|e| e.to == v) {
                if existing.ov_from == 0 && ov_from > 0 {
                    existing.ov_from = ov_from;
                }
                if existing.ov_to == 0 && ov_to > 0 {
                    existing.ov_to = ov_to;
                }
                existing.gfa_rc = match (existing.gfa_rc, rc_opt) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    (Some(a), None) => Some(a),
                    (None, Some(b)) => Some(b),
                    (None, None) => None,
                };
            } else {
                out_adj[ui].push(LinkEdge {
                    to: v,
                    ov_from,
                    ov_to,
                    gfa_rc: rc_opt,
                });
                in_adj[vi].push(u);
            }
        };

        let mut resolved_raw_links: Vec<RawLink> = Vec::with_capacity(raw_links.len());
        let mut raw_links_by_from: Vec<Vec<usize>> = vec![Vec::new(); segments.len()];

        for pl in raw_links {
            let Some(&u_id) = seg_by_name.get(&pl.from_name) else {
                continue;
            };
            let Some(&v_id) = seg_by_name.get(&pl.to_name) else {
                continue;
            };
            let u = OrientedSeg::new(u_id, pl.from_or);
            let v = OrientedSeg::new(v_id, pl.to_or);
            let link_idx = resolved_raw_links.len();
            resolved_raw_links.push(RawLink {
                from: u,
                to: v,
                cigar: pl.cigar,
                gfa_rc: pl.rc_opt,
                raw_tags: pl.raw_tags,
            });
            raw_links_by_from[u_id].push(link_idx);
            add_directed(&mut out_adj, &mut in_adj, u, v, pl.ov_from, pl.ov_to, pl.rc_opt);
            add_directed(
                &mut out_adj,
                &mut in_adj,
                v.rev(),
                u.rev(),
                pl.ov_to,
                pl.ov_from,
                pl.rc_opt,
            );
        }

        for list in &mut out_adj {
            list.sort_by_key(|e| e.to);
        }
        for list in &mut in_adj {
            list.sort();
            list.dedup();
        }

        struct ValidPath {
            bare_name: Option<String>,
            qualified_name: String,
            interval_name: Option<String>,
            steps: Vec<PathStep>,
            total_len: usize,
        }

        let mut valid_paths: Vec<ValidPath> = Vec::with_capacity(raw_paths.len());
        let mut key_counts: HashMap<String, usize> = HashMap::new();

        for pp in raw_paths {
            if !pp.syntax_valid {
                continue;
            }
            let mut steps = Vec::with_capacity(pp.steps.len());
            let mut offset = 0usize;
            let mut prev_seg: Option<OrientedSeg> = None;
            let mut all_valid = true;

            for (idx, (sname, orient)) in pp.steps.iter().enumerate() {
                let Some(&sid) = seg_by_name.get(sname) else {
                    all_valid = false;
                    break;
                };
                let cur = OrientedSeg::new(sid, *orient);
                let slen = segments[sid].len;
                let left_ov = if idx == 0 {
                    0
                } else if idx - 1 < pp.ovs.len() {
                    pp.ovs[idx - 1]
                } else if let Some(prev) = prev_seg {
                    out_adj[prev.node_idx()]
                        .iter()
                        .find(|e| e.to == cur)
                        .map(|e| e.ov_to)
                        .unwrap_or(0)
                } else {
                    0
                };
                let left_ov = left_ov.min(slen);
                let contrib = slen.saturating_sub(left_ov);
                let p_start = offset;
                let p_end = offset + contrib;
                steps.push(PathStep {
                    seg: cur,
                    path_start: p_start,
                    path_end: p_end,
                    left_ov,
                });
                offset = p_end;
                prev_seg = Some(cur);
            }

            if all_valid && !steps.is_empty() {
                let mut seen_keys: Vec<&str> = Vec::with_capacity(3);
                if let Some(ref b) = pp.bare_name {
                    seen_keys.push(b.as_str());
                }
                if !seen_keys.contains(&pp.qualified_name.as_str()) {
                    seen_keys.push(pp.qualified_name.as_str());
                }
                if let Some(ref iv) = pp.interval_name {
                    if !seen_keys.contains(&iv.as_str()) {
                        seen_keys.push(iv.as_str());
                    }
                }
                for k in seen_keys {
                    *key_counts.entry(k.to_string()).or_insert(0) += 1;
                }
                valid_paths.push(ValidPath {
                    bare_name: pp.bare_name,
                    qualified_name: pp.qualified_name,
                    interval_name: pp.interval_name,
                    steps,
                    total_len: offset,
                });
            }
        }

        let mut paths: Vec<GfaPath> = Vec::with_capacity(valid_paths.len());
        let mut path_by_name: HashMap<String, usize> = HashMap::with_capacity(valid_paths.len());
        let mut ambiguous_path_names: HashSet<String> = HashSet::new();
        for (k, &cnt) in &key_counts {
            if cnt > 1 {
                ambiguous_path_names.insert(k.clone());
            }
        }
        let mut seg_to_paths: Vec<Vec<usize>> = vec![Vec::new(); segments.len()];

        for vp in valid_paths {
            let pid = paths.len();
            for st in &vp.steps {
                let entry = &mut seg_to_paths[st.seg.id];
                if entry.last().copied() != Some(pid) && !entry.contains(&pid) {
                    entry.push(pid);
                }
            }
            if let Some(ref b) = vp.bare_name {
                if key_counts.get(b).copied() == Some(1) {
                    path_by_name.insert(b.clone(), pid);
                }
            }
            if key_counts.get(&vp.qualified_name).copied() == Some(1) {
                path_by_name.insert(vp.qualified_name.clone(), pid);
            }
            if let Some(ref iv) = vp.interval_name {
                if key_counts.get(iv).copied() == Some(1) {
                    path_by_name.insert(iv.clone(), pid);
                }
            }
            let display_name = if let Some(ref b) = vp.bare_name {
                if key_counts.get(b).copied() == Some(1) {
                    b.clone()
                } else if key_counts.get(&vp.qualified_name).copied() == Some(1) {
                    vp.qualified_name
                } else {
                    vp.interval_name.unwrap_or(vp.qualified_name)
                }
            } else if key_counts.get(&vp.qualified_name).copied() == Some(1) {
                vp.qualified_name
            } else {
                vp.interval_name.unwrap_or(vp.qualified_name)
            };
            paths.push(GfaPath {
                name: display_name,
                steps: vp.steps,
                total_len: vp.total_len,
            });
        }

        Ok(Self {
            segments,
            seg_by_name,
            out_adj,
            in_adj,
            paths,
            path_by_name,
            ambiguous_path_names,
            seg_to_paths,
            raw_link_lines,
            raw_links: resolved_raw_links,
            raw_links_by_from,
        })
    }

    /// Outgoing edges from oriented segment `u`.
    #[inline]
    pub fn out_edges(&self, u: OrientedSeg) -> &[LinkEdge] {
        &self.out_adj[u.node_idx()]
    }

    /// Incoming oriented segments into `u`.
    #[inline]
    pub fn in_nodes(&self, u: OrientedSeg) -> &[OrientedSeg] {
        &self.in_adj[u.node_idx()]
    }

    /// Looks up the directed link `u -> v`.
    #[inline]
    pub fn find_link(&self, u: OrientedSeg, v: OrientedSeg) -> Option<LinkEdge> {
        self.out_adj[u.node_idx()].iter().copied().find(|e| e.to == v)
    }

    /// Number of canonical undirected links in the bidirected graph.
    pub fn canonical_link_count(&self) -> usize {
        let mut count = 0usize;
        for u_idx in 0..self.out_adj.len() {
            let u = OrientedSeg::from_node_idx(u_idx);
            for e in &self.out_adj[u_idx] {
                if (u, e.to) <= (e.to.rev(), u.rev()) {
                    count += 1;
                }
            }
        }
        count
    }

    /// Returns the oriented DNA sequence of `u`, or empty slice when sequences are absent.
    pub fn oriented_seq(&self, u: OrientedSeg) -> Vec<u8> {
        let s = &self.segments[u.id].seq;
        if s.is_empty() {
            return Vec::new();
        }
        match u.orient {
            Orient::Plus => s.clone(),
            Orient::Minus => revcomp(s),
        }
    }

    /// Computes exact circular length and trimmed overlap bases for a cycle `[s_0, ..., s_{m-1}]`.
    pub fn cycle_length_bp(&self, cycle: &[OrientedSeg]) -> Result<(usize, usize), String> {
        if cycle.is_empty() {
            return Err("empty cycle".to_string());
        }
        let m = cycle.len();
        let mut total_len = 0usize;
        let mut total_ov = 0usize;
        for i in 0..m {
            let u = cycle[i];
            let v = cycle[(i + 1) % m];
            let edge = self.find_link(u, v).ok_or_else(|| {
                format!(
                    "missing GFA link {}{} -> {}{}",
                    self.segments[u.id].name,
                    u.orient.as_char(),
                    self.segments[v.id].name,
                    v.orient.as_char()
                )
            })?;
            let slen = self.segments[u.id].len;
            if edge.ov_from >= slen {
                return Err(format!(
                    "overlap {} >= segment length {} on {}",
                    edge.ov_from, slen, self.segments[u.id].name
                ));
            }
            total_len += slen - edge.ov_from;
            total_ov += edge.ov_from;
        }
        Ok((total_len, total_ov))
    }

    /// Assembles the exact circular sequence of `cycle` by trimming every link's CIGAR overlap.
    ///
    /// Returns `(sequence, total_overlap_trimmed_bp, computed_length_bp)`. When the input GFA
    /// lacks nucleotide sequences (`*` / length-only), `sequence` is empty while length is exact.
    pub fn assemble_circular_sequence(
        &self,
        cycle: &[OrientedSeg],
    ) -> Result<(Vec<u8>, usize, usize), String> {
        let (expected_len, total_ov) = self.cycle_length_bp(cycle)?;
        let has_all_seqs = cycle.iter().all(|s| !self.segments[s.id].seq.is_empty());
        if !has_all_seqs {
            return Ok((Vec::new(), total_ov, expected_len));
        }
        let m = cycle.len();
        let mut seq = Vec::with_capacity(expected_len);
        for i in 0..m {
            let u = cycle[i];
            let v = cycle[(i + 1) % m];
            let edge = self.find_link(u, v).unwrap();
            let oseq = self.oriented_seq(u);
            let keep = oseq.len().saturating_sub(edge.ov_from);
            seq.extend_from_slice(&oseq[..keep]);
        }
        Ok((seq, total_ov, expected_len))
    }

    /// Formats a sequence of oriented segments as a comma-separated GFA path string.
    pub fn format_path(&self, path: &[OrientedSeg]) -> String {
        let mut out = String::new();
        for (i, s) in path.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&self.segments[s.id].name);
            out.push(s.orient.as_char());
        }
        out
    }

    /// Returns `true` when `name` matches multiple distinct `P`/`W` records.
    pub fn is_ambiguous_path_name(&self, name: &str) -> bool {
        self.ambiguous_path_names.contains(name)
    }

    /// Resolves a segment or unambiguous `P`/`W`-path name to its constituent segment IDs.
    pub fn resolve_name_to_segments(&self, name: &str) -> Vec<usize> {
        if let Some(&sid) = self.seg_by_name.get(name) {
            return vec![sid];
        }
        if let Some(&pid) = self.path_by_name.get(name) {
            let mut ids: Vec<usize> = self.paths[pid].steps.iter().map(|st| st.seg.id).collect();
            ids.sort_unstable();
            ids.dedup();
            return ids;
        }
        Vec::new()
    }
}

/// Loads per-segment depths from a MetaBAT2 depth table or a 2-column TSV (`name\tdepth`).
///
/// Accepts either GFA segment names or `P`/`W` path names and returns a vector indexed by `seg_id`
/// containing `Option<f64>` (plus a map of raw contig depths for contig-level consumers).
pub fn load_depths_tsv<P: AsRef<Path>>(
    path: P,
    graph: &GfaGraph,
) -> io::Result<(Vec<Option<f64>>, HashMap<String, f64>)> {
    let reader = BufReader::with_capacity(131_072, open_maybe_gz(path)?);
    let mut raw_depths: HashMap<String, f64> = HashMap::new();
    let mut seg_acc: Vec<(f64, f64)> = vec![(0.0, 0.0); graph.segments.len()];
    let mut direct_depth: Vec<Option<f64>> = vec![None; graph.segments.len()];
    let mut is_metabat_header = false;

    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if line_idx == 0 {
            if cols.len() >= 3
                && (cols[0].eq_ignore_ascii_case("contigName")
                    || cols[2].eq_ignore_ascii_case("totalAvgDepth"))
            {
                is_metabat_header = true;
                continue;
            }
            if cols.len() >= 2 && cols[1].parse::<f64>().is_err() {
                continue;
            }
        }

        let (name, depth) = if is_metabat_header && cols.len() >= 3 {
            match cols[2].parse::<f64>() {
                Ok(d) => (cols[0], d),
                Err(_) => continue,
            }
        } else if cols.len() >= 3 && cols[1].parse::<usize>().is_ok() && cols[2].parse::<f64>().is_ok()
        {
            (cols[0], cols[2].parse::<f64>().unwrap())
        } else if cols.len() >= 2 {
            match cols[1].parse::<f64>() {
                Ok(d) => (cols[0], d),
                Err(_) => continue,
            }
        } else {
            continue;
        };

        if !depth.is_finite() {
            continue;
        }
        raw_depths.insert(name.to_string(), depth);

        if let Some(&sid) = graph.seg_by_name.get(name) {
            direct_depth[sid] = Some(depth);
        } else if let Some(&pid) = graph.path_by_name.get(name) {
            let gpath = &graph.paths[pid];
            for st in &gpath.steps {
                let w = (st.path_end.saturating_sub(st.path_start)).max(1) as f64;
                seg_acc[st.seg.id].0 += depth * w;
                seg_acc[st.seg.id].1 += w;
            }
        }
    }

    let mut seg_depths = vec![None; graph.segments.len()];
    for sid in 0..graph.segments.len() {
        if let Some(d) = direct_depth[sid] {
            seg_depths[sid] = Some(d);
        } else if seg_acc[sid].1 > 0.0 {
            seg_depths[sid] = Some(seg_acc[sid].0 / seg_acc[sid].1);
        }
    }
    Ok((seg_depths, raw_depths))
}
