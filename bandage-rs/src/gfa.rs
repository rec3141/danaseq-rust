//! GFA v1.0 (+ v1.1 W-walk) parser and bidirected assembly graph data structures.

use std::collections::{HashMap, HashSet};
use std::io;
use std::path::Path;

use crate::zlib::open_maybe_gz;

/// A GFA segment (`S` record).
#[derive(Debug, Clone)]
pub struct Segment {
    pub id: String,
    pub seq: Vec<u8>,
    pub len: usize,
    pub depth: Option<f64>,
    pub kc: Option<u64>,
    pub rc: Option<u64>,
    pub gc: f64,
    pub raw_tags: Vec<String>,
}

impl Segment {
    /// Returns segment coverage depth, defaulting to 1.0 when no depth tag is present.
    pub fn effective_depth(&self) -> f64 {
        self.depth.unwrap_or(1.0)
    }
}

/// An original GFA link (`L` record) preserved verbatim for lossless subgraph export.
#[derive(Debug, Clone)]
pub struct RawLink {
    pub from: usize,
    pub from_orient: bool,
    pub to: usize,
    pub to_orient: bool,
    pub cigar: String,
    pub overlap_bp: usize,
    pub raw_tags: Vec<String>,
}

/// A deduplicated canonical bidirected edge connecting two oriented segment ends.
#[derive(Debug, Clone)]
pub struct CanonicalEdge {
    pub from: usize,
    pub from_orient: bool,
    pub to: usize,
    pub to_orient: bool,
    pub overlap_bp: usize,
    pub is_self_loop: bool,
    pub is_circular_self_loop: bool,
}

/// Directed adjacency entry leaving oriented segment `(u, ou)` and entering `(to, to_orient)`.
#[derive(Debug, Clone, Copy)]
pub struct AdjEdge {
    pub to: usize,
    pub to_orient: bool,
    pub overlap_bp: usize,
    pub edge_idx: usize,
}

/// A GFA path (`P` record).
#[derive(Debug, Clone)]
pub struct PathRecord {
    pub name: String,
    pub steps: Vec<(usize, bool)>,
    pub raw_line: String,
}

/// A GFA v1.1 walk (`W` record).
#[derive(Debug, Clone)]
pub struct WalkRecord {
    pub name: String,
    pub steps: Vec<(usize, bool)>,
    pub raw_line: String,
}

/// Complete parsed GFA assembly graph with canonical bidirected adjacency.
#[derive(Debug, Clone)]
pub struct GfaGraph {
    pub headers: Vec<String>,
    pub segments: Vec<Segment>,
    pub seg_index: HashMap<String, usize>,
    pub raw_links: Vec<RawLink>,
    pub canonical_edges: Vec<CanonicalEdge>,
    /// Outgoing adjacency list indexed by `orient_idx(seg, orient)`.
    pub out_adj: Vec<Vec<AdjEdge>>,
    /// Undirected neighbor list per segment for fast connected-component and hop-distance BFS.
    pub undir_adj: Vec<Vec<usize>>,
    pub paths: Vec<PathRecord>,
    pub walks: Vec<WalkRecord>,
    /// Maps unambiguous GFA `P` or `W` names to their constituent segment indices.
    pub path_to_segs: HashMap<String, Vec<usize>>,
    /// Path or walk lookup names that matched multiple distinct `P`/`W` records.
    pub ambiguous_path_names: HashSet<String>,
}

#[inline]
pub fn orient_idx(seg: usize, orient: bool) -> usize {
    (seg << 1) | if orient { 0 } else { 1 }
}

impl GfaGraph {
    /// Loads a plain or gzip-compressed GFA v1.0 (+ W-walk) file, retaining segment sequences.
    pub fn from_file(path: &Path) -> io::Result<Self> {
        Self::from_file_opts(path, true)
    }

    /// Loads a plain or gzip-compressed GFA v1.0 (+ W-walk) file; when `keep_seq` is false,
    /// sequence length and GC fraction are computed on the fly without retaining raw base buffers.
    pub fn from_file_opts(path: &Path, keep_seq: bool) -> io::Result<Self> {
        let mut reader = open_maybe_gz(path)?;
        let mut headers = Vec::new();
        let mut segments = Vec::new();
        let mut seg_index = HashMap::new();

        struct PendingLink {
            from_id: String,
            from_orient: bool,
            to_id: String,
            to_orient: bool,
            cigar: String,
            overlap_bp: usize,
            raw_tags: Vec<String>,
        }
        struct PendingPath {
            name: String,
            segs_field: String,
            raw_line: String,
        }
        struct PendingWalk {
            bare_name: Option<String>,
            qualified_name: String,
            interval_name: Option<String>,
            walk_field: String,
            raw_line: String,
        }

        let mut pending_links = Vec::new();
        let mut pending_paths = Vec::new();
        let mut pending_walks = Vec::new();

        let mut raw_buf: Vec<u8> = Vec::with_capacity(64 * 1024);
        loop {
            raw_buf.clear();
            let n = reader.read_until(b'\n', &mut raw_buf)?;
            if n == 0 {
                break;
            }
            while matches!(raw_buf.last(), Some(b'\n' | b'\r')) {
                raw_buf.pop();
            }
            if raw_buf.is_empty() {
                continue;
            }
            let first = raw_buf[0];
            match first {
                b'H' => {
                    headers.push(String::from_utf8_lossy(&raw_buf).into_owned());
                }
                b'S' => {
                    let mut fields = raw_buf.split(|&b| b == b'\t');
                    let _rec = fields.next();
                    let id_bytes = match fields.next() {
                        Some(s) if !s.is_empty() => s,
                        _ => continue,
                    };
                    let id = String::from_utf8_lossy(id_bytes).into_owned();
                    let seq_bytes = fields.next().unwrap_or(b"*");
                    let mut raw_tags = Vec::new();
                    let mut ln_tag: Option<usize> = None;
                    let mut dp_tag: Option<f64> = None;
                    let mut kc_tag: Option<u64> = None;
                    let mut rc_tag: Option<u64> = None;

                    for tag_b in fields {
                        if tag_b.is_empty() {
                            continue;
                        }
                        let tag = String::from_utf8_lossy(tag_b);
                        if keep_seq {
                            raw_tags.push(tag.as_ref().to_string());
                        }
                        if let Some(rest) = tag.strip_prefix("LN:i:") {
                            if let Ok(v) = rest.parse::<usize>() {
                                ln_tag = Some(v);
                            }
                        } else if let Some(rest) = tag.strip_prefix("dp:f:") {
                            if let Ok(v) = rest.parse::<f64>() {
                                dp_tag = Some(v);
                            }
                        } else if let Some(rest) = tag.strip_prefix("dp:i:") {
                            if let Ok(v) = rest.parse::<f64>() {
                                dp_tag = Some(v);
                            }
                        } else if let Some(rest) = tag.strip_prefix("KC:i:") {
                            if let Ok(v) = rest.parse::<u64>() {
                                kc_tag = Some(v);
                            }
                        } else if let Some(rest) = tag.strip_prefix("RC:i:") {
                            if let Ok(v) = rest.parse::<u64>() {
                                rc_tag = Some(v);
                            }
                        }
                    }

                    let (seq, len, gc) = if seq_bytes == b"*" || seq_bytes.is_empty() {
                        (Vec::new(), ln_tag.unwrap_or(0), 0.0)
                    } else {
                        let slen = seq_bytes.len();
                        let mut gc_cnt = 0usize;
                        let mut acgt_cnt = 0usize;
                        let mut s = if keep_seq {
                            Vec::with_capacity(slen)
                        } else {
                            Vec::new()
                        };
                        if keep_seq {
                            for &b in seq_bytes {
                                match b.to_ascii_uppercase() {
                                    b'G' | b'C' => {
                                        gc_cnt += 1;
                                        acgt_cnt += 1;
                                    }
                                    b'A' | b'T' => {
                                        acgt_cnt += 1;
                                    }
                                    _ => {}
                                }
                                // Preserve original base case (including soft-masking) for lossless export.
                                s.push(b);
                            }
                        } else {
                            for &b in seq_bytes {
                                match b {
                                    b'G' | b'C' | b'g' | b'c' => {
                                        gc_cnt += 1;
                                        acgt_cnt += 1;
                                    }
                                    b'A' | b'T' | b'a' | b't' => {
                                        acgt_cnt += 1;
                                    }
                                    _ => {}
                                }
                            }
                        }
                        let gc_frac = if acgt_cnt > 0 {
                            gc_cnt as f64 / acgt_cnt as f64
                        } else {
                            0.0
                        };
                        (s, slen, gc_frac)
                    };

                    let depth = if let Some(d) = dp_tag {
                        Some(d)
                    } else if let Some(kc) = kc_tag {
                        Some(kc as f64 / len.max(1) as f64)
                    } else if let Some(rc) = rc_tag {
                        Some(rc as f64 / len.max(1) as f64)
                    } else {
                        None
                    };

                    if seg_index.contains_key(&id) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("duplicate GFA segment name: '{id}'"),
                        ));
                    }
                    let idx = segments.len();
                    seg_index.insert(id.clone(), idx);
                    segments.push(Segment {
                        id,
                        seq,
                        len,
                        depth,
                        kc: kc_tag,
                        rc: rc_tag,
                        gc,
                        raw_tags,
                    });
                }
                b'L' => {
                    let trimmed = String::from_utf8_lossy(&raw_buf);
                    let mut fields = trimmed.split('\t');
                    let _rec = fields.next();
                    let from_id = match fields.next() {
                        Some(s) => s.to_string(),
                        None => continue,
                    };
                    let from_orient = match fields.next() {
                        Some("+") => true,
                        Some("-") => false,
                        _ => continue,
                    };
                    let to_id = match fields.next() {
                        Some(s) => s.to_string(),
                        None => continue,
                    };
                    let to_orient = match fields.next() {
                        Some("+") => true,
                        Some("-") => false,
                        _ => continue,
                    };
                    let cigar = fields.next().unwrap_or("*").to_string();
                    let overlap_bp = parse_cigar_overlap(&cigar);
                    let raw_tags: Vec<String> = fields
                        .filter(|t| !t.is_empty())
                        .map(|t| t.to_string())
                        .collect();
                    pending_links.push(PendingLink {
                        from_id,
                        from_orient,
                        to_id,
                        to_orient,
                        cigar,
                        overlap_bp,
                        raw_tags,
                    });
                }
                b'P' => {
                    let trimmed = String::from_utf8_lossy(&raw_buf).into_owned();
                    let mut fields = trimmed.split('\t');
                    let _rec = fields.next();
                    let name = match fields.next() {
                        Some(s) => s.to_string(),
                        None => continue,
                    };
                    let segs_field = fields.next().unwrap_or("").to_string();
                    pending_paths.push(PendingPath {
                        name,
                        segs_field,
                        raw_line: trimmed,
                    });
                }
                b'W' => {
                    let trimmed = String::from_utf8_lossy(&raw_buf).into_owned();
                    let mut fields = trimmed.split('\t');
                    let _rec = fields.next();
                    let sample = fields.next().unwrap_or("");
                    let hap = fields.next().unwrap_or("0");
                    let seq_id = fields.next().unwrap_or("");
                    let start = fields.next().unwrap_or("");
                    let end = fields.next().unwrap_or("");
                    let walk_field = fields.next().unwrap_or("").to_string();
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
                    pending_walks.push(PendingWalk {
                        bare_name,
                        qualified_name,
                        interval_name,
                        walk_field,
                        raw_line: trimmed,
                    });
                }
                _ => {}
            }
        }

        let n_segs = segments.len();
        let mut raw_links = Vec::with_capacity(pending_links.len());
        let mut canonical_edges = Vec::new();
        let mut seen_canon: HashSet<(usize, bool, usize, bool, usize)> = HashSet::new();
        let mut out_adj = vec![Vec::new(); n_segs * 2];
        let mut undir_adj = vec![Vec::new(); n_segs];

        for pl in pending_links {
            let (&from, &to) = match (seg_index.get(&pl.from_id), seg_index.get(&pl.to_id)) {
                (Some(u), Some(v)) => (u, v),
                _ => continue,
            };
            raw_links.push(RawLink {
                from,
                from_orient: pl.from_orient,
                to,
                to_orient: pl.to_orient,
                cigar: pl.cigar,
                overlap_bp: pl.overlap_bp,
                raw_tags: pl.raw_tags,
            });

            let fwd = (from, pl.from_orient, to, pl.to_orient);
            let rev = (to, !pl.to_orient, from, !pl.from_orient);
            let canon = if fwd <= rev { fwd } else { rev };
            let key = (canon.0, canon.1, canon.2, canon.3, pl.overlap_bp);
            if !seen_canon.insert(key) {
                continue;
            }

            let is_self_loop = from == to;
            let is_circular_self_loop = is_self_loop && (pl.from_orient == pl.to_orient);
            let edge_idx = canonical_edges.len();
            canonical_edges.push(CanonicalEdge {
                from: canon.0,
                from_orient: canon.1,
                to: canon.2,
                to_orient: canon.3,
                overlap_bp: pl.overlap_bp,
                is_self_loop,
                is_circular_self_loop,
            });

            out_adj[orient_idx(canon.0, canon.1)].push(AdjEdge {
                to: canon.2,
                to_orient: canon.3,
                overlap_bp: pl.overlap_bp,
                edge_idx,
            });
            let twin = (canon.2, !canon.3, canon.0, !canon.1);
            if twin != canon {
                out_adj[orient_idx(twin.0, twin.1)].push(AdjEdge {
                    to: twin.2,
                    to_orient: twin.3,
                    overlap_bp: pl.overlap_bp,
                    edge_idx,
                });
            }

            if canon.0 != canon.2 {
                undir_adj[canon.0].push(canon.2);
                undir_adj[canon.2].push(canon.0);
            }
        }

        // Sort adjacency lists deterministically for reproducible traversal and layout.
        for adj in &mut out_adj {
            adj.sort_by_key(|e| (e.to, e.to_orient, e.overlap_bp, e.edge_idx));
        }
        for adj in &mut undir_adj {
            adj.sort_unstable();
            adj.dedup();
        }

        struct ValidPathEntry {
            name: String,
            steps: Vec<(usize, bool)>,
            seg_ids: Vec<usize>,
            raw_line: String,
        }
        struct ValidWalkEntry {
            bare_name: Option<String>,
            qualified_name: String,
            interval_name: Option<String>,
            steps: Vec<(usize, bool)>,
            seg_ids: Vec<usize>,
            raw_line: String,
        }

        let mut valid_paths = Vec::with_capacity(pending_paths.len());
        let mut key_counts: HashMap<String, usize> = HashMap::new();
        for pp in pending_paths {
            let mut steps = Vec::new();
            let mut seg_ids = Vec::new();
            let mut all_resolved = true;
            for tok in pp.segs_field.split(',') {
                let tok = tok.trim();
                if tok.len() < 2 {
                    all_resolved = false;
                    break;
                }
                let last = tok.as_bytes()[tok.len() - 1];
                let orient = match last {
                    b'+' => true,
                    b'-' => false,
                    _ => {
                        all_resolved = false;
                        break;
                    }
                };
                let sid = &tok[..tok.len() - 1];
                if let Some(&idx) = seg_index.get(sid) {
                    steps.push((idx, orient));
                    seg_ids.push(idx);
                } else {
                    all_resolved = false;
                    break;
                }
            }
            if all_resolved && !steps.is_empty() {
                *key_counts.entry(pp.name.clone()).or_insert(0) += 1;
                valid_paths.push(ValidPathEntry {
                    name: pp.name,
                    steps,
                    seg_ids,
                    raw_line: pp.raw_line,
                });
            }
        }

        let mut valid_walks = Vec::with_capacity(pending_walks.len());
        for pw in pending_walks {
            let mut steps = Vec::new();
            let mut seg_ids = Vec::new();
            let mut all_resolved = true;
            let bytes = pw.walk_field.as_bytes();
            let mut i = 0usize;
            while i < bytes.len() {
                let orient = match bytes[i] {
                    b'>' => true,
                    b'<' => false,
                    _ => {
                        all_resolved = false;
                        break;
                    }
                };
                i += 1;
                let start = i;
                while i < bytes.len() && bytes[i] != b'>' && bytes[i] != b'<' {
                    i += 1;
                }
                let sid = &pw.walk_field[start..i];
                if sid.is_empty() {
                    all_resolved = false;
                    break;
                }
                if let Some(&idx) = seg_index.get(sid) {
                    steps.push((idx, orient));
                    seg_ids.push(idx);
                } else {
                    all_resolved = false;
                    break;
                }
            }
            if all_resolved && !steps.is_empty() {
                let mut seen_keys: Vec<&str> = Vec::with_capacity(3);
                if let Some(ref b) = pw.bare_name {
                    seen_keys.push(b.as_str());
                }
                if !seen_keys.contains(&pw.qualified_name.as_str()) {
                    seen_keys.push(pw.qualified_name.as_str());
                }
                if let Some(ref iv) = pw.interval_name {
                    if !seen_keys.contains(&iv.as_str()) {
                        seen_keys.push(iv.as_str());
                    }
                }
                for k in seen_keys {
                    *key_counts.entry(k.to_string()).or_insert(0) += 1;
                }
                valid_walks.push(ValidWalkEntry {
                    bare_name: pw.bare_name,
                    qualified_name: pw.qualified_name,
                    interval_name: pw.interval_name,
                    steps,
                    seg_ids,
                    raw_line: pw.raw_line,
                });
            }
        }

        let mut ambiguous_path_names: HashSet<String> = HashSet::new();
        for (k, &cnt) in &key_counts {
            if cnt > 1 {
                ambiguous_path_names.insert(k.clone());
            }
        }

        let mut paths = Vec::with_capacity(valid_paths.len());
        let mut path_to_segs: HashMap<String, Vec<usize>> = HashMap::new();
        for vp in valid_paths {
            if key_counts.get(&vp.name).copied() == Some(1) {
                path_to_segs.insert(vp.name.clone(), vp.seg_ids);
            }
            paths.push(PathRecord {
                name: vp.name,
                steps: vp.steps,
                raw_line: vp.raw_line,
            });
        }

        let mut walks = Vec::with_capacity(valid_walks.len());
        for vw in valid_walks {
            if let Some(ref b) = vw.bare_name {
                if key_counts.get(b).copied() == Some(1) {
                    path_to_segs.insert(b.clone(), vw.seg_ids.clone());
                }
            }
            if key_counts.get(&vw.qualified_name).copied() == Some(1) {
                path_to_segs.insert(vw.qualified_name.clone(), vw.seg_ids.clone());
            }
            if let Some(ref iv) = vw.interval_name {
                if key_counts.get(iv).copied() == Some(1) {
                    path_to_segs.insert(iv.clone(), vw.seg_ids.clone());
                }
            }
            let display_name = if let Some(ref b) = vw.bare_name {
                if key_counts.get(b).copied() == Some(1) {
                    b.clone()
                } else if key_counts.get(&vw.qualified_name).copied() == Some(1) {
                    vw.qualified_name
                } else {
                    vw.interval_name.unwrap_or(vw.qualified_name)
                }
            } else if key_counts.get(&vw.qualified_name).copied() == Some(1) {
                vw.qualified_name
            } else {
                vw.interval_name.unwrap_or(vw.qualified_name)
            };
            walks.push(WalkRecord {
                name: display_name,
                steps: vw.steps,
                raw_line: vw.raw_line,
            });
        }

        Ok(Self {
            headers,
            segments,
            seg_index,
            raw_links,
            canonical_edges,
            out_adj,
            undir_adj,
            paths,
            walks,
            path_to_segs,
            ambiguous_path_names,
        })
    }

    /// Number of canonical links incident on the 3' end of segment `u`.
    #[inline]
    pub fn deg_3p(&self, u: usize) -> usize {
        self.out_adj[orient_idx(u, true)].len()
    }

    /// Number of canonical links incident on the 5' end of segment `u`.
    #[inline]
    pub fn deg_5p(&self, u: usize) -> usize {
        self.out_adj[orient_idx(u, false)].len()
    }

    /// Total incident link degree across both ends of segment `u`.
    #[inline]
    pub fn total_degree(&self, u: usize) -> usize {
        self.deg_5p(u) + self.deg_3p(u)
    }

    /// Returns oriented sequence of segment `u` (`+` forward, `-` reverse complement).
    pub fn oriented_seq(&self, u: usize, orient: bool) -> Vec<u8> {
        let s = &self.segments[u].seq;
        if orient {
            s.clone()
        } else {
            revcomp(s)
        }
    }

    /// Extracts at most `max_len` bases starting at `start` along the oriented segment `(u, orient)`
    /// without cloning the full segment sequence.
    pub fn oriented_slice(&self, u: usize, orient: bool, start: usize, max_len: usize) -> Vec<u8> {
        let s = &self.segments[u].seq;
        let len = s.len();
        if start >= len || max_len == 0 {
            return Vec::new();
        }
        let end = (start + max_len).min(len);
        if orient {
            s[start..end].to_vec()
        } else {
            let fwd_start = len - end;
            let fwd_end = len - start;
            revcomp(&s[fwd_start..fwd_end])
        }
    }

    /// Returns `true` when `name` matches multiple distinct `P`/`W` records.
    pub fn is_ambiguous_name(&self, name: &str) -> bool {
        self.ambiguous_path_names.contains(name)
    }

    /// Resolves a node or unambiguous GFA path/walk name into one or more segment indices.
    pub fn resolve_name(&self, name: &str) -> Vec<usize> {
        if let Some(&idx) = self.seg_index.get(name) {
            return vec![idx];
        }
        if let Some(segs) = self.path_to_segs.get(name) {
            return segs.clone();
        }
        Vec::new()
    }

    /// Computes undirected connected components sorted deterministically by total_bp desc.
    pub fn connected_components(&self) -> Vec<Vec<usize>> {
        let n = self.segments.len();
        let mut visited = vec![false; n];
        let mut comps = Vec::new();
        let mut queue = Vec::new();
        for start in 0..n {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            queue.clear();
            queue.push(start);
            let mut head = 0usize;
            while head < queue.len() {
                let u = queue[head];
                head += 1;
                for &v in &self.undir_adj[u] {
                    if !visited[v] {
                        visited[v] = true;
                        queue.push(v);
                    }
                }
            }
            let mut comp = queue.clone();
            comp.sort_unstable();
            comps.push(comp);
        }
        comps.sort_by(|a, b| {
            let bp_a: usize = a.iter().map(|&u| self.segments[u].len).sum();
            let bp_b: usize = b.iter().map(|&u| self.segments[u].len).sum();
            bp_b
                .cmp(&bp_a)
                .then_with(|| self.segments[a[0]].id.cmp(&self.segments[b[0]].id))
        });
        comps
    }

    /// Loads a 2-column `contig_or_segment<TAB>bin_id` TSV and maps it to segment indices.
    pub fn load_bins_tsv(&self, path: &Path) -> io::Result<HashMap<usize, String>> {
        let mut reader = open_maybe_gz(path)?;
        let mut seg_to_bin: HashMap<usize, String> = HashMap::new();
        let mut line = String::new();
        let mut line_no = 0usize;
        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            line_no += 1;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let mut parts = trimmed.split('\t');
            let name = match parts.next() {
                Some(s) => s.trim(),
                None => continue,
            };
            let bin = match parts.next() {
                Some(s) => s.trim(),
                None => continue,
            };
            if line_no == 1
                && (name.eq_ignore_ascii_case("contig")
                    || name.eq_ignore_ascii_case("contig_id")
                    || name.eq_ignore_ascii_case("node")
                    || name.eq_ignore_ascii_case("segment"))
            {
                continue;
            }
            for seg_idx in self.resolve_name(name) {
                seg_to_bin.entry(seg_idx).or_insert_with(|| bin.to_string());
            }
        }
        Ok(seg_to_bin)
    }
}

/// Parses overlap length in bp from a GFA CIGAR string (e.g. `55M`, `0M`, `*`, `10M1I5M`).
pub fn parse_cigar_overlap(cigar: &str) -> usize {
    if cigar.is_empty() || cigar == "*" {
        return 0;
    }
    let mut total = 0usize;
    let mut num = 0usize;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add((b - b'0') as usize);
        } else {
            match b {
                b'M' | b'=' | b'X' | b'I' => total = total.saturating_add(num),
                _ => {}
            }
            num = 0;
        }
    }
    total
}

/// Computes the reverse complement of an ASCII DNA sequence.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'a' => b't',
            b't' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            _ => b'N',
        });
    }
    out
}

/// Escapes a string for JSON serialization.
pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                out.push_str(&format!("\\u{:04x}", c as u32));
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}
