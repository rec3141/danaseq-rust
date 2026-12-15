//! Input/output parsers for FASTA (plain & `.gz`), GFF3, Bakta `.tsv`,
//! contig-to-MAG bins TSV, HMMER3 `domtblout`, and dbCAN substrate mapping TSV.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{self, BufRead};
use std::path::{Component, Path, PathBuf};

use crate::zlib::open_maybe_gz;

/// A parsed FASTA sequence record.
#[derive(Clone, Debug)]
pub struct FastaRecord {
    pub id: String,
    pub desc: String,
    pub seq: Vec<u8>,
}

/// Gene coordinate and annotation metadata merged from GFF3 and/or Bakta `.tsv`.
#[derive(Clone, Debug, Default)]
pub struct GeneMeta {
    pub id: String,
    pub contig: String,
    pub start: u64,
    pub stop: u64,
    pub strand: char,
    pub gene: String,
    pub product: String,
    pub pfams: Vec<String>,
    pub ecs: Vec<String>,
}

/// A parsed HMMER3 `--domtblout` hit.
#[derive(Clone, Debug)]
pub struct HmmerHit {
    pub query_id: String,
    pub target_name: String,
    pub evalue: f64,
    pub score: f64,
    pub ali_from: u32,
    pub ali_to: u32,
    pub hmm_len: u32,
    pub coverage: f64,
}

/// Reads a plain or gzipped FASTA file.
/// When `strip_stop` is true, trailing `*` characters are trimmed from protein sequences.
pub fn read_fasta(path: &Path, strip_stop: bool) -> io::Result<Vec<FastaRecord>> {
    let mut reader = open_maybe_gz(path)?;
    let mut records = Vec::new();
    let mut line = String::new();
    let mut cur_id: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq: Vec<u8> = Vec::new();

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            line.clear();
            continue;
        }
        if let Some(hdr) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                if strip_stop {
                    while cur_seq.last() == Some(&b'*') {
                        cur_seq.pop();
                    }
                }
                records.push(FastaRecord {
                    id,
                    desc: std::mem::take(&mut cur_desc),
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let mut parts = hdr.splitn(2, char::is_whitespace);
            let id = parts.next().unwrap_or("").to_string();
            let desc = parts.next().unwrap_or("").trim().to_string();
            cur_id = Some(id);
            cur_desc = desc;
            cur_seq.clear();
        } else {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
        line.clear();
    }

    if let Some(id) = cur_id {
        if strip_stop {
            while cur_seq.last() == Some(&b'*') {
                cur_seq.pop();
            }
        }
        records.push(FastaRecord {
            id,
            desc: cur_desc,
            seq: cur_seq,
        });
    }
    Ok(records)
}

/// Parses a GFF3 file (plain or `.gz`) and inserts/merges CDS metadata into `meta_map`.
pub fn load_gff3(path: &Path, meta_map: &mut HashMap<String, GeneMeta>) -> io::Result<usize> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut count = 0usize;

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            if trimmed == "##FASTA" {
                break;
            }
            line.clear();
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 {
            line.clear();
            continue;
        }
        let feature = cols[2];
        if feature != "CDS" && feature != "rRNA" && feature != "gene" {
            line.clear();
            continue;
        }
        let contig = cols[0];
        let start = cols[3].parse::<u64>().unwrap_or(0);
        let stop = cols[4].parse::<u64>().unwrap_or(0);
        let strand = cols[6].chars().next().unwrap_or('+');
        let attrs = cols[8];

        let mut id = String::new();
        let mut locus_tag = String::new();
        let mut gene = String::new();
        let mut product = String::new();
        let mut pfams: Vec<String> = Vec::new();
        let mut ecs: Vec<String> = Vec::new();

        for kv in attrs.split(';') {
            if let Some((k, v)) = kv.split_once('=') {
                let v = percent_decode(v.trim());
                match k.trim() {
                    "ID" => id = v,
                    "locus_tag" => locus_tag = v,
                    "gene" => gene = v,
                    "product" => product = v,
                    "Dbxref" | "db_xref" => extract_dbxrefs(&v, &mut pfams, &mut ecs),
                    "eC_number" | "EC_number" => {
                        for item in v.split(',') {
                            let clean = item.trim();
                            if !clean.is_empty() {
                                ecs.push(clean.to_string());
                            }
                        }
                    }
                    _ => {}
                }
            }
        }

        let key = if !locus_tag.is_empty() {
            locus_tag
        } else if !id.is_empty() {
            id
        } else {
            line.clear();
            continue;
        };

        let entry = meta_map.entry(key.clone()).or_insert_with(|| GeneMeta {
            id: key,
            ..Default::default()
        });
        if entry.contig.is_empty() {
            entry.contig = contig.to_string();
            entry.start = start;
            entry.stop = stop;
            entry.strand = strand;
        }
        if entry.gene.is_empty() && !gene.is_empty() {
            entry.gene = gene;
        }
        if entry.product.is_empty() && !product.is_empty() {
            entry.product = product;
        }
        for p in pfams {
            if !entry.pfams.contains(&p) {
                entry.pfams.push(p);
            }
        }
        for e in ecs {
            if !entry.ecs.contains(&e) {
                entry.ecs.push(e);
            }
        }
        count += 1;
        line.clear();
    }
    Ok(count)
}

/// Parses a Bakta `.tsv` annotation table (plain or `.gz`) and merges into `meta_map`.
pub fn load_bakta_tsv(path: &Path, meta_map: &mut HashMap<String, GeneMeta>) -> io::Result<usize> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut count = 0usize;

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 8 {
            line.clear();
            continue;
        }
        let contig = cols[0].trim();
        let start = cols[2].trim().parse::<u64>().unwrap_or(0);
        let stop = cols[3].trim().parse::<u64>().unwrap_or(0);
        let strand = cols[4].trim().chars().next().unwrap_or('+');
        let locus_tag = cols[5].trim();
        let gene = cols[6].trim();
        let product = cols[7].trim();
        let dbxrefs = cols.get(8).copied().unwrap_or("").trim();

        if locus_tag.is_empty() {
            line.clear();
            continue;
        }

        let mut pfams = Vec::new();
        let mut ecs = Vec::new();
        if !dbxrefs.is_empty() {
            extract_dbxrefs(dbxrefs, &mut pfams, &mut ecs);
        }

        let entry = meta_map
            .entry(locus_tag.to_string())
            .or_insert_with(|| GeneMeta {
                id: locus_tag.to_string(),
                ..Default::default()
            });
        if entry.contig.is_empty() {
            entry.contig = contig.to_string();
            entry.start = start;
            entry.stop = stop;
            entry.strand = strand;
        }
        if entry.gene.is_empty() && !gene.is_empty() {
            entry.gene = gene.to_string();
        }
        if entry.product.is_empty() && !product.is_empty() {
            entry.product = product.to_string();
        }
        for p in pfams {
            if !entry.pfams.contains(&p) {
                entry.pfams.push(p);
            }
        }
        for e in ecs {
            if !entry.ecs.contains(&e) {
                entry.ecs.push(e);
            }
        }
        count += 1;
        line.clear();
    }
    Ok(count)
}

/// Parses a two-column contig-to-bin TSV (such as `binette_bins.tsv`).
pub fn load_bins_tsv(path: &Path) -> io::Result<HashMap<String, String>> {
    let mut reader = open_maybe_gz(path)?;
    let mut map = HashMap::new();
    let mut line = String::new();
    let mut first = true;

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let mut cols = trimmed.split('\t');
        let c1 = cols.next().unwrap_or("").trim();
        let c2 = cols.next().unwrap_or("").trim();
        if first {
            first = false;
            let l1 = c1.to_ascii_lowercase();
            let l2 = c2.to_ascii_lowercase();
            if (l1 == "contig" || l1 == "contig_id" || l1 == "sequence_id")
                && (l2 == "bin" || l2 == "bin_id" || l2 == "mag" || l2 == "cluster")
            {
                line.clear();
                continue;
            }
        }
        if !c1.is_empty() && !c2.is_empty() {
            map.insert(c1.to_string(), c2.to_string());
        }
        line.clear();
    }
    Ok(map)
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum PathId {
    #[cfg(unix)]
    Inode(u64, u64),
    Normalized(PathBuf),
}

fn is_dev_null(path: &Path) -> bool {
    if path == Path::new("/dev/null") {
        return true;
    }
    fs::canonicalize(path)
        .map(|p| p == Path::new("/dev/null"))
        .unwrap_or(false)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn canonicalize_with_suffix(start: &Path) -> Option<PathBuf> {
    let mut suffix: Vec<std::ffi::OsString> = Vec::new();
    let mut probe = start;
    loop {
        if let Ok(canon) = fs::canonicalize(probe) {
            let mut resolved = canon;
            for part in suffix.into_iter().rev() {
                resolved.push(part);
            }
            return Some(resolved);
        }
        match (probe.parent(), probe.file_name()) {
            (Some(parent), Some(name)) if parent != probe => {
                suffix.push(name.to_os_string());
                probe = parent;
            }
            _ => return None,
        }
    }
}

fn resolve_path_id(path: &Path) -> io::Result<PathId> {
    if let Ok(meta) = fs::metadata(path) {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            return Ok(PathId::Inode(meta.dev(), meta.ino()));
        }
        #[cfg(not(unix))]
        {
            let _ = meta;
            if let Ok(canon) = fs::canonicalize(path) {
                return Ok(PathId::Normalized(canon));
            }
        }
    }

    let mut cur = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()?.join(path)
    };

    // Follow dangling symlink chains so a broken link and its target resolve to one identity.
    for _ in 0..16 {
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                if let Ok(target) = fs::read_link(&cur) {
                    cur = if target.is_absolute() {
                        target
                    } else {
                        cur.parent().unwrap_or_else(|| Path::new("/")).join(target)
                    };
                    if let Ok(m) = fs::metadata(&cur) {
                        #[cfg(unix)]
                        {
                            use std::os::unix::fs::MetadataExt;
                            return Ok(PathId::Inode(m.dev(), m.ino()));
                        }
                        #[cfg(not(unix))]
                        {
                            let _ = m;
                            if let Ok(canon) = fs::canonicalize(&cur) {
                                return Ok(PathId::Normalized(canon));
                            }
                        }
                    }
                    continue;
                }
                break;
            }
            _ => break,
        }
    }

    if let Some(resolved) = canonicalize_with_suffix(&cur) {
        return Ok(PathId::Normalized(resolved));
    }
    let cleaned = normalize_lexical(&cur);
    if let Some(resolved) = canonicalize_with_suffix(&cleaned) {
        return Ok(PathId::Normalized(resolved));
    }
    Ok(PathId::Normalized(cleaned))
}

/// Rejects overlapping output paths and output paths that alias any input path.
pub fn validate_io_paths(inputs: &[&Path], outputs: &[&Path]) -> io::Result<()> {
    let mut out_ids: Vec<(&Path, PathId)> = Vec::with_capacity(outputs.len());
    for &out in outputs {
        if is_dev_null(out) {
            continue;
        }
        let id = resolve_path_id(out)?;
        for &(prev_path, ref prev_id) in &out_ids {
            if *prev_id == id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "overlapping output paths: '{}' and '{}' resolve to the same file",
                        prev_path.display(),
                        out.display()
                    ),
                ));
            }
        }
        out_ids.push((out, id));
    }

    for &inp in inputs {
        if is_dev_null(inp) {
            continue;
        }
        let in_id = resolve_path_id(inp)?;
        for &(out_path, ref out_id) in &out_ids {
            if *out_id == in_id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output path '{}' aliases input path '{}'",
                        out_path.display(),
                        inp.display()
                    ),
                ));
            }
        }
    }
    Ok(())
}

struct DomtblCandidate {
    col0: String,
    col3: String,
    tlen: u32,
    qlen: u32,
    evalue: f64,
    score: f64,
    hmm_from: u32,
    hmm_to: u32,
    ali_from: u32,
    ali_to: u32,
}

/// Parses a HMMER3 `--domtblout` file (plain or `.gz`), supporting both `hmmscan`
/// (target=HMM, query=sequence) and `hmmsearch` (target=sequence, query=HMM) layouts.
/// Validates row shape and threshold eligibility while streaming so invalid or
/// filtered rows are discarded immediately instead of being retained in memory.
pub fn load_hmmer_domtblout(
    path: &Path,
    max_evalue: f64,
    min_cov: f64,
) -> io::Result<Vec<HmmerHit>> {
    let mut reader = open_maybe_gz(path)?;
    let mut candidates: Vec<DomtblCandidate> = Vec::new();
    let mut detected_hmmsearch: Option<bool> = None;
    let mut search_votes = 0i32;
    let mut scan_votes = 0i32;
    let mut line = String::new();

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            line.clear();
            continue;
        }
        if trimmed.starts_with('#') {
            if let Some(rest) = trimmed.strip_prefix("# Program:") {
                let prog = rest.trim().to_ascii_lowercase();
                if prog.starts_with("hmmsearch") {
                    detected_hmmsearch = Some(true);
                } else if prog.starts_with("hmmscan") {
                    detected_hmmsearch = Some(false);
                }
            }
            line.clear();
            continue;
        }

        let mut iter = trimmed.split_whitespace();
        let mut cols = [""; 19];
        let mut filled = 0usize;
        while filled < 19 {
            match iter.next() {
                Some(tok) => {
                    cols[filled] = tok;
                    filled += 1;
                }
                None => break,
            }
        }
        if filled < 19 {
            line.clear();
            continue;
        }

        let (Ok(tlen), Ok(qlen), Ok(hmm_from), Ok(hmm_to), Ok(ali_from), Ok(ali_to)) = (
            cols[2].parse::<u32>(),
            cols[5].parse::<u32>(),
            cols[15].parse::<u32>(),
            cols[16].parse::<u32>(),
            cols[17].parse::<u32>(),
            cols[18].parse::<u32>(),
        ) else {
            line.clear();
            continue;
        };

        let evalue = match cols[12]
            .parse::<f64>()
            .or_else(|_| cols[6].parse::<f64>())
        {
            Ok(v) if v.is_finite() => v,
            _ => {
                line.clear();
                continue;
            }
        };
        let score = match cols[13].parse::<f64>() {
            Ok(v) if v.is_finite() => v,
            _ => {
                line.clear();
                continue;
            }
        };

        if tlen > 0 && qlen > 0 {
            if hmm_to > tlen && hmm_to <= qlen {
                search_votes += 4;
            } else if hmm_to > qlen && hmm_to <= tlen {
                scan_votes += 4;
            }
            if ali_to > qlen && ali_to <= tlen {
                search_votes += 4;
            } else if ali_to > tlen && ali_to <= qlen {
                scan_votes += 4;
            }
        }
        let c0_hmm = looks_like_hmm_profile(cols[0], cols[1]);
        let c3_hmm = looks_like_hmm_profile(cols[3], cols[4]);
        if c3_hmm && !c0_hmm {
            search_votes += 2;
        } else if c0_hmm && !c3_hmm {
            scan_votes += 2;
        }

        let cov_scan = if hmm_to >= hmm_from {
            (hmm_to - hmm_from + 1) as f64 / tlen.max(1) as f64
        } else {
            0.0
        };
        let cov_search = if hmm_to >= hmm_from {
            (hmm_to - hmm_from + 1) as f64 / qlen.max(1) as f64
        } else {
            0.0
        };

        if evalue <= max_evalue && (cov_scan >= min_cov || cov_search >= min_cov) {
            candidates.push(DomtblCandidate {
                col0: cols[0].to_string(),
                col3: cols[3].to_string(),
                tlen,
                qlen,
                evalue,
                score,
                hmm_from,
                hmm_to,
                ali_from,
                ali_to,
            });
        }
        line.clear();
    }

    // When no `# Program:` footer is present, infer hmmsearch vs hmmscan from accumulated votes.
    let is_hmmsearch = detected_hmmsearch.unwrap_or(search_votes > scan_votes);

    let mut hits = Vec::with_capacity(candidates.len());
    for row in candidates {
        // Standard HMMER3 domtblout columns:
        // hmmscan:   0=HMM, 2=hmm_len, 3=sequence, 5=seq_len
        // hmmsearch: 0=sequence, 2=seq_len, 3=HMM, 5=hmm_len
        let (target_name, hmm_len, query_id) = if is_hmmsearch {
            (
                row.col3.trim_end_matches(".hmm").to_string(),
                row.qlen.max(1),
                row.col0,
            )
        } else {
            (
                row.col0.trim_end_matches(".hmm").to_string(),
                row.tlen.max(1),
                row.col3,
            )
        };
        let coverage = if row.hmm_to >= row.hmm_from {
            (row.hmm_to - row.hmm_from + 1) as f64 / hmm_len as f64
        } else {
            0.0
        };

        if row.evalue <= max_evalue && coverage >= min_cov {
            hits.push(HmmerHit {
                query_id,
                target_name,
                evalue: row.evalue,
                score: row.score,
                ali_from: row.ali_from,
                ali_to: row.ali_to,
                hmm_len,
                coverage,
            });
        }
    }
    Ok(hits)
}

fn looks_like_hmm_profile(name: &str, acc: &str) -> bool {
    if name.ends_with(".hmm") {
        return true;
    }
    if acc.starts_with("PF") || acc.starts_with("TIGR") || acc.starts_with("NF") {
        return true;
    }
    !crate::cazy::extract_cazy_families(name).is_empty()
}

/// Parses dbCAN `fam-substrate-mapping.tsv` into `family -> set of high-level substrates`.
pub fn load_substrate_map(path: &Path) -> io::Result<HashMap<String, Vec<String>>> {
    let mut reader = open_maybe_gz(path)?;
    let mut temp: HashMap<String, HashSet<String>> = HashMap::new();
    let mut line = String::new();
    let mut first = true;

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        if first {
            first = false;
            if trimmed.to_ascii_lowercase().starts_with("substrate") {
                line.clear();
                continue;
            }
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 3 {
            let sub = cols[0].trim().trim_matches('"').to_string();
            let fam = cols[2].trim().trim_matches('"').to_string();
            if !sub.is_empty() && !fam.is_empty() && fam != "-" {
                temp.entry(fam).or_default().insert(sub);
            }
        }
        line.clear();
    }

    let mut out = HashMap::with_capacity(temp.len());
    for (k, v) in temp {
        let mut sorted: Vec<String> = v.into_iter().collect();
        sorted.sort();
        out.insert(k, sorted);
    }
    Ok(out)
}

/// Extracts `PFxxxxx` (version stripped) and `EC:x.x.x.x` entries from a comma-separated DbXref field.
fn extract_dbxrefs(raw: &str, pfams: &mut Vec<String>, ecs: &mut Vec<String>) {
    for tok in raw.split(',') {
        let t = tok.trim();
        if let Some(rest) = t.strip_prefix("PFAM:").or_else(|| t.strip_prefix("Pfam:")) {
            let base = rest.split('.').next().unwrap_or(rest).trim();
            if base.starts_with("PF") && base.len() == 7 {
                pfams.push(base.to_string());
            }
        } else if let Some(rest) = t.strip_prefix("EC:") {
            let clean = rest.trim();
            if !clean.is_empty() {
                ecs.push(clean.to_string());
            }
        }
    }
}

/// Decodes minimal GFF3 percent-escapes (`%2C`, `%3B`, `%3D`, `%25`).
fn percent_decode(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            if let (Some(hi), Some(lo)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2])) {
                out.push((hi << 4) | lo);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

/// Infers contig ID from Prokka/Bakta-style protein IDs (`contig_0001_12` -> `contig_0001`)
/// when no GFF3 or Bakta TSV metadata is present.
pub fn infer_contig_id(protein_id: &str) -> String {
    if let Some((prefix, suffix)) = protein_id.rsplit_once('_') {
        if !prefix.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return prefix.to_string();
        }
    }
    protein_id.to_string()
}
