//! Streaming parsers for all `nanopore_live` and `danaseq-rust` tool outputs.

use std::collections::HashMap;
use std::path::Path;

use crate::io::AnyReader;

#[derive(Debug, Clone)]
pub struct KrakenRow {
    pub seqid: String,
    pub taxid: Option<i64>,
    pub taxa_name: String,
}

#[derive(Debug, Clone)]
pub struct KrakenReportRow {
    pub percent: f64,
    pub reads: i64,
    pub direct: i64,
    pub rank: String,
    pub taxid: i64,
    pub name: String,
    pub level: i64,
    pub flowcell: String,
    pub barcode: String,
    pub taxonomy: String,
    pub rank_full: String,
}

#[derive(Debug, Clone)]
pub struct SketchRow {
    pub read_id: String,
    pub status: String,
    pub ani: f64,
    pub ref_name: String,
    pub lineage: String,
}

#[derive(Debug, Clone)]
pub struct TetraRow {
    pub seqid: String,
    pub fileid: String,
    pub freqs: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct ReadLengthRow {
    pub seqid: String,
    pub length: i64,
    pub mean_q: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct AnnotRow {
    pub locus_tag: String,
    pub ftype: String,
    pub length_bp: i64,
    pub gene: String,
    pub ec_number: String,
    pub cog: String,
    pub product: String,
}

#[derive(Debug, Clone)]
pub struct StatsRow {
    pub seqid: String,
    pub length: i64,
}

#[derive(Debug, Clone)]
pub struct LocusRow {
    pub seqid: String,
    pub locus_tag: String,
}

#[derive(Debug, Clone)]
pub struct ReadContigRow {
    pub read_id: String,
    pub contig_id: String,
    pub fileid: String,
}

#[derive(Debug, Clone)]
pub struct MappingRow {
    pub reference: String,
    pub qname: String,
    pub flag: i64,
    pub rname: String,
    pub pos: i64,
    pub mapq: i64,
    pub cigar: String,
    pub nm: Option<i64>,
    pub as_score: Option<i64>,
    pub de: Option<f64>,
    pub identity_pct: Option<f64>,
    pub aligned_len: i64,
}

#[derive(Debug, Clone)]
pub struct ProteinHitRow {
    pub db: String,
    pub chunk: String,
    pub gene_id: String,
    pub target: String,
    pub evalue: Option<f64>,
    pub score: Option<f64>,
    pub pident: Option<f64>,
    pub qcov: Option<f64>,
    pub scov: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct ProteinAnnotRow {
    pub db: String,
    pub target: String,
    pub gene: String,
    pub category: String,
    pub pathway: String,
    pub subpathway: String,
}

#[derive(Debug, Clone)]
pub struct ProteinSearchRow {
    pub db: String,
    pub chunk: String,
    pub n_proteins: Option<i64>,
    pub n_hits: i64,
    pub params: String,
}

#[derive(Debug, Clone)]
pub struct ParsedProteinFile {
    pub rel_path: String,
    pub db: String,
    pub chunk: String,
    pub hits: Vec<ProteinHitRow>,
    pub annots: Vec<ProteinAnnotRow>,
    pub search: ProteinSearchRow,
}

/// Extract trailing `(taxid N)` or `_(taxid_N)` from Kraken2 taxon field.
fn split_kraken_taxid(raw: &str) -> (Option<i64>, String) {
    if let Some(end) = raw.strip_suffix(')') {
        for pat in ["(taxid ", "(taxid_"] {
            if let Some(pos) = end.rfind(pat) {
                let digits = &end[pos + pat.len()..];
                if !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) {
                    if let Ok(tid) = digits.parse::<i64>() {
                        let name = raw[..pos].trim_end_matches(|c| c == ' ' || c == '_');
                        return (Some(tid), name.to_string());
                    }
                }
            }
        }
    }
    (None, raw.trim_end().to_string())
}

/// Parse either danaSeq 2-column `kraken/*.tsv` or standard 5-column Kraken2/taxkmer-rs output.
pub fn parse_kraken_tsv(path: &Path) -> Result<Vec<KrakenRow>, String> {
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(4096);
    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let c0 = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let c1 = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let c2 = it.next();
        let c3 = it.next();
        // Raw Kraken2 / taxkmer-rs 5-column output: C/U \t seqid \t taxid \t len \t kmers
        if (c0 == "C" || c0 == "U") && c2.is_some() && c3.is_some() {
            if c0 == "U" {
                continue;
            }
            let seqid = c1.split_whitespace().next().unwrap_or(c1).to_string();
            let raw_tax = c2.unwrap();
            let (taxid, taxa_name) = if let Ok(tid) = raw_tax.trim().parse::<i64>() {
                (Some(tid), format!("taxid_{}", tid))
            } else {
                split_kraken_taxid(raw_tax)
            };
            rows.push(KrakenRow { seqid, taxid, taxa_name });
        } else {
            let seqid = c0.split_whitespace().next().unwrap_or(c0).to_string();
            let (taxid, taxa_name) = split_kraken_taxid(c1);
            rows.push(KrakenRow { seqid, taxid, taxa_name });
        }
    }
    Ok(rows)
}

/// Parse Kraken2 / taxkmer-rs 6-column indented report, reconstructing full taxonomy paths.
pub fn parse_kraken_report(
    path: &Path,
    default_flowcell: &str,
    default_barcode: &str,
) -> Result<Vec<KrakenReportRow>, String> {
    let basename = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let parts: Vec<&str> = basename.split('_').collect();
    let flowcell = if !parts.is_empty() && !parts[0].is_empty() {
        parts[0].to_string()
    } else {
        default_flowcell.to_string()
    };
    let barcode = if parts.len() > 2 && !parts[2].is_empty() {
        parts[2].to_string()
    } else {
        default_barcode.to_string()
    };

    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(4096);
    let mut tax_stack: Vec<String> = Vec::new();
    let mut rank_stack: Vec<String> = Vec::new();

    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 6 {
            continue;
        }
        let percent = fields[0].trim().parse::<f64>().unwrap_or(0.0);
        let reads = fields[1].trim().parse::<i64>().unwrap_or(0);
        let direct = fields[2].trim().parse::<i64>().unwrap_or(0);
        let rank = fields[3].trim().to_string();
        let taxid = fields[4].trim().parse::<i64>().unwrap_or(0);
        let raw_name = fields[5];
        let stripped = raw_name.trim_start_matches(' ');
        let n_spaces = raw_name.len() - stripped.len();
        let level = (n_spaces / 2 + 1) as i64;
        let name = stripped.trim().to_string();

        let level_idx = (level - 1) as usize;
        if level_idx < tax_stack.len() {
            tax_stack.truncate(level_idx);
            rank_stack.truncate(level_idx);
        }
        tax_stack.push(name.clone());
        rank_stack.push(rank.clone());

        let taxonomy = tax_stack.join("; ");
        let rank_full = rank_stack.join(" ");

        rows.push(KrakenReportRow {
            percent,
            reads,
            direct,
            rank,
            taxid,
            name,
            level,
            flowcell: flowcell.clone(),
            barcode: barcode.clone(),
            taxonomy,
            rank_full,
        });
    }
    Ok(rows)
}

/// Parse per-read GTDB sendsketch / sketch-rs TSV (`read_id status ANI ref_name lineage`).
pub fn parse_sketch_tsv(path: &Path) -> Result<Vec<SketchRow>, String> {
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(4096);
    let mut first = true;
    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if first {
            first = false;
            // Skip header row if present
            if line.starts_with("read_id\t") || line.starts_with("query\t") || line.starts_with('#')
            {
                continue;
            }
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let raw_id = match it.next() {
            Some(v) if !v.is_empty() => v,
            _ => continue,
        };
        let status = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let ani_s = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let ref_name = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let lineage = match it.next() {
            Some(v) => v,
            None => continue,
        };
        let Ok(ani) = ani_s.trim().parse::<f64>() else {
            continue;
        };
        let read_id = raw_id.split_whitespace().next().unwrap_or(raw_id).to_string();
        rows.push(SketchRow {
            read_id,
            status: status.to_string(),
            ani,
            ref_name: ref_name.to_string(),
            lineage: lineage.to_string(),
        });
    }
    Ok(rows)
}

/// Parse tetramer `.lrn` file into `(seqid, fileid, [f64; n_kmer])`.
pub fn parse_tetra_lrn(path: &Path, expected_cols: usize) -> Result<Vec<TetraRow>, String> {
    let fileid = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_string();
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(8192);
    let n_freqs = expected_cols.saturating_sub(1);
    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.is_empty() || line.starts_with('%') {
            continue;
        }
        let mut it = line.split('\t');
        let seqid = match it.next() {
            Some(s) if !s.is_empty() => s.to_string(),
            _ => continue,
        };
        let mut freqs = Vec::with_capacity(n_freqs);
        for tok in it {
            freqs.push(tok.trim().parse::<f64>().unwrap_or(0.0));
        }
        if freqs.len() != n_freqs {
            continue;
        }
        rows.push(TetraRow { seqid, fileid: fileid.clone(), freqs });
    }
    Ok(rows)
}

/// Parse `tetra/*.lengths` (`seqid\tlength[\tmean_q]`).
pub fn parse_lengths_file(path: &Path) -> Result<Vec<ReadLengthRow>, String> {
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(1024);
    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split('\t');
        let seqid = match it.next() {
            Some(s) if !s.is_empty() => s.split_whitespace().next().unwrap_or(s).to_string(),
            _ => continue,
        };
        let len_s = match it.next() {
            Some(s) => s,
            None => continue,
        };
        let Ok(length) = len_s.trim().parse::<i64>() else {
            continue;
        };
        let mean_q = it.next().and_then(|s| s.trim().parse::<f64>().ok());
        rows.push(ReadLengthRow { seqid, length, mean_q });
    }
    Ok(rows)
}

/// Extract token following `prefix` up to whitespace (matches `EC:(\S+)` / `COG:(\S+)`).
fn extract_dbxref(dbxrefs: &str, prefix: &str) -> String {
    if let Some(pos) = dbxrefs.find(prefix) {
        let rest = &dbxrefs[pos + prefix.len()..];
        let tok = rest.split_whitespace().next().unwrap_or("");
        tok.to_string()
    } else {
        String::new()
    }
}

/// Extract GFF attribute `key=value` up to `;`.
fn extract_gff_attr(attrs: &str, key: &str) -> Option<String> {
    let needle = format!("{}=", key);
    let mut start = 0usize;
    while let Some(rel) = attrs[start..].find(&needle) {
        let idx = start + rel;
        if idx == 0 || attrs.as_bytes()[idx - 1] == b';' {
            let val_start = idx + needle.len();
            let val_end = attrs[val_start..]
                .find(';')
                .map(|o| val_start + o)
                .unwrap_or(attrs.len());
            if val_end > val_start {
                return Some(attrs[val_start..val_end].to_string());
            }
            return None;
        }
        start = idx + 1;
    }
    None
}

/// Parse Bakta or Prokka annotation TSV matching `import_all.py`.
pub fn parse_annotation_tsv(path: &Path, is_bakta: bool) -> Result<Vec<AnnotRow>, String> {
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(4096);
    let mut col_idx: Option<HashMap<String, usize>> = None;

    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if is_bakta {
            if line.starts_with("#Sequence") || line.starts_with("#sequence") {
                let hdr = line.trim_start_matches('#').to_lowercase().replace(' ', "_");
                let map: HashMap<String, usize> =
                    hdr.split('\t').enumerate().map(|(i, s)| (s.to_string(), i)).collect();
                col_idx = Some(map);
                continue;
            }
            if line.starts_with('#') {
                continue;
            }
            let Some(cols) = col_idx.as_ref() else {
                continue;
            };
            let fields: Vec<&str> = line.split('\t').collect();
            let get = |k: &str| -> &str {
                cols.get(k).and_then(|&i| fields.get(i)).copied().unwrap_or("")
            };
            let ftype_raw = get("type");
            let ftype = if ftype_raw.is_empty() {
                "CDS".to_string()
            } else {
                ftype_raw.to_uppercase()
            };
            if ftype != "CDS" && ftype != "TRNA" && ftype != "RRNA" {
                continue;
            }
            let start = get("start").trim().parse::<i64>().unwrap_or(0);
            let stop = get("stop").trim().parse::<i64>().unwrap_or(0);
            let length_bp = if start != 0 || stop != 0 {
                (stop - start).abs() + 1
            } else {
                0
            };
            let dbxrefs = get("dbxrefs");
            let ec_number = if dbxrefs.is_empty() {
                String::new()
            } else {
                extract_dbxref(dbxrefs, "EC:")
            };
            let cog = if dbxrefs.is_empty() {
                String::new()
            } else {
                extract_dbxref(dbxrefs, "COG:")
            };
            rows.push(AnnotRow {
                locus_tag: get("locus_tag").to_string(),
                ftype,
                length_bp,
                gene: get("gene").to_string(),
                ec_number,
                cog,
                product: get("product").to_string(),
            });
        } else {
            if col_idx.is_none() {
                let hdr = line.to_lowercase();
                let map: HashMap<String, usize> =
                    hdr.split('\t').enumerate().map(|(i, s)| (s.to_string(), i)).collect();
                col_idx = Some(map);
                continue;
            }
            let cols = col_idx.as_ref().unwrap();
            let fields: Vec<&str> = line.split('\t').collect();
            let get = |k: &str| -> &str {
                cols.get(k).and_then(|&i| fields.get(i)).copied().unwrap_or("")
            };
            let ftype = get("ftype");
            if ftype != "CDS" && ftype != "rRNA" && ftype != "tRNA" {
                continue;
            }
            let length_bp = get("length_bp").trim().parse::<i64>().unwrap_or(0);
            rows.push(AnnotRow {
                locus_tag: get("locus_tag").to_string(),
                ftype: ftype.to_string(),
                length_bp,
                gene: get("gene").to_string(),
                ec_number: get("ec_number").to_string(),
                cog: get("cog").to_string(),
                product: get("product").to_string(),
            });
        }
    }
    Ok(rows)
}

/// Parse Bakta `.gff3` or Prokka `.gff` for `stats`, `locus_index`, and contig order.
pub fn parse_annotation_gff(
    path: &Path,
    fileid: &str,
    is_bakta: bool,
) -> Result<(Vec<StatsRow>, Vec<LocusRow>, Vec<String>), String> {
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut stats_rows = Vec::new();
    let mut locus_rows = Vec::new();
    let mut contig_order = Vec::new();
    let mut buf = Vec::with_capacity(4096);

    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.starts_with("##FASTA") {
            break;
        }
        if line.starts_with("##sequence-region") {
            let mut parts = line.split_whitespace();
            let _tag = parts.next();
            let Some(raw_contig) = parts.next() else {
                continue;
            };
            let _start = parts.next();
            let Some(end_s) = parts.next() else {
                continue;
            };
            let length = end_s.parse::<i64>().unwrap_or(0);
            let prefixed = format!("{}:{}", fileid, raw_contig);
            stats_rows.push(StatsRow { seqid: prefixed, length });
            contig_order.push(raw_contig.to_string());
            continue;
        }
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        let ftype = fields[2];
        let valid = if is_bakta {
            ftype == "CDS" || ftype == "tRNA" || ftype == "rRNA" || ftype == "cds"
        } else {
            ftype == "CDS" || ftype == "tRNA" || ftype == "rRNA"
        };
        if !valid {
            continue;
        }
        let prefixed = format!("{}:{}", fileid, fields[0]);
        let attrs = fields[8];
        let lt = extract_gff_attr(attrs, "locus_tag")
            .or_else(|| if is_bakta { extract_gff_attr(attrs, "ID") } else { None });
        if let Some(locus_tag) = lt {
            locus_rows.push(LocusRow { seqid: prefixed, locus_tag });
        }
    }
    Ok((stats_rows, locus_rows, contig_order))
}

/// Read FASTA sequence headers in order to build `read_contig_map`.
pub fn parse_fasta_ids(path: &Path) -> Result<Vec<String>, String> {
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut ids = Vec::new();
    let mut buf = Vec::with_capacity(8192);
    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(id) = rest.split_whitespace().next() {
                ids.push(id.to_string());
            }
        }
    }
    Ok(ids)
}

/// Count FASTA sequences in a `.faa` / `.faa.gz` file.
pub fn count_fasta_records(path: &Path) -> Option<i64> {
    let mut reader = AnyReader::open(path).ok()?;
    let mut count = 0i64;
    let mut buf = Vec::with_capacity(4096);
    while let Ok(Some(line)) = reader.read_line_lossy(&mut buf) {
        if line.starts_with('>') {
            count += 1;
        }
    }
    Some(count)
}

/// Compute aligned length (`M`, `=`, `X` operations) from a CIGAR string.
pub fn cigar_aligned_len(cigar: &str) -> i64 {
    let mut total = 0i64;
    let mut num = 0i64;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as i64;
        } else {
            if b == b'M' || b == b'=' || b == b'X' {
                total += num;
            }
            num = 0;
        }
    }
    total
}

/// Parse minimap2 / `lr-map-rs` filtered SAM-like `.txt`, `.sam`, or `.paf`/`.paf.gz`.
pub fn parse_mapping_file(path: &Path, reference: &str) -> Result<Vec<MappingRow>, String> {
    let fname = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let is_paf = fname.ends_with(".paf") || fname.ends_with(".paf.gz");
    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut rows = Vec::new();
    let mut buf = Vec::with_capacity(8192);

    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.is_empty() || line.starts_with('@') || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if is_paf {
            if f.len() < 12 {
                continue;
            }
            let rname = f[5];
            let block_len = f[10].parse::<i64>().unwrap_or(0);
            if rname == "*" || block_len <= 0 {
                continue;
            }
            let mut is_secondary = false;
            let mut nm = None;
            let mut as_score = None;
            let mut de = None;
            let mut cigar = String::new();
            for tag in &f[12..] {
                if *tag == "tp:A:S" {
                    is_secondary = true;
                    break;
                } else if let Some(v) = tag.strip_prefix("NM:i:") {
                    nm = v.parse::<i64>().ok();
                } else if let Some(v) = tag.strip_prefix("AS:i:") {
                    as_score = v.parse::<i64>().ok();
                } else if let Some(v) = tag.strip_prefix("de:f:") {
                    de = v.parse::<f64>().ok();
                } else if let Some(v) = tag.strip_prefix("cg:Z:") {
                    cigar = v.to_string();
                }
            }
            if is_secondary {
                continue;
            }
            let qname = f[0].to_string();
            let flag = if f[4] == "-" { 16 } else { 0 };
            let rname = rname.to_string();
            let pos = f[7].parse::<i64>().unwrap_or(0) + 1;
            let matches = f[9].parse::<f64>().unwrap_or(0.0);
            let mapq = f[11].parse::<i64>().unwrap_or(0);
            let aligned_len = if !cigar.is_empty() {
                cigar_aligned_len(&cigar)
            } else {
                block_len
            };
            let identity_pct = if let Some(d) = de {
                Some((1.0 - d) * 100.0)
            } else if block_len > 0 {
                Some((matches / block_len as f64) * 100.0)
            } else {
                None
            };
            rows.push(MappingRow {
                reference: reference.to_string(),
                qname,
                flag,
                rname,
                pos,
                mapq,
                cigar,
                nm,
                as_score,
                de,
                identity_pct,
                aligned_len,
            });
        } else {
            if f.len() < 6 {
                continue;
            }
            let Ok(flag) = f[1].parse::<i64>() else {
                continue;
            };
            // Skip unmapped (0x4), secondary (0x100), and supplementary (0x800) SAM alignments.
            if (flag & 0x904) != 0 || f[2] == "*" {
                continue;
            }
            let Ok(pos) = f[3].parse::<i64>() else {
                continue;
            };
            let Ok(mapq) = f[4].parse::<i64>() else {
                continue;
            };
            let qname = f[0].to_string();
            let rname = f[2].to_string();
            let cigar = f[5].to_string();
            let mut nm = None;
            let mut as_score = None;
            let mut de = None;
            for tag in &f[6..] {
                if let Some(v) = tag.strip_prefix("NM:i:") {
                    nm = v.parse::<i64>().ok();
                } else if let Some(v) = tag.strip_prefix("AS:i:") {
                    as_score = v.parse::<i64>().ok();
                } else if let Some(v) = tag.strip_prefix("de:f:") {
                    de = v.parse::<f64>().ok();
                }
            }
            let aligned_len = cigar_aligned_len(&cigar);
            let identity_pct = if let Some(d) = de {
                Some((1.0 - d) * 100.0)
            } else if let Some(nm_v) = nm {
                if aligned_len > 0 {
                    Some(((aligned_len - nm_v).max(0) as f64 / aligned_len as f64) * 100.0)
                } else {
                    None
                }
            } else {
                None
            };
            rows.push(MappingRow {
                reference: reference.to_string(),
                qname,
                flag,
                rname,
                pos,
                mapq,
                cigar,
                nm,
                as_score,
                de,
                identity_pct,
                aligned_len,
            });
        }
    }
    Ok(rows)
}

fn parse_opt_f64(s: &str) -> Option<f64> {
    let t = s.trim();
    if t.is_empty() || t == "-" {
        None
    } else {
        t.parse::<f64>().ok()
    }
}

fn parse_opt_i64(s: &str) -> Option<i64> {
    let t = s.trim();
    if t.is_empty() || t == "-" {
        None
    } else {
        t.parse::<i64>().ok()
    }
}

/// Count annotation `.faa` proteins for a legacy protein search file.
fn count_chunk_faa(barcode_dir: &Path, chunk: &str) -> Option<i64> {
    let cands = [
        barcode_dir.join("bakta").join(chunk).join(format!("{}.faa", chunk)),
        barcode_dir.join("bakta").join(chunk).join(format!("{}.faa.gz", chunk)),
    ];
    for p in &cands {
        if p.exists() {
            return count_fasta_records(p);
        }
    }
    let prokka_dir = barcode_dir.join("prokka").join(chunk);
    if let Ok(rd) = std::fs::read_dir(prokka_dir) {
        let mut files: Vec<_> = rd.flatten().map(|e| e.path()).collect();
        files.sort();
        for p in files {
            let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
            if (name.ends_with(".faa") || name.ends_with(".faa.gz")) && !name.contains(".tmp.") {
                return count_fasta_records(&p);
            }
        }
    }
    None
}

/// Parse `hmm/*.tsv`, `protdb/*.tsv`, raw HMMER `--tblout` (`*.tbl`), or DIAMOND/protalign-rs `.m8`.
pub fn parse_protein_hits_file(
    barcode_dir: &Path,
    path: &Path,
    rel_path: &str,
) -> Result<ParsedProteinFile, String> {
    let fname = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let is_tblout = fname.ends_with(".tbl") || fname.ends_with(".tblout");
    let is_m8 = fname.ends_with(".m8") || fname.ends_with(".outfmt6");

    let base = fname
        .strip_suffix(".tsv")
        .or_else(|| fname.strip_suffix(".tbl"))
        .or_else(|| fname.strip_suffix(".tblout"))
        .or_else(|| fname.strip_suffix(".m8"))
        .or_else(|| fname.strip_suffix(".outfmt6"))
        .unwrap_or(fname);

    let mut reader = AnyReader::open(path).map_err(|e| format!("open {:?}: {}", path, e))?;
    let mut buf = Vec::with_capacity(4096);

    if is_tblout {
        let (chunk, db) = match base.rsplit_once('.') {
            Some((c, d)) => (c.to_string(), d.to_string()),
            None => (base.to_string(), "hmm".to_string()),
        };
        let mut hits = Vec::new();
        while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.len() < 6 {
                continue;
            }
            // HMMER3 hmmsearch tblout: target_name (protein) acc query_name (HMM) acc evalue score
            let gene_id = f[0].to_string();
            let target = f[2].to_string();
            let evalue = parse_opt_f64(f[4]);
            let score = parse_opt_f64(f[5]);
            hits.push(ProteinHitRow {
                db: db.clone(),
                chunk: chunk.clone(),
                gene_id,
                target,
                evalue,
                score,
                pident: None,
                qcov: None,
                scov: None,
            });
        }
        let n_proteins = count_chunk_faa(barcode_dir, &chunk);
        let n_hits = hits.len() as i64;
        return Ok(ParsedProteinFile {
            rel_path: rel_path.to_string(),
            db: db.clone(),
            chunk: chunk.clone(),
            hits,
            annots: Vec::new(),
            search: ProteinSearchRow {
                db,
                chunk,
                n_proteins,
                n_hits,
                params: "method=hmmsearch_tblout".to_string(),
            },
        });
    }

    if is_m8 {
        let (chunk, db) = match base.rsplit_once('.') {
            Some((c, d)) => (c.to_string(), d.to_string()),
            None => (base.to_string(), "protdb".to_string()),
        };
        let mut hits = Vec::new();
        while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 12 {
                continue;
            }
            hits.push(ProteinHitRow {
                db: db.clone(),
                chunk: chunk.clone(),
                gene_id: f[0].to_string(),
                target: f[1].to_string(),
                evalue: parse_opt_f64(f[10]),
                score: parse_opt_f64(f[11]),
                pident: parse_opt_f64(f[2]),
                qcov: None,
                scov: None,
            });
        }
        let n_proteins = count_chunk_faa(barcode_dir, &chunk);
        let n_hits = hits.len() as i64;
        return Ok(ParsedProteinFile {
            rel_path: rel_path.to_string(),
            db: db.clone(),
            chunk: chunk.clone(),
            hits,
            annots: Vec::new(),
            search: ProteinSearchRow {
                db,
                chunk,
                n_proteins,
                n_hits,
                params: "method=diamond_outfmt6".to_string(),
            },
        });
    }

    // Standard danaSeq protein_db_search.sh TSV (modern or legacy 4-col)
    let first = match reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        Some(l) => l,
        None => {
            let (chunk, db) = match base.rsplit_once('.') {
                Some((c, d)) => (c.to_string(), d.to_string()),
                None => (base.to_string(), "unknown".to_string()),
            };
            return Ok(ParsedProteinFile {
                rel_path: rel_path.to_string(),
                db: db.clone(),
                chunk: chunk.clone(),
                hits: Vec::new(),
                annots: Vec::new(),
                search: ProteinSearchRow {
                    db,
                    chunk,
                    n_proteins: None,
                    n_hits: 0,
                    params: String::new(),
                },
            });
        }
    };

    let mut meta_order: Vec<(String, String)> = Vec::new();
    let mut meta_map: HashMap<String, String> = HashMap::new();
    let header_line = if let Some(rest) = first.strip_prefix('#') {
        for kv in rest.split('\t') {
            if let Some((k, v)) = kv.split_once('=') {
                let kk = k.trim().to_string();
                let vv = v.trim().to_string();
                meta_order.push((kk.clone(), vv.clone()));
                meta_map.insert(kk, vv);
            }
        }
        reader
            .read_line_lossy(&mut buf)
            .map_err(|e| e.to_string())?
            .unwrap_or_default()
    } else {
        first
    };

    let header: Vec<&str> = header_line.split('\t').collect();
    let col: HashMap<&str, usize> = header.iter().enumerate().map(|(i, &h)| (h, i)).collect();
    let legacy = col.contains_key("hmm_name");

    let db = meta_map
        .get("db")
        .filter(|s| !s.is_empty())
        .cloned()
        .unwrap_or_else(|| base.rsplit('.').next().unwrap_or(base).to_string());
    let chunk = if let Some(prefix) = base.strip_suffix(&format!(".{}", db)) {
        prefix.to_string()
    } else {
        base.rsplit_once('.').map(|(c, _)| c).unwrap_or(base).to_string()
    };

    let mut hits = Vec::new();
    let mut annot_map: HashMap<(String, String), ProteinAnnotRow> = HashMap::new();

    while let Some(line) = reader.read_line_lossy(&mut buf).map_err(|e| e.to_string())? {
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < header.len() || f[0].is_empty() {
            continue;
        }
        if legacy {
            let target = col.get("hmm_name").and_then(|&i| f.get(i)).copied().unwrap_or("");
            let evalue = col.get("evalue").and_then(|&i| f.get(i)).and_then(|s| parse_opt_f64(s));
            let score = col.get("score").and_then(|&i| f.get(i)).and_then(|s| parse_opt_f64(s));
            hits.push(ProteinHitRow {
                db: db.clone(),
                chunk: chunk.clone(),
                gene_id: f[0].to_string(),
                target: target.to_string(),
                evalue,
                score,
                pident: None,
                qcov: None,
                scov: None,
            });
            continue;
        }
        let get = |k: &str| -> &str { col.get(k).and_then(|&i| f.get(i)).copied().unwrap_or("") };
        let target = get("target").to_string();
        hits.push(ProteinHitRow {
            db: db.clone(),
            chunk: chunk.clone(),
            gene_id: f[0].to_string(),
            target: target.clone(),
            evalue: parse_opt_f64(get("evalue")),
            score: parse_opt_f64(get("score")),
            pident: parse_opt_f64(get("pident")),
            qcov: parse_opt_f64(get("qcov")),
            scov: parse_opt_f64(get("scov")),
        });
        let gene = get("gene");
        let category = get("category");
        if !gene.is_empty() || !category.is_empty() {
            annot_map.insert(
                (db.clone(), target.clone()),
                ProteinAnnotRow {
                    db: db.clone(),
                    target,
                    gene: gene.to_string(),
                    category: category.to_string(),
                    pathway: get("pathway").to_string(),
                    subpathway: get("subpathway").to_string(),
                },
            );
        }
    }

    let n_proteins = meta_map
        .get("n_proteins")
        .and_then(|s| parse_opt_i64(s))
        .or_else(|| count_chunk_faa(barcode_dir, &chunk));
    let params = meta_order
        .iter()
        .filter(|(k, _)| k != "db" && k != "n_proteins")
        .map(|(k, v)| format!("{}={}", k, v))
        .collect::<Vec<_>>()
        .join("\t");
    let n_hits = hits.len() as i64;

    Ok(ParsedProteinFile {
        rel_path: rel_path.to_string(),
        db: db.clone(),
        chunk: chunk.clone(),
        hits,
        annots: annot_map.into_values().collect(),
        search: ProteinSearchRow { db, chunk, n_proteins, n_hits, params },
    })
}

/// Extract earliest ISO `start_time=` timestamp from `fq/*.fastq.gz` (matching `preprocess.py`).
pub fn extract_start_time(barcode_dir: &Path) -> Option<String> {
    let fq_dir = barcode_dir.join("fq");
    if !fq_dir.is_dir() {
        return None;
    }
    let mut files: Vec<std::path::PathBuf> = std::fs::read_dir(&fq_dir)
        .ok()?
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|s| s.to_str())
                .map(|s| s.ends_with(".fastq.gz") || s.ends_with(".fastq"))
                .unwrap_or(false)
        })
        .collect();
    files.sort_by_key(|p| {
        let name = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
        let stem = name
            .strip_suffix(".fastq.gz")
            .or_else(|| name.strip_suffix(".fastq"))
            .unwrap_or(name);
        let batch_num = stem
            .rsplit('_')
            .next()
            .and_then(|s| s.parse::<u64>().ok())
            .unwrap_or(0);
        (batch_num, name.to_string())
    });

    for fq in files {
        let size = std::fs::metadata(&fq).map(|m| m.len()).unwrap_or(0);
        if size < 100 {
            continue;
        }
        let Ok(mut reader) = AnyReader::open(&fq) else {
            continue;
        };
        let mut buf = Vec::with_capacity(1024);
        if let Ok(Some(header)) = reader.read_line_lossy(&mut buf) {
            if let Some(pos) = header.find("start_time=") {
                let rest = &header[pos + "start_time=".len()..];
                let ts = rest.split_whitespace().next().unwrap_or("");
                if !ts.is_empty() {
                    let clean = ts.split('.').next().unwrap_or(ts);
                    return Some(clean.to_string());
                }
            }
        }
    }
    None
}
