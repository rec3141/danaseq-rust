//! Parsers for Bakta/Prodigal GFF3, Bakta TSV annotations, and MetaBAT2/TSV contig depth tables.

use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;

use crate::gzip::open_maybe_gz;

#[derive(Debug, Clone)]
pub struct GeneRecord {
    /// 1-based inclusive start coordinate.
    pub start: usize,
    /// 1-based inclusive end coordinate.
    pub end: usize,
    /// `+1` for forward strand, `-1` for reverse strand.
    pub strand: i8,
    pub id: String,
    pub gene: String,
    pub product: String,
    /// Feature type (e.g. `CDS`, `tRNA`, `rRNA`).
    pub ftype: String,
}

impl GeneRecord {
    #[inline]
    pub fn len(&self) -> usize {
        self.end.saturating_sub(self.start) + 1
    }

    #[inline]
    pub fn is_cds(&self) -> bool {
        self.ftype.eq_ignore_ascii_case("cds")
    }
}

/// Parses CDS/RNA features from a GFF3 file (stopping at `##FASTA`).
pub fn parse_gff3(path: &Path) -> Result<HashMap<String, Vec<GeneRecord>>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("failed to open GFF3 {}: {}", path.display(), e))?;
    let mut by_contig: HashMap<String, Vec<GeneRecord>> = HashMap::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("GFF3 read error: {}", e))?;
        if n == 0 {
            break;
        }
        if line.starts_with("##FASTA") {
            break;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let mut cols = line.trim_end_matches(&['\r', '\n'][..]).split('\t');
        let contig = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _source = cols.next();
        let ftype = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        if !(ftype.eq_ignore_ascii_case("CDS")
            || ftype.eq_ignore_ascii_case("tRNA")
            || ftype.eq_ignore_ascii_case("rRNA"))
        {
            continue;
        }
        let start: usize = match cols.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let end: usize = match cols.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let _score = cols.next();
        let strand = match cols.next() {
            Some("-") => -1,
            _ => 1,
        };
        let _phase = cols.next();
        let attrs = cols.next().unwrap_or("");

        let mut id = String::new();
        let mut gene = String::new();
        let mut product = String::new();
        for attr in attrs.split(';') {
            if let Some(v) = attr.strip_prefix("ID=") {
                id = url_decode(v);
            } else if let Some(v) = attr.strip_prefix("gene=") {
                gene = url_decode(v);
            } else if let Some(v) = attr.strip_prefix("product=") {
                product = url_decode(v);
            } else if product.is_empty() {
                if let Some(v) = attr.strip_prefix("Name=") {
                    product = url_decode(v);
                }
            }
        }
        by_contig.entry(contig.to_string()).or_default().push(GeneRecord {
            start,
            end,
            strand,
            id,
            gene,
            product,
            ftype: ftype.to_string(),
        });
    }

    for genes in by_contig.values_mut() {
        genes.sort_by_key(|g| (g.start, g.end));
    }
    Ok(by_contig)
}

/// Parses a Bakta `.tsv` annotation table (`#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs`).
pub fn parse_bakta_tsv(path: &Path) -> Result<HashMap<String, Vec<GeneRecord>>, String> {
    let mut reader = open_maybe_gz(path)
        .map_err(|e| format!("failed to open annotation TSV {}: {}", path.display(), e))?;
    let mut by_contig: HashMap<String, Vec<GeneRecord>> = HashMap::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("annotation TSV read error: {}", e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < 8 {
            continue;
        }
        let ftype = parts[1];
        if !(ftype.eq_ignore_ascii_case("cds")
            || ftype.eq_ignore_ascii_case("trna")
            || ftype.eq_ignore_ascii_case("rrna"))
        {
            continue;
        }
        let start: usize = match parts[2].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let end: usize = match parts[3].parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let strand = if parts[4] == "-" { -1 } else { 1 };
        by_contig
            .entry(parts[0].to_string())
            .or_default()
            .push(GeneRecord {
                start,
                end,
                strand,
                id: parts[5].to_string(),
                gene: parts[6].to_string(),
                product: parts[7].to_string(),
                ftype: ftype.to_string(),
            });
    }

    for genes in by_contig.values_mut() {
        genes.sort_by_key(|g| (g.start, g.end));
    }
    Ok(by_contig)
}

/// Loads annotations from optional `--gff` and/or `--tsv`, merging gene/product info if both exist.
pub fn load_annotations(
    gff: Option<&Path>,
    tsv: Option<&Path>,
) -> Result<Option<HashMap<String, Vec<GeneRecord>>>, String> {
    match (gff, tsv) {
        (None, None) => Ok(None),
        (Some(g), None) => Ok(Some(parse_gff3(g)?)),
        (None, Some(t)) => Ok(Some(parse_bakta_tsv(t)?)),
        (Some(g), Some(t)) => {
            let mut base = parse_gff3(g)?;
            let extra = parse_bakta_tsv(t)?;
            for (contig, tsv_genes) in extra {
                let entry = base.entry(contig).or_default();
                if entry.is_empty() {
                    *entry = tsv_genes;
                } else {
                    let mut by_pos: HashMap<(usize, usize), usize> = HashMap::new();
                    for (idx, gr) in entry.iter().enumerate() {
                        by_pos.insert((gr.start, gr.end), idx);
                    }
                    for tg in tsv_genes {
                        if let Some(&idx) = by_pos.get(&(tg.start, tg.end)) {
                            if entry[idx].gene.is_empty() && !tg.gene.is_empty() {
                                entry[idx].gene = tg.gene;
                            }
                            if (entry[idx].product.is_empty()
                                || entry[idx].product.eq_ignore_ascii_case("hypothetical protein"))
                                && !tg.product.is_empty()
                            {
                                entry[idx].product = tg.product;
                            }
                        } else {
                            entry.push(tg);
                        }
                    }
                    entry.sort_by_key(|x| (x.start, x.end));
                }
            }
            Ok(Some(base))
        }
    }
}

/// Contig coverage table plus median bacterial depth baseline.
#[derive(Debug, Clone)]
pub struct DepthTable {
    pub depths: HashMap<String, f64>,
    pub median_baseline: f64,
}

impl DepthTable {
    /// Parses MetaBAT2 `depths.txt` (`contigName\tcontigLen\ttotalAvgDepth...`) or a 2-column `contig\tdepth` TSV.
    pub fn parse(path: &Path) -> Result<Self, String> {
        let mut reader = open_maybe_gz(path)
            .map_err(|e| format!("failed to open depths {}: {}", path.display(), e))?;
        let mut depths = HashMap::new();
        let mut long_vals = Vec::new();
        let mut all_vals = Vec::new();
        let mut line = String::new();
        let mut is_header_checked = false;

        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("depths read error: {}", e))?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let parts: Vec<&str> = trimmed.split('\t').collect();
            if parts.len() < 2 {
                continue;
            }
            if !is_header_checked {
                is_header_checked = true;
                if parts[0].eq_ignore_ascii_case("contigName")
                    || parts[0].eq_ignore_ascii_case("contig")
                    || parts[1].parse::<f64>().is_err()
                {
                    continue;
                }
            }
            let (len_opt, depth_val) = if parts.len() >= 3 {
                let len = parts[1].parse::<usize>().ok();
                let d = parts[2].parse::<f64>().ok();
                (len, d)
            } else {
                (None, parts[1].parse::<f64>().ok())
            };
            if let Some(d) = depth_val {
                if d.is_finite() && d >= 0.0 {
                    depths.insert(parts[0].to_string(), d);
                    if d > 0.0 {
                        all_vals.push(d);
                        if len_opt.unwrap_or(0) >= 5000 {
                            long_vals.push(d);
                        }
                    }
                }
            }
        }

        let baseline_src = if long_vals.len() >= 10 {
            &mut long_vals
        } else {
            &mut all_vals
        };
        let median_baseline = if baseline_src.is_empty() {
            1.0
        } else {
            baseline_src.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mid = baseline_src.len() / 2;
            let med = if baseline_src.len() % 2 == 0 {
                0.5 * (baseline_src[mid - 1] + baseline_src[mid])
            } else {
                baseline_src[mid]
            };
            med.max(1e-6)
        };

        Ok(Self {
            depths,
            median_baseline,
        })
    }

    /// Returns `contig_depth / median_baseline`, if present.
    pub fn ratio(&self, contig: &str) -> Option<f64> {
        self.depths.get(contig).map(|&d| d / self.median_baseline)
    }
}

fn url_decode(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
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

fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}
