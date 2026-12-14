//! MarFERReT taxonomy/Pfam join and per-contig rollup.
//!
//! Matches the exact schemas of `danaSeq/mag_analysis/bin/parse_marferret_results.py`:
//! - Per-protein TSV: `protein_id\tcontig_id\tbest_hit\tpident\taln_length\tevalue\tbitscore\tstitle\ttaxon_id\ttaxonomy\tpfam`
//! - Per-contig TSV:  `contig_id\tn_proteins\tn_classified\ttop_taxonomy\tpfam_domains`

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::fasta::ProteinRecord;
use crate::index::PdbIndexMeta;
use crate::search::{format_bitscore, format_evalue, SearchHit};
use crate::zlib::open_maybe_gzip;

/// Loaded MarFERReT taxonomy mapping: `ref_name -> (taxon_id, lineage)`.
pub type TaxonomyMap = HashMap<String, (String, String)>;
/// Loaded MarFERReT Pfam mapping: `ref_name -> pfam_str`.
pub type PfamMap = HashMap<String, String>;

/// Extracts the contig ID from a MetaEuk/prokaryotic protein header (`contig_name|...` -> `contig_name`).
#[inline]
pub fn extract_contig_id(protein_id: &str) -> &str {
    protein_id.split('|').next().unwrap_or(protein_id)
}

/// Loads a MarFERReT `taxonomies.tab[.gz]` file (`ref_name\ttaxon_id\tlineage` with header line).
pub fn load_taxonomy(path: &Path) -> io::Result<TaxonomyMap> {
    let reader = BufReader::with_capacity(256 * 1024, open_maybe_gzip(path)?);
    let mut map = HashMap::new();
    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        if line_idx == 0 {
            continue; // skip header
        }
        let mut parts = line.split('\t');
        let seq_id = match parts.next() {
            Some(s) if !s.is_empty() => s,
            _ => continue,
        };
        let taxon_id = parts.next().unwrap_or_default();
        let lineage = parts.next().unwrap_or_default();
        map.insert(
            seq_id.to_string(),
            (taxon_id.to_string(), lineage.to_string()),
        );
    }
    Ok(map)
}

/// Parses a single CSV line handling double-quoted fields.
fn parse_csv_line(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut chars = line.chars().peekable();
    let mut in_quotes = false;
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                    cur.push('"');
                } else {
                    in_quotes = false;
                }
            } else {
                cur.push(c);
            }
        } else {
            match c {
                '"' => in_quotes = true,
                ',' => {
                    fields.push(std::mem::take(&mut cur));
                }
                _ => cur.push(c),
            }
        }
    }
    fields.push(cur);
    fields
}

/// Loads a MarFERReT `best_pfam_annotations.csv[.gz]` file.
pub fn load_pfam(path: &Path) -> io::Result<PfamMap> {
    let reader = BufReader::with_capacity(256 * 1024, open_maybe_gzip(path)?);
    let mut map = HashMap::new();
    let mut lines = reader.lines();
    let header_line = match lines.next() {
        Some(Ok(h)) => h,
        Some(Err(e)) => return Err(e),
        None => return Ok(map),
    };
    let headers = parse_csv_line(&header_line);
    if headers.is_empty() {
        return Ok(map);
    }

    let id_col = ["ref_name", "sequence_id", "seq_id", "protein_id"]
        .iter()
        .find_map(|cand| headers.iter().position(|h| h == cand))
        .unwrap_or(0);
    let pfam_col = ["best_pfam", "pfam_accession", "pfam", "pfam_id", "Pfam"]
        .iter()
        .find_map(|cand| headers.iter().position(|h| h == cand))
        .unwrap_or(headers.len() - 1);

    for line_res in lines {
        let line = line_res?;
        if line.is_empty() {
            continue;
        }
        let cols = parse_csv_line(&line);
        let seq_id = cols.get(id_col).map(|s| s.as_str()).unwrap_or("");
        let pfam_val = cols.get(pfam_col).map(|s| s.as_str()).unwrap_or("");
        if !seq_id.is_empty() && !pfam_val.is_empty() && pfam_val != "nan" && pfam_val != "NA" {
            map.insert(seq_id.to_string(), pfam_val.to_string());
        }
    }
    Ok(map)
}

/// Per-protein MarFERReT classification row.
#[derive(Debug, Clone)]
pub struct MarferretProteinRow {
    pub protein_id: String,
    pub contig_id: String,
    pub best_hit: String,
    pub pident: f64,
    pub aln_length: usize,
    pub evalue: String,
    pub bitscore: String,
    pub stitle: String,
    pub taxon_id: String,
    pub taxonomy: String,
    pub pfam: String,
}

/// Per-contig aggregated MarFERReT rollup row.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MarferretContigRow {
    pub contig_id: String,
    pub n_proteins: usize,
    pub n_classified: usize,
    pub top_taxonomy: String,
    pub pfam_domains: String,
}

/// Builds MarFERReT per-protein and per-contig rollup tables directly from `SearchHit` results.
/// Uses the best hit per query protein when multiple target hits exist.
pub fn build_marferret_rollup(
    hits: &[SearchHit],
    queries: &[ProteinRecord],
    meta: &PdbIndexMeta,
    tax_map: &TaxonomyMap,
    pfam_map: &PfamMap,
) -> (Vec<MarferretProteinRow>, Vec<MarferretContigRow>) {
    // Keep only the best hit per query protein (hits are already sorted best-first per query_idx).
    let mut best_per_query: HashMap<usize, &SearchHit> = HashMap::new();
    for h in hits {
        best_per_query
            .entry(h.query_idx)
            .and_modify(|cur| {
                if h.raw_score > cur.raw_score {
                    *cur = h;
                }
            })
            .or_insert(h);
    }

    let mut protein_rows: Vec<MarferretProteinRow> = Vec::with_capacity(best_per_query.len());
    for h in best_per_query.values() {
        let qid = &queries[h.query_idx].id;
        let sid = meta.id(h.subject_idx);
        let stitle = meta.title(h.subject_idx);
        let (taxon_id, lineage) = tax_map
            .get(sid)
            .map(|(t, l)| (t.as_str(), l.as_str()))
            .unwrap_or(("", ""));
        let pfam = pfam_map.get(sid).map(|s| s.as_str()).unwrap_or("");
        protein_rows.push(MarferretProteinRow {
            protein_id: qid.clone(),
            contig_id: extract_contig_id(qid).to_string(),
            best_hit: sid.to_string(),
            pident: h.pident,
            aln_length: h.aln_len,
            evalue: format_evalue(h.evalue),
            bitscore: format_bitscore(h.bitscore),
            stitle: stitle.to_string(),
            taxon_id: taxon_id.to_string(),
            taxonomy: lineage.to_string(),
            pfam: pfam.to_string(),
        });
    }

    protein_rows.sort_by(|a, b| {
        a.contig_id
            .cmp(&b.contig_id)
            .then_with(|| a.protein_id.cmp(&b.protein_id))
    });

    // Aggregate per contig
    struct ContigAcc {
        n_proteins: usize,
        n_classified: usize,
        tax_counts: BTreeMap<String, usize>,
        pfam_domains: BTreeSet<String>,
    }

    let mut contigs: BTreeMap<String, ContigAcc> = BTreeMap::new();
    for p in &protein_rows {
        let entry = contigs.entry(p.contig_id.clone()).or_insert_with(|| ContigAcc {
            n_proteins: 0,
            n_classified: 0,
            tax_counts: BTreeMap::new(),
            pfam_domains: BTreeSet::new(),
        });
        entry.n_proteins += 1;
        if !p.taxonomy.is_empty() {
            entry.n_classified += 1;
            *entry.tax_counts.entry(p.taxonomy.clone()).or_insert(0) += 1;
        }
        if !p.pfam.is_empty() {
            for dom in p.pfam.split(';') {
                let d = dom.trim();
                if !d.is_empty() {
                    entry.pfam_domains.insert(d.to_string());
                }
            }
        }
    }

    let mut contig_rows = Vec::with_capacity(contigs.len());
    for (cid, acc) in contigs {
        let top_taxonomy = acc
            .tax_counts
            .into_iter()
            .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(&a.0)))
            .map(|(tax, _)| tax)
            .unwrap_or_default();
        let pfam_domains = acc.pfam_domains.into_iter().collect::<Vec<_>>().join(";");
        contig_rows.push(MarferretContigRow {
            contig_id: cid,
            n_proteins: acc.n_proteins,
            n_classified: acc.n_classified,
            top_taxonomy,
            pfam_domains,
        });
    }

    (protein_rows, contig_rows)
}

/// Writes `marferret_proteins.tsv` matching `parse_marferret_results.py`.
pub fn write_marferret_proteins(path: &Path, rows: &[MarferretProteinRow]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "protein_id\tcontig_id\tbest_hit\tpident\taln_length\tevalue\tbitscore\tstitle\ttaxon_id\ttaxonomy\tpfam"
    )?;
    for p in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            p.protein_id,
            p.contig_id,
            p.best_hit,
            p.pident,
            p.aln_length,
            p.evalue,
            p.bitscore,
            p.stitle,
            p.taxon_id,
            p.taxonomy,
            p.pfam
        )?;
    }
    w.flush()
}

/// Writes `marferret_contigs.tsv` matching `parse_marferret_results.py`.
pub fn write_marferret_contigs(path: &Path, rows: &[MarferretContigRow]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "contig_id\tn_proteins\tn_classified\ttop_taxonomy\tpfam_domains"
    )?;
    for c in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}",
            c.contig_id, c.n_proteins, c.n_classified, c.top_taxonomy, c.pfam_domains
        )?;
    }
    w.flush()
}
