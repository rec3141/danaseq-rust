//! Unified ordered-contig gene model and parsers for GFF3, Bakta TSV, HMMER tblout, PFAM TSV, circular lists, and MAG bins.

use std::io::{self, BufRead};
use std::path::Path;

use crate::io::{open_reader, FxHashMap, FxHashSet};

/// HMMER profile alignment hit attached to a gene.
#[derive(Debug, Clone)]
pub struct HmmHit {
    pub profile_name: String,
    pub profile_name_lc: String,
    pub profile_acc: String,
    pub score: f64,
    pub evalue: f64,
    pub profile_cov: f64,
    pub seq_cov: f64,
    pub begin_match: u32,
    pub end_match: u32,
}

/// Ordered coding sequence on a contig with normalized functional hits.
#[derive(Debug, Clone)]
pub struct Gene {
    pub idx: usize,
    pub id: String,
    pub start: u64,
    pub end: u64,
    pub strand: i8,
    pub gene_symbol: String,
    pub gene_symbol_lc: String,
    pub product: String,
    pub product_lc: String,
    pub pfams: Vec<String>,
    pub hmms: Vec<HmmHit>,
}

impl Gene {
    pub fn aa_len(&self) -> u32 {
        let bp = self.end.saturating_sub(self.start).saturating_add(1);
        (bp / 3) as u32
    }

    pub fn add_pfam(&mut self, raw: &str) {
        if let Some(norm) = normalize_pfam(raw) {
            if !self.pfams.iter().any(|p| p == &norm) {
                self.pfams.push(norm);
            }
        }
    }
}

/// Replicon / assembly contig holding genes in genomic coordinate order.
#[derive(Debug, Clone)]
pub struct Contig {
    pub name: String,
    pub length: u64,
    pub circular: bool,
    pub genes: Vec<Gene>,
}

/// Collection of ordered contigs plus lookup index from gene ID to `(contig_idx, gene_idx)`.
#[derive(Debug, Default)]
pub struct GenomeDataset {
    pub contigs: Vec<Contig>,
    pub contig_index: FxHashMap<String, usize>,
    pub gene_index: FxHashMap<String, (usize, usize)>,
}

impl GenomeDataset {
    pub fn total_genes(&self) -> usize {
        self.contigs.iter().map(|c| c.genes.len()).sum()
    }

    fn get_or_create_contig(&mut self, name: &str) -> usize {
        if let Some(&idx) = self.contig_index.get(name) {
            idx
        } else {
            let idx = self.contigs.len();
            self.contig_index.insert(name.to_string(), idx);
            self.contigs.push(Contig {
                name: name.to_string(),
                length: 0,
                circular: false,
                genes: Vec::new(),
            });
            idx
        }
    }

    /// Sorts genes by `(start, end, id)` within each contig, assigns ordinal indices, and refreshes lookup tables.
    pub fn finalize(&mut self, circular_all: bool, circular_set: &FxHashSet<String>) {
        self.gene_index.clear();
        for (c_idx, contig) in self.contigs.iter_mut().enumerate() {
            if circular_all || circular_set.contains(&contig.name) {
                contig.circular = true;
            }
            contig
                .genes
                .sort_unstable_by(|a, b| a.start.cmp(&b.start).then(a.end.cmp(&b.end)).then(a.id.cmp(&b.id)));
            let mut max_end = contig.length;
            for (g_idx, g) in contig.genes.iter_mut().enumerate() {
                g.idx = g_idx;
                if g.end > max_end {
                    max_end = g.end;
                }
                self.gene_index.insert(g.id.clone(), (c_idx, g_idx));
            }
            contig.length = max_end;
        }
    }
}

/// Normalizes a PFAM identifier such as `PFAM:PF00494.19` or `pf00494.2` to `PF00494`.
pub fn normalize_pfam(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    let stripped = if let Some(rest) = trimmed.strip_prefix("PFAM:").or_else(|| trimmed.strip_prefix("pfam:")) {
        rest.trim()
    } else if let Some(rest) = trimmed.strip_prefix("Pfam:") {
        rest.trim()
    } else {
        trimmed
    };
    let core = stripped.split('.').next().unwrap_or("");
    let upper = core.to_ascii_uppercase();
    if upper.starts_with("PF") && upper.len() == 7 && upper[2..].bytes().all(|b| b.is_ascii_digit()) {
        Some(upper)
    } else {
        None
    }
}

/// Decodes percent-encoded GFF3 attribute strings.
fn decode_gff3_value(s: &str) -> String {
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

#[inline]
fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

fn parse_strand(s: &str) -> i8 {
    match s.trim() {
        "+" => 1,
        "-" => -1,
        _ => 0,
    }
}

fn extract_dbxrefs(raw: &str, pfams: &mut Vec<String>) {
    for tok in raw.split(',') {
        let t = tok.trim();
        if let Some(pf) = normalize_pfam(t) {
            if !pfams.iter().any(|x| x == &pf) {
                pfams.push(pf);
            }
        }
    }
}

/// Parses a GFF3 file (plain or gzip) into the genome dataset. Stops at `##FASTA`.
pub fn load_gff3<P: AsRef<Path>>(path: P, dataset: &mut GenomeDataset) -> io::Result<usize> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut n_cds = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with("##FASTA") {
            break;
        }
        if let Some(rest) = trimmed.strip_prefix("##sequence-region") {
            let mut it = rest.split_whitespace();
            if let (Some(seqid), Some(_s), Some(e)) = (it.next(), it.next(), it.next()) {
                let c_idx = dataset.get_or_create_contig(seqid);
                if let Ok(end_pos) = e.parse::<u64>() {
                    if end_pos > dataset.contigs[c_idx].length {
                        dataset.contigs[c_idx].length = end_pos;
                    }
                }
            }
            continue;
        }
        if trimmed.starts_with('#') {
            continue;
        }

        let mut cols = trimmed.split('\t');
        let seqid = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _source = cols.next();
        let ftype = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let start_s = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let end_s = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _score = cols.next();
        let strand_s = cols.next().unwrap_or(".");
        let _phase = cols.next();
        let attrs = cols.next().unwrap_or("");

        if ftype.eq_ignore_ascii_case("region") {
            let c_idx = dataset.get_or_create_contig(seqid);
            if let Ok(end_pos) = end_s.parse::<u64>() {
                if end_pos > dataset.contigs[c_idx].length {
                    dataset.contigs[c_idx].length = end_pos;
                }
            }
            for kv in attrs.split(';') {
                if let Some((k, v)) = kv.split_once('=') {
                    if (k.eq_ignore_ascii_case("Is_circular") || k.eq_ignore_ascii_case("circular"))
                        && v.eq_ignore_ascii_case("true")
                    {
                        dataset.contigs[c_idx].circular = true;
                    }
                }
            }
            continue;
        }

        if !ftype.eq_ignore_ascii_case("CDS") {
            continue;
        }

        let start = match start_s.parse::<u64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let end = match end_s.parse::<u64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let strand = parse_strand(strand_s);

        let mut id = String::new();
        let mut locus_tag = String::new();
        let mut gene_symbol = String::new();
        let mut product = String::new();
        let mut name_fallback = String::new();
        let mut pfams = Vec::new();

        for kv in attrs.split(';') {
            if kv.is_empty() {
                continue;
            }
            if let Some((k, v)) = kv.split_once('=') {
                match k {
                    "ID" => id = decode_gff3_value(v),
                    "locus_tag" => locus_tag = decode_gff3_value(v),
                    "gene" => gene_symbol = decode_gff3_value(v),
                    "product" => product = decode_gff3_value(v),
                    "Name" => name_fallback = decode_gff3_value(v),
                    "Dbxref" | "db_xref" | "Ontology_term" => {
                        let decoded = decode_gff3_value(v);
                        extract_dbxrefs(&decoded, &mut pfams);
                    }
                    _ => {}
                }
            }
        }

        let gene_id = if !locus_tag.is_empty() {
            locus_tag
        } else if !id.is_empty() {
            id
        } else {
            format!("{}_{}_{}", seqid, start, end)
        };
        if product.is_empty() && !name_fallback.is_empty() {
            product = name_fallback;
        }

        let c_idx = dataset.get_or_create_contig(seqid);
        let gene_symbol_lc = gene_symbol.to_ascii_lowercase();
        let product_lc = product.to_ascii_lowercase();
        let g_idx = dataset.contigs[c_idx].genes.len();
        dataset.gene_index.insert(gene_id.clone(), (c_idx, g_idx));
        dataset.contigs[c_idx].genes.push(Gene {
            idx: g_idx,
            id: gene_id,
            start,
            end,
            strand,
            gene_symbol,
            gene_symbol_lc,
            product,
            product_lc,
            pfams,
            hmms: Vec::new(),
        });
        n_cds += 1;
    }

    Ok(n_cds)
}

/// Parses a Bakta `annotation.tsv` file, enriching existing GFF3 genes or populating contigs when no GFF3 is provided.
pub fn load_bakta_tsv<P: AsRef<Path>>(path: P, dataset: &mut GenomeDataset) -> io::Result<usize> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut n_records = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 8 {
            continue;
        }
        let seqid = cols[0].trim();
        let ftype = cols[1].trim();
        if !ftype.eq_ignore_ascii_case("cds") {
            continue;
        }
        let start = match cols[2].trim().parse::<u64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let end = match cols[3].trim().parse::<u64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let strand = parse_strand(cols[4]);
        let locus_tag = cols[5].trim();
        let gene_sym = cols[6].trim();
        let product = cols[7].trim();
        let dbxrefs = cols.get(8).copied().unwrap_or("");

        if let Some(&(c_idx, g_idx)) = dataset.gene_index.get(locus_tag) {
            let g = &mut dataset.contigs[c_idx].genes[g_idx];
            if g.gene_symbol.is_empty() && !gene_sym.is_empty() {
                g.gene_symbol = gene_sym.to_string();
                g.gene_symbol_lc = gene_sym.to_ascii_lowercase();
            }
            if (g.product.is_empty() || g.product_lc == "hypothetical protein") && !product.is_empty() {
                g.product = product.to_string();
                g.product_lc = product.to_ascii_lowercase();
            }
            extract_dbxrefs(dbxrefs, &mut g.pfams);
        } else {
            let c_idx = dataset.get_or_create_contig(seqid);
            let mut pfams = Vec::new();
            extract_dbxrefs(dbxrefs, &mut pfams);
            let gene_id = if locus_tag.is_empty() {
                format!("{}_{}_{}", seqid, start, end)
            } else {
                locus_tag.to_string()
            };
            let g_idx = dataset.contigs[c_idx].genes.len();
            dataset.gene_index.insert(gene_id.clone(), (c_idx, g_idx));
            dataset.contigs[c_idx].genes.push(Gene {
                idx: g_idx,
                id: gene_id,
                start,
                end,
                strand,
                gene_symbol: gene_sym.to_string(),
                gene_symbol_lc: gene_sym.to_ascii_lowercase(),
                product: product.to_string(),
                product_lc: product.to_ascii_lowercase(),
                pfams,
                hmms: Vec::new(),
            });
        }
        n_records += 1;
    }

    Ok(n_records)
}

/// Parses HMMER3 `--tblout` or `--domtblout` files and attaches filtered hits to genes in the dataset.
pub fn load_hmmer_tblout<P: AsRef<Path>>(
    path: P,
    dataset: &mut GenomeDataset,
    max_evalue: f64,
    min_score: f64,
    min_profile_cov: f64,
) -> io::Result<usize> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut n_hits = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() < 6 {
            continue;
        }

        // Distinguish domtblout (>= 22 tokens with numeric tlen at col 2 and qlen at col 5) vs tblout (>= 18 tokens).
        let is_domtblout = toks.len() >= 22
            && toks[2].parse::<u32>().is_ok()
            && toks[5].parse::<u32>().is_ok()
            && toks[12].parse::<f64>().is_ok()
            && toks[13].parse::<f64>().is_ok();

        let (t_name, t_acc, q_name, q_acc, evalue, score, tlen, qlen, hmm_span, ali_span, beg, end) =
            if is_domtblout {
                let tlen = toks[2].parse::<u32>().unwrap_or(0);
                let qlen = toks[5].parse::<u32>().unwrap_or(0);
                let i_eval = toks[12].parse::<f64>().unwrap_or(1.0);
                let dom_score = toks[13].parse::<f64>().unwrap_or(0.0);
                let hmm_from = toks[15].parse::<u32>().unwrap_or(0);
                let hmm_to = toks[16].parse::<u32>().unwrap_or(0);
                let ali_from = toks[17].parse::<u32>().unwrap_or(0);
                let ali_to = toks[18].parse::<u32>().unwrap_or(0);
                let hmm_span = if hmm_to >= hmm_from && hmm_from > 0 {
                    hmm_to - hmm_from + 1
                } else {
                    0
                };
                let ali_span = if ali_to >= ali_from && ali_from > 0 {
                    ali_to - ali_from + 1
                } else {
                    0
                };
                (
                    toks[0], toks[1], toks[3], toks[4], i_eval, dom_score, tlen, qlen, hmm_span,
                    ali_span, ali_from, ali_to,
                )
            } else {
                let eval = toks[4].parse::<f64>().unwrap_or(1.0);
                let sc = toks[5].parse::<f64>().unwrap_or(0.0);
                (toks[0], toks[1], toks[2], toks[3], eval, sc, 0u32, 0u32, 0u32, 0u32, 0u32, 0u32)
            };

        if evalue > max_evalue || score < min_score {
            continue;
        }

        // Determine orientation:
        // hmmsearch: target=gene (tlen=seq_len), query=profile (qlen=hmm_len)
        // hmmscan:   target=profile (tlen=hmm_len), query=gene (qlen=seq_len)
        // In both formats, hmm_from..hmm_to is the profile span and ali_from..ali_to is the sequence span.
        let resolved = if let Some(&loc) = dataset.gene_index.get(t_name) {
            let pcov = if qlen > 0 { hmm_span as f64 / qlen as f64 } else { 0.0 };
            let scov = if tlen > 0 { ali_span as f64 / tlen as f64 } else { 0.0 };
            Some((loc, q_name, q_acc, pcov, scov, beg, end))
        } else if let Some(&loc) = dataset.gene_index.get(q_name) {
            let pcov = if tlen > 0 { hmm_span as f64 / tlen as f64 } else { 0.0 };
            let scov = if qlen > 0 { ali_span as f64 / qlen as f64 } else { 0.0 };
            Some((loc, t_name, t_acc, pcov, scov, beg, end))
        } else {
            None
        };

        if let Some(((c_idx, g_idx), prof_name, prof_acc, pcov, scov, b_m, e_m)) = resolved {
            if is_domtblout && pcov < min_profile_cov {
                continue;
            }
            let g = &mut dataset.contigs[c_idx].genes[g_idx];
            if let Some(pf) = normalize_pfam(prof_acc).or_else(|| normalize_pfam(prof_name)) {
                g.add_pfam(&pf);
            }
            g.hmms.push(HmmHit {
                profile_name: prof_name.to_string(),
                profile_name_lc: prof_name.to_ascii_lowercase(),
                profile_acc: if prof_acc == "-" {
                    String::new()
                } else {
                    prof_acc.to_string()
                },
                score,
                evalue,
                profile_cov: pcov,
                seq_cov: scov,
                begin_match: b_m,
                end_match: e_m,
            });
            n_hits += 1;
        }
    }

    Ok(n_hits)
}

/// Parses a PFAM annotation TSV (`gene_id\tpfam_acc[\tscore\tevalue]`) and attaches normalized PFAM IDs.
pub fn load_pfam_tsv<P: AsRef<Path>>(
    path: P,
    dataset: &mut GenomeDataset,
    max_evalue: f64,
) -> io::Result<usize> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(256);
    let mut n_hits = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        let gene_id = cols[0].trim();
        let pfam_col = cols[1].trim();
        if let Some(eval_str) = cols.get(3) {
            if let Ok(ev) = eval_str.trim().parse::<f64>() {
                if ev > max_evalue {
                    continue;
                }
            }
        }
        if let Some(&(c_idx, g_idx)) = dataset.gene_index.get(gene_id) {
            let g = &mut dataset.contigs[c_idx].genes[g_idx];
            if let Some(pf) = normalize_pfam(pfam_col) {
                g.add_pfam(&pf);
                n_hits += 1;
            }
        }
    }

    Ok(n_hits)
}

/// Loads a newline-delimited list of circular contig identifiers.
pub fn load_circular_list<P: AsRef<Path>>(path: P) -> io::Result<FxHashSet<String>> {
    let mut reader = open_reader(path)?;
    let mut set = FxHashSet::default();
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let tok = line.split_whitespace().next().unwrap_or("");
        if !tok.is_empty() && !tok.starts_with('#') {
            set.insert(tok.to_string());
        }
    }
    Ok(set)
}

/// Loads a 2-column `contig\tbin_id` mapping TSV (auto-skipping optional header rows).
pub fn load_bins_tsv<P: AsRef<Path>>(path: P) -> io::Result<FxHashMap<String, String>> {
    let mut reader = open_reader(path)?;
    let mut map = FxHashMap::default();
    let mut line = String::new();
    let mut first = true;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut cols = trimmed.split('\t');
        let contig = match cols.next() {
            Some(c) => c.trim(),
            None => continue,
        };
        let bin = match cols.next() {
            Some(b) => b.trim(),
            None => continue,
        };
        if first
            && (contig.eq_ignore_ascii_case("contig")
                || contig.eq_ignore_ascii_case("contig_id")
                || contig.eq_ignore_ascii_case("sequence_id"))
        {
            first = false;
            continue;
        }
        first = false;
        if !contig.is_empty() && !bin.is_empty() {
            map.insert(contig.to_string(), bin.to_string());
        }
    }
    Ok(map)
}
