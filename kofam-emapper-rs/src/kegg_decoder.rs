//! KEGG-Decoder (`KEGG-decoder` + `prepare_keggdecoder_input.py`) drop-in replacement.
//!
//! Evaluates >= 90 canonical Graham et al. biogeochemical, metabolic, and cryomics pathways
//! across MAGs and communities, emitting exact TSV completeness matrices, JSON summaries,
//! and standalone clustered inline SVG heatmaps with category bands, colorbars, and tooltips.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::kegg_decoder_db::{category_color, DecoderPathway, KeggExpr, DECODER_PATHWAYS};
use crate::zlib::open_maybe_gzip;

/// Matrix layout orientation for TSV output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatrixLayout {
    /// One row per genome, columns are pathways (matches `KEGG-decoder -v static`).
    GenomeRows,
    /// One row per pathway, columns are genomes (`Function\tMAG1\tMAG2...`).
    PathwayRows,
}

/// Configuration for the `kegg-decoder` subcommand.
#[derive(Debug, Clone)]
pub struct DecoderConfig {
    pub input: Option<PathBuf>,
    pub kofam: Option<PathBuf>,
    pub emapper: Option<PathBuf>,
    pub community_annotations: Option<PathBuf>,
    pub per_mag_dir: Option<PathBuf>,
    pub bins: Option<PathBuf>,
    pub gff: Option<PathBuf>,
    pub bakta_tsv: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub svg_out: Option<PathBuf>,
    pub json_out: Option<PathBuf>,
    pub write_decoder_input: Option<PathBuf>,
    pub layout: MatrixLayout,
    pub include_community: bool,
    pub svg_only_active: bool,
    pub threads: usize,
}

impl Default for DecoderConfig {
    fn default() -> Self {
        Self {
            input: None,
            kofam: None,
            emapper: None,
            community_annotations: None,
            per_mag_dir: None,
            bins: None,
            gff: None,
            bakta_tsv: None,
            output: None,
            svg_out: None,
            json_out: None,
            write_decoder_input: None,
            layout: MatrixLayout::GenomeRows,
            include_community: false,
            svg_only_active: false,
            threads: 2,
        }
    }
}

/// Computed completeness scores for one genome across all `DECODER_PATHWAYS`.
#[derive(Debug, Clone)]
pub struct GenomeProfile {
    pub genome: String,
    pub unique_kos: usize,
    pub scores: Vec<f64>,
    pub step_info: Vec<(f64, usize)>,
}

/// Run telemetry returned by `execute_kegg_decoder`.
#[derive(Debug, Clone, Default)]
pub struct DecoderStats {
    pub n_genomes: usize,
    pub n_pathways: usize,
    pub total_ko_assignments: usize,
    pub svg_written: bool,
    pub elapsed_sec: f64,
}

/// Extracts all valid `Kxxxxx` KO identifiers from a field (stripping `ko:` prefixes).
pub fn extract_kos(raw: &str, out: &mut Vec<String>) {
    for tok in raw.split(|c: char| c == ',' || c == ';' || c.is_ascii_whitespace()) {
        let t = tok.trim();
        let bare = t.strip_prefix("ko:").or_else(|| t.strip_prefix("KEGG:")).unwrap_or(t);
        let bare = bare.strip_prefix("ko:").unwrap_or(bare);
        let b = bare.as_bytes();
        if b.len() == 6 && b[0] == b'K' && b[1..].iter().all(|c| c.is_ascii_digit()) {
            out.push(bare.to_string());
        }
    }
}

/// Extracts contig ID from `<contig>_<gene_num>` protein IDs when GFF mapping is not provided.
fn infer_contig_from_gene(gene_id: &str) -> &str {
    if let Some((prefix, suffix)) = gene_id.rsplit_once('_') {
        if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return prefix;
        }
    }
    gene_id
}

/// Parses a `contig2bin` TSV (`contig_id\tbin_id`, skipping optional header).
fn load_bins_map(path: &Path) -> io::Result<HashMap<String, String>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map = HashMap::new();
    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut it = trimmed.split('\t');
        let Some(c0) = it.next() else { continue };
        let Some(c1) = it.next() else { continue };
        let c0 = c0.trim();
        let c1 = c1.trim();
        if c0.eq_ignore_ascii_case("contig")
            || c0.eq_ignore_ascii_case("contig_id")
            || c0.eq_ignore_ascii_case("sequence_id")
        {
            continue;
        }
        if !c0.is_empty() && !c1.is_empty() {
            map.insert(c0.to_string(), c1.to_string());
        }
    }
    Ok(map)
}

/// Parses gene->contig mappings from GFF3 (`ID=` or `locus_tag=` attributes).
fn load_gff_gene_to_contig(path: &Path) -> io::Result<HashMap<String, String>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map = HashMap::new();
    for line_res in br.lines() {
        let line = line_res?;
        if line.starts_with("##FASTA") {
            break;
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let contig = cols[0].trim();
        let attrs = cols[8];
        for kv in attrs.split(';') {
            if let Some(val) = kv
                .strip_prefix("ID=")
                .or_else(|| kv.strip_prefix("locus_tag="))
                .or_else(|| kv.strip_prefix("Name="))
            {
                let v = val.trim();
                if !v.is_empty() {
                    map.entry(v.to_string()).or_insert_with(|| contig.to_string());
                }
            }
        }
    }
    Ok(map)
}

/// Parses gene->contig mappings from Bakta `annotation.tsv`.
fn load_bakta_gene_to_contig(path: &Path) -> io::Result<HashMap<String, String>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map = HashMap::new();
    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 6 {
            let contig = cols[0].trim();
            let locus = cols[5].trim();
            if !contig.is_empty() && !locus.is_empty() {
                map.insert(locus.to_string(), contig.to_string());
            }
        }
    }
    Ok(map)
}

/// Loads `(gene_id, Vec<KO>)` from KofamScan `detail-tsv` (keeping `*` significant hits) or `mapper` format.
fn load_kofam_gene_kos(path: &Path) -> io::Result<HashMap<String, Vec<String>>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    let mut tmp = Vec::new();

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        tmp.clear();
        // Distinguish KofamScan detail-tsv (`[*|""]\tgene\tKO\tthrshld\tscore\tE-value\tdef`)
        // from mapper / mapper-one-line (`gene\tKO1[\tKO2\tKO3\tKO4...]`).
        let c0 = cols[0].trim();
        let is_detail_tsv = cols.len() >= 6 && (c0 == "*" || c0.is_empty());
        if is_detail_tsv {
            if c0 != "*" {
                continue;
            }
            extract_kos(cols[2], &mut tmp);
            if !tmp.is_empty() {
                map.entry(cols[1].trim().to_string())
                    .or_default()
                    .extend(tmp.drain(..));
            }
        } else if cols.len() >= 2 {
            // mapper / mapper-one-line: gene\tKO[\tKO2...]
            for c in &cols[1..] {
                extract_kos(c, &mut tmp);
            }
            if !tmp.is_empty() {
                map.entry(c0.to_string())
                    .or_default()
                    .extend(tmp.drain(..));
            }
        }
    }
    Ok(map)
}

/// Loads `(gene_id, Vec<KO>)` from eggNOG-mapper 21-column `.emapper.annotations`.
fn load_emapper_gene_kos(path: &Path) -> io::Result<HashMap<String, Vec<String>>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    let mut tmp = Vec::new();

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 12 {
            tmp.clear();
            extract_kos(cols[11], &mut tmp);
            if !tmp.is_empty() {
                map.entry(cols[0].trim().to_string())
                    .or_default()
                    .extend(tmp.drain(..));
            }
        }
    }
    Ok(map)
}

/// Collects per-genome KO sets and optional raw `(genome, gene, ko)` entries from configured inputs.
fn collect_genome_kos(
    cfg: &DecoderConfig,
) -> Result<(BTreeMap<String, HashSet<String>>, Vec<(String, String, String)>), String> {
    let mut genome_kos: BTreeMap<String, HashSet<String>> = BTreeMap::new();
    let mut raw_entries: Vec<(String, String, String)> = Vec::new();
    let mut community_kos: HashSet<String> = HashSet::new();

    if let Some(ref input_path) = cfg.input {
        let reader = open_maybe_gzip(input_path)
            .map_err(|e| format!("failed reading --input '{}': {}", input_path.display(), e))?;
        let br = BufReader::with_capacity(256 * 1024, reader);
        let mut tmp = Vec::new();
        for line_res in br.lines() {
            let line = line_res.map_err(|e| format!("read error: {}", e))?;
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let mut it = trimmed.split('\t');
            let Some(id_col) = it.next() else { continue };
            let Some(ko_col) = it.next() else { continue };
            let (genome, gene) = match id_col.split_once('_') {
                Some((g, rest)) => (g.trim(), rest.trim()),
                None => (id_col.trim(), id_col.trim()),
            };
            tmp.clear();
            extract_kos(ko_col, &mut tmp);
            for ko in tmp.drain(..) {
                genome_kos
                    .entry(genome.to_string())
                    .or_default()
                    .insert(ko.clone());
                community_kos.insert(ko.clone());
                if cfg.write_decoder_input.is_some() {
                    raw_entries.push((genome.to_string(), gene.to_string(), ko));
                }
            }
        }
    } else if let Some(ref comm_path) = cfg.community_annotations {
        let bins_map = match &cfg.bins {
            Some(bp) => Some(
                load_bins_map(bp)
                    .map_err(|e| format!("failed reading --bins '{}': {}", bp.display(), e))?,
            ),
            None => None,
        };
        let reader = open_maybe_gzip(comm_path).map_err(|e| {
            format!(
                "failed reading --community-annotations '{}': {}",
                comm_path.display(),
                e
            )
        })?;
        let br = BufReader::with_capacity(256 * 1024, reader);
        let mut header_parsed = false;
        let mut idx_bin: Option<usize> = None;
        let mut idx_contig: Option<usize> = None;
        let mut idx_gene: Option<usize> = None;
        let mut idx_ko: Option<usize> = None;
        let mut tmp = Vec::new();

        for line_res in br.lines() {
            let line = line_res.map_err(|e| format!("read error: {}", e))?;
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if !header_parsed {
                header_parsed = true;
                let header: Vec<String> = cols
                    .iter()
                    .map(|s| s.trim().to_ascii_lowercase())
                    .collect();
                idx_bin = header.iter().position(|h| {
                    h == "bin_id" || h == "mag_id" || h == "genome_id" || h == "mag" || h == "bin"
                });
                idx_contig = header
                    .iter()
                    .position(|h| h == "contig_id" || h == "contig" || h == "sequence_id");
                idx_gene = header.iter().position(|h| {
                    h == "protein_id"
                        || h == "gene_id"
                        || h == "gene"
                        || h == "gene name"
                        || h == "locus_tag"
                        || h == "query"
                });
                idx_ko = header.iter().position(|h| {
                    h == "ko" || h == "ko_ids" || h == "ko_id" || h == "kegg_ko"
                });
                if idx_ko.is_none() {
                    return Err(format!(
                        "--community-annotations '{}' header is missing a recognized KO column (expected KO, ko_ids, ko_id, or KEGG_ko)",
                        comm_path.display()
                    ));
                }
                if bins_map.is_some() && idx_contig.is_none() {
                    return Err(format!(
                        "--community-annotations '{}' header is missing a contig column required with --bins",
                        comm_path.display()
                    ));
                }
                if bins_map.is_none() && idx_bin.is_none() && !cfg.include_community {
                    return Err(format!(
                        "--community-annotations '{}' header is missing a bin/MAG column (expected bin_id, mag_id, genome_id, mag, or bin)",
                        comm_path.display()
                    ));
                }
                continue;
            }

            let Some(k_i) = idx_ko else { continue };
            let Some(&ko_raw) = cols.get(k_i) else { continue };
            tmp.clear();
            extract_kos(ko_raw, &mut tmp);
            if tmp.is_empty() {
                continue;
            }

            let gene_id = idx_gene
                .and_then(|i| cols.get(i).copied())
                .unwrap_or("gene")
                .trim();
            let bin_id: Option<String> = if let Some(ref bmap) = bins_map {
                idx_contig
                    .and_then(|i| cols.get(i).copied())
                    .map(|c| c.trim())
                    .and_then(|c| bmap.get(c).cloned())
            } else {
                idx_bin
                    .and_then(|i| cols.get(i).copied())
                    .map(|b| b.trim().to_string())
                    .filter(|b| !b.is_empty() && b != "unbinned" && b != "-")
            };

            for ko in tmp.drain(..) {
                community_kos.insert(ko.clone());
                if let Some(ref b) = bin_id {
                    genome_kos.entry(b.clone()).or_default().insert(ko.clone());
                    if cfg.write_decoder_input.is_some() {
                        raw_entries.push((b.clone(), gene_id.to_string(), ko));
                    }
                }
            }
        }
    } else if let Some(ref dir_path) = cfg.per_mag_dir {
        let mut files: Vec<PathBuf> = Vec::new();
        for entry in fs::read_dir(dir_path)
            .map_err(|e| format!("failed reading --per-mag-dir '{}': {}", dir_path.display(), e))?
        {
            let entry = entry.map_err(|e| format!("dir error: {}", e))?;
            let p = entry.path();
            if p.is_file() {
                let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
                if name.ends_with(".tsv") || name.ends_with(".tsv.gz") {
                    files.push(p);
                }
            }
        }
        files.sort();
        let mut tmp = Vec::new();
        for p in files {
            let fname = p.file_name().and_then(|n| n.to_str()).unwrap_or("mag");
            let mag_id = fname
                .strip_suffix(".tsv.gz")
                .or_else(|| fname.strip_suffix(".tsv"))
                .unwrap_or(fname)
                .to_string();
            let reader = open_maybe_gzip(&p)
                .map_err(|e| format!("failed reading '{}': {}", p.display(), e))?;
            let br = BufReader::new(reader);
            let mut idx_ko: Option<usize> = None;
            let mut idx_gene: Option<usize> = None;
            let mut is_kofam_detail_tsv = false;
            let mut header_checked = false;
            let mut had_non_empty = false;
            let mut mag_ko_count = 0usize;
            for line_res in br.lines() {
                let line = line_res.map_err(|e| format!("read error: {}", e))?;
                let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
                if trimmed.is_empty() || trimmed.starts_with("##") {
                    continue;
                }
                had_non_empty = true;
                if !header_checked {
                    header_checked = true;
                    let hdr_line = trimmed.strip_prefix('#').unwrap_or(trimmed);
                    let hdr_cols: Vec<String> = hdr_line
                        .split('\t')
                        .map(|s| s.trim().to_ascii_lowercase())
                        .collect();
                    if trimmed.starts_with('#') && hdr_cols.len() == 1 {
                        let lower = trimmed.to_ascii_lowercase();
                        if lower.contains("gene name")
                            && lower.contains("thrshld")
                            && lower.contains("score")
                            && lower.contains("e-value")
                        {
                            return Err(format!(
                                "unsupported space-aligned KofamScan 'detail' format in '{}'; use 'detail-tsv' or 'mapper' format",
                                p.display()
                            ));
                        }
                    }
                    is_kofam_detail_tsv = trimmed.starts_with('#')
                        && hdr_cols.len() >= 5
                        && hdr_cols.iter().any(|h| h == "ko")
                        && hdr_cols.iter().any(|h| h == "thrshld")
                        && hdr_cols.iter().any(|h| h == "score")
                        && hdr_cols.iter().any(|h| h == "e-value");
                    idx_ko = hdr_cols
                        .iter()
                        .position(|h| h == "ko" || h == "kegg_ko" || h == "ko_id" || h == "ko_ids");
                    idx_gene = hdr_cols.iter().position(|h| {
                        h == "query"
                            || h == "protein_id"
                            || h == "gene_id"
                            || h == "gene"
                            || h == "gene name"
                            || h == "locus_tag"
                    });
                    if is_kofam_detail_tsv || idx_ko.is_some() || trimmed.starts_with('#') {
                        continue;
                    }
                }
                if trimmed.starts_with('#') {
                    continue;
                }
                let cols: Vec<&str> = trimmed.split('\t').collect();
                tmp.clear();
                let gene_id = if is_kofam_detail_tsv {
                    if cols.len() < 3 || cols[0].trim() != "*" {
                        continue;
                    }
                    extract_kos(cols[2], &mut tmp);
                    let g = cols[1].trim();
                    if g.is_empty() {
                        "gene"
                    } else {
                        g
                    }
                } else if let Some(ki) = idx_ko {
                    let Some(&ko_raw) = cols.get(ki) else { continue };
                    extract_kos(ko_raw, &mut tmp);
                    let g = idx_gene
                        .and_then(|i| cols.get(i).copied())
                        .unwrap_or("gene")
                        .trim();
                    if g.is_empty() {
                        "gene"
                    } else {
                        g
                    }
                } else if cols.len() == 1 {
                    extract_kos(cols[0], &mut tmp);
                    "gene"
                } else {
                    let c0 = cols[0].trim();
                    if cols.len() >= 6 && (c0 == "*" || c0.is_empty()) {
                        if c0 != "*" {
                            continue;
                        }
                        extract_kos(cols[2], &mut tmp);
                        let g = cols[1].trim();
                        if g.is_empty() {
                            "gene"
                        } else {
                            g
                        }
                    } else {
                        // Headerless multi-column TSV (`gene\tKO[\tKO2...]`): column 0 is the gene ID.
                        for c in &cols[1..] {
                            extract_kos(c, &mut tmp);
                        }
                        if c0.is_empty() {
                            "gene"
                        } else {
                            c0
                        }
                    }
                };
                for ko in tmp.drain(..) {
                    genome_kos.entry(mag_id.clone()).or_default().insert(ko.clone());
                    community_kos.insert(ko.clone());
                    mag_ko_count += 1;
                    if cfg.write_decoder_input.is_some() {
                        raw_entries.push((mag_id.clone(), gene_id.to_string(), ko));
                    }
                }
            }
            if had_non_empty && mag_ko_count == 0 {
                eprintln!(
                    "[WARN] No valid KO identifiers found in per-MAG file '{}'",
                    p.display()
                );
            }
        }
    } else if cfg.kofam.is_some() || cfg.emapper.is_some() {
        let mut gene_kos: HashMap<String, Vec<String>> = HashMap::new();
        if let Some(ref kp) = cfg.kofam {
            let km = load_kofam_gene_kos(kp)
                .map_err(|e| format!("failed reading --kofam '{}': {}", kp.display(), e))?;
            for (g, kos) in km {
                gene_kos.entry(g).or_default().extend(kos);
            }
        }
        if let Some(ref ep) = cfg.emapper {
            let em = load_emapper_gene_kos(ep)
                .map_err(|e| format!("failed reading --emapper '{}': {}", ep.display(), e))?;
            for (g, kos) in em {
                gene_kos.entry(g).or_default().extend(kos);
            }
        }

        let mut gene_to_contig: HashMap<String, String> = HashMap::new();
        if let Some(ref gp) = cfg.gff {
            gene_to_contig.extend(
                load_gff_gene_to_contig(gp)
                    .map_err(|e| format!("failed reading --gff '{}': {}", gp.display(), e))?,
            );
        }
        if let Some(ref bp) = cfg.bakta_tsv {
            gene_to_contig.extend(
                load_bakta_gene_to_contig(bp)
                    .map_err(|e| format!("failed reading --bakta-tsv '{}': {}", bp.display(), e))?,
            );
        }

        let bins_map = match &cfg.bins {
            Some(bp) => Some(
                load_bins_map(bp)
                    .map_err(|e| format!("failed reading --bins '{}': {}", bp.display(), e))?,
            ),
            None => None,
        };

        // Ensure every bin declared in --bins appears even if it has few/no KOs.
        if let Some(ref bmap) = bins_map {
            let mut all_bins = BTreeSet::new();
            for b in bmap.values() {
                all_bins.insert(b.clone());
            }
            for b in all_bins {
                genome_kos.entry(b).or_default();
            }
        }

        for (gene, kos) in gene_kos {
            let contig = gene_to_contig
                .get(&gene)
                .map(|s| s.as_str())
                .unwrap_or_else(|| infer_contig_from_gene(&gene));
            let bin_opt = match &bins_map {
                Some(bmap) => bmap.get(contig).cloned(),
                None => Some("COMMUNITY".to_string()),
            };
            for ko in kos {
                community_kos.insert(ko.clone());
                if let Some(ref b) = bin_opt {
                    genome_kos.entry(b.clone()).or_default().insert(ko.clone());
                    if cfg.write_decoder_input.is_some() {
                        raw_entries.push((b.clone(), gene.clone(), ko));
                    }
                }
            }
        }
    } else {
        return Err(
            "kegg-decoder requires --input, --kofam/--emapper, --community-annotations, or --per-mag-dir"
                .to_string(),
        );
    }

    if cfg.include_community && !community_kos.is_empty() {
        genome_kos.insert("COMMUNITY".to_string(), community_kos);
    }

    Ok((genome_kos, raw_entries))
}

/// Evaluates all `DECODER_PATHWAYS` across all genomes in parallel with deterministic order.
pub fn evaluate_genomes(
    genome_kos: &BTreeMap<String, HashSet<String>>,
    threads: usize,
) -> Vec<GenomeProfile> {
    let compiled: Vec<KeggExpr> = DECODER_PATHWAYS
        .iter()
        .map(|p| KeggExpr::parse(p.definition))
        .collect();

    let genomes: Vec<(&String, &HashSet<String>)> = genome_kos.iter().collect();
    let n_genomes = genomes.len();
    if n_genomes == 0 {
        return Vec::new();
    }

    let n_threads = threads.max(1).min(n_genomes);
    let next_idx = AtomicUsize::new(0);

    let per_thread: Vec<Vec<(usize, GenomeProfile)>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            let genomes_ref = &genomes;
            let comp_ref = &compiled;
            handles.push(scope.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_genomes {
                        break;
                    }
                    let (name, kos) = genomes_ref[idx];
                    let mut scores = Vec::with_capacity(comp_ref.len());
                    let mut step_info = Vec::with_capacity(comp_ref.len());
                    for expr in comp_ref {
                        scores.push(expr.evaluate(kos));
                        step_info.push(expr.step_counts(kos));
                    }
                    local.push((
                        idx,
                        GenomeProfile {
                            genome: name.clone(),
                            unique_kos: kos.len(),
                            scores,
                            step_info,
                        },
                    ));
                }
                local
            }));
        }
        let mut out = Vec::with_capacity(n_threads);
        for h in handles {
            out.push(h.join().expect("kegg-decoder worker thread panicked"));
        }
        out
    });

    let mut flat: Vec<(usize, GenomeProfile)> = per_thread.into_iter().flatten().collect();
    flat.sort_by_key(|(idx, _)| *idx);
    flat.into_iter().map(|(_, p)| p).collect()
}

/// Writes the KEGG-Decoder completeness matrix TSV.
pub fn write_decoder_matrix<W: Write>(
    writer: &mut W,
    profiles: &[GenomeProfile],
    layout: MatrixLayout,
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(256 * 1024, writer);
    match layout {
        MatrixLayout::GenomeRows => {
            write!(w, "Function")?;
            for p in DECODER_PATHWAYS {
                write!(w, "\t{}", p.id)?;
            }
            writeln!(w)?;
            for gp in profiles {
                write!(w, "{}", gp.genome)?;
                for &sc in &gp.scores {
                    write!(w, "\t{:.4}", sc)?;
                }
                writeln!(w)?;
            }
        }
        MatrixLayout::PathwayRows => {
            write!(w, "Function")?;
            for gp in profiles {
                write!(w, "\t{}", gp.genome)?;
            }
            writeln!(w)?;
            for (pi, p) in DECODER_PATHWAYS.iter().enumerate() {
                write!(w, "{}", p.id)?;
                for gp in profiles {
                    write!(w, "\t{:.4}", gp.scores[pi])?;
                }
                writeln!(w)?;
            }
        }
    }
    w.flush()
}

/// Non-recursive iterative UPGMA leaf ordering for clustering genomes by metabolic similarity.
fn cluster_genome_order(profiles: &[GenomeProfile]) -> Vec<usize> {
    let n = profiles.len();
    if n <= 2 {
        return (0..n).collect();
    }
    if n > 256 {
        // For very large genome counts, order by total metabolic richness descending.
        let mut idx: Vec<usize> = (0..n).collect();
        idx.sort_by(|&a, &b| {
            let sa: f64 = profiles[a].scores.iter().sum();
            let sb: f64 = profiles[b].scores.iter().sum();
            sb.total_cmp(&sa).then_with(|| profiles[a].genome.cmp(&profiles[b].genome))
        });
        return idx;
    }

    // Compute pairwise squared Euclidean distance matrix.
    let mut dist = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let mut d2 = 0.0;
            for k in 0..profiles[i].scores.len() {
                let diff = profiles[i].scores[k] - profiles[j].scores[k];
                d2 += diff * diff;
            }
            let d = d2.sqrt();
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }

    let mut clusters: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    while clusters.len() > 1 {
        let m = clusters.len();
        let mut best_i = 0usize;
        let mut best_j = 1usize;
        let mut best_d = f64::INFINITY;
        for i in 0..m {
            for j in (i + 1)..m {
                let mut sum = 0.0;
                let mut cnt = 0usize;
                for &a in &clusters[i] {
                    for &b in &clusters[j] {
                        sum += dist[a][b];
                        cnt += 1;
                    }
                }
                let avg = sum / (cnt.max(1) as f64);
                if avg < best_d {
                    best_d = avg;
                    best_i = i;
                    best_j = j;
                }
            }
        }
        let right = clusters.remove(best_j);
        clusters[best_i].extend(right);
    }
    clusters.pop().unwrap_or_else(|| (0..n).collect())
}

/// Maps a completeness value in `0.0..=1.0` to a smooth YlGnBu / Viridis-inspired RGB hex color.
fn completeness_color(v: f64) -> String {
    let x = v.clamp(0.0, 1.0);
    if x <= 0.0001 {
        return "#f8fafc".to_string();
    }
    // 5-stop perceptually clear gradient: pale cyan -> mint -> teal -> ocean blue -> deep indigo.
    const STOPS: [(f64, [f64; 3]); 5] = [
        (0.00, [241.0, 245.0, 249.0]),
        (0.25, [153.0, 246.0, 228.0]),
        (0.50, [45.0, 212.0, 191.0]),
        (0.75, [2.0, 132.0, 199.0]),
        (1.00, [30.0, 27.0, 75.0]),
    ];
    for w in STOPS.windows(2) {
        let (t0, c0) = w[0];
        let (t1, c1) = w[1];
        if x <= t1 {
            let f = ((x - t0) / (t1 - t0)).clamp(0.0, 1.0);
            let r = (c0[0] + f * (c1[0] - c0[0])).round() as u8;
            let g = (c0[1] + f * (c1[1] - c0[1])).round() as u8;
            let b = (c0[2] + f * (c1[2] - c0[2])).round() as u8;
            return format!("#{:02x}{:02x}{:02x}", r, g, b);
        }
    }
    "#1e1b4b".to_string()
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
    out
}

/// Generates a crisp, zero-dependency standalone inline SVG heatmap grouped by pathway category.
pub fn write_decoder_svg(
    path: &Path,
    profiles: &[GenomeProfile],
    only_active: bool,
) -> io::Result<()> {
    let pathway_indices: Vec<usize> = if only_active {
        let active: Vec<usize> = (0..DECODER_PATHWAYS.len())
            .filter(|&pi| profiles.iter().any(|gp| gp.scores[pi] > 0.0))
            .collect();
        if active.is_empty() {
            (0..DECODER_PATHWAYS.len()).collect()
        } else {
            active
        }
    } else {
        (0..DECODER_PATHWAYS.len()).collect()
    };

    let genome_order = cluster_genome_order(profiles);
    let n_paths = pathway_indices.len();
    let n_genomes = genome_order.len();

    let cell_w = 18usize;
    let cell_h = 22usize;
    let left_margin = 190usize;
    let top_margin = 168usize;
    let right_margin = 40usize;
    let bottom_margin = 76usize;
    let cat_band_h = 10usize;

    let grid_w = n_paths * cell_w;
    let grid_h = n_genomes * cell_h;
    let total_w = (left_margin + grid_w + right_margin).max(760);
    let total_h = top_margin + grid_h + bottom_margin;

    let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
    writeln!(w, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")?;
    writeln!(
        w,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" width=\"{}\" height=\"{}\">",
        total_w, total_h, total_w, total_h
    )?;
    writeln!(
        w,
        "  <style>\n    .title {{ font: 700 15px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; fill: #0f172a; }}\n    .sub {{ font: 400 11px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; fill: #475569; }}\n    .rowlbl {{ font: 600 11px monospace; fill: #1e293b; }}\n    .collbl {{ font: 400 9.5px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; fill: #334155; }}\n    .catlbl {{ font: 700 8.5px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; fill: #ffffff; }}\n    .cell {{ stroke: #e2e8f0; stroke-width: 0.6; }}\n    .cell:hover {{ stroke: #0f172a; stroke-width: 1.5; }}\n  </style>"
    )?;
    writeln!(
        w,
        "  <rect x=\"0\" y=\"0\" width=\"{}\" height=\"{}\" fill=\"#ffffff\"/>",
        total_w, total_h
    )?;
    writeln!(
        w,
        "  <text x=\"20\" y=\"28\" class=\"title\">KEGG-Decoder Biogeochemical &amp; Metabolic Pathway Completeness</text>"
    )?;
    writeln!(
        w,
        "  <text x=\"20\" y=\"45\" class=\"sub\">{} genomes x {} pathways (kofam-emapper-rs, clustered by UPGMA Euclidean similarity)</text>",
        n_genomes, n_paths
    )?;

    // Category bands above columns.
    let mut cat_start = 0usize;
    while cat_start < n_paths {
        let cat = DECODER_PATHWAYS[pathway_indices[cat_start]].category;
        let mut cat_end = cat_start + 1;
        while cat_end < n_paths && DECODER_PATHWAYS[pathway_indices[cat_end]].category == cat {
            cat_end += 1;
        }
        let x = left_margin + cat_start * cell_w;
        let bw = (cat_end - cat_start) * cell_w;
        let y = top_margin - cat_band_h - 4;
        let col = category_color(cat);
        writeln!(
            w,
            "  <g><rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" rx=\"2\" fill=\"{}\"><title>{}</title></rect></g>",
            x,
            y,
            bw.saturating_sub(1),
            cat_band_h,
            col,
            xml_escape(cat)
        )?;
        cat_start = cat_end;
    }

    // Rotated column labels.
    for (ci, &pi) in pathway_indices.iter().enumerate() {
        let pw: &DecoderPathway = &DECODER_PATHWAYS[pi];
        let lx = left_margin + ci * cell_w + cell_w / 2 + 3;
        let ly = top_margin - cat_band_h - 9;
        writeln!(
            w,
            "  <text x=\"{}\" y=\"{}\" transform=\"rotate(-55 {} {})\" class=\"collbl\">{}</text>",
            lx,
            ly,
            lx,
            ly,
            xml_escape(pw.name)
        )?;
    }

    // Genome rows and heatmap cells with tooltips.
    for (ri, &gi) in genome_order.iter().enumerate() {
        let gp = &profiles[gi];
        let y = top_margin + ri * cell_h;
        writeln!(
            w,
            "  <text x=\"{}\" y=\"{}\" text-anchor=\"end\" class=\"rowlbl\">{}</text>",
            left_margin - 10,
            y + cell_h / 2 + 4,
            xml_escape(&gp.genome)
        )?;
        for (ci, &pi) in pathway_indices.iter().enumerate() {
            let pw = &DECODER_PATHWAYS[pi];
            let sc = gp.scores[pi];
            let (present_f, total_steps) = gp.step_info[pi];
            let x = left_margin + ci * cell_w;
            let fill = completeness_color(sc);
            writeln!(
                w,
                "  <rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"{}\" class=\"cell\"><title>{} | {} ({}): {:.1}% ({:.1}/{})</title></rect>",
                x,
                y,
                cell_w,
                cell_h,
                fill,
                xml_escape(&gp.genome),
                xml_escape(pw.name),
                xml_escape(pw.category),
                sc * 100.0,
                present_f,
                total_steps
            )?;
        }
    }

    // Colorbar legend at bottom.
    let leg_y = top_margin + grid_h + 26;
    writeln!(w, "  <defs><linearGradient id=\"kd_grad\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"0%\">")?;
    writeln!(w, "    <stop offset=\"0%\" stop-color=\"#f1f5f9\"/>")?;
    writeln!(w, "    <stop offset=\"25%\" stop-color=\"#99f6e4\"/>")?;
    writeln!(w, "    <stop offset=\"50%\" stop-color=\"#2dd4bf\"/>")?;
    writeln!(w, "    <stop offset=\"75%\" stop-color=\"#0284c7\"/>")?;
    writeln!(w, "    <stop offset=\"100%\" stop-color=\"#1e1b4b\"/>")?;
    writeln!(w, "  </linearGradient></defs>")?;
    writeln!(
        w,
        "  <text x=\"20\" y=\"{}\" class=\"sub\">Completeness:</text>",
        leg_y + 11
    )?;
    writeln!(
        w,
        "  <rect x=\"110\" y=\"{}\" width=\"180\" height=\"12\" rx=\"2\" fill=\"url(#kd_grad)\" stroke=\"#cbd5e1\"/>",
        leg_y
    )?;
    writeln!(
        w,
        "  <text x=\"110\" y=\"{}\" class=\"collbl\">0.0</text>",
        leg_y + 25
    )?;
    writeln!(
        w,
        "  <text x=\"195\" y=\"{}\" text-anchor=\"middle\" class=\"collbl\">0.5</text>",
        leg_y + 25
    )?;
    writeln!(
        w,
        "  <text x=\"290\" y=\"{}\" text-anchor=\"end\" class=\"collbl\">1.0</text>",
        leg_y + 25
    )?;

    // Compact category color legend alongside colorbar.
    let mut seen_cats: Vec<&str> = Vec::new();
    for &pi in &pathway_indices {
        let c = DECODER_PATHWAYS[pi].category;
        if !seen_cats.contains(&c) {
            seen_cats.push(c);
        }
    }
    let mut cx = 320usize;
    let mut cy = leg_y;
    for cat in seen_cats {
        if cx + 130 > total_w {
            cx = 320;
            cy += 16;
        }
        writeln!(
            w,
            "  <rect x=\"{}\" y=\"{}\" width=\"10\" height=\"10\" rx=\"2\" fill=\"{}\"/>",
            cx,
            cy,
            category_color(cat)
        )?;
        writeln!(
            w,
            "  <text x=\"{}\" y=\"{}\" class=\"collbl\">{}</text>",
            cx + 14,
            cy + 9,
            xml_escape(cat)
        )?;
        cx += 130;
    }

    writeln!(w, "</svg>")?;
    w.flush()
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            _ => out.push(c),
        }
    }
    out
}

/// Writes structured JSON summary including top active pathways per genome.
pub fn write_decoder_json(
    path: &Path,
    profiles: &[GenomeProfile],
    stats: &DecoderStats,
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"subcommand\": \"kegg-decoder\",")?;
    writeln!(w, "  \"n_genomes\": {},", stats.n_genomes)?;
    writeln!(w, "  \"n_pathways\": {},", stats.n_pathways)?;
    writeln!(w, "  \"total_ko_assignments\": {},", stats.total_ko_assignments)?;
    writeln!(w, "  \"svg_written\": {},", stats.svg_written)?;
    writeln!(w, "  \"elapsed_sec\": {:.6},", stats.elapsed_sec)?;
    writeln!(w, "  \"genomes\": [")?;
    for (gi, gp) in profiles.iter().enumerate() {
        let mut ranked: Vec<(usize, f64)> = gp
            .scores
            .iter()
            .copied()
            .enumerate()
            .filter(|(_, s)| *s > 0.0)
            .collect();
        ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        let n_complete = ranked.iter().filter(|(_, s)| *s >= 0.9999).count();
        let n_active_50 = ranked.iter().filter(|(_, s)| *s >= 0.5).count();

        writeln!(w, "    {{")?;
        writeln!(w, "      \"genome\": \"{}\",", json_escape(&gp.genome))?;
        writeln!(w, "      \"unique_kos\": {},", gp.unique_kos)?;
        writeln!(w, "      \"pathways_complete_100pct\": {},", n_complete)?;
        writeln!(w, "      \"pathways_active_ge50pct\": {},", n_active_50)?;
        writeln!(w, "      \"top_pathways\": [")?;
        let top_k = ranked.len().min(15);
        for (ti, &(pi, sc)) in ranked.iter().take(top_k).enumerate() {
            let pw = &DECODER_PATHWAYS[pi];
            let comma = if ti + 1 < top_k { "," } else { "" };
            writeln!(
                w,
                "        {{\"id\": \"{}\", \"name\": \"{}\", \"category\": \"{}\", \"completeness\": {:.4}}}{}",
                json_escape(pw.id),
                json_escape(pw.name),
                json_escape(pw.category),
                sc,
                comma
            )?;
        }
        writeln!(w, "      ]")?;
        let gcomma = if gi + 1 < profiles.len() { "," } else { "" };
        writeln!(w, "    }}{}", gcomma)?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}

/// Executes the `kegg-decoder` subcommand end-to-end.
pub fn execute_kegg_decoder(cfg: &DecoderConfig) -> Result<DecoderStats, String> {
    let t0 = Instant::now();
    let (genome_kos, raw_entries) = collect_genome_kos(cfg)?;

    if let Some(ref dec_in_path) = cfg.write_decoder_input {
        let mut sanitized_origins: BTreeMap<String, String> = BTreeMap::new();
        for genome in genome_kos.keys() {
            let safe_genome = genome.replace('_', "-");
            if let Some(prev) = sanitized_origins.insert(safe_genome.clone(), genome.clone()) {
                if prev != *genome {
                    return Err(format!(
                        "cannot write --write-decoder-input '{}': distinct genome IDs '{}' and '{}' collide as '{}' after '_' -> '-' sanitization",
                        dec_in_path.display(),
                        prev,
                        genome,
                        safe_genome
                    ));
                }
            }
        }
        for (genome, _, _) in &raw_entries {
            let safe_genome = genome.replace('_', "-");
            if let Some(prev) = sanitized_origins.get(&safe_genome) {
                if prev != genome {
                    return Err(format!(
                        "cannot write --write-decoder-input '{}': distinct genome IDs '{}' and '{}' collide as '{}' after '_' -> '-' sanitization",
                        dec_in_path.display(),
                        prev,
                        genome,
                        safe_genome
                    ));
                }
            }
        }
        let mut w = BufWriter::new(
            File::create(dec_in_path)
                .map_err(|e| format!("failed creating '{}': {}", dec_in_path.display(), e))?,
        );
        for (genome, gene, ko) in &raw_entries {
            let safe_genome = genome.replace('_', "-");
            writeln!(w, "{}_{}\t{}", safe_genome, gene, ko)
                .map_err(|e| format!("write error: {}", e))?;
        }
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }

    let total_ko_assignments: usize = genome_kos.values().map(|s| s.len()).sum();
    let profiles = evaluate_genomes(&genome_kos, cfg.threads);

    match &cfg.output {
        Some(path) if path.as_os_str() != "-" => {
            let mut f = File::create(path)
                .map_err(|e| format!("failed creating '{}': {}", path.display(), e))?;
            write_decoder_matrix(&mut f, &profiles, cfg.layout)
                .map_err(|e| format!("failed writing matrix: {}", e))?;
        }
        _ => {
            let stdout = io::stdout();
            let mut lock = stdout.lock();
            write_decoder_matrix(&mut lock, &profiles, cfg.layout)
                .map_err(|e| format!("failed writing stdout: {}", e))?;
        }
    }

    let mut svg_written = false;
    if let Some(ref svg_path) = cfg.svg_out {
        write_decoder_svg(svg_path, &profiles, cfg.svg_only_active)
            .map_err(|e| format!("failed writing SVG '{}': {}", svg_path.display(), e))?;
        svg_written = true;
    }

    let stats = DecoderStats {
        n_genomes: profiles.len(),
        n_pathways: DECODER_PATHWAYS.len(),
        total_ko_assignments,
        svg_written,
        elapsed_sec: t0.elapsed().as_secs_f64(),
    };

    if let Some(ref jp) = cfg.json_out {
        write_decoder_json(jp, &profiles, &stats)
            .map_err(|e| format!("failed writing JSON '{}': {}", jp.display(), e))?;
    }
    Ok(stats)
}
