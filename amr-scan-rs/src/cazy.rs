//! dbCAN-compatible CAZyme annotation scanner (`GH`, `GT`, `PL`, `CE`, `AA`, `CBM`),
//! emitting exact 6-column `overview.txt` (`Gene ID\tEC#\tHMMER\tdbCAN_sub\tDIAMOND\t#ofTools`)
//! and optional per-MAG CAZyme substrate profile rollups.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::align::{banded_gotoh_align, ProteinIndex, SearchWorkspace};
use crate::blosum::encode_aa;
use crate::io::{
    infer_contig_id, load_bakta_tsv, load_bins_tsv, load_gff3, load_hmmer_domtblout,
    load_substrate_map, read_fasta, validate_io_paths, FastaRecord, GeneMeta,
};
use crate::zlib::open_maybe_gz;

/// Exact dbCAN `overview.txt` 6-column header.
pub const DBCAN_OVERVIEW_HEADER: &str = "Gene ID\tEC#\tHMMER\tdbCAN_sub\tDIAMOND\t#ofTools";

/// Canonical CAZyme major classes.
pub const CAZY_CLASSES: [&str; 6] = ["GH", "GT", "PL", "CE", "AA", "CBM"];

/// Configuration for the `cazy` subcommand.
#[derive(Clone, Debug)]
pub struct CazyConfig {
    pub protein_fasta: Option<PathBuf>,
    pub gff3: Option<PathBuf>,
    pub bakta_tsv: Option<PathBuf>,
    pub cazy_db: Option<PathBuf>,
    pub hmmer_domtblout: Option<PathBuf>,
    pub dbcan_sub_domtblout: Option<PathBuf>,
    pub diamond_tsv: Option<PathBuf>,
    pub substrate_map: Option<PathBuf>,
    pub bins_tsv: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub mag_summary: Option<PathBuf>,
    pub ident_min: f64,
    pub coverage_min: f64,
    pub max_evalue: f64,
    pub diamond_evalue: f64,
    pub min_tools: usize,
    pub threads: usize,
}

impl Default for CazyConfig {
    fn default() -> Self {
        Self {
            protein_fasta: None,
            gff3: None,
            bakta_tsv: None,
            cazy_db: None,
            hmmer_domtblout: None,
            dbcan_sub_domtblout: None,
            diamond_tsv: None,
            substrate_map: None,
            bins_tsv: None,
            output: None,
            mag_summary: None,
            ident_min: 0.35,
            coverage_min: 0.35,
            max_evalue: 1e-15,
            diamond_evalue: 1e-102,
            min_tools: 1,
            threads: 2,
        }
    }
}

/// One row of dbCAN `overview.txt`.
#[derive(Clone, Debug)]
pub struct CazyOverviewRow {
    pub gene_id: String,
    pub contig_id: String,
    pub ec: String,
    pub hmmer: String,
    pub dbcan_sub: String,
    pub diamond: String,
    pub n_tools: usize,
    pub families: Vec<String>,
}

impl CazyOverviewRow {
    pub fn to_tsv_line(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            self.gene_id, self.ec, self.hmmer, self.dbcan_sub, self.diamond, self.n_tools
        )
    }
}

/// Per-MAG CAZyme & substrate rollup.
#[derive(Clone, Debug, Default)]
pub struct MagCazyProfile {
    pub total_cazymes: usize,
    pub high_conf_ge2: usize,
    pub class_counts: BTreeMap<String, usize>,
    pub family_counts: BTreeMap<String, usize>,
    pub substrate_counts: BTreeMap<String, usize>,
}

/// Summary statistics returned by `run_cazy`.
#[derive(Clone, Debug, Default)]
pub struct CazySummary {
    pub n_queries: usize,
    pub n_cazyme_genes: usize,
    pub n_high_conf_ge2: usize,
    pub by_class: BTreeMap<String, usize>,
    pub by_family: BTreeMap<String, usize>,
    pub by_substrate: BTreeMap<String, usize>,
    pub by_mag: BTreeMap<String, MagCazyProfile>,
}

/// Extracts all valid CAZy family tokens (`GH`, `GT`, `PL`, `CE`, `AA`, `CBM` + digits + optional `_sub`)
/// from a string such as a CAZy FASTA header, HMMER target name, or annotation text.
pub fn extract_cazy_families(text: &str) -> Vec<String> {
    let bytes = text.as_bytes();
    let len = bytes.len();
    let mut found: BTreeSet<String> = BTreeSet::new();
    let mut i = 0usize;

    while i < len {
        // Must start on a non-alphanumeric boundary (except `_` when preceded by non-letter).
        if i > 0 && bytes[i - 1].is_ascii_alphanumeric() {
            i += 1;
            continue;
        }

        let prefix_len = if i + 3 < len && &bytes[i..i + 3] == b"CBM" {
            3
        } else if i + 2 < len
            && matches!(
                &bytes[i..i + 2],
                b"GH" | b"GT" | b"PL" | b"CE" | b"AA"
            )
        {
            2
        } else {
            0
        };

        if prefix_len > 0 {
            let mut j = i + prefix_len;
            let num_start = j;
            while j < len && bytes[j].is_ascii_digit() {
                j += 1;
            }
            if j > num_start && j - num_start <= 4 {
                // Optional subfamily suffix `_<digits>` (e.g. `GH13_20`).
                let mut end = j;
                if j + 1 < len && bytes[j] == b'_' && bytes[j + 1].is_ascii_digit() {
                    let mut k = j + 1;
                    while k < len && bytes[k].is_ascii_digit() {
                        k += 1;
                    }
                    if k - (j + 1) <= 3 && (k == len || !bytes[k].is_ascii_alphanumeric()) {
                        end = k;
                    }
                }
                if end == len || !bytes[end].is_ascii_alphabetic() {
                    let token = std::str::from_utf8(&bytes[i..end]).unwrap_or("");
                    if !token.is_empty() {
                        found.insert(token.to_string());
                    }
                    i = end;
                    continue;
                }
            }
        }
        i += 1;
    }

    found.into_iter().collect()
}

/// Returns the major CAZy class (`GH`, `GT`, `PL`, `CE`, `AA`, `CBM`) of a family token.
pub fn cazy_major_class(family: &str) -> Option<&'static str> {
    let base = family.split('(').next().unwrap_or(family);
    if base.starts_with("CBM") {
        Some("CBM")
    } else if base.starts_with("GH") {
        Some("GH")
    } else if base.starts_with("GT") {
        Some("GT")
    } else if base.starts_with("PL") {
        Some("PL")
    } else if base.starts_with("CE") {
        Some("CE")
    } else if base.starts_with("AA") {
        Some("AA")
    } else {
        None
    }
}

/// Strips domain coordinates `(from-to)` and subfamily suffix (`_20`) to yield base family (e.g. `GH13`).
pub fn cazy_base_family(token: &str) -> String {
    let no_coord = token.split('(').next().unwrap_or(token).trim();
    no_coord.split('_').next().unwrap_or(no_coord).to_string()
}

/// Runs the dbCAN-compatible CAZyme annotation pipeline.
pub fn run_cazy(cfg: &CazyConfig) -> io::Result<(Vec<CazyOverviewRow>, CazySummary)> {
    if !cfg.ident_min.is_finite()
        || !cfg.coverage_min.is_finite()
        || !(0.0..=1.0).contains(&cfg.ident_min)
        || !(0.0..=1.0).contains(&cfg.coverage_min)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "CAZy identity/coverage thresholds must be finite values in [0.0, 1.0]",
        ));
    }
    if !cfg.max_evalue.is_finite()
        || cfg.max_evalue < 0.0
        || !cfg.diamond_evalue.is_finite()
        || cfg.diamond_evalue < 0.0
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "CAZy E-value thresholds must be finite and >= 0.0",
        ));
    }
    let mut inputs: Vec<&Path> = Vec::new();
    for opt in [
        &cfg.protein_fasta,
        &cfg.gff3,
        &cfg.bakta_tsv,
        &cfg.cazy_db,
        &cfg.hmmer_domtblout,
        &cfg.dbcan_sub_domtblout,
        &cfg.diamond_tsv,
        &cfg.substrate_map,
        &cfg.bins_tsv,
    ] {
        if let Some(p) = opt.as_deref() {
            inputs.push(p);
        }
    }
    let mut outputs: Vec<&Path> = Vec::new();
    if let Some(p) = cfg.output.as_deref() {
        if p.as_os_str() != "-" {
            outputs.push(p);
        }
    }
    if let Some(p) = cfg.mag_summary.as_deref() {
        outputs.push(p);
    }
    validate_io_paths(&inputs, &outputs)?;

    let mut meta_map: HashMap<String, GeneMeta> = HashMap::new();
    if let Some(ref gff_path) = cfg.gff3 {
        load_gff3(gff_path, &mut meta_map)?;
    }
    if let Some(ref tsv_path) = cfg.bakta_tsv {
        load_bakta_tsv(tsv_path, &mut meta_map)?;
    }
    let bins_map: HashMap<String, String> = match cfg.bins_tsv {
        Some(ref p) => load_bins_tsv(p)?,
        None => HashMap::new(),
    };
    let ext_substrate_map: HashMap<String, Vec<String>> = match cfg.substrate_map {
        Some(ref p) => load_substrate_map(p)?,
        None => HashMap::new(),
    };

    let queries: Vec<FastaRecord> = match cfg.protein_fasta {
        Some(ref p) => read_fasta(p, true)?,
        None => Vec::new(),
    };

    // Track 1: HMMER (external domtblout only).
    let mut hmmer_by_gene: HashMap<String, BTreeSet<String>> = HashMap::new();
    if let Some(ref p) = cfg.hmmer_domtblout {
        for hit in load_hmmer_domtblout(p, cfg.max_evalue, cfg.coverage_min)? {
            for fam in extract_cazy_families(&hit.target_name) {
                hmmer_by_gene
                    .entry(hit.query_id.clone())
                    .or_default()
                    .insert(format!("{}({}-{})", fam, hit.ali_from, hit.ali_to));
            }
        }
    }

    // Track 2: dbCAN_sub (external domtblout, or single combined annotation-derived fallback).
    let mut sub_by_gene: HashMap<String, BTreeSet<String>> = HashMap::new();
    let mut ec_by_gene: HashMap<String, BTreeSet<String>> = HashMap::new();
    let has_external_sub = cfg.dbcan_sub_domtblout.is_some();
    if let Some(ref p) = cfg.dbcan_sub_domtblout {
        for hit in load_hmmer_domtblout(p, cfg.max_evalue, cfg.coverage_min)? {
            for fam in extract_cazy_families(&hit.target_name) {
                sub_by_gene
                    .entry(hit.query_id.clone())
                    .or_default()
                    .insert(fam);
            }
        }
    }

    // Track 3: DIAMOND (sequence alignment against --cazy-db and/or precomputed --diamond TSV).
    let mut diamond_by_gene: HashMap<String, BTreeSet<String>> = HashMap::new();
    if let Some(ref p) = cfg.diamond_tsv {
        load_diamond_cazy(p, cfg.diamond_evalue, cfg.ident_min * 100.0, &mut diamond_by_gene)?;
    }
    if let Some(ref db_path) = cfg.cazy_db {
        if !queries.is_empty() {
            let aligned = align_cazy_db(&queries, db_path, cfg)?;
            for (gid, fams) in aligned {
                diamond_by_gene.entry(gid).or_default().extend(fams);
            }
        }
    }

    // Annotation-derived evidence (Pfam, EC, and product text from Bakta/GFF3/FASTA headers)
    // is merged into a single evidence track (dbCAN_sub fallback when --dbcan-sub is absent)
    // so one annotation record never counts as two independent tools.
    let pfam_table = builtin_pfam_to_cazy();
    let mut all_gene_ids: BTreeSet<String> = BTreeSet::new();
    let mut gene_desc_map: HashMap<String, String> = HashMap::new();

    for q in &queries {
        all_gene_ids.insert(q.id.clone());
        if !q.desc.is_empty() {
            gene_desc_map.insert(q.id.clone(), q.desc.clone());
        }
    }
    for gid in meta_map.keys() {
        all_gene_ids.insert(gid.clone());
    }
    for gid in hmmer_by_gene.keys() {
        all_gene_ids.insert(gid.clone());
    }
    for gid in sub_by_gene.keys() {
        all_gene_ids.insert(gid.clone());
    }
    for gid in diamond_by_gene.keys() {
        all_gene_ids.insert(gid.clone());
    }

    for gid in &all_gene_ids {
        let meta = meta_map.get(gid);
        if let Some(m) = meta {
            for pf in &m.pfams {
                if let Some(&(fam, ec)) = pfam_table.get(pf.as_str()) {
                    if !has_external_sub {
                        sub_by_gene
                            .entry(gid.clone())
                            .or_default()
                            .insert(fam.to_string());
                    }
                    if !ec.is_empty() {
                        ec_by_gene
                            .entry(gid.clone())
                            .or_default()
                            .insert(ec.to_string());
                    }
                }
            }
            for ec in &m.ecs {
                ec_by_gene.entry(gid.clone()).or_default().insert(ec.clone());
                if !has_external_sub {
                    if let Some(fam) = ec_to_cazy_family(ec) {
                        sub_by_gene
                            .entry(gid.clone())
                            .or_default()
                            .insert(fam.to_string());
                    }
                }
            }
        }

        let prod_text = meta
            .map(|m| m.product.as_str())
            .filter(|s| !s.is_empty())
            .or_else(|| gene_desc_map.get(gid).map(|s| s.as_str()))
            .unwrap_or("");

        if !prod_text.is_empty() {
            let (prod_fams, prod_ecs) = classify_product_cazy(prod_text);
            if !has_external_sub {
                for fam in prod_fams {
                    sub_by_gene.entry(gid.clone()).or_default().insert(fam);
                }
            }
            for ec in prod_ecs {
                ec_by_gene.entry(gid.clone()).or_default().insert(ec);
            }
        }
    }

    // Assemble dbCAN overview.txt rows.
    let mut rows: Vec<CazyOverviewRow> = Vec::new();
    for gid in &all_gene_ids {
        let h_set = hmmer_by_gene.get(gid);
        let s_set = sub_by_gene.get(gid);
        let d_set = diamond_by_gene.get(gid);

        let h_has = h_set.map_or(false, |s| !s.is_empty());
        let s_has = s_set.map_or(false, |s| !s.is_empty());
        let d_has = d_set.map_or(false, |s| !s.is_empty());
        let n_tools = (h_has as usize) + (s_has as usize) + (d_has as usize);

        if n_tools < cfg.min_tools {
            continue;
        }

        let hmmer_str = format_set(h_set);
        let sub_str = format_set(s_set);
        let diam_str = format_set(d_set);

        let mut base_fams: BTreeSet<String> = BTreeSet::new();
        for set in [h_set, s_set, d_set].into_iter().flatten() {
            for tok in set {
                base_fams.insert(cazy_base_family(tok));
            }
        }

        // Fill default EC from family if none recorded yet.
        let mut ecs = ec_by_gene.get(gid).cloned().unwrap_or_default();
        if ecs.is_empty() {
            for f in &base_fams {
                if let Some(ec) = default_ec_for_family(f) {
                    ecs.insert(ec.to_string());
                }
            }
        }
        let ec_str = if ecs.is_empty() {
            "-".to_string()
        } else {
            ecs.into_iter().collect::<Vec<_>>().join("|")
        };

        let contig_id = meta_map
            .get(gid)
            .map(|m| m.contig.clone())
            .filter(|c| !c.is_empty())
            .unwrap_or_else(|| infer_contig_id(gid));

        rows.push(CazyOverviewRow {
            gene_id: gid.clone(),
            contig_id,
            ec: ec_str,
            hmmer: hmmer_str,
            dbcan_sub: sub_str,
            diamond: diam_str,
            n_tools,
            families: base_fams.into_iter().collect(),
        });
    }

    // Write overview.txt.
    write_overview_tsv(&rows, cfg.output.as_deref())?;

    // Build summary and per-MAG substrate rollup.
    let mut summary = CazySummary {
        n_queries: if !queries.is_empty() {
            queries.len()
        } else {
            all_gene_ids.len()
        },
        n_cazyme_genes: rows.len(),
        n_high_conf_ge2: rows.iter().filter(|r| r.n_tools >= 2).count(),
        ..Default::default()
    };

    for row in &rows {
        let mut row_classes: BTreeSet<&str> = BTreeSet::new();
        let mut row_substrates: BTreeSet<String> = BTreeSet::new();
        for fam in &row.families {
            *summary.by_family.entry(fam.clone()).or_insert(0) += 1;
            if let Some(cls) = cazy_major_class(fam) {
                row_classes.insert(cls);
            }
            for sub in lookup_substrates(fam, &ext_substrate_map) {
                row_substrates.insert(sub);
            }
        }
        for cls in &row_classes {
            *summary.by_class.entry((*cls).to_string()).or_insert(0) += 1;
        }
        for sub in &row_substrates {
            *summary.by_substrate.entry(sub.clone()).or_insert(0) += 1;
        }

        if !bins_map.is_empty() {
            let mag = bins_map
                .get(&row.contig_id)
                .cloned()
                .unwrap_or_else(|| "unbinned".to_string());
            let prof = summary.by_mag.entry(mag).or_default();
            prof.total_cazymes += 1;
            if row.n_tools >= 2 {
                prof.high_conf_ge2 += 1;
            }
            for cls in &row_classes {
                *prof.class_counts.entry((*cls).to_string()).or_insert(0) += 1;
            }
            for fam in &row.families {
                *prof.family_counts.entry(fam.clone()).or_insert(0) += 1;
            }
            for sub in &row_substrates {
                *prof.substrate_counts.entry(sub.clone()).or_insert(0) += 1;
            }
        }
    }

    if let Some(ref mag_out) = cfg.mag_summary {
        write_cazy_mag_summary(mag_out, &summary.by_mag)?;
    }

    Ok((rows, summary))
}

fn align_cazy_db(
    queries: &[FastaRecord],
    db_path: &Path,
    cfg: &CazyConfig,
) -> io::Result<HashMap<String, BTreeSet<String>>> {
    let refs = read_fasta(db_path, true)?;
    if refs.is_empty() {
        return Ok(HashMap::new());
    }
    let ref_fams: Vec<Vec<String>> = refs
        .iter()
        .map(|r| {
            let full = if r.desc.is_empty() {
                r.id.clone()
            } else {
                format!("{} {}", r.id, r.desc)
            };
            extract_cazy_families(&full)
        })
        .collect();
    let raw_slices: Vec<&[u8]> = refs.iter().map(|r| r.seq.as_slice()).collect();
    let index = ProteinIndex::build(&raw_slices);

    let n_threads = cfg.threads.max(1).min(queries.len().max(1));
    let chunk_size = (queries.len() + n_threads - 1) / n_threads;
    let ident_min_pct = cfg.ident_min * 100.0;
    let cov_min_pct = cfg.coverage_min * 100.0;
    let max_ev = cfg.diamond_evalue;

    let parts: Vec<Vec<(String, Vec<String>)>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for chunk in queries.chunks(chunk_size.max(1)) {
            let ref_fams = &ref_fams;
            let index = &index;
            handles.push(s.spawn(move || {
                let mut ws = SearchWorkspace::default();
                let mut q_enc = Vec::new();
                let mut out = Vec::new();

                for qrec in chunk {
                    if qrec.seq.len() < 20 {
                        continue;
                    }
                    q_enc.clear();
                    q_enc.extend(qrec.seq.iter().map(|&b| encode_aa(b)));
                    let cands = index.find_candidates(&q_enc, 28, 12, &mut ws);

                    let mut best: Option<(f64, usize)> = None;
                    for &(tid, diag, _) in &cands {
                        if ref_fams[tid].is_empty() {
                            continue;
                        }
                        let t_enc = &index.encoded_targets[tid];
                        let len_diff = (q_enc.len() as isize - t_enc.len() as isize).unsigned_abs();
                        let half_band = (len_diff + 24).clamp(24, 96);
                        if let Some(aln) = banded_gotoh_align(
                            &q_enc,
                            t_enc,
                            diag,
                            half_band,
                            index.total_residues,
                            false,
                            &mut ws,
                        ) {
                            let cov = aln.ref_cov.max(aln.query_cov);
                            if aln.pident >= ident_min_pct && cov >= cov_min_pct && aln.e_value <= max_ev {
                                if best.map_or(true, |(bs, _)| aln.bit_score > bs) {
                                    best = Some((aln.bit_score, tid));
                                }
                            }
                        }
                    }

                    if let Some((_, tid)) = best {
                        out.push((qrec.id.clone(), ref_fams[tid].clone()));
                    }
                }
                out
            }));
        }
        handles
            .into_iter()
            .map(|h| h.join().expect("cazy worker thread panicked"))
            .collect()
    });

    let mut map: HashMap<String, BTreeSet<String>> = HashMap::new();
    for chunk in parts {
        for (gid, fams) in chunk {
            map.entry(gid).or_default().extend(fams);
        }
    }
    Ok(map)
}

fn load_diamond_cazy(
    path: &Path,
    max_evalue: f64,
    min_pident: f64,
    out: &mut HashMap<String, BTreeSet<String>>,
) -> io::Result<()> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 11 {
            let qid = cols[0].trim();
            let sid = cols[1].trim();
            let pident = cols[2].trim().parse::<f64>().unwrap_or(0.0);
            let evalue = cols[10].trim().parse::<f64>().unwrap_or(1.0);
            if pident >= min_pident && evalue <= max_evalue {
                for fam in extract_cazy_families(sid) {
                    out.entry(qid.to_string()).or_default().insert(fam);
                }
            }
        }
        line.clear();
    }
    Ok(())
}

/// Curated product-description CAZyme family and EC classifier spanning all 6 CAZyme classes.
/// Explicitly excludes non-CAZyme lyases and general non-carbohydrate hydrolases.
fn classify_product_cazy(product: &str) -> (Vec<String>, Vec<String>) {
    let mut fams: BTreeSet<String> = BTreeSet::new();
    let mut ecs: BTreeSet<String> = BTreeSet::new();
    let lc = product.to_ascii_lowercase();

    if lc == "hypothetical protein" || lc.is_empty() {
        return (Vec::new(), Vec::new());
    }

    // 1. Direct CAZy tokens in product string (e.g. `GH114`, `GT2`, `PL7`, `CBM50`).
    for tok in extract_cazy_families(product) {
        fams.insert(tok);
    }

    // 2. Natural-language explicit CAZy family numbers (`glycoside hydrolase family 108` -> `GH108`).
    for (prefix, cazy_cls) in [
        ("glycoside hydrolase family ", "GH"),
        ("glycoside-hydrolase family ", "GH"),
        ("glycosyl transferase family ", "GT"),
        ("glycosyltransferase family ", "GT"),
        ("glycosyltransferase ", "GT"),
        ("polysaccharide lyase family ", "PL"),
        ("carbohydrate esterase family ", "CE"),
        ("carbohydrate-binding module family ", "CBM"),
    ] {
        if let Some(pos) = lc.find(prefix) {
            let rest = &lc[pos + prefix.len()..];
            let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            if !digits.is_empty() && digits.len() <= 3 {
                fams.insert(format!("{}{}", cazy_cls, digits));
            }
        }
    }

    // 3. Curated enzyme-name rules across all 6 CAZyme classes.
    // GH — Glycoside Hydrolases
    if lc.contains("cellulase") || lc.contains("endoglucanase") || lc.contains("endo-1,4-beta-glucanase") {
        fams.insert("GH5".to_string());
        ecs.insert("3.2.1.4".to_string());
    }
    if lc.contains("xylanase") || lc.contains("endo-1,4-beta-xylanase") {
        fams.insert("GH10".to_string());
        ecs.insert("3.2.1.8".to_string());
    }
    if lc.contains("chitinase") {
        fams.insert("GH18".to_string());
        ecs.insert("3.2.1.14".to_string());
    }
    if lc.contains("beta-agarase") || lc.contains("agarase") {
        fams.insert("GH16".to_string());
        ecs.insert("3.2.1.81".to_string());
    }
    if lc.contains("laminarinase") || lc.contains("beta-1,3-glucanase") {
        fams.insert("GH16".to_string());
        ecs.insert("3.2.1.39".to_string());
    }
    if lc.contains("carrageenase") {
        fams.insert("GH16".to_string());
        ecs.insert("3.2.1.83".to_string());
    }
    if lc.contains("fucoidanase") {
        fams.insert("GH107".to_string());
        ecs.insert("3.2.1.211".to_string());
    }
    if lc.contains("lytic transglycosylase") {
        fams.insert("GH23".to_string());
        ecs.insert("4.2.2.29".to_string());
    }
    if lc.contains("lysozyme") || lc.contains("muramidase") {
        fams.insert("GH24".to_string());
        ecs.insert("3.2.1.17".to_string());
    }
    if lc.contains("alpha-amylase") || lc.contains("1,4-alpha-glucan branching") || lc.contains("glycogen debranching") || lc.contains("pullulanase") || lc.contains("maltodextrin glucosidase") {
        fams.insert("GH13".to_string());
        if lc.contains("branching") {
            ecs.insert("2.4.1.18".to_string());
        } else if lc.contains("debranching") {
            ecs.insert("3.2.1.68".to_string());
        } else {
            ecs.insert("3.2.1.1".to_string());
        }
    }
    if lc.contains("beta-galactosidase") {
        fams.insert("GH2".to_string());
        ecs.insert("3.2.1.23".to_string());
    }
    if lc.contains("alpha-galactosidase") {
        fams.insert("GH36".to_string());
        ecs.insert("3.2.1.22".to_string());
    }
    if lc.contains("beta-glucosidase") {
        fams.insert("GH3".to_string());
        ecs.insert("3.2.1.21".to_string());
    }
    if lc.contains("alpha-glucosidase") {
        fams.insert("GH31".to_string());
        ecs.insert("3.2.1.20".to_string());
    }
    if lc.contains("beta-xylosidase") || lc.contains("arabinofuranosidase") {
        fams.insert("GH43".to_string());
        ecs.insert("3.2.1.37".to_string());
    }
    if lc.contains("alpha-fucosidase") || lc.contains("alpha-l-fucosidase") {
        fams.insert("GH29".to_string());
        ecs.insert("3.2.1.51".to_string());
    }
    if lc.contains("alpha-mannosidase") {
        fams.insert("GH38".to_string());
        ecs.insert("3.2.1.24".to_string());
    }
    if lc.contains("beta-mannosidase") || lc.contains("beta-mannanase") {
        fams.insert("GH26".to_string());
        ecs.insert("3.2.1.78".to_string());
    }
    if lc.contains("alpha-l-rhamnosidase") || lc.contains("rhamnosidase") {
        fams.insert("GH78".to_string());
        ecs.insert("3.2.1.40".to_string());
    }
    if lc.contains("sialidase") || lc.contains("neuraminidase") {
        fams.insert("GH33".to_string());
        ecs.insert("3.2.1.18".to_string());
    }
    if lc.contains("trehalase") {
        fams.insert("GH37".to_string());
        ecs.insert("3.2.1.28".to_string());
    }
    if lc.contains("polygalacturonase") {
        fams.insert("GH28".to_string());
        ecs.insert("3.2.1.15".to_string());
    }
    if lc.contains("beta-n-acetylglucosaminidase") || lc.contains("beta-hexosaminidase") {
        fams.insert("GH20".to_string());
        ecs.insert("3.2.1.52".to_string());
    }
    if fams.is_empty() && (lc.contains("glycoside hydrolase") || lc.contains("glycosyl hydrolase")) {
        fams.insert("GH0".to_string());
        ecs.insert("3.2.1.-".to_string());
    }

    // GT — GlycosylTransferases
    if lc.contains("peptidoglycan glycosyltransferase") {
        fams.insert("GT51".to_string());
        ecs.insert("2.4.1.129".to_string());
    }
    if lc.contains("cellulose synthase") || lc.contains("glucans biosynthesis glucosyltransferase") || lc.contains("poly-beta-1,6-n-acetylglucosamine synthase") {
        fams.insert("GT2".to_string());
        ecs.insert("2.4.1.12".to_string());
    }
    if lc.contains("glycogen synthase") || lc.contains("starch synthase") {
        fams.insert("GT5".to_string());
        ecs.insert("2.4.1.21".to_string());
    }
    if lc.contains("trehalose-phosphate synthase") || lc.contains("trehalose-6-phosphate synthase") {
        fams.insert("GT20".to_string());
        ecs.insert("2.4.1.15".to_string());
    }
    if lc.contains("udp-n-acetylglucosamine--n-acetylmuramyl") || lc.contains("murg") {
        fams.insert("GT28".to_string());
        ecs.insert("2.4.1.227".to_string());
    }
    if lc.contains("mannosyltransferase") || lc.contains("galactosyl transferase") || lc.contains("galactosyltransferase") || lc.contains("inositol 3-phosphate glycosyltransferase") {
        fams.insert("GT4".to_string());
        ecs.insert("2.4.1.-".to_string());
    }
    if fams.is_empty() && (lc.contains("glycosyltransferase") || lc.contains("glycosyl transferase")) {
        fams.insert("GT2".to_string());
        ecs.insert("2.4.1.-".to_string());
    }

    // PL — Polysaccharide Lyases (strict carbohydrate lyases only)
    if lc.contains("alginate lyase") || lc.contains("mannuronate lyase") || lc.contains("guluronate lyase") {
        fams.insert("PL7".to_string());
        ecs.insert("4.2.2.3".to_string());
    }
    if lc.contains("pectate lyase") || lc.contains("pectin lyase") {
        fams.insert("PL1".to_string());
        ecs.insert("4.2.2.2".to_string());
    }
    if lc.contains("xanthan lyase") || lc.contains("hyaluronate lyase") || lc.contains("chondroitin") && lc.contains("lyase") {
        fams.insert("PL8".to_string());
        ecs.insert("4.2.2.12".to_string());
    }
    if lc.contains("ulvan lyase") {
        fams.insert("PL24".to_string());
        ecs.insert("4.2.2.-".to_string());
    }
    if lc.contains("rhamnogalacturonan lyase") {
        fams.insert("PL11".to_string());
        ecs.insert("4.2.2.23".to_string());
    }
    if lc.contains("heparin lyase") || lc.contains("heparan") && lc.contains("lyase") {
        fams.insert("PL12".to_string());
        ecs.insert("4.2.2.8".to_string());
    }
    if lc.contains("polysaccharide lyase") && !fams.iter().any(|f| f.starts_with("PL")) {
        fams.insert("PL0".to_string());
        ecs.insert("4.2.2.-".to_string());
    }

    // CE — Carbohydrate Esterases
    if lc.contains("chitooligosaccharide deacetylase")
        || lc.contains("polysaccharide deacetylase")
        || lc.contains("chitin deacetylase")
        || lc.contains("peptidoglycan") && lc.contains("deacetylase")
        || lc.contains("n-acetyl-d-glucosamine n-deacetylase")
        || lc.contains("n-acetylglucosamine deacetylase")
    {
        fams.insert("CE4".to_string());
        ecs.insert("3.5.1.41".to_string());
    }
    if lc.contains("pectinesterase") || lc.contains("pectin methylesterase") {
        fams.insert("CE8".to_string());
        ecs.insert("3.1.1.11".to_string());
    }
    if lc.contains("acetylxylan esterase") || lc.contains("feruloyl esterase") {
        fams.insert("CE1".to_string());
        ecs.insert("3.1.1.72".to_string());
    }
    if lc.contains("n-acetylglucosamine-6-phosphate deacetylase") {
        fams.insert("CE9".to_string());
        ecs.insert("3.5.1.25".to_string());
    }
    if lc.contains("udp-3-o-acyl-n-acetylglucosamine deacetylase") || lc.contains("lpxc") {
        fams.insert("CE11".to_string());
        ecs.insert("3.5.1.108".to_string());
    }

    // AA — Auxiliary Activities
    if lc.contains("catalase-peroxidase") || lc.contains("lignin peroxidase") || lc.contains("manganese peroxidase") || lc.contains("plant heme peroxidase") {
        fams.insert("AA2".to_string());
        ecs.insert("1.11.1.21".to_string());
    }
    if lc.contains("laccase") || lc.contains("multicopper oxidase") {
        fams.insert("AA1".to_string());
        ecs.insert("1.10.3.2".to_string());
    }
    if lc.contains("gmc oxidoreductase") || lc.contains("cellobiose dehydrogenase") || lc.contains("glucose-methanol-choline oxidoreductase") {
        fams.insert("AA3".to_string());
        ecs.insert("1.1.99.18".to_string());
    }
    if lc.contains("lytic polysaccharide monooxygenase") || lc.contains("lpmo") {
        fams.insert("AA10".to_string());
        ecs.insert("1.14.99.54".to_string());
    }

    // CBM — Carbohydrate-Binding Modules
    if lc.contains("lysm") {
        fams.insert("CBM50".to_string());
    }
    if lc.contains("chitin-binding") || lc.contains("chitin binding") {
        fams.insert("CBM5".to_string());
    }
    if lc.contains("cellulose-binding") || lc.contains("cellulose binding") {
        fams.insert("CBM2".to_string());
    }
    if lc.contains("starch-binding") || lc.contains("starch binding") {
        fams.insert("CBM20".to_string());
    }
    if lc.contains("carbohydrate-binding domain") || lc.contains("carbohydrate-binding protein susd") {
        if !fams.iter().any(|f| f.starts_with("CBM")) {
            fams.insert("CBM32".to_string());
        }
    }

    (fams.into_iter().collect(), ecs.into_iter().collect())
}

/// Maps standard carbohydrate EC numbers to canonical CAZy families.
fn ec_to_cazy_family(ec: &str) -> Option<&'static str> {
    match ec {
        "3.2.1.1" | "2.4.1.18" | "3.2.1.68" | "3.2.1.41" => Some("GH13"),
        "3.2.1.4" => Some("GH5"),
        "3.2.1.8" => Some("GH10"),
        "3.2.1.14" => Some("GH18"),
        "3.2.1.15" => Some("GH28"),
        "3.2.1.17" => Some("GH24"),
        "3.2.1.18" => Some("GH33"),
        "3.2.1.20" => Some("GH31"),
        "3.2.1.21" => Some("GH3"),
        "3.2.1.22" => Some("GH36"),
        "3.2.1.23" => Some("GH2"),
        "3.2.1.24" => Some("GH38"),
        "3.2.1.28" => Some("GH37"),
        "3.2.1.37" | "3.2.1.55" => Some("GH43"),
        "3.2.1.39" | "3.2.1.81" | "3.2.1.83" => Some("GH16"),
        "3.2.1.40" => Some("GH78"),
        "3.2.1.51" => Some("GH29"),
        "3.2.1.52" => Some("GH20"),
        "3.2.1.78" => Some("GH26"),
        "2.4.1.12" => Some("GT2"),
        "2.4.1.15" => Some("GT20"),
        "2.4.1.21" => Some("GT5"),
        "2.4.1.129" => Some("GT51"),
        "2.4.1.227" => Some("GT28"),
        "4.2.2.2" => Some("PL1"),
        "4.2.2.3" | "4.2.2.11" => Some("PL7"),
        "4.2.2.12" | "4.2.2.1" => Some("PL8"),
        "4.2.2.23" => Some("PL11"),
        "4.2.2.29" => Some("GH23"),
        "3.5.1.41" => Some("CE4"),
        "3.1.1.11" => Some("CE8"),
        "3.1.1.72" => Some("CE1"),
        "3.5.1.25" => Some("CE9"),
        "3.5.1.108" => Some("CE11"),
        "1.10.3.2" => Some("AA1"),
        "1.11.1.21" => Some("AA2"),
        _ => None,
    }
}

/// Curated PFAM accession -> (CAZy family, default EC) mapping across all 6 CAZyme classes.
fn builtin_pfam_to_cazy() -> HashMap<&'static str, (&'static str, &'static str)> {
    let entries: &[(&str, (&str, &str))] = &[
        // GH
        ("PF00232", ("GH1", "3.2.1.21")),
        ("PF00703", ("GH2", "3.2.1.23")),
        ("PF02836", ("GH2", "3.2.1.23")),
        ("PF02837", ("GH2", "3.2.1.23")),
        ("PF00933", ("GH3", "3.2.1.21")),
        ("PF01915", ("GH3", "3.2.1.21")),
        ("PF02056", ("GH4", "3.2.1.20")),
        ("PF00150", ("GH5", "3.2.1.4")),
        ("PF01341", ("GH6", "3.2.1.91")),
        ("PF00840", ("GH7", "3.2.1.4")),
        ("PF01270", ("GH8", "3.2.1.4")),
        ("PF00759", ("GH9", "3.2.1.4")),
        ("PF00331", ("GH10", "3.2.1.8")),
        ("PF00457", ("GH11", "3.2.1.8")),
        ("PF01670", ("GH12", "3.2.1.4")),
        ("PF00128", ("GH13", "3.2.1.1")),
        ("PF00723", ("GH15", "3.2.1.3")),
        ("PF03200", ("GH15", "3.2.1.3")),
        ("PF00722", ("GH16", "3.2.1.81")),
        ("PF00704", ("GH18", "3.2.1.14")),
        ("PF00182", ("GH19", "3.2.1.14")),
        ("PF01374", ("GH20", "3.2.1.52")),
        ("PF01464", ("GH23", "4.2.2.29")),
        ("PF00959", ("GH24", "3.2.1.17")),
        ("PF01183", ("GH25", "3.2.1.17")),
        ("PF02156", ("GH26", "3.2.1.78")),
        ("PF00295", ("GH28", "3.2.1.15")),
        ("PF01120", ("GH29", "3.2.1.51")),
        ("PF07944", ("GH29", "3.2.1.51")),
        ("PF02055", ("GH30", "3.2.1.45")),
        ("PF01055", ("GH31", "3.2.1.20")),
        ("PF00251", ("GH32", "3.2.1.26")),
        ("PF01301", ("GH35", "3.2.1.23")),
        ("PF01074", ("GH38", "3.2.1.24")),
        ("PF02927", ("GH38", "3.2.1.24")),
        ("PF01229", ("GH39", "3.2.1.37")),
        ("PF02449", ("GH42", "3.2.1.23")),
        ("PF01051", ("GH43", "3.2.1.37")),
        ("PF04616", ("GH43", "3.2.1.37")),
        ("PF01532", ("GH47", "3.2.1.113")),
        ("PF02011", ("GH53", "3.2.1.89")),
        ("PF03065", ("GH57", "3.2.1.1")),
        ("PF03648", ("GH65", "2.4.1.8")),
        ("PF01832", ("GH73", "3.2.1.17")),
        ("PF03662", ("GH73", "3.2.1.17")),
        ("PF05592", ("GH78", "3.2.1.40")),
        ("PF05838", ("GH108", "3.2.1.17")),
        ("PF03537", ("GH114", "3.2.1.-")),
        // GT
        ("PF00201", ("GT1", "2.4.1.-")),
        ("PF00535", ("GT2", "2.4.1.-")),
        ("PF00534", ("GT4", "2.4.1.-")),
        ("PF08323", ("GT5", "2.4.1.21")),
        ("PF01501", ("GT8", "2.4.1.-")),
        ("PF01755", ("GT9", "2.4.1.-")),
        ("PF01531", ("GT14", "2.4.1.-")),
        ("PF01075", ("GT19", "2.4.1.182")),
        ("PF00982", ("GT20", "2.4.1.15")),
        ("PF02485", ("GT26", "2.4.1.-")),
        ("PF03808", ("GT26", "2.4.1.-")),
        ("PF02366", ("GT28", "2.4.1.227")),
        ("PF03033", ("GT28", "2.4.1.227")),
        ("PF04101", ("GT28", "2.4.1.227")),
        ("PF04413", ("GT30", "2.4.99.12")),
        ("PF05045", ("GT32", "2.4.1.-")),
        ("PF00343", ("GT35", "2.4.1.1")),
        ("PF00912", ("GT51", "2.4.1.129")),
        ("PF04464", ("GT66", "2.4.99.18")),
        ("PF04572", ("GT83", "2.4.2.43")),
        // PL
        ("PF00544", ("PL1", "4.2.2.2")),
        ("PF03211", ("PL3", "4.2.2.2")),
        ("PF05426", ("PL7", "4.2.2.3")),
        ("PF02278", ("PL8", "4.2.2.12")),
        ("PF08124", ("PL8", "4.2.2.12")),
        ("PF07940", ("PL11", "4.2.2.23")),
        // CE
        ("PF00756", ("CE1", "3.1.1.72")),
        ("PF01522", ("CE4", "3.5.1.41")),
        ("PF03629", ("CE7", "3.1.1.72")),
        ("PF01095", ("CE8", "3.1.1.11")),
        ("PF03283", ("CE9", "3.5.1.25")),
        ("PF01764", ("CE10", "3.1.1.-")),
        ("PF03331", ("CE11", "3.5.1.108")),
        ("PF04685", ("CE14", "3.5.1.-")),
        // AA
        ("PF00394", ("AA1", "1.10.3.2")),
        ("PF07731", ("AA1", "1.10.3.2")),
        ("PF07732", ("AA1", "1.10.3.2")),
        ("PF00141", ("AA2", "1.11.1.21")),
        ("PF00732", ("AA3", "1.1.99.-")),
        ("PF05199", ("AA3", "1.1.99.-")),
        ("PF01565", ("AA4", "1.1.3.38")),
        ("PF03067", ("AA10", "1.14.99.54")),
        // CBM
        ("PF00553", ("CBM2", "")),
        ("PF00942", ("CBM3", "")),
        ("PF02018", ("CBM4", "")),
        ("PF02839", ("CBM5", "")),
        ("PF03422", ("CBM6", "")),
        ("PF03425", ("CBM13", "")),
        ("PF01607", ("CBM14", "")),
        ("PF00686", ("CBM20", "")),
        ("PF02922", ("CBM48", "")),
        ("PF01476", ("CBM50", "")),
    ];
    entries.iter().copied().collect()
}

fn default_ec_for_family(fam: &str) -> Option<&'static str> {
    match fam {
        "GH1" | "GH3" => Some("3.2.1.21"),
        "GH2" | "GH35" | "GH42" => Some("3.2.1.23"),
        "GH5" | "GH6" | "GH8" | "GH9" | "GH12" => Some("3.2.1.4"),
        "GH10" | "GH11" => Some("3.2.1.8"),
        "GH13" | "GH57" => Some("3.2.1.1"),
        "GH15" => Some("3.2.1.3"),
        "GH16" => Some("3.2.1.81"),
        "GH18" | "GH19" => Some("3.2.1.14"),
        "GH20" => Some("3.2.1.52"),
        "GH23" => Some("4.2.2.29"),
        "GH24" | "GH25" | "GH73" | "GH108" => Some("3.2.1.17"),
        "GH26" => Some("3.2.1.78"),
        "GH28" => Some("3.2.1.15"),
        "GH29" => Some("3.2.1.51"),
        "GH31" => Some("3.2.1.20"),
        "GH33" => Some("3.2.1.18"),
        "GH36" => Some("3.2.1.22"),
        "GH38" => Some("3.2.1.24"),
        "GH43" => Some("3.2.1.37"),
        "GH78" => Some("3.2.1.40"),
        "GT2" => Some("2.4.1.-"),
        "GT5" => Some("2.4.1.21"),
        "GT20" => Some("2.4.1.15"),
        "GT28" => Some("2.4.1.227"),
        "GT51" => Some("2.4.1.129"),
        "PL1" | "PL3" => Some("4.2.2.2"),
        "PL7" => Some("4.2.2.3"),
        "PL8" => Some("4.2.2.12"),
        "PL11" => Some("4.2.2.23"),
        "CE1" | "CE7" => Some("3.1.1.72"),
        "CE4" => Some("3.5.1.41"),
        "CE8" => Some("3.1.1.11"),
        "CE9" => Some("3.5.1.25"),
        "CE11" => Some("3.5.1.108"),
        "AA1" => Some("1.10.3.2"),
        "AA2" => Some("1.11.1.21"),
        "AA10" => Some("1.14.99.54"),
        _ => None,
    }
}

fn lookup_substrates(fam: &str, ext: &HashMap<String, Vec<String>>) -> Vec<String> {
    if let Some(list) = ext.get(fam) {
        if !list.is_empty() {
            return list.clone();
        }
    }
    let builtin: &[&str] = match fam {
        "GH5" | "GH6" | "GH7" | "GH8" | "GH9" | "GH12" | "CBM2" | "CBM3" => &["cellulose"],
        "GH10" | "GH11" | "GH39" | "GH43" | "CE1" | "CE7" | "CBM4" | "CBM6" => &["xylan"],
        "GH13" | "GH15" | "GH57" | "GT5" | "GT35" | "CBM20" | "CBM48" => &["starch/glycogen"],
        "GH16" | "GH50" | "GH86" | "GH117" | "GH118" => &["agarose/laminarin"],
        "GH18" | "GH19" | "GH20" | "CE4" | "CBM5" | "CBM14" | "AA10" => &["chitin/peptidoglycan"],
        "GH23" | "GH24" | "GH25" | "GH73" | "GH108" | "GT28" | "GT51" | "CBM50" => &["peptidoglycan"],
        "GH28" | "PL1" | "PL3" | "PL11" | "CE8" => &["pectin"],
        "GH29" | "GH107" => &["fucoidan/fucose"],
        "GH2" | "GH35" | "GH36" | "GH42" => &["galactan"],
        "GH26" | "GH38" => &["mannan"],
        "GH1" | "GH3" | "GH31" => &["glucan/oligosaccharides"],
        "GH33" => &["host/sialic-glycan"],
        "GH37" | "GH65" | "GT20" => &["trehalose/maltose"],
        "GH114" => &["EPS/alpha-1,4-galactosaminogalactan"],
        "PL7" | "PL14" | "PL17" => &["alginate"],
        "PL8" => &["xanthan/hyaluronan"],
        "PL24" | "PL28" => &["ulvan"],
        "GT2" | "GT4" | "GT1" | "GT8" | "GT9" | "GT26" => &["polysaccharide_biosynthesis"],
        "CE9" | "CE11" => &["aminosugar/LPS"],
        "AA1" | "AA2" | "AA3" | "AA4" => &["oxidative/lignin_peroxide"],
        _ => &[],
    };
    builtin.iter().map(|s| (*s).to_string()).collect()
}

fn format_set(set: Option<&BTreeSet<String>>) -> String {
    match set {
        Some(s) if !s.is_empty() => s.iter().cloned().collect::<Vec<_>>().join("+"),
        _ => "-".to_string(),
    }
}

fn write_overview_tsv(rows: &[CazyOverviewRow], output: Option<&Path>) -> io::Result<()> {
    match output {
        Some(p) if p.as_os_str() != "-" => {
            if let Some(parent) = p.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }
            let mut w = BufWriter::new(File::create(p)?);
            writeln!(w, "{}", DBCAN_OVERVIEW_HEADER)?;
            for r in rows {
                writeln!(w, "{}", r.to_tsv_line())?;
            }
            w.flush()
        }
        _ => {
            let stdout = io::stdout();
            let mut w = BufWriter::new(stdout.lock());
            writeln!(w, "{}", DBCAN_OVERVIEW_HEADER)?;
            for r in rows {
                writeln!(w, "{}", r.to_tsv_line())?;
            }
            w.flush()
        }
    }
}

fn write_cazy_mag_summary(
    path: &Path,
    by_mag: &BTreeMap<String, MagCazyProfile>,
) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "MAG\tTotal_CAZymes\tHighConf_ge2\tGH\tGT\tPL\tCE\tAA\tCBM\tTop_Families\tSubstrates"
    )?;
    for (mag, prof) in by_mag {
        let mut fams: Vec<(&String, &usize)> = prof.family_counts.iter().collect();
        fams.sort_by(|a, b| b.1.cmp(a.1).then_with(|| a.0.cmp(b.0)));
        let top_fams = fams
            .into_iter()
            .take(10)
            .map(|(k, v)| format!("{}:{}", k, v))
            .collect::<Vec<_>>()
            .join(";");

        let mut subs: Vec<(&String, &usize)> = prof.substrate_counts.iter().collect();
        subs.sort_by(|a, b| b.1.cmp(a.1).then_with(|| a.0.cmp(b.0)));
        let sub_str = subs
            .into_iter()
            .take(8)
            .map(|(k, v)| format!("{}:{}", k, v))
            .collect::<Vec<_>>()
            .join(";");

        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            mag,
            prof.total_cazymes,
            prof.high_conf_ge2,
            prof.class_counts.get("GH").copied().unwrap_or(0),
            prof.class_counts.get("GT").copied().unwrap_or(0),
            prof.class_counts.get("PL").copied().unwrap_or(0),
            prof.class_counts.get("CE").copied().unwrap_or(0),
            prof.class_counts.get("AA").copied().unwrap_or(0),
            prof.class_counts.get("CBM").copied().unwrap_or(0),
            top_fams,
            sub_str
        )?;
    }
    w.flush()
}
