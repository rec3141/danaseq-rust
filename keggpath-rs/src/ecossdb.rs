//! `ecossdb` subcommand (`ECOSSDB_MAP` + `ECOSSDB_SCORE`): maps KO/COG/EC/Pfam/CAZy
//! hits onto EcoSSDB ecosystem-service trait tables and computes role-weighted
//! completeness scores per MAG, per contig, and for the whole community.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::io::Write;
use std::path::Path;

use crate::io::{
    fx_hashmap_with_capacity, open_reader, open_writer, trim_line_end, FxHashMap, FxHashSet,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScoreLevel {
    Bin,
    Contig,
}

#[derive(Debug, Clone)]
pub struct EcossdbArgs {
    pub annotations: String,
    pub traits: String,
    pub contig2bin: Option<String>,
    pub ontology: Option<String>,
    pub role_weights: String,
    pub level: ScoreLevel,
    pub outdir: Option<String>,
    pub scores_out: Option<String>,
    pub mag_out: Option<String>,
    pub catalog_out: Option<String>,
    pub contigs_out: Option<String>,
    pub confidence_out: Option<String>,
    pub stats_out: Option<String>,
    pub community_out: Option<String>,
}

impl Default for EcossdbArgs {
    fn default() -> Self {
        Self {
            annotations: String::new(),
            traits: String::new(),
            contig2bin: None,
            ontology: None,
            role_weights: "producer:1.0,transformer:0.7,consumer:-0.3,inhibitor:-0.5".to_string(),
            level: ScoreLevel::Bin,
            outdir: None,
            scores_out: None,
            mag_out: None,
            catalog_out: None,
            contigs_out: None,
            confidence_out: None,
            stats_out: None,
            community_out: None,
        }
    }
}

#[derive(Debug, Clone)]
struct TraitMapping {
    es_id: u32,
    es_code: String,
    es_name: String,
    gene_id: String,
    gene_id_type: String,
    detection_method: String,
    confidence: f64,
    functional_role: String,
    role_weight: f64,
}

/// Compact catalog entry indexing directly into the trait table and interned contig/bin tables.
#[derive(Debug, Clone)]
struct CatalogHit {
    protein_id: String,
    contig_idx: u32,
    bin_idx: u32,
    mapping_idx: u32,
}

const NONE_IDX: u32 = u32::MAX;

#[derive(Debug, Clone)]
pub struct EcossdbStats {
    pub total_proteins: usize,
    pub mapped_proteins: usize,
    pub catalog_entries: usize,
    pub unique_es_codes: usize,
    pub n_mags_scored: usize,
}

/// Five typed lookup tables (`KO`, `COG`, `EC`, `Pfam`, `CAZy`) supporting zero-allocation `&str` probes.
struct TraitDb {
    mappings: Vec<TraitMapping>,
    es_codes: Vec<String>,
    es_names: Vec<String>,
    by_type: [FxHashMap<String, Vec<u32>>; 5],
    pathway_steps: Vec<HashMap<String, HashSet<String>>>,
}

const TYPE_KO: usize = 0;
const TYPE_COG: usize = 1;
const TYPE_EC: usize = 2;
const TYPE_PFAM: usize = 3;
const TYPE_CAZY: usize = 4;

struct StringInterner {
    strings: Vec<String>,
    index: FxHashMap<String, u32>,
}

impl StringInterner {
    fn with_capacity(cap: usize) -> Self {
        Self {
            strings: Vec::with_capacity(cap),
            index: fx_hashmap_with_capacity(cap),
        }
    }

    #[inline]
    fn intern(&mut self, s: &str) -> u32 {
        if s.is_empty() {
            return NONE_IDX;
        }
        if let Some(&id) = self.index.get(s) {
            return id;
        }
        let id = self.strings.len() as u32;
        let owned = s.to_owned();
        self.index.insert(owned.clone(), id);
        self.strings.push(owned);
        id
    }

    #[inline]
    fn get(&self, idx: u32) -> &str {
        if idx == NONE_IDX {
            ""
        } else {
            self.strings[idx as usize].as_str()
        }
    }
}

pub fn parse_ecossdb_args(args: &[String]) -> Result<EcossdbArgs, String> {
    let mut cfg = EcossdbArgs::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--annotations" | "--input" | "-i" => {
                i += 1;
                cfg.annotations = require_arg(args, i, "--annotations")?;
            }
            "--traits" | "--mapping" | "-m" => {
                i += 1;
                cfg.traits = require_arg(args, i, "--traits")?;
            }
            "--contig2bin" | "-c" => {
                i += 1;
                cfg.contig2bin = Some(require_arg(args, i, "--contig2bin")?);
            }
            "--ontology" => {
                i += 1;
                cfg.ontology = Some(require_arg(args, i, "--ontology")?);
            }
            "--role-weights" => {
                i += 1;
                cfg.role_weights = require_arg(args, i, "--role-weights")?;
            }
            "--level" => {
                i += 1;
                let s = require_arg(args, i, "--level")?;
                cfg.level = match s.as_str() {
                    "bin" | "mag" => ScoreLevel::Bin,
                    "contig" => ScoreLevel::Contig,
                    other => {
                        return Err(format!(
                            "Unknown --level '{other}' (expected 'bin' or 'contig')"
                        ))
                    }
                };
            }
            "--outdir" | "-o" => {
                i += 1;
                cfg.outdir = Some(require_arg(args, i, "--outdir")?);
            }
            "--scores-out" | "--output" => {
                i += 1;
                cfg.scores_out = Some(require_arg(args, i, "--scores-out")?);
            }
            "--mag-out" => {
                i += 1;
                cfg.mag_out = Some(require_arg(args, i, "--mag-out")?);
            }
            "--catalog-out" => {
                i += 1;
                cfg.catalog_out = Some(require_arg(args, i, "--catalog-out")?);
            }
            "--contigs-out" => {
                i += 1;
                cfg.contigs_out = Some(require_arg(args, i, "--contigs-out")?);
            }
            "--confidence-out" => {
                i += 1;
                cfg.confidence_out = Some(require_arg(args, i, "--confidence-out")?);
            }
            "--stats-out" => {
                i += 1;
                cfg.stats_out = Some(require_arg(args, i, "--stats-out")?);
            }
            "--community-out" => {
                i += 1;
                cfg.community_out = Some(require_arg(args, i, "--community-out")?);
            }
            "--threads" | "-t" => {
                i += 1;
                let _ = require_arg(args, i, "--threads")?;
            }
            "-h" | "--help" => {
                print_ecossdb_help();
                std::process::exit(0);
            }
            other => return Err(format!("Unknown argument for ecossdb: {other}")),
        }
        i += 1;
    }

    if cfg.annotations.is_empty() {
        return Err("Missing required --annotations <tsv | per_mag_dir>".to_string());
    }
    if cfg.traits.is_empty() {
        return Err("Missing required --traits <es_gene_mapping.tsv>".to_string());
    }
    if cfg.outdir.is_none() && cfg.scores_out.is_none() {
        cfg.outdir = Some("ecossdb_out".to_string());
    }
    Ok(cfg)
}

pub fn print_ecossdb_help() {
    eprintln!(
        "Usage: keggpath-rs ecossdb [OPTIONS]\n\
         \n\
         Map gene annotations to EcoSSDB ecosystem-service traits and compute\n\
         role-weighted completeness scores per MAG, per contig, and community.\n\
         \n\
         Options:\n\
           --annotations <PATH>     Merged/community TSV or directory of per-MAG TSVs\n\
           --traits <FILE>          EcoSSDB trait mapping table (es_gene_mapping.tsv)\n\
           --contig2bin <FILE>      Optional contig-to-bin TSV\n\
           --ontology <FILE>        Optional CICES ontology TSV (cices_v5.2.tsv)\n\
           --role-weights <STR>     Default: producer:1.0,transformer:0.7,consumer:-0.3,inhibitor:-0.5\n\
           --level <MODE>           Scoring entity level: bin (default) or contig\n\
           --outdir <DIR>           Output directory for all EcoSSDB tables\n\
           --scores-out <FILE>      Override path for es_scores.tsv\n\
           --community-out <FILE>   Override path for es_community_scores.tsv\n\
           -h, --help               Show help"
    );
}

fn require_arg(args: &[String], idx: usize, flag: &str) -> Result<String, String> {
    args.get(idx)
        .cloned()
        .ok_or_else(|| format!("Missing value for {flag}"))
}

pub fn run_ecossdb(cfg: &EcossdbArgs) -> Result<EcossdbStats, String> {
    let role_weights = parse_role_weights(&cfg.role_weights)?;
    let db = load_traits(&cfg.traits, &role_weights)?;
    let ontology = match &cfg.ontology {
        Some(p) => load_ontology(p)?,
        None => HashMap::new(),
    };

    let mut contigs = StringInterner::with_capacity(16384);
    let mut bins = StringInterner::with_capacity(512);
    let mut contig2bin: FxHashMap<String, u32> = fx_hashmap_with_capacity(16384);
    if let Some(ref p) = cfg.contig2bin {
        load_contig2bin(p, &mut bins, &mut contig2bin)?;
    }

    if let Some(ref d) = cfg.outdir {
        fs::create_dir_all(d).map_err(|e| format!("Failed to create {d}: {e}"))?;
    }

    // Deduplicate hits by (protein_id, es_id) keeping highest confidence.
    let mut best_hits: FxHashMap<(String, u32), CatalogHit> = fx_hashmap_with_capacity(32768);
    let mut total_proteins = 0usize;
    let mut mapped_proteins = 0usize;
    let mut raw_hits = 0usize;
    let mut raw_es_counts: Vec<usize> = vec![0; db.es_codes.len()];

    let annot_path = Path::new(&cfg.annotations);
    if annot_path.is_dir() {
        let mut files: Vec<String> = fs::read_dir(annot_path)
            .map_err(|e| format!("Failed to read dir {}: {e}", annot_path.display()))?
            .filter_map(|e| e.ok())
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .filter(|f| {
                (f.ends_with(".tsv") || f.ends_with(".tsv.gz"))
                    && !f.starts_with("_community")
                    && !f.starts_with("_unbinned")
            })
            .collect();
        files.sort();
        for fname in files {
            let default_bin = fname
                .strip_suffix(".tsv.gz")
                .or_else(|| fname.strip_suffix(".tsv"))
                .unwrap_or(&fname);
            let default_bin_idx = bins.intern(default_bin);
            let fpath = annot_path.join(&fname);
            process_annotation_file(
                &fpath,
                default_bin_idx,
                &contig2bin,
                &db,
                &mut contigs,
                &mut bins,
                &mut best_hits,
                &mut total_proteins,
                &mut mapped_proteins,
                &mut raw_hits,
                &mut raw_es_counts,
            )?;
        }
    } else {
        process_annotation_file(
            annot_path,
            NONE_IDX,
            &contig2bin,
            &db,
            &mut contigs,
            &mut bins,
            &mut best_hits,
            &mut total_proteins,
            &mut mapped_proteins,
            &mut raw_hits,
            &mut raw_es_counts,
        )?;
    }

    let mut catalog: Vec<CatalogHit> = best_hits.into_values().collect();
    catalog.sort_unstable_by(|a, b| {
        contigs
            .get(a.contig_idx)
            .cmp(contigs.get(b.contig_idx))
            .then_with(|| a.protein_id.cmp(&b.protein_id))
            .then_with(|| {
                db.mappings[a.mapping_idx as usize]
                    .es_code
                    .cmp(&db.mappings[b.mapping_idx as usize].es_code)
            })
    });

    let unique_es_codes = raw_es_counts.iter().filter(|&&c| c > 0).count();

    let resolve = |override_opt: &Option<String>, default_name: &str| -> Option<String> {
        if let Some(p) = override_opt {
            Some(p.clone())
        } else {
            cfg.outdir
                .as_ref()
                .map(|d| Path::new(d).join(default_name).to_string_lossy().into_owned())
        }
    };

    // 1. Write es_gene_catalog.tsv
    if let Some(cat_path) = resolve(&cfg.catalog_out, "es_gene_catalog.tsv") {
        let mut w = open_writer(&cat_path)?;
        w.write_all(
            b"protein_id\tcontig_id\tgene_id\tgene_id_type\tes_code\tes_name\tconfidence\tfunctional_role\tdetection_method\n",
        )
        .map_err(|e| format!("Write error: {e}"))?;
        for h in &catalog {
            let m = &db.mappings[h.mapping_idx as usize];
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                h.protein_id,
                contigs.get(h.contig_idx),
                m.gene_id,
                m.gene_id_type,
                m.es_code,
                m.es_name,
                m.confidence,
                m.functional_role,
                m.detection_method,
            )
            .map_err(|e| format!("Write error: {e}"))?;
        }
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }

    // 2. Write es_mapping_stats.tsv
    if let Some(stats_path) = resolve(&cfg.stats_out, "es_mapping_stats.tsv") {
        let mut w = open_writer(&stats_path)?;
        let pct = if total_proteins > 0 {
            mapped_proteins as f64 / total_proteins as f64 * 100.0
        } else {
            0.0
        };
        writeln!(w, "metric\tvalue").map_err(|e| format!("Write error: {e}"))?;
        writeln!(w, "total_proteins\t{total_proteins}").map_err(|e| format!("Write error: {e}"))?;
        writeln!(w, "mapped_proteins\t{mapped_proteins}").map_err(|e| format!("Write error: {e}"))?;
        writeln!(w, "total_hits\t{raw_hits}").map_err(|e| format!("Write error: {e}"))?;
        writeln!(w, "unique_es_codes\t{unique_es_codes}").map_err(|e| format!("Write error: {e}"))?;
        writeln!(w, "mapping_rate_pct\t{pct:.1}").map_err(|e| format!("Write error: {e}"))?;
        writeln!(w).map_err(|e| format!("Write error: {e}"))?;
        writeln!(w, "es_code\tes_name\thit_count").map_err(|e| format!("Write error: {e}"))?;

        let mut sorted_es: Vec<(usize, usize)> = raw_es_counts
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c > 0)
            .map(|(i, &c)| (i, c))
            .collect();
        sorted_es.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| db.es_codes[a.0].cmp(&db.es_codes[b.0])));
        for (idx, cnt) in sorted_es {
            let code = &db.es_codes[idx];
            let name = ontology.get(code).map(|s| s.as_str()).unwrap_or("");
            writeln!(w, "{code}\t{name}\t{cnt}").map_err(|e| format!("Write error: {e}"))?;
        }
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }

    // 3. Write es_per_contig.tsv
    if let Some(contigs_path) = resolve(&cfg.contigs_out, "es_per_contig.tsv") {
        write_per_contig(&contigs_path, &catalog, &db, &contigs)?;
    }

    // 4. Write es_per_mag.tsv
    let n_mags = if let Some(mag_path) = resolve(&cfg.mag_out, "es_per_mag.tsv") {
        write_per_mag(&mag_path, &catalog, &db, &bins)?
    } else {
        let mut seen: FxHashSet<u32> = FxHashSet::default();
        for h in &catalog {
            if h.bin_idx != NONE_IDX {
                seen.insert(h.bin_idx);
            }
        }
        seen.len()
    };

    // 5. Write es_scores.tsv and es_confidence.tsv
    if let Some(scores_path) = resolve(&cfg.scores_out, "es_scores.tsv") {
        let conf_path = resolve(&cfg.confidence_out, "es_confidence.tsv");
        write_scores(
            &scores_path,
            conf_path.as_deref(),
            &catalog,
            &db,
            &contigs,
            &bins,
            cfg.level,
        )?;
    }

    // 6. Write community-level trait completeness scores.
    if let Some(comm_path) = resolve(&cfg.community_out, "es_community_scores.tsv") {
        write_community_scores(&comm_path, &catalog, &db)?;
    }

    let stats = EcossdbStats {
        total_proteins,
        mapped_proteins,
        catalog_entries: catalog.len(),
        unique_es_codes,
        n_mags_scored: n_mags,
    };
    eprintln!(
        "[INFO] EcoSSDB mapped {}/{} proteins -> {} catalog hits across {} ES codes ({} MAGs)",
        stats.mapped_proteins,
        stats.total_proteins,
        stats.catalog_entries,
        stats.unique_es_codes,
        stats.n_mags_scored
    );
    Ok(stats)
}

#[allow(clippy::too_many_arguments)]
fn process_annotation_file(
    path: &Path,
    default_bin_idx: u32,
    contig2bin: &FxHashMap<String, u32>,
    db: &TraitDb,
    contigs: &mut StringInterner,
    bins: &mut StringInterner,
    best_hits: &mut FxHashMap<(String, u32), CatalogHit>,
    total_proteins: &mut usize,
    mapped_proteins: &mut usize,
    raw_hits: &mut usize,
    raw_es_counts: &mut [usize],
) -> Result<(), String> {
    let mut reader = open_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Read error in {}: {e}", path.display()))?;
    if n == 0 {
        return Ok(());
    }
    trim_line_end(&mut header);
    let cols: Vec<&str> = header.split('\t').collect();

    let idx_prot = find_col(&cols, &["protein_id", "gene_id", "locus_tag"])
        .ok_or_else(|| format!("Missing protein_id/gene_id column in {}", path.display()))?;
    let idx_contig = find_col(&cols, &["contig_id", "contig"]);
    let idx_bin = find_col(&cols, &["bin_id", "mag_id"]);
    let idx_ko = find_col(&cols, &["KO", "ko_ids", "ko"]);
    let idx_cog = find_col(&cols, &["COG", "COG_category", "cog"]);
    let idx_ec = find_col(&cols, &["EC", "ec"]);
    let idx_pfam = find_col(&cols, &["Pfam", "PFAMs", "pfam"]);
    let idx_cazy = find_col(&cols, &["CAZy", "cazy", "CAZy_family"]);

    // Only probe annotation columns that actually have entries in the trait table.
    let active_cols: Vec<(usize, usize)> = [
        (idx_ko, TYPE_KO),
        (idx_cog, TYPE_COG),
        (idx_ec, TYPE_EC),
        (idx_pfam, TYPE_PFAM),
        (idx_cazy, TYPE_CAZY),
    ]
    .into_iter()
    .filter_map(|(c_opt, tid)| {
        c_opt.filter(|_| !db.by_type[tid].is_empty()).map(|c| (c, tid))
    })
    .collect();

    let mut line = String::with_capacity(512);
    let mut matched_indices: Vec<u32> = Vec::with_capacity(8);

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {}: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }
        *total_proteins += 1;

        let mut fields = [""; 16];
        let mut n_fields = 0usize;
        for f in line.split('\t') {
            if n_fields < fields.len() {
                fields[n_fields] = f;
                n_fields += 1;
            }
        }
        let fields = &fields[..n_fields];
        let protein_id = fields.get(idx_prot).copied().unwrap_or("").trim();
        if protein_id.is_empty() {
            continue;
        }

        matched_indices.clear();
        for &(ci, tid) in &active_cols {
            let raw_val = fields.get(ci).copied().unwrap_or("").trim();
            if raw_val.is_empty() || raw_val == "-" {
                continue;
            }
            let table = &db.by_type[tid];
            for token in raw_val.split(',') {
                let mut gid = token.trim();
                if gid.is_empty() || gid == "-" {
                    continue;
                }
                if tid == TYPE_KO {
                    gid = gid.strip_prefix("ko:").unwrap_or(gid);
                }
                let hit_list = table.get(gid).or_else(|| {
                    if tid == TYPE_PFAM {
                        gid.split_once('.').and_then(|(base, _)| table.get(base))
                    } else {
                        None
                    }
                });
                if let Some(mids) = hit_list {
                    matched_indices.extend_from_slice(mids);
                }
            }
        }

        if matched_indices.is_empty() {
            continue;
        }
        *mapped_proteins += 1;

        let contig_str = idx_contig
            .and_then(|i| fields.get(i).copied())
            .unwrap_or("")
            .trim();
        let contig_idx = contigs.intern(contig_str);
        let bin_idx = if let Some(&b) = contig2bin.get(contig_str) {
            b
        } else if let Some(bi) = idx_bin {
            let v = fields.get(bi).copied().unwrap_or("").trim();
            if !v.is_empty() {
                bins.intern(v)
            } else {
                default_bin_idx
            }
        } else {
            default_bin_idx
        };

        for &mid in &matched_indices {
            let m = &db.mappings[mid as usize];
            *raw_hits += 1;
            raw_es_counts[m.es_id as usize] += 1;

            let key = (protein_id.to_owned(), m.es_id);
            match best_hits.get_mut(&key) {
                Some(prev) => {
                    if m.confidence > db.mappings[prev.mapping_idx as usize].confidence {
                        prev.mapping_idx = mid;
                    }
                }
                None => {
                    best_hits.insert(
                        key,
                        CatalogHit {
                            protein_id: protein_id.to_owned(),
                            contig_idx,
                            bin_idx,
                            mapping_idx: mid,
                        },
                    );
                }
            }
        }
    }
    Ok(())
}

fn write_per_contig(
    path: &str,
    catalog: &[CatalogHit],
    db: &TraitDb,
    contigs: &StringInterner,
) -> Result<(), String> {
    #[derive(Default)]
    struct Acc<'a> {
        gene_count: usize,
        max_conf: f64,
        sum_conf: f64,
        roles: BTreeMap<&'a str, usize>,
        genes: Vec<u32>,
    }

    let mut by_contig: BTreeMap<&str, BTreeMap<u32, Acc>> = BTreeMap::new();
    for h in catalog {
        if h.contig_idx == NONE_IDX {
            continue;
        }
        let cid = contigs.get(h.contig_idx);
        let m = &db.mappings[h.mapping_idx as usize];
        let e = by_contig
            .entry(cid)
            .or_default()
            .entry(m.es_id)
            .or_default();
        e.gene_count += 1;
        if m.confidence > e.max_conf {
            e.max_conf = m.confidence;
        }
        e.sum_conf += m.confidence;
        *e.roles.entry(m.functional_role.as_str()).or_insert(0) += 1;
        if e.genes.len() < 10 {
            e.genes.push(h.mapping_idx);
        }
    }

    let mut w = open_writer(path)?;
    w.write_all(
        b"contig_id\tes_code\tes_name\tgene_count\tmean_confidence\tmax_confidence\tfunctional_roles\ttop_genes\n",
    )
    .map_err(|e| format!("Write error: {e}"))?;

    let mut roles_buf = String::with_capacity(64);
    let mut genes_buf = String::with_capacity(128);
    for (cid, es_map) in by_contig {
        for (es_id, e) in es_map {
            let mean_conf = e.sum_conf / e.gene_count as f64;
            roles_buf.clear();
            for (i, (r, c)) in e.roles.iter().enumerate() {
                if i > 0 {
                    roles_buf.push(',');
                }
                use std::fmt::Write as _;
                let _ = write!(roles_buf, "{r}:{c}");
            }
            genes_buf.clear();
            for (i, &mid) in e.genes.iter().enumerate() {
                if i > 0 {
                    genes_buf.push(',');
                }
                let m = &db.mappings[mid as usize];
                use std::fmt::Write as _;
                let _ = write!(genes_buf, "{}({:.2})", m.gene_id, m.confidence);
            }
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{}",
                cid,
                db.es_codes[es_id as usize],
                db.es_names[es_id as usize],
                e.gene_count,
                mean_conf,
                e.max_conf,
                roles_buf,
                genes_buf,
            )
            .map_err(|e| format!("Write error: {e}"))?;
        }
    }
    w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    Ok(())
}

fn write_per_mag(
    path: &str,
    catalog: &[CatalogHit],
    db: &TraitDb,
    bins: &StringInterner,
) -> Result<usize, String> {
    #[derive(Default)]
    struct MagEs<'a> {
        gene_count: usize,
        sum_weighted: f64,
        unique_genes: FxHashSet<&'a str>,
        roles: BTreeMap<&'a str, usize>,
        genes: Vec<(f64, u32)>,
    }

    let mut by_bin: BTreeMap<&str, BTreeMap<u32, MagEs>> = BTreeMap::new();
    for h in catalog {
        if h.bin_idx == NONE_IDX {
            continue;
        }
        let bid = bins.get(h.bin_idx);
        let m = &db.mappings[h.mapping_idx as usize];
        let e = by_bin.entry(bid).or_default().entry(m.es_id).or_default();
        e.gene_count += 1;
        e.sum_weighted += m.confidence * m.role_weight;
        e.unique_genes.insert(m.gene_id.as_str());
        *e.roles.entry(m.functional_role.as_str()).or_insert(0) += 1;
        e.genes.push((m.confidence, h.mapping_idx));
    }

    let n_mags = by_bin.len();
    let mut w = open_writer(path)?;
    w.write_all(
        b"entity_id\tentity_type\tes_code\tes_name\tgene_count\tweighted_score\tcompleteness\tfunctional_roles\ttop_genes\n",
    )
    .map_err(|e| format!("Write error: {e}"))?;

    let mut roles_buf = String::with_capacity(64);
    let mut genes_buf = String::with_capacity(128);
    for (bin_id, es_map) in by_bin {
        for (es_id, mut e) in es_map {
            let mean_weighted = e.sum_weighted / e.gene_count as f64;
            let comp = eval_es_completeness(&e.unique_genes, &db.pathway_steps[es_id as usize]);
            roles_buf.clear();
            for (i, (r, c)) in e.roles.iter().enumerate() {
                if i > 0 {
                    roles_buf.push(',');
                }
                use std::fmt::Write as _;
                let _ = write!(roles_buf, "{r}:{c}");
            }
            e.genes.sort_by(|a, b| {
                b.0.partial_cmp(&a.0)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            genes_buf.clear();
            for (i, &(_, mid)) in e.genes.iter().take(5).enumerate() {
                if i > 0 {
                    genes_buf.push(',');
                }
                let m = &db.mappings[mid as usize];
                use std::fmt::Write as _;
                let _ = write!(genes_buf, "{}({:.2})", m.gene_id, m.confidence);
            }
            writeln!(
                w,
                "{}\tMAG\t{}\t{}\t{}\t{:.4}\t{:.3}\t{}\t{}",
                bin_id,
                db.es_codes[es_id as usize],
                db.es_names[es_id as usize],
                e.gene_count,
                mean_weighted,
                comp,
                roles_buf,
                genes_buf,
            )
            .map_err(|e| format!("Write error: {e}"))?;
        }
    }
    w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    Ok(n_mags)
}

fn write_scores(
    scores_path: &str,
    conf_path: Option<&str>,
    catalog: &[CatalogHit],
    db: &TraitDb,
    contigs: &StringInterner,
    bins: &StringInterner,
    level: ScoreLevel,
) -> Result<(), String> {
    #[derive(Default)]
    struct ScoreAcc<'a> {
        genes: FxHashSet<&'a str>,
        details: Vec<u32>,
        roles: BTreeMap<&'a str, usize>,
        sum_weighted: f64,
    }

    let mut entities: BTreeMap<&str, BTreeMap<u32, ScoreAcc>> = BTreeMap::new();
    for h in catalog {
        let entity_id = match level {
            ScoreLevel::Bin => {
                if h.bin_idx != NONE_IDX {
                    bins.get(h.bin_idx)
                } else {
                    contigs.get(h.contig_idx)
                }
            }
            ScoreLevel::Contig => contigs.get(h.contig_idx),
        };
        if entity_id.is_empty() {
            continue;
        }
        let m = &db.mappings[h.mapping_idx as usize];
        let e = entities
            .entry(entity_id)
            .or_default()
            .entry(m.es_id)
            .or_default();
        e.genes.insert(m.gene_id.as_str());
        if conf_path.is_some() {
            e.details.push(h.mapping_idx);
        }
        *e.roles.entry(m.functional_role.as_str()).or_insert(0) += 1;
        e.sum_weighted += m.confidence * m.role_weight;
    }

    let mut sw = open_writer(scores_path)?;
    sw.write_all(
        b"entity_id\tes_code\tes_name\tgene_count\tweighted_score\traw_score\tcompleteness\tfunctional_roles\n",
    )
    .map_err(|e| format!("Write error: {e}"))?;

    let mut cw = match conf_path {
        Some(p) => {
            let mut w = open_writer(p)?;
            w.write_all(b"entity_id\tes_code\tgene_id\tconfidence\tfunctional_role\trole_weight\n")
                .map_err(|e| format!("Write error: {e}"))?;
            Some(w)
        }
        None => None,
    };

    let mut roles_buf = String::with_capacity(64);
    for (entity_id, es_map) in entities {
        for (es_id, e) in es_map {
            let n_genes = e.genes.len();
            let comp = eval_es_completeness(&e.genes, &db.pathway_steps[es_id as usize]);
            let raw_score = if n_genes > 0 {
                e.sum_weighted / n_genes as f64
            } else {
                0.0
            };
            let final_score = raw_score * comp;
            roles_buf.clear();
            for (i, (r, c)) in e.roles.iter().enumerate() {
                if i > 0 {
                    roles_buf.push(',');
                }
                use std::fmt::Write as _;
                let _ = write!(roles_buf, "{r}:{c}");
            }
            let es_code = &db.es_codes[es_id as usize];
            writeln!(
                sw,
                "{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.3}\t{}",
                entity_id,
                es_code,
                db.es_names[es_id as usize],
                n_genes,
                final_score,
                raw_score,
                comp,
                roles_buf,
            )
            .map_err(|e| format!("Write error: {e}"))?;

            if let Some(ref mut w) = cw {
                for &mid in &e.details {
                    let m = &db.mappings[mid as usize];
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{:.3}\t{}\t{:.2}",
                        entity_id,
                        es_code,
                        m.gene_id,
                        m.confidence,
                        m.functional_role,
                        m.role_weight
                    )
                    .map_err(|e| format!("Write error: {e}"))?;
                }
            }
        }
    }
    sw.finish().map_err(|e| format!("Finalize error: {e}"))?;
    if let Some(w) = cw {
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }
    Ok(())
}

fn write_community_scores(
    path: &str,
    catalog: &[CatalogHit],
    db: &TraitDb,
) -> Result<(), String> {
    #[derive(Default)]
    struct CommAcc<'a> {
        genes: FxHashSet<&'a str>,
        mags: BTreeSet<u32>,
        hit_count: usize,
        roles: BTreeMap<&'a str, usize>,
        sum_weighted: f64,
    }

    let mut by_es: BTreeMap<u32, CommAcc> = BTreeMap::new();
    for h in catalog {
        let m = &db.mappings[h.mapping_idx as usize];
        let e = by_es.entry(m.es_id).or_default();
        e.genes.insert(m.gene_id.as_str());
        if h.bin_idx != NONE_IDX {
            e.mags.insert(h.bin_idx);
        }
        e.hit_count += 1;
        *e.roles.entry(m.functional_role.as_str()).or_insert(0) += 1;
        e.sum_weighted += m.confidence * m.role_weight;
    }

    let mut w = open_writer(path)?;
    w.write_all(
        b"entity_id\tes_code\tes_name\tunique_genes\ttotal_hits\tn_mags\tweighted_score\traw_score\tcompleteness\tfunctional_roles\n",
    )
    .map_err(|e| format!("Write error: {e}"))?;

    for (es_id, e) in by_es {
        let n_genes = e.genes.len();
        let comp = eval_es_completeness(&e.genes, &db.pathway_steps[es_id as usize]);
        let raw_score = if n_genes > 0 {
            e.sum_weighted / n_genes as f64
        } else {
            0.0
        };
        let final_score = raw_score * comp;
        let roles_str: Vec<String> = e.roles.iter().map(|(r, c)| format!("{r}:{c}")).collect();
        writeln!(
            w,
            "_community\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.3}\t{}",
            db.es_codes[es_id as usize],
            db.es_names[es_id as usize],
            n_genes,
            e.hit_count,
            e.mags.len(),
            final_score,
            raw_score,
            comp,
            roles_str.join(","),
        )
        .map_err(|e| format!("Write error: {e}"))?;
    }
    w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    Ok(())
}

fn eval_es_completeness(
    gene_set: &FxHashSet<&str>,
    steps: &HashMap<String, HashSet<String>>,
) -> f64 {
    if steps.is_empty() {
        return 1.0;
    }
    let present = steps
        .values()
        .filter(|step_genes| step_genes.iter().any(|g| gene_set.contains(g.as_str())))
        .count();
    present as f64 / steps.len() as f64
}

fn parse_role_weights(s: &str) -> Result<HashMap<String, f64>, String> {
    let mut map = HashMap::new();
    for pair in s.split(',') {
        let p = pair.trim();
        if p.is_empty() {
            continue;
        }
        let (role, w_str) = p
            .split_once(':')
            .ok_or_else(|| format!("Invalid role weight pair '{p}' (expected role:weight)"))?;
        let w = w_str
            .trim()
            .parse::<f64>()
            .map_err(|_| format!("Invalid weight '{w_str}' in role-weights"))?;
        map.insert(role.trim().to_owned(), w);
    }
    Ok(map)
}

fn load_traits(path: &str, role_weights: &HashMap<String, f64>) -> Result<TraitDb, String> {
    let mut reader = open_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Read error in {path}: {e}"))?;
    if n == 0 {
        return Err(format!("Empty traits file: {path}"));
    }
    trim_line_end(&mut header);
    let cols: Vec<&str> = header.split('\t').collect();

    let idx_code = find_col(&cols, &["es_code", "trait_id", "code"])
        .ok_or_else(|| format!("Traits file {path} missing es_code/trait_id column"))?;
    let idx_name = find_col(&cols, &["es_name", "trait_name", "name"]);
    let idx_gene = find_col(&cols, &["gene_id", "feature_id", "marker_id"])
        .ok_or_else(|| format!("Traits file {path} missing gene_id column"))?;
    let idx_type = find_col(&cols, &["gene_id_type", "id_type", "type"]);
    let idx_conf = find_col(&cols, &["confidence", "weight"]);
    let idx_role = find_col(&cols, &["functional_role", "role"]);
    let idx_step = find_col(&cols, &["pathway_context", "step", "pathway_step"]);

    let mut raw_rows: Vec<(String, String, String, String, f64, String, String)> = Vec::new();
    let mut es_code_set: BTreeMap<String, String> = BTreeMap::new();
    let mut line = String::with_capacity(256);

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        let es_code = parts.get(idx_code).copied().unwrap_or("").trim();
        let gene_id = parts.get(idx_gene).copied().unwrap_or("").trim();
        if es_code.is_empty() || gene_id.is_empty() {
            continue;
        }
        let es_name = idx_name
            .and_then(|i| parts.get(i).copied())
            .unwrap_or(es_code)
            .trim();
        let id_type = idx_type
            .and_then(|i| parts.get(i).copied())
            .unwrap_or("KO")
            .trim();
        let confidence = idx_conf
            .and_then(|i| parts.get(i).copied())
            .and_then(|s| s.trim().parse::<f64>().ok())
            .unwrap_or(1.0);
        let role = idx_role
            .and_then(|i| parts.get(i).copied())
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .unwrap_or("producer");
        let step = idx_step
            .and_then(|i| parts.get(i).copied())
            .unwrap_or("")
            .trim();

        es_code_set
            .entry(es_code.to_owned())
            .or_insert_with(|| es_name.to_owned());
        raw_rows.push((
            es_code.to_owned(),
            es_name.to_owned(),
            gene_id.to_owned(),
            id_type.to_owned(),
            confidence,
            role.to_owned(),
            step.to_owned(),
        ));
    }

    // Assign sorted dense `es_id`s so BTreeMap<u32, _> iterates in exact lexicographic `es_code` order.
    let mut es_codes = Vec::with_capacity(es_code_set.len());
    let mut es_names = Vec::with_capacity(es_code_set.len());
    let mut es_to_id: FxHashMap<String, u32> = fx_hashmap_with_capacity(es_code_set.len());
    for (code, name) in es_code_set {
        let id = es_codes.len() as u32;
        es_to_id.insert(code.clone(), id);
        es_codes.push(code);
        es_names.push(name);
    }

    let mut by_type: [FxHashMap<String, Vec<u32>>; 5] = [
        fx_hashmap_with_capacity(512),
        fx_hashmap_with_capacity(64),
        fx_hashmap_with_capacity(64),
        fx_hashmap_with_capacity(256),
        fx_hashmap_with_capacity(64),
    ];
    let mut pathway_steps: Vec<HashMap<String, HashSet<String>>> =
        (0..es_codes.len()).map(|_| HashMap::new()).collect();
    let mut mappings = Vec::with_capacity(raw_rows.len());

    for (es_code, es_name, gene_id, id_type, confidence, role, step) in raw_rows {
        let es_id = es_to_id[&es_code];
        let tid = match id_type.to_ascii_lowercase().as_str() {
            "ko" => TYPE_KO,
            "cog" => TYPE_COG,
            "ec" => TYPE_EC,
            "pfam" => TYPE_PFAM,
            "cazy" => TYPE_CAZY,
            _ => continue,
        };
        let mid = mappings.len() as u32;
        let rw = role_weights.get(&role).copied().unwrap_or(0.0);
        if !step.is_empty() {
            pathway_steps[es_id as usize]
                .entry(step)
                .or_default()
                .insert(gene_id.clone());
        }
        by_type[tid].entry(gene_id.clone()).or_default().push(mid);
        mappings.push(TraitMapping {
            es_id,
            es_code,
            es_name,
            gene_id,
            detection_method: id_type.to_ascii_lowercase(),
            gene_id_type: id_type,
            confidence,
            functional_role: role,
            role_weight: rw,
        });
    }

    Ok(TraitDb {
        mappings,
        es_codes,
        es_names,
        by_type,
        pathway_steps,
    })
}

fn load_ontology(path: &str) -> Result<HashMap<String, String>, String> {
    let mut reader = open_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Read error in {path}: {e}"))?;
    if n == 0 {
        return Ok(HashMap::new());
    }
    trim_line_end(&mut header);
    let cols: Vec<&str> = header.split('\t').collect();
    let idx_code = find_col(&cols, &["es_code", "code"]).unwrap_or(0);
    let idx_name = find_col(&cols, &["name", "es_name"]).unwrap_or(1);

    let mut out = HashMap::new();
    let mut line = String::with_capacity(256);
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if let (Some(&c), Some(&nm)) = (parts.get(idx_code), parts.get(idx_name)) {
            out.insert(c.trim().to_owned(), nm.trim().to_owned());
        }
    }
    Ok(out)
}

fn load_contig2bin(
    path: &str,
    bins: &mut StringInterner,
    out: &mut FxHashMap<String, u32>,
) -> Result<(), String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(128);
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some((c, rest)) = line.split_once('\t') {
            let b = rest.split('\t').next().unwrap_or("").trim();
            let c = c.trim();
            if !c.is_empty() && !b.is_empty() && !out.contains_key(c) {
                let bid = bins.intern(b);
                out.insert(c.to_owned(), bid);
            }
        }
    }
    Ok(())
}

fn find_col(headers: &[&str], candidates: &[&str]) -> Option<usize> {
    for &cand in candidates {
        if let Some(pos) = headers
            .iter()
            .position(|&h| h.trim().eq_ignore_ascii_case(cand))
        {
            return Some(pos);
        }
    }
    None
}
