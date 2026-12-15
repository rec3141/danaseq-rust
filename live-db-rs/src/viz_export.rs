//! Live dashboard JSON exporter (`nanopore_live/viz/preprocess/preprocess.py` replacement).
//!
//! Emits both the exact `nanopore_live` Svelte SPA JSON schema (`overview.json`,
//! `samples.json`, `sample_tsne.json`, `sample_taxonomy.json`, `taxonomy_sunburst.json`,
//! `sample_function.json`, `metadata.json`, `pollutants.json`, `<cat>_<ref>.json`)
//! and the structured bundle (`run_summary.json`, `barcodes.json`, `taxonomy.json`,
//! `mapping.json`, `proteins.json`, `chunks.json`).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use crate::io::write_string_file;
use crate::json::{parse_json, push_json_f64, push_json_f64_round, push_json_str, JsonVal};
use crate::merge_runs::{discover_sqlite_dbs, DiscoveredDb};
use crate::parsers::extract_start_time;
use crate::sqlite::SqliteDb;

#[derive(Debug, Clone)]
pub struct VizExportConfig {
    pub input: PathBuf,
    pub output_dir: PathBuf,
    pub db_name: String,
    pub metadata_path: Option<PathBuf>,
    pub sketch_distances_path: Option<PathBuf>,
    pub mapping_refs_dir: Option<PathBuf>,
    pub threads: usize,
}

#[allow(dead_code)]
#[derive(Debug, Default, Clone)]
pub struct VizExportStats {
    pub n_samples: usize,
    pub total_reads: i64,
    pub total_bases: i64,
    pub n_refs: usize,
    pub n_pollutant_features: usize,
    pub n_chunks: usize,
    pub files_written: Vec<String>,
    pub elapsed_secs: f64,
}

#[derive(Debug, Default, Clone)]
struct FunctionSummary {
    cds_count: i64,
    rrna_count: i64,
    trna_count: i64,
    hypothetical_pct: f64,
    n_genes: i64,
    ec_counts: Vec<(String, i64)>,
    cog_counts: Vec<(String, i64)>,
}

#[derive(Debug, Default, Clone)]
struct ChunkRow {
    chunk_id: String,
    n_reads: i64,
    total_bases: i64,
    n_classified: i64,
    n_sketch_classified: i64,
    n_genes: i64,
    n_mappings: i64,
    n_protein_hits: i64,
}

#[derive(Debug, Clone)]
struct MappingHitLight {
    reference: String,
    qname: String,
    identity_pct: f64,
    mapq: i64,
    rname: String,
    pos: i64,
}

#[derive(Debug, Clone)]
struct ProteinSearchInfo {
    db: String,
    n_proteins: i64,
    params: String,
}

#[derive(Debug, Clone)]
struct PollutantGeneCount {
    db: String,
    category: String,
    pathway: String,
    gene: String,
    count: i64,
}

#[derive(Debug, Default, Clone)]
struct SampleBundle {
    id: String,
    flowcell: String,
    barcode: String,
    read_count: i64,
    total_bases: i64,
    avg_length: f64,
    mean_q: Option<f64>,
    gc: f64,
    n_classified: i64,
    n_sketch_classified: i64,
    n_genes: i64,
    start_time: Option<String>,
    diversity: f64,
    dominant_class: Option<String>,
    dominant_phylum: Option<String>,

    phylum_kraken: BTreeMap<String, i64>,
    class_kraken: BTreeMap<String, i64>,
    sb_paths_kraken: HashMap<(String, String), i64>,
    sb_names_kraken: HashMap<String, String>,
    lca_ranks: BTreeMap<String, i64>,

    phylum_gtdb: BTreeMap<String, i64>,
    class_gtdb: BTreeMap<String, i64>,
    sb_paths_gtdb: HashMap<(String, String), i64>,
    sb_names_gtdb: HashMap<String, String>,

    function: FunctionSummary,
    mappings: Vec<MappingHitLight>,
    mapped_files_count: i64,
    protein_searches: Vec<ProteinSearchInfo>,
    pollutant_counts: Vec<PollutantGeneCount>,
    pollutant_pair_counts: Vec<(String, String, String, String, i64)>,
    pollutant_carriers: HashMap<String, BTreeMap<String, i64>>,
    chunks: Vec<ChunkRow>,
}

const POLLUTANT_PAIRS: [(&str, &str, &str, &str, &str, &str); 1] = [(
    "Hg-MATE",
    "hgcA",
    "hgcB",
    "Mercury",
    "Hg methylation",
    "hgcAB pair (same read)",
)];

const POLLUTANT_CARRIER_GENES: [(&str, &str); 2] = [("Hg-MATE", "hgcA"), ("Hg-MATE", "hgcB")];

const MARKER_MIN_IDENTITY: f64 = 90.0;
const MARKER_DB: &str = "Mapping markers";

fn parse_gtdb_lineage(lineage: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for tok in lineage.split(';') {
        let t = tok.trim();
        if t.len() < 4 || &t.as_bytes()[1..3] != b"__" {
            continue;
        }
        let rank = match t.as_bytes()[0] {
            b'd' => "D",
            b'p' => "P",
            b'c' => "C",
            b'o' => "O",
            b'f' => "F",
            b'g' => "G",
            b's' => "S",
            _ => continue,
        };
        let name = t[3..].trim();
        if !name.is_empty() {
            out.push((rank.to_string(), name.to_string()));
        }
    }
    out
}

fn shannon_diversity(counts: &BTreeMap<String, i64>) -> f64 {
    let total: i64 = counts.values().copied().sum();
    if total <= 0 {
        return 0.0;
    }
    let tot = total as f64;
    let mut h = 0.0;
    for &c in counts.values() {
        if c > 0 {
            let p = c as f64 / tot;
            h -= p * p.ln();
        }
    }
    (h * 1000.0).round() / 1000.0
}

fn filter_sample_sunburst(path_counts: &HashMap<(String, String), i64>, min_frac: f64) -> BTreeMap<String, i64> {
    let mut by_taxon: HashMap<&str, i64> = HashMap::new();
    let mut total = 0i64;
    for ((_, leaf), &cnt) in path_counts {
        *by_taxon.entry(leaf.as_str()).or_insert(0) += cnt;
        total += cnt;
    }
    let denom = total.max(1) as f64;
    let mut out = BTreeMap::new();
    for (k, v) in by_taxon {
        if (v as f64) / denom >= min_frac {
            out.insert(k.to_string(), v);
        }
    }
    out
}

#[derive(Default)]
struct SbNode {
    count: f64,
    children: HashMap<String, SbNode>,
}

fn build_taxonomy_sunburst(
    all_path_counts: &HashMap<(String, String), f64>,
    all_name_rank: &HashMap<String, String>,
) -> JsonVal {
    let mut root_children: HashMap<String, SbNode> = HashMap::new();
    for ((taxonomy, _leaf), &count) in all_path_counts {
        let filtered: Vec<&str> = taxonomy
            .split(';')
            .map(|p| p.trim())
            .filter(|p| all_name_rank.contains_key(*p))
            .collect();
        if filtered.is_empty() {
            continue;
        }
        let last_idx = filtered.len() - 1;
        let mut cur = &mut root_children;
        for (i, &part) in filtered.iter().enumerate() {
            let entry = cur.entry(part.to_string()).or_default();
            if i == last_idx {
                entry.count += count;
            }
            cur = &mut entry.children;
        }
    }

    fn to_json(map: &HashMap<String, SbNode>) -> Vec<(f64, JsonVal)> {
        let mut items = Vec::new();
        for (name, node) in map {
            let child_pairs = to_json(&node.children);
            let mut sub_total = node.count;
            let mut children_vals = Vec::with_capacity(child_pairs.len());
            for (ct, cv) in child_pairs {
                sub_total += ct;
                children_vals.push(cv);
            }
            let mut obj = vec![("name".to_string(), JsonVal::Str(name.clone()))];
            if !children_vals.is_empty() {
                obj.push(("children".to_string(), JsonVal::Arr(children_vals)));
            }
            if node.count > 0.0 {
                obj.push(("value".to_string(), JsonVal::Float(node.count)));
            }
            if obj.len() > 1 {
                items.push((sub_total, JsonVal::Obj(obj)));
            }
        }
        items.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
        items
    }

    let children: Vec<JsonVal> = to_json(&root_children).into_iter().map(|(_, v)| v).collect();
    JsonVal::Obj(vec![
        ("name".into(), JsonVal::Str("Community".into())),
        ("children".into(), JsonVal::Arr(children)),
    ])
}

fn build_taxonomy_parent_map(
    all_path_counts: &HashMap<(String, String), f64>,
    all_name_rank: &HashMap<String, String>,
) -> BTreeMap<String, String> {
    let mut parents = BTreeMap::new();
    let mut keys: Vec<&(String, String)> = all_path_counts.keys().collect();
    keys.sort();
    for (taxonomy, _) in keys {
        let filtered: Vec<&str> = taxonomy
            .split(';')
            .map(|p| p.trim())
            .filter(|p| all_name_rank.contains_key(*p))
            .collect();
        for i in 1..filtered.len() {
            parents
                .entry(filtered[i].to_string())
                .or_insert_with(|| filtered[i - 1].to_string());
        }
    }
    parents
}

/// Clean kraken taxon label matching `preprocess.py::_carrier_taxa`.
fn clean_kraken_carrier_name(raw: &str) -> String {
    let s = if let Some(pos) = raw.rfind("(taxid") {
        &raw[..pos]
    } else {
        raw
    };
    s.trim_end_matches('_').replace('_', " ").trim().to_string()
}

fn query_sample_bundle(disc: &DiscoveredDb) -> Result<SampleBundle, String> {
    let db = SqliteDb::open_readonly(&disc.db_path)?;
    let mut sb = SampleBundle {
        id: disc.sample_id.clone(),
        flowcell: disc.flowcell.clone(),
        barcode: disc.barcode.clone(),
        ..Default::default()
    };

    // 1. Sample stats: prefer per-chunk reconciled `chunks` totals so disjoint chunks
    // with lengths-only vs annotation-only files all contribute to run totals.
    let has_chunks = db.table_exists("chunks");
    if has_chunks {
        if let Ok(mut st) = db.prepare("SELECT COALESCE(SUM(n_reads), 0), COALESCE(SUM(total_bases), 0) FROM chunks") {
            if let Ok(true) = st.step_row() {
                let c_reads = st.col_i64(0);
                let c_bases = st.col_i64(1);
                if c_reads > 0 {
                    sb.read_count = c_reads;
                    sb.total_bases = c_bases;
                    sb.avg_length = (((c_bases as f64) / (c_reads as f64)) * 10.0).round() / 10.0;
                }
            }
        }
    }
    if db.table_exists("stats") {
        let cols = db.table_columns("stats");
        let has_gc = cols.iter().any(|c| c == "gc");
        let sql = if has_gc {
            "SELECT COUNT(*), COALESCE(SUM(length), 0), COALESCE(AVG(length), 0.0), AVG(gc) FROM stats"
        } else {
            "SELECT COUNT(*), COALESCE(SUM(length), 0), COALESCE(AVG(length), 0.0) FROM stats"
        };
        if let Ok(mut st) = db.prepare(sql) {
            if let Ok(true) = st.step_row() {
                if sb.read_count == 0 {
                    sb.read_count = st.col_i64(0);
                    sb.total_bases = st.col_i64(1);
                    sb.avg_length = (st.col_f64(2) * 10.0).round() / 10.0;
                }
                if has_gc {
                    if let Some(g) = st.col_opt_f64(3) {
                        sb.gc = (g * 10.0).round() / 10.0;
                    }
                }
            }
        }
    }
    if db.table_exists("read_lengths") {
        if let Ok(mut st) = db.prepare(
            "SELECT COUNT(*), COALESCE(SUM(length), 0), COALESCE(AVG(length), 0.0), AVG(mean_q) FROM read_lengths",
        ) {
            if let Ok(true) = st.step_row() {
                let n = st.col_i64(0);
                if sb.read_count == 0 || (!has_chunks && n > sb.read_count) {
                    sb.read_count = n;
                    sb.total_bases = st.col_i64(1);
                    sb.avg_length = (st.col_f64(2) * 10.0).round() / 10.0;
                }
                sb.mean_q = st.col_opt_f64(3).map(|q| (q * 100.0).round() / 100.0);
            }
        }
    }
    if db.table_exists("kraken") {
        sb.n_classified = db.query_i64("SELECT COUNT(*) FROM kraken").unwrap_or(0);
    }
    if db.table_exists("sendsketch") {
        sb.n_sketch_classified = db
            .query_i64("SELECT COUNT(*) FROM sendsketch WHERE status = 'C'")
            .unwrap_or(0);
    }
    if db.table_exists("prokka_annotations") {
        sb.n_genes = db.query_i64("SELECT COUNT(*) FROM prokka_annotations").unwrap_or(0);
    }

    sb.start_time = extract_start_time(&disc.barcode_dir);

    // 2. Kraken taxonomy + sunburst + LCA ranks
    let mut class_to_phylum_k: HashMap<String, String> = HashMap::new();
    if db.table_exists("krakenreport") {
        if let Ok(mut st) = db.prepare(
            "SELECT name, SUM(reads) AS cnt FROM krakenreport WHERE rank = 'P' GROUP BY name ORDER BY cnt DESC",
        ) {
            while let Ok(true) = st.step_row() {
                let name = st.col_string(0).trim().to_string();
                let cnt = st.col_i64(1);
                if !name.is_empty() && cnt > 0 {
                    sb.phylum_kraken.insert(name, cnt);
                }
            }
        }
        if let Ok(mut st) = db.prepare(
            "SELECT name, SUM(reads) AS cnt, MAX(taxonomy) FROM krakenreport WHERE rank = 'C' GROUP BY name ORDER BY cnt DESC",
        ) {
            while let Ok(true) = st.step_row() {
                let name = st.col_string(0).trim().to_string();
                let cnt = st.col_i64(1);
                let tax = st.col_string(2);
                if !name.is_empty() && cnt > 0 {
                    sb.class_kraken.insert(name.clone(), cnt);
                    for part in tax.split(';').map(|p| p.trim()) {
                        if sb.phylum_kraken.contains_key(part) {
                            class_to_phylum_k.insert(name.clone(), part.to_string());
                            break;
                        }
                    }
                }
            }
        }
        if let Ok(mut st) = db.prepare(
            "SELECT name, rank, taxonomy, SUM(CAST(direct AS INTEGER)) \
             FROM krakenreport \
             WHERE rank IN ('R2','D','K','P','C','O','F','G','S') \
             GROUP BY name, rank, taxonomy",
        ) {
            while let Ok(true) = st.step_row() {
                let name = st.col_string(0).trim().to_string();
                let rank = st.col_string(1);
                let tax = st.col_string(2);
                let cnt = st.col_i64(3);
                sb.sb_names_kraken.insert(name.clone(), rank);
                if cnt > 0 && !tax.is_empty() {
                    *sb.sb_paths_kraken.entry((tax, name)).or_insert(0) += cnt;
                }
            }
        }
        if let Ok(mut st) = db.prepare("SELECT rank, COALESCE(SUM(direct), 0) FROM krakenreport GROUP BY rank") {
            while let Ok(true) = st.step_row() {
                let rk = st.col_string(0);
                let direct = st.col_i64(1);
                let bucket = match rk.as_str() {
                    "U" | "R" | "D" | "K" | "P" | "C" | "O" | "F" | "G" | "S" => rk,
                    _ => "other".to_string(),
                };
                *sb.lca_ranks.entry(bucket).or_insert(0) += direct;
            }
        }
    }

    // 3. GTDB taxonomy + sunburst from sendsketch
    let mut class_to_phylum_g: HashMap<String, String> = HashMap::new();
    if db.table_exists("sendsketch") {
        if let Ok(mut st) = db.prepare(
            "SELECT lineage, COUNT(*) FROM sendsketch WHERE status = 'C' GROUP BY lineage",
        ) {
            while let Ok(true) = st.step_row() {
                let lineage = st.col_string(0);
                let cnt = st.col_i64(1);
                if lineage.is_empty() || cnt <= 0 {
                    continue;
                }
                let parsed = parse_gtdb_lineage(&lineage);
                if parsed.is_empty() {
                    continue;
                }
                let mut cur_phylum: Option<String> = None;
                for (rk, nm) in &parsed {
                    sb.sb_names_gtdb.insert(nm.clone(), rk.clone());
                    if rk == "P" {
                        *sb.phylum_gtdb.entry(nm.clone()).or_insert(0) += cnt;
                        cur_phylum = Some(nm.clone());
                    } else if rk == "C" {
                        *sb.class_gtdb.entry(nm.clone()).or_insert(0) += cnt;
                        if let Some(p) = cur_phylum.as_ref() {
                            class_to_phylum_g.insert(nm.clone(), p.clone());
                        }
                    }
                }
                let leaf_name = parsed.last().unwrap().1.clone();
                let tax_str = parsed
                    .iter()
                    .map(|(_, n)| n.as_str())
                    .collect::<Vec<_>>()
                    .join(";");
                *sb.sb_paths_gtdb.entry((tax_str, leaf_name)).or_insert(0) += cnt;
            }
        }
    }

    // Derived dominant phylum/class + diversity (Kraken preferred, GTDB fallback)
    let use_kraken = !sb.phylum_kraken.is_empty();
    let prim_phylum = if use_kraken { &sb.phylum_kraken } else { &sb.phylum_gtdb };
    let prim_class = if !sb.class_kraken.is_empty() {
        &sb.class_kraken
    } else {
        &sb.class_gtdb
    };
    let prim_c2p = if use_kraken { &class_to_phylum_k } else { &class_to_phylum_g };
    sb.diversity = shannon_diversity(prim_phylum);
    if let Some((dom_c, _)) = prim_class.iter().max_by_key(|&(_, &v)| v) {
        sb.dominant_class = Some(dom_c.clone());
        if let Some(p) = prim_c2p.get(dom_c) {
            sb.dominant_phylum = Some(p.clone());
        } else if let Some((dom_p, _)) = prim_phylum.iter().max_by_key(|&(_, &v)| v) {
            sb.dominant_phylum = Some(dom_p.clone());
        }
    } else if let Some((dom_p, _)) = prim_phylum.iter().max_by_key(|&(_, &v)| v) {
        sb.dominant_phylum = Some(dom_p.clone());
    }

    // 4. Functional annotation summary
    if db.table_exists("prokka_annotations") {
        if let Ok(mut st) = db.prepare("SELECT ftype, COUNT(*) FROM prokka_annotations GROUP BY ftype") {
            while let Ok(true) = st.step_row() {
                let ft = st.col_string(0);
                let cnt = st.col_i64(1);
                match ft.as_str() {
                    "CDS" => sb.function.cds_count += cnt,
                    "rRNA" => sb.function.rrna_count += cnt,
                    "tRNA" => sb.function.trna_count += cnt,
                    _ => {}
                }
            }
        }
        sb.function.n_genes =
            sb.function.cds_count + sb.function.rrna_count + sb.function.trna_count;
        if sb.function.cds_count > 0 {
            let hyp = db
                .query_i64(
                    "SELECT COUNT(*) FROM prokka_annotations \
                     WHERE ftype = 'CDS' AND product LIKE '%hypothetical%'",
                )
                .unwrap_or(0);
            sb.function.hypothetical_pct =
                ((hyp as f64 / sb.function.cds_count as f64) * 1000.0).round() / 10.0;
        }
        if let Ok(mut st) = db.prepare(
            "SELECT ec_number, COUNT(*) AS cnt FROM prokka_annotations \
             WHERE ec_number IS NOT NULL AND ec_number != '' \
             GROUP BY ec_number ORDER BY cnt DESC LIMIT 100",
        ) {
            while let Ok(true) = st.step_row() {
                sb.function.ec_counts.push((st.col_string(0), st.col_i64(1)));
            }
        }
        if let Ok(mut st) = db.prepare(
            "SELECT cog, COUNT(*) AS cnt FROM prokka_annotations \
             WHERE cog IS NOT NULL AND cog != '' \
             GROUP BY cog ORDER BY cnt DESC LIMIT 50",
        ) {
            while let Ok(true) = st.step_row() {
                sb.function.cog_counts.push((st.col_string(0), st.col_i64(1)));
            }
        }
    }

    // 5. Reference mappings (primary mapped alignments only; exclude unmapped/secondary/supplementary)
    if db.table_exists("mapping") {
        if let Ok(mut st) = db.prepare(
            "SELECT reference, qname, COALESCE(identity_pct, 0.0), COALESCE(mapq, 0), rname, pos \
             FROM mapping WHERE reference IS NOT NULL AND (flag IS NULL OR (flag & 2308) = 0)",
        ) {
            while let Ok(true) = st.step_row() {
                sb.mappings.push(MappingHitLight {
                    reference: st.col_string(0),
                    qname: st.col_string(1),
                    identity_pct: st.col_f64(2),
                    mapq: st.col_i64(3),
                    rname: st.col_string(4),
                    pos: st.col_i64(5),
                });
            }
        }
    }
    if db.table_exists("import_log") {
        sb.mapped_files_count = db
            .query_i64("SELECT COUNT(*) FROM import_log WHERE filename LIKE 'map/%'")
            .unwrap_or(0);
    }

    // 6. Protein-DB / pollutant search summary (exact POLLUTANT_COUNT_SQL semantics)
    if db.table_exists("protein_db_searches") && db.table_exists("protein_hits") {
        if let Ok(mut st) = db.prepare(
            "SELECT db, COALESCE(SUM(n_proteins), 0), MAX(params) \
             FROM protein_db_searches GROUP BY db",
        ) {
            while let Ok(true) = st.step_row() {
                sb.protein_searches.push(ProteinSearchInfo {
                    db: st.col_string(0),
                    n_proteins: st.col_i64(1),
                    params: st.col_opt_string(2).unwrap_or_default(),
                });
            }
        }

        // Load best target per (db, chunk, gene_id) by max score
        let mut best: HashMap<(String, String, String), (String, f64)> = HashMap::new();
        if let Ok(mut st) = db.prepare(
            "SELECT db, chunk, gene_id, target, COALESCE(score, -1e30) FROM protein_hits",
        ) {
            while let Ok(true) = st.step_row() {
                let db_n = st.col_string(0);
                let ch = st.col_string(1);
                let gid = st.col_string(2);
                let tgt = st.col_string(3);
                let sc = st.col_f64(4);
                let key = (db_n, ch, gid);
                match best.get(&key) {
                    Some((_, prev_sc)) if *prev_sc >= sc => {}
                    _ => {
                        best.insert(key, (tgt, sc));
                    }
                }
            }
        }

        if !best.is_empty() {
            // Load protein_db_annot
            let mut annot_map: HashMap<(String, String), (String, String, String)> = HashMap::new();
            if db.table_exists("protein_db_annot") {
                if let Ok(mut st) =
                    db.prepare("SELECT db, target, gene, category, pathway FROM protein_db_annot")
                {
                    while let Ok(true) = st.step_row() {
                        annot_map.insert(
                            (st.col_string(0), st.col_string(1)),
                            (st.col_string(2), st.col_string(3), st.col_string(4)),
                        );
                    }
                }
            }

            // Place gene_id -> read_id via locus_index -> read_contig_map
            let mut locus_to_read: HashMap<String, String> = HashMap::new();
            if db.table_exists("locus_index") {
                let sql = if db.table_exists("read_contig_map") {
                    "SELECT l.locus_tag, COALESCE(m.read_id, l.seqid) \
                     FROM locus_index l LEFT JOIN read_contig_map m ON m.contig_id = l.seqid"
                } else {
                    "SELECT locus_tag, seqid FROM locus_index"
                };
                if let Ok(mut st) = db.prepare(sql) {
                    while let Ok(true) = st.step_row() {
                        locus_to_read
                            .entry(st.col_string(0))
                            .or_insert_with(|| st.col_string(1));
                    }
                }
            }

            // Build distinct (db, target, read_id) occurrences
            let mut occ_set: HashSet<(String, String, String)> = HashSet::new();
            for ((db_n, ch, gid), (tgt, _)) in &best {
                let rid = locus_to_read
                    .get(gid)
                    .cloned()
                    .unwrap_or_else(|| format!("{}:{}", ch, gid));
                occ_set.insert((db_n.clone(), tgt.clone(), rid));
            }

            // Suppress `_nomotif` targets when the read also carries the motif-confirmed target
            let mut filtered_occ: Vec<(String, String, String, String, String, String)> = Vec::new();
            for (db_n, tgt, rid) in &occ_set {
                if let Some(base_tgt) = tgt.strip_suffix("_nomotif") {
                    if occ_set.contains(&(db_n.clone(), base_tgt.to_string(), rid.clone())) {
                        continue;
                    }
                }
                let (gene, cat, pw) = match annot_map.get(&(db_n.clone(), tgt.clone())) {
                    Some((g, c, p)) => (
                        if g.is_empty() { tgt.clone() } else { g.clone() },
                        if c.is_empty() { "Unassigned".to_string() } else { c.clone() },
                        if p.is_empty() { "Unassigned".to_string() } else { p.clone() },
                    ),
                    None => (tgt.clone(), "Unassigned".to_string(), "Unassigned".to_string()),
                };
                filtered_occ.push((db_n.clone(), cat, pw, gene, rid.clone(), tgt.clone()));
            }

            // Count distinct read_id per (db, category, pathway, gene)
            let mut feat_reads: BTreeMap<(String, String, String, String), HashSet<String>> =
                BTreeMap::new();
            let mut db_gene_reads: HashMap<(String, String), HashSet<String>> = HashMap::new();
            for (db_n, cat, pw, gene, rid, _) in &filtered_occ {
                feat_reads
                    .entry((db_n.clone(), cat.clone(), pw.clone(), gene.clone()))
                    .or_default()
                    .insert(rid.clone());
                db_gene_reads
                    .entry((db_n.clone(), gene.clone()))
                    .or_default()
                    .insert(rid.clone());
            }
            for ((db_n, cat, pw, gene), rset) in feat_reads {
                sb.pollutant_counts.push(PollutantGeneCount {
                    db: db_n,
                    category: cat,
                    pathway: pw,
                    gene,
                    count: rset.len() as i64,
                });
            }

            // Same-read pairs (e.g. Hg-MATE hgcA + hgcB)
            for &(pdb, ga, gb, cat, pw, label) in &POLLUTANT_PAIRS {
                if let (Some(ra), Some(rb)) = (
                    db_gene_reads.get(&(pdb.to_string(), ga.to_string())),
                    db_gene_reads.get(&(pdb.to_string(), gb.to_string())),
                ) {
                    let inter = ra.intersection(rb).count() as i64;
                    if inter > 0 {
                        sb.pollutant_pair_counts.push((
                            pdb.to_string(),
                            cat.to_string(),
                            pw.to_string(),
                            label.to_string(),
                            inter,
                        ));
                    }
                }
            }

            // Carrier taxonomy breakdown for POLLUTANT_CARRIER_GENES
            let mut need_rids: HashSet<String> = HashSet::new();
            for &(cdb, cgene) in &POLLUTANT_CARRIER_GENES {
                if let Some(rset) = db_gene_reads.get(&(cdb.to_string(), cgene.to_string())) {
                    need_rids.extend(rset.iter().cloned());
                }
            }
            if !need_rids.is_empty() {
                let mut sk_lin: HashMap<String, String> = HashMap::new();
                if db.table_exists("sendsketch") {
                    if let Ok(mut st) =
                        db.prepare("SELECT read_id, lineage FROM sendsketch WHERE status = 'C'")
                    {
                        while let Ok(true) = st.step_row() {
                            let rid = st.col_string(0);
                            if need_rids.contains(&rid) {
                                sk_lin.entry(rid).or_insert_with(|| st.col_string(1));
                            }
                        }
                    }
                }
                let mut kr_nm: HashMap<String, String> = HashMap::new();
                if db.table_exists("kraken") {
                    if let Ok(mut st) = db.prepare("SELECT seqid, taxa_name FROM kraken") {
                        while let Ok(true) = st.step_row() {
                            let rid = st.col_string(0);
                            if need_rids.contains(&rid) {
                                kr_nm.entry(rid).or_insert_with(|| st.col_string(1));
                            }
                        }
                    }
                }
                for &(cdb, cgene) in &POLLUTANT_CARRIER_GENES {
                    if let Some(rset) = db_gene_reads.get(&(cdb.to_string(), cgene.to_string())) {
                        let mut taxa_map: BTreeMap<String, i64> = BTreeMap::new();
                        for rid in rset {
                            let mut label: Option<String> = None;
                            if let Some(lin) = sk_lin.get(rid) {
                                let parsed = parse_gtdb_lineage(lin);
                                for rk in ["G", "F", "O", "C", "P"] {
                                    if let Some((_, nm)) = parsed.iter().find(|(r, _)| r == rk) {
                                        label = Some(if rk == "G" {
                                            nm.clone()
                                        } else {
                                            format!("{} ({})", nm, rk.to_lowercase())
                                        });
                                        break;
                                    }
                                }
                            }
                            if label.is_none() {
                                if let Some(kn) = kr_nm.get(rid) {
                                    let clean = clean_kraken_carrier_name(kn);
                                    if !clean.is_empty() && clean != "unclassified" && clean != "root"
                                    {
                                        label = Some(format!("{} (kraken)", clean));
                                    }
                                }
                            }
                            *taxa_map
                                .entry(label.unwrap_or_else(|| "Unclassified".to_string()))
                                .or_insert(0) += 1;
                        }
                        if !taxa_map.is_empty() {
                            sb.pollutant_carriers
                                .insert(format!("{}|{}", cdb, cgene), taxa_map);
                        }
                    }
                }
            }
        }
    }

    // 7. Chunk progression
    if db.table_exists("chunks") {
        if let Ok(mut st) = db.prepare(
            "SELECT chunk_id, n_reads, total_bases, n_classified, n_sketch_classified, \
             n_genes, n_mappings, n_protein_hits \
             FROM chunks ORDER BY chunk_id",
        ) {
            while let Ok(true) = st.step_row() {
                sb.chunks.push(ChunkRow {
                    chunk_id: st.col_string(0),
                    n_reads: st.col_i64(1),
                    total_bases: st.col_i64(2),
                    n_classified: st.col_i64(3),
                    n_sketch_classified: st.col_i64(4),
                    n_genes: st.col_i64(5),
                    n_mappings: st.col_i64(6),
                    n_protein_hits: st.col_i64(7),
                });
            }
        }
    }

    Ok(sb)
}

fn compute_grid_layout(samples: &[&SampleBundle]) -> BTreeMap<String, [f64; 2]> {
    let mut ordered: Vec<&SampleBundle> = samples.to_vec();
    ordered.sort_by(|a, b| {
        let ta = a.start_time.as_deref().unwrap_or("9999");
        let tb = b.start_time.as_deref().unwrap_or("9999");
        ta.cmp(tb)
            .then_with(|| a.flowcell.cmp(&b.flowcell))
            .then_with(|| a.barcode.cmp(&b.barcode))
    });
    let n = ordered.len();
    let mut grid = BTreeMap::new();
    if n == 0 {
        return grid;
    }
    let cols = (n as f64).sqrt().ceil() as usize;
    let rows = (n + cols - 1) / cols;
    for (i, s) in ordered.iter().enumerate() {
        let r = (i / cols) as f64;
        let c = (i % cols) as f64;
        let x = (c - (cols as f64) / 2.0) * 2.0;
        let y = -(r - (rows as f64) / 2.0) * 2.0;
        grid.insert(s.id.clone(), [x, y]);
    }
    grid
}

/// Pure-Rust deterministic 2D embedding (classical MDS via power iteration on doubly-centered
/// squared distance matrix) from `comparesketch` distances TSV when `n >= 3`.
fn compute_sketch_embedding(
    sketch_distances_path: &Path,
    sample_ids: &[String],
) -> Option<BTreeMap<String, [f64; 2]>> {
    if !sketch_distances_path.is_file() || sample_ids.len() < 3 {
        return None;
    }
    let text = fs::read_to_string(sketch_distances_path).ok()?;
    let mut name_to_sid: HashMap<String, &str> = HashMap::new();
    for sid in sample_ids {
        name_to_sid.insert(sid.replace(':', "_"), sid.as_str());
    }
    let mut id_list: Vec<&str> = sample_ids.iter().map(|s| s.as_str()).collect();
    id_list.sort();
    let n = id_list.len();
    let idx: HashMap<&str, usize> = id_list.iter().enumerate().map(|(i, &s)| (s, i)).collect();

    let mut dmat = vec![vec![100.0f64; n]; n];
    for i in 0..n {
        dmat[i][i] = 0.0;
    }
    let mut any_hit = false;
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = l.split('\t').collect();
        if parts.len() < 3 {
            continue;
        }
        let q = parts[0].trim_end_matches(".fa");
        let r = parts[1].trim_end_matches(".fa");
        let Ok(ani) = parts[2].trim().parse::<f64>() else {
            continue;
        };
        if let (Some(&qs), Some(&rs)) = (name_to_sid.get(q), name_to_sid.get(r)) {
            if qs != rs {
                let i = idx[qs];
                let j = idx[rs];
                let dist = (100.0 - ani).max(0.0);
                if dist < dmat[i][j] {
                    dmat[i][j] = dist;
                    dmat[j][i] = dist;
                    any_hit = true;
                }
            }
        }
    }
    if !any_hit {
        return None;
    }

    // Classical MDS: B = -0.5 * J * D^2 * J
    let mut d2 = vec![vec![0.0f64; n]; n];
    let mut row_mean = vec![0.0f64; n];
    let mut grand = 0.0f64;
    for i in 0..n {
        for j in 0..n {
            let v = dmat[i][j] * dmat[i][j];
            d2[i][j] = v;
            row_mean[i] += v;
        }
        row_mean[i] /= n as f64;
        grand += row_mean[i];
    }
    grand /= n as f64;

    let mut b = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            b[i][j] = -0.5 * (d2[i][j] - row_mean[i] - row_mean[j] + grand);
        }
    }

    // Power iteration for top 2 eigenvectors
    let mut vecs: Vec<(f64, Vec<f64>)> = Vec::new();
    for dim in 0..2 {
        let mut v: Vec<f64> = (0..n)
            .map(|i| (((i * 37 + dim * 101 + 7) % 97) as f64 - 48.0) / 48.0)
            .collect();
        for _ in 0..80 {
            let mut w = vec![0.0f64; n];
            for i in 0..n {
                let mut acc = 0.0;
                for j in 0..n {
                    acc += b[i][j] * v[j];
                }
                w[i] = acc;
            }
            for (_, prev) in &vecs {
                let dot: f64 = w.iter().zip(prev.iter()).map(|(a, p)| a * p).sum();
                for i in 0..n {
                    w[i] -= dot * prev[i];
                }
            }
            let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm < 1e-12 {
                break;
            }
            for i in 0..n {
                v[i] = w[i] / norm;
            }
        }
        let mut bw = vec![0.0f64; n];
        for i in 0..n {
            bw[i] = (0..n).map(|j| b[i][j] * v[j]).sum();
        }
        let eig: f64 = v.iter().zip(bw.iter()).map(|(a, c)| a * c).sum();
        vecs.push((eig.max(0.0), v));
    }

    let s0 = vecs[0].0.sqrt();
    let s1 = vecs[1].0.sqrt();
    let mut xs: Vec<f64> = (0..n).map(|i| vecs[0].1[i] * s0).collect();
    let mut ys: Vec<f64> = (0..n).map(|i| vecs[1].1[i] * s1).collect();
    let x_span = xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        - xs.iter().cloned().fold(f64::INFINITY, f64::min);
    let y_span = ys.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        - ys.iter().cloned().fold(f64::INFINITY, f64::min);
    if y_span > x_span {
        std::mem::swap(&mut xs, &mut ys);
    }

    let mut out = BTreeMap::new();
    for i in 0..n {
        out.insert(id_list[i].to_string(), [xs[i], ys[i]]);
    }
    Some(out)
}

fn normalize_barcode(raw: &str) -> Option<String> {
    let s = raw.trim().to_lowercase();
    let digits = s.strip_prefix("barcode").unwrap_or(&s);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let n: u32 = digits.parse().ok()?;
    Some(format!("barcode{:02}", n))
}

fn load_metadata(path: &Path) -> JsonVal {
    let Ok(text) = fs::read_to_string(path) else {
        return JsonVal::Obj(Vec::new());
    };
    let mut lines = text.lines();
    let Some(hdr_line) = lines.next() else {
        return JsonVal::Obj(Vec::new());
    };
    let header: Vec<String> = hdr_line
        .trim()
        .split('\t')
        .map(|h| match h.trim().to_lowercase().as_str() {
            "latitude" => "lat".to_string(),
            "longitude" | "long" | "lng" => "lon".to_string(),
            other => other.to_string(),
        })
        .collect();
    let fc_idx = header.iter().position(|h| h == "flowcell");
    let bc_idx = header.iter().position(|h| h == "barcode");
    let (Some(fi), Some(bi)) = (fc_idx, bc_idx) else {
        return JsonVal::Obj(Vec::new());
    };

    let mut map: BTreeMap<String, JsonVal> = BTreeMap::new();
    for line in lines {
        let fields: Vec<&str> = line.trim().split('\t').collect();
        let fc = fields.get(fi).map(|s| s.trim()).unwrap_or("");
        let bc = fields.get(bi).and_then(|s| normalize_barcode(s));
        let Some(bc_norm) = bc else {
            continue;
        };
        if fc.is_empty() {
            continue;
        }
        let key = format!("{}:{}", fc, bc_norm);
        let mut entries = Vec::new();
        for (i, col) in header.iter().enumerate() {
            if i == fi || i == bi {
                continue;
            }
            if let Some(&raw) = fields.get(i) {
                let v = raw.trim();
                if v.is_empty() {
                    continue;
                }
                if let Ok(f) = v.parse::<f64>() {
                    entries.push((col.clone(), JsonVal::Float(f)));
                } else {
                    entries.push((col.clone(), JsonVal::Str(v.to_string())));
                }
            }
        }
        map.insert(key, JsonVal::Obj(entries));
    }
    JsonVal::Obj(map.into_iter().collect())
}

#[derive(Debug, Clone)]
struct RefMeta {
    category: String,
    common_name: String,
    species: String,
    accession: String,
    notes: String,
    sub_cat: String,
    total_length: i64,
    contigs: Vec<(String, i64, i64)>, // (name, offset, length)
}

fn load_ref_meta(refs_dir: Option<&Path>, ref_name: &str) -> RefMeta {
    let mut rm = RefMeta {
        category: "AIS".to_string(),
        common_name: ref_name.to_string(),
        species: String::new(),
        accession: String::new(),
        notes: String::new(),
        sub_cat: "Markers".to_string(),
        total_length: 0,
        contigs: Vec::new(),
    };
    let Some(rdir) = refs_dir else {
        return rm;
    };
    let mdir = rdir.join(ref_name);
    if let Ok(text) = fs::read_to_string(mdir.join("meta.json")) {
        if let Ok(j) = parse_json(&text) {
            if let Some(raw_cat) = j.get("category").and_then(|v| v.as_str()) {
                let parts: Vec<&str> = raw_cat.splitn(2, '-').collect();
                let cat = parts[0].to_uppercase();
                if matches!(cat.as_str(), "AIS" | "HAB" | "SAR" | "POLLUTANT") {
                    rm.category = cat;
                }
                if parts.len() > 1 && !parts[1].is_empty() {
                    let mut chs = parts[1].chars();
                    if let Some(first) = chs.next() {
                        rm.sub_cat =
                            format!("{}{} markers", first.to_uppercase(), chs.as_str());
                    }
                }
            }
            if let Some(s) = j.get("common_name").and_then(|v| v.as_str()) {
                if !s.is_empty() {
                    rm.common_name = s.to_string();
                }
            }
            if let Some(s) = j.get("species").and_then(|v| v.as_str()) {
                rm.species = s.to_string();
            }
            if let Some(s) = j.get("accession").and_then(|v| v.as_str()) {
                rm.accession = s.to_string();
            }
            if let Some(s) = j.get("notes").and_then(|v| v.as_str()) {
                rm.notes = s.to_string();
            }
        }
    }
    if let Ok(text) = fs::read_to_string(mdir.join(format!("{}.contigs.json", ref_name))) {
        if let Ok(j) = parse_json(&text) {
            let mut sum_len = 0i64;
            if let Some(arr) = j.get("contigs").and_then(|v| v.as_arr()) {
                for c in arr {
                    let name = c.get("name").and_then(|v| v.as_str()).unwrap_or("").to_string();
                    let offset = c.get("offset").and_then(|v| v.as_i64()).unwrap_or(0);
                    let length = c.get("length").and_then(|v| v.as_i64()).unwrap_or(0);
                    sum_len += length;
                    rm.contigs.push((name, offset, length));
                }
            }
            rm.total_length = j.get("total_length").and_then(|v| v.as_i64()).unwrap_or(sum_len);
        }
    }
    rm
}

pub fn run_viz_export(cfg: &VizExportConfig) -> Result<VizExportStats, String> {
    let t0 = Instant::now();
    fs::create_dir_all(&cfg.output_dir).map_err(|e| e.to_string())?;

    let dbs = discover_sqlite_dbs(&[cfg.input.clone()], &cfg.db_name);
    if dbs.is_empty() {
        return Err(format!("No SQLite DBs named '{}' found under {:?}", cfg.db_name, cfg.input));
    }

    // Auto-detect mapping_refs marker file if omitted
    let mapping_refs_dir = cfg.mapping_refs_dir.clone().or_else(|| {
        let marker = cfg.input.join(".pipeline_state").join("mapping_refs");
        fs::read_to_string(marker)
            .ok()
            .map(|s| PathBuf::from(s.trim()))
            .filter(|p| p.is_dir())
    });

    // Query all barcode DBs in parallel
    let n_threads = cfg.threads.max(1).min(dbs.len());
    let next = AtomicUsize::new(0);
    let bundles_mtx: Mutex<Vec<Option<SampleBundle>>> =
        Mutex::new((0..dbs.len()).map(|_| None).collect());
    let err_mtx: Mutex<Option<String>> = Mutex::new(None);

    std::thread::scope(|scope| {
        for _ in 0..n_threads {
            scope.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= dbs.len() {
                    break;
                }
                match query_sample_bundle(&dbs[i]) {
                    Ok(b) => {
                        bundles_mtx.lock().unwrap()[i] = Some(b);
                    }
                    Err(e) => {
                        let mut eg = err_mtx.lock().unwrap();
                        if eg.is_none() {
                            *eg = Some(e);
                        }
                    }
                }
            });
        }
    });
    if let Some(e) = err_mtx.into_inner().unwrap() {
        return Err(e);
    }

    let all_bundles: Vec<SampleBundle> = bundles_mtx
        .into_inner()
        .unwrap()
        .into_iter()
        .flatten()
        .collect();
    let active: Vec<&SampleBundle> = all_bundles.iter().filter(|b| b.read_count > 0).collect();
    let sample_ids: Vec<String> = active.iter().map(|b| b.id.clone()).collect();

    let mut files_written = Vec::new();
    let mut write_out = |name: &str, content: &str| -> Result<(), String> {
        write_string_file(cfg.output_dir.join(name), content).map_err(|e| e.to_string())?;
        files_written.push(name.to_string());
        Ok(())
    };

    // --- 1. overview.json & samples.json ---
    let n_flowcells = active
        .iter()
        .map(|s| s.flowcell.as_str())
        .collect::<BTreeSet<_>>()
        .len();
    let total_reads: i64 = active.iter().map(|s| s.read_count).sum();
    let total_bases: i64 = active.iter().map(|s| s.total_bases).sum();
    let total_classified: i64 = active.iter().map(|s| s.n_classified).sum();
    let total_sketch_classified: i64 = active.iter().map(|s| s.n_sketch_classified).sum();
    let total_genes: i64 = active.iter().map(|s| s.n_genes).sum();
    let total_mappings: i64 = active.iter().map(|s| s.mappings.len() as i64).sum();
    let total_chunks: usize = active.iter().map(|s| s.chunks.len()).sum();

    let overview = JsonVal::Obj(vec![
        ("n_flowcells".into(), JsonVal::Int(n_flowcells as i64)),
        ("n_samples".into(), JsonVal::Int(active.len() as i64)),
        ("total_reads".into(), JsonVal::Int(total_reads)),
        ("total_bases".into(), JsonVal::Int(total_bases)),
    ]);
    write_out("overview.json", &overview.to_compact_string())?;

    let samples_json = JsonVal::Arr(
        active
            .iter()
            .map(|s| {
                let mut entries = vec![
                    ("id".into(), JsonVal::Str(s.id.clone())),
                    ("flowcell".into(), JsonVal::Str(s.flowcell.clone())),
                    ("barcode".into(), JsonVal::Str(s.barcode.clone())),
                    ("read_count".into(), JsonVal::Int(s.read_count)),
                    ("total_bases".into(), JsonVal::Int(s.total_bases)),
                    ("avg_length".into(), JsonVal::Float(s.avg_length)),
                    ("gc".into(), JsonVal::Float(s.gc)),
                    ("n_classified".into(), JsonVal::Int(s.n_classified)),
                    ("n_genes".into(), JsonVal::Int(s.n_genes)),
                ];
                if let Some(st) = s.start_time.as_ref() {
                    entries.push(("start_time".into(), JsonVal::Str(st.clone())));
                }
                entries.push(("diversity".into(), JsonVal::Float(s.diversity)));
                if let Some(dc) = s.dominant_class.as_ref() {
                    entries.push(("dominant_class".into(), JsonVal::Str(dc.clone())));
                }
                if let Some(dp) = s.dominant_phylum.as_ref() {
                    entries.push(("dominant_phylum".into(), JsonVal::Str(dp.clone())));
                }
                JsonVal::Obj(entries)
            })
            .collect(),
    );
    write_out("samples.json", &samples_json.to_compact_string())?;

    // --- 2. sample_tsne.json ---
    let grid = compute_grid_layout(&active);
    let tsne = cfg
        .sketch_distances_path
        .as_ref()
        .and_then(|p| compute_sketch_embedding(p, &sample_ids));
    let mut emb_entries = vec![(
        "grid".to_string(),
        JsonVal::Obj(
            grid.iter()
                .map(|(k, v)| {
                    (
                        k.clone(),
                        JsonVal::Arr(vec![JsonVal::Float(v[0]), JsonVal::Float(v[1])]),
                    )
                })
                .collect(),
        ),
    )];
    if let Some(tmap) = tsne {
        emb_entries.push((
            "tsne".to_string(),
            JsonVal::Obj(
                tmap.into_iter()
                    .map(|(k, v)| {
                        (
                            k,
                            JsonVal::Arr(vec![JsonVal::Float(v[0]), JsonVal::Float(v[1])]),
                        )
                    })
                    .collect(),
            ),
        ));
    }
    write_out("sample_tsne.json", &JsonVal::Obj(emb_entries).to_compact_string())?;

    // --- 3. sample_taxonomy.json & taxonomy_sunburst.json ---
    let mut all_sb_paths_k: HashMap<(String, String), f64> = HashMap::new();
    let mut all_sb_names_k: HashMap<String, String> = HashMap::new();
    let mut all_sb_paths_g: HashMap<(String, String), f64> = HashMap::new();
    let mut all_sb_names_g: HashMap<String, String> = HashMap::new();
    let mut sample_sb_k: HashMap<String, BTreeMap<String, i64>> = HashMap::new();
    let mut sample_sb_g: HashMap<String, BTreeMap<String, i64>> = HashMap::new();

    for s in &active {
        all_sb_names_k.extend(s.sb_names_kraken.iter().map(|(k, v)| (k.clone(), v.clone())));
        let tot_k: i64 = s.sb_paths_kraken.values().copied().sum();
        let den_k = tot_k.max(1) as f64;
        for (k, &v) in &s.sb_paths_kraken {
            *all_sb_paths_k.entry(k.clone()).or_insert(0.0) += (v as f64) / den_k;
        }
        sample_sb_k.insert(s.id.clone(), filter_sample_sunburst(&s.sb_paths_kraken, 0.001));

        all_sb_names_g.extend(s.sb_names_gtdb.iter().map(|(k, v)| (k.clone(), v.clone())));
        let tot_g: i64 = s.sb_paths_gtdb.values().copied().sum();
        let den_g = tot_g.max(1) as f64;
        for (k, &v) in &s.sb_paths_gtdb {
            *all_sb_paths_g.entry(k.clone()).or_insert(0.0) += (v as f64) / den_g;
        }
        sample_sb_g.insert(s.id.clone(), filter_sample_sunburst(&s.sb_paths_gtdb, 0.001));
    }

    let sunburst_k = build_taxonomy_sunburst(&all_sb_paths_k, &all_sb_names_k);
    let sunburst_g = build_taxonomy_sunburst(&all_sb_paths_g, &all_sb_names_g);
    let parents_k = build_taxonomy_parent_map(&all_sb_paths_k, &all_sb_names_k);
    let parents_g = build_taxonomy_parent_map(&all_sb_paths_g, &all_sb_names_g);

    let build_tax_branch = |parents: &BTreeMap<String, String>,
                            ranks: &HashMap<String, String>,
                            is_kraken: bool|
     -> JsonVal {
        let sorted_ranks: BTreeMap<&str, &str> =
            ranks.iter().map(|(k, v)| (k.as_str(), v.as_str())).collect();
        let mut samp_entries = Vec::with_capacity(active.len());
        for s in &active {
            let (ph, cl, dir_map) = if is_kraken {
                (
                    &s.phylum_kraken,
                    &s.class_kraken,
                    sample_sb_k.get(&s.id).unwrap(),
                )
            } else {
                (&s.phylum_gtdb, &s.class_gtdb, sample_sb_g.get(&s.id).unwrap())
            };
            samp_entries.push((
                s.id.clone(),
                JsonVal::Obj(vec![
                    ("phylum".into(), JsonVal::from_btree_i64(ph)),
                    ("class".into(), JsonVal::from_btree_i64(cl)),
                    ("direct".into(), JsonVal::from_btree_i64(dir_map)),
                ]),
            ));
        }
        JsonVal::Obj(vec![
            (
                "parents".into(),
                JsonVal::Obj(
                    parents
                        .iter()
                        .map(|(k, v)| (k.clone(), JsonVal::Str(v.clone())))
                        .collect(),
                ),
            ),
            (
                "ranks".into(),
                JsonVal::Obj(
                    sorted_ranks
                        .into_iter()
                        .map(|(k, v)| (k.to_string(), JsonVal::Str(v.to_string())))
                        .collect(),
                ),
            ),
            ("samples".into(), JsonVal::Obj(samp_entries)),
        ])
    };

    let sample_taxonomy = JsonVal::Obj(vec![
        ("kraken".into(), build_tax_branch(&parents_k, &all_sb_names_k, true)),
        ("gtdb".into(), build_tax_branch(&parents_g, &all_sb_names_g, false)),
    ]);
    write_out("sample_taxonomy.json", &sample_taxonomy.to_compact_string())?;

    let taxonomy_sunburst = JsonVal::Obj(vec![
        ("kraken".into(), sunburst_k.clone()),
        ("gtdb".into(), sunburst_g.clone()),
    ]);
    write_out("taxonomy_sunburst.json", &taxonomy_sunburst.to_compact_string())?;

    // --- 4. sample_function.json ---
    let sample_function = JsonVal::Obj(
        active
            .iter()
            .map(|s| {
                let ec_obj = JsonVal::Obj(
                    s.function
                        .ec_counts
                        .iter()
                        .map(|(k, v)| (k.clone(), JsonVal::Int(*v)))
                        .collect(),
                );
                (
                    s.id.clone(),
                    JsonVal::Obj(vec![
                        ("cds_count".into(), JsonVal::Int(s.function.cds_count)),
                        ("rrna_count".into(), JsonVal::Int(s.function.rrna_count)),
                        ("trna_count".into(), JsonVal::Int(s.function.trna_count)),
                        (
                            "hypothetical_pct".into(),
                            JsonVal::Float(s.function.hypothetical_pct),
                        ),
                        ("n_genes".into(), JsonVal::Int(s.function.n_genes)),
                        ("ec_counts".into(), ec_obj),
                    ]),
                )
            })
            .collect(),
    );
    write_out("sample_function.json", &sample_function.to_compact_string())?;

    // --- 5. metadata.json ---
    let metadata_val = match cfg.metadata_path.as_ref() {
        Some(p) => load_metadata(p),
        None => JsonVal::Obj(Vec::new()),
    };
    write_out("metadata.json", &metadata_val.to_compact_string())?;

    // --- 6. Per-reference mapping payloads (<cat>_<ref>.json) + combined mapping.json ---
    let mut all_refs: BTreeSet<String> = BTreeSet::new();
    for s in &all_bundles {
        for m in &s.mappings {
            all_refs.insert(m.reference.clone());
        }
    }
    let mut ref_metas: BTreeMap<String, RefMeta> = BTreeMap::new();
    for r in &all_refs {
        ref_metas.insert(r.clone(), load_ref_meta(mapping_refs_dir.as_deref(), r));
    }

    const ID_LO: f64 = 60.0;
    const ID_HI: f64 = 100.0;
    const ID_BINS: usize = 40;
    const POS_BINS: usize = 200;
    const HQ_BIN: usize = 30; // 90% - 60%

    let mut combined_mapping_refs = Vec::new();
    for r in &all_refs {
        let rm = &ref_metas[r];
        let contig_off: HashMap<&str, i64> =
            rm.contigs.iter().map(|(n, o, _)| (n.as_str(), *o)).collect();
        let use_pos = rm.total_length > 0;

        let mut counts_entries = Vec::new();
        let mut stats_entries = Vec::new();
        let mut ref_total_hits = 0i64;
        let mut ref_total_hq = 0i64;

        for s in &all_bundles {
            let hits: Vec<&MappingHitLight> =
                s.mappings.iter().filter(|m| &m.reference == r).collect();
            if hits.is_empty() {
                continue;
            }
            let n = hits.len() as i64;
            ref_total_hits += n;
            let mut sum_id = 0.0;
            let mut sum_mq = 0.0;
            let mut id_hist = [0i64; ID_BINS];
            let mut pos_hist = [0i64; POS_BINS];
            for h in &hits {
                sum_id += h.identity_pct;
                sum_mq += h.mapq as f64;
                let bi = ((h.identity_pct - ID_LO).floor() as isize).clamp(0, (ID_BINS - 1) as isize)
                    as usize;
                id_hist[bi] += 1;
                if use_pos {
                    let off = contig_off.get(h.rname.as_str()).copied().unwrap_or(0);
                    let gp = (off + h.pos) as f64;
                    let pi = ((gp / rm.total_length as f64) * POS_BINS as f64).floor() as isize;
                    let pi = pi.clamp(0, (POS_BINS - 1) as isize) as usize;
                    pos_hist[pi] += 1;
                }
            }
            let hq_hits: i64 = id_hist[HQ_BIN..].iter().sum();
            ref_total_hq += hq_hits;
            counts_entries.push((s.id.clone(), JsonVal::Int(n)));
            let mut st_obj = vec![
                ("n".into(), JsonVal::Int(n)),
                ("hq_hits".into(), JsonVal::Int(hq_hits)),
                ("mean_identity".into(), JsonVal::Float(sum_id / n as f64)),
                ("mean_mapq".into(), JsonVal::Float(sum_mq / n as f64)),
                (
                    "identity_hist".into(),
                    JsonVal::Arr(id_hist.iter().map(|&v| JsonVal::Int(v)).collect()),
                ),
            ];
            if use_pos {
                st_obj.push((
                    "pos_hist".into(),
                    JsonVal::Arr(pos_hist.iter().map(|&v| JsonVal::Int(v)).collect()),
                ));
            }
            stats_entries.push((s.id.clone(), JsonVal::Obj(st_obj)));
        }

        let mut payload = vec![
            ("counts".into(), JsonVal::Obj(counts_entries)),
            ("stats".into(), JsonVal::Obj(stats_entries)),
            (
                "identity_bins".into(),
                JsonVal::Obj(vec![
                    ("lo_pct".into(), JsonVal::Int(ID_LO as i64)),
                    ("hi_pct".into(), JsonVal::Int(ID_HI as i64)),
                    ("n".into(), JsonVal::Int(ID_BINS as i64)),
                ]),
            ),
        ];
        if use_pos {
            payload.push((
                "pos_bins".into(),
                JsonVal::Obj(vec![
                    ("n".into(), JsonVal::Int(POS_BINS as i64)),
                    ("total_length".into(), JsonVal::Int(rm.total_length)),
                    ("n_contigs".into(), JsonVal::Int(rm.contigs.len() as i64)),
                ]),
            ));
            if !rm.contigs.is_empty() && rm.contigs.len() <= 64 {
                payload.push((
                    "contigs".into(),
                    JsonVal::Arr(
                        rm.contigs
                            .iter()
                            .map(|(nm, off, len)| {
                                JsonVal::Obj(vec![
                                    ("name".into(), JsonVal::Str(nm.clone())),
                                    ("offset".into(), JsonVal::Int(*off)),
                                    ("length".into(), JsonVal::Int(*len)),
                                ])
                            })
                            .collect(),
                    ),
                ));
            }
        }
        let payload_val = JsonVal::Obj(payload);
        let fname = format!("{}_{}.json", rm.category.to_lowercase(), r);
        write_out(&fname, &payload_val.to_compact_string())?;

        combined_mapping_refs.push((
            r.clone(),
            JsonVal::Obj(vec![
                ("category".into(), JsonVal::Str(rm.category.clone())),
                ("total_hits".into(), JsonVal::Int(ref_total_hits)),
                ("total_hq_hits".into(), JsonVal::Int(ref_total_hq)),
                ("payload".into(), payload_val),
            ]),
        ));
    }

    // --- 7. pollutants.json ---
    let mut feat_idx: HashMap<(String, String, String, String), usize> = HashMap::new();
    let mut features: Vec<[String; 4]> = Vec::new();
    let mut dbs_meta: BTreeMap<String, (String, i64, BTreeSet<String>)> = BTreeMap::new();
    let mut out_poll_samples: BTreeMap<String, (BTreeMap<String, i64>, BTreeMap<usize, i64>)> =
        BTreeMap::new();
    let mut read_features: BTreeSet<usize> = BTreeSet::new();
    let mut carriers_out: BTreeMap<String, BTreeMap<String, BTreeMap<String, i64>>> =
        BTreeMap::new();

    let marker_refs: BTreeMap<&String, &RefMeta> = ref_metas
        .iter()
        .filter(|(_, m)| m.category == "POLLUTANT")
        .collect();

    for s in &active {
        let mut marker_counts: BTreeMap<String, i64> = BTreeMap::new();
        if !marker_refs.is_empty() {
            let mut per_ref_reads: HashMap<&str, HashSet<&str>> = HashMap::new();
            for m in &s.mappings {
                if m.identity_pct >= MARKER_MIN_IDENTITY && marker_refs.contains_key(&m.reference) {
                    per_ref_reads
                        .entry(m.reference.as_str())
                        .or_default()
                        .insert(m.qname.as_str());
                }
            }
            for (r, rset) in per_ref_reads {
                marker_counts.insert(r.to_string(), rset.len() as i64);
            }
        }
        if s.protein_searches.is_empty() && !(s.mapped_files_count > 0 && !marker_refs.is_empty()) {
            continue;
        }
        let mut n_prot: BTreeMap<String, i64> = BTreeMap::new();
        for ps in &s.protein_searches {
            n_prot.insert(ps.db.clone(), ps.n_proteins);
            let e = dbs_meta
                .entry(ps.db.clone())
                .or_insert_with(|| (ps.params.clone(), 0, BTreeSet::new()));
            e.1 += 1;
        }
        let mut counts: BTreeMap<usize, i64> = BTreeMap::new();
        for pg in &s.pollutant_counts {
            let key = (
                pg.db.clone(),
                pg.category.clone(),
                pg.pathway.clone(),
                pg.gene.clone(),
            );
            let idx = *feat_idx.entry(key.clone()).or_insert_with(|| {
                let id = features.len();
                features.push([key.0.clone(), key.1.clone(), key.2.clone(), key.3.clone()]);
                id
            });
            counts.insert(idx, pg.count);
            dbs_meta
                .entry(pg.db.clone())
                .or_insert_with(|| (String::new(), 0, BTreeSet::new()))
                .2
                .insert(pg.gene.clone());
        }
        for (pdb, cat, pw, label, n) in &s.pollutant_pair_counts {
            let key = (pdb.clone(), cat.clone(), pw.clone(), label.clone());
            let idx = *feat_idx.entry(key.clone()).or_insert_with(|| {
                let id = features.len();
                features.push([key.0.clone(), key.1.clone(), key.2.clone(), key.3.clone()]);
                read_features.insert(id);
                id
            });
            counts.insert(idx, *n);
        }
        for (ref_name, n) in &marker_counts {
            let rm = marker_refs[ref_name];
            let pw = if rm.species.is_empty() {
                ref_name.clone()
            } else {
                rm.species.clone()
            };
            let key = (
                MARKER_DB.to_string(),
                rm.sub_cat.clone(),
                pw,
                rm.common_name.clone(),
            );
            let idx = *feat_idx.entry(key.clone()).or_insert_with(|| {
                let id = features.len();
                features.push([key.0.clone(), key.1.clone(), key.2.clone(), key.3.clone()]);
                read_features.insert(id);
                id
            });
            counts.insert(idx, *n);
            dbs_meta
                .entry(MARKER_DB.to_string())
                .or_insert_with(|| {
                    (
                        format!("minimap2 map-ont, identity >= {}%", MARKER_MIN_IDENTITY),
                        0,
                        BTreeSet::new(),
                    )
                })
                .2
                .insert(rm.common_name.clone());
        }
        if !marker_refs.is_empty() && s.mapped_files_count > 0 {
            dbs_meta
                .entry(MARKER_DB.to_string())
                .or_insert_with(|| {
                    (
                        format!("minimap2 map-ont, identity >= {}%", MARKER_MIN_IDENTITY),
                        0,
                        BTreeSet::new(),
                    )
                })
                .1 += 1;
        }
        for (k, taxa_map) in &s.pollutant_carriers {
            carriers_out
                .entry(k.clone())
                .or_default()
                .insert(s.id.clone(), taxa_map.clone());
        }
        out_poll_samples.insert(s.id.clone(), (n_prot, counts));
    }

    let pollutants_payload = JsonVal::Obj(vec![
        (
            "features".into(),
            JsonVal::Arr(
                features
                    .iter()
                    .map(|f| JsonVal::Arr(f.iter().map(|s| JsonVal::Str(s.clone())).collect()))
                    .collect(),
            ),
        ),
        (
            "dbs".into(),
            JsonVal::Obj(
                dbs_meta
                    .iter()
                    .map(|(db, (params, ns, tgts))| {
                        (
                            db.clone(),
                            JsonVal::Obj(vec![
                                ("params".into(), JsonVal::Str(params.clone())),
                                ("n_samples".into(), JsonVal::Int(*ns)),
                                ("n_genes_hit".into(), JsonVal::Int(tgts.len() as i64)),
                            ]),
                        )
                    })
                    .collect(),
            ),
        ),
        (
            "samples".into(),
            JsonVal::Obj(
                out_poll_samples
                    .iter()
                    .map(|(sid, (np, cnts))| {
                        (
                            sid.clone(),
                            JsonVal::Obj(vec![
                                ("n_proteins".into(), JsonVal::from_btree_i64(np)),
                                (
                                    "counts".into(),
                                    JsonVal::Obj(
                                        cnts.iter()
                                            .map(|(k, &v)| (k.to_string(), JsonVal::Int(v)))
                                            .collect(),
                                    ),
                                ),
                            ]),
                        )
                    })
                    .collect(),
            ),
        ),
        (
            "read_features".into(),
            JsonVal::Arr(read_features.iter().map(|&i| JsonVal::Int(i as i64)).collect()),
        ),
        (
            "carriers".into(),
            JsonVal::Obj(
                carriers_out
                    .iter()
                    .map(|(k, smap)| {
                        (
                            k.clone(),
                            JsonVal::Obj(
                                smap.iter()
                                    .map(|(sid, tm)| (sid.clone(), JsonVal::from_btree_i64(tm)))
                                    .collect(),
                            ),
                        )
                    })
                    .collect(),
            ),
        ),
        (
            "markers".into(),
            JsonVal::Obj(
                marker_refs
                    .iter()
                    .map(|(&r, rm)| {
                        (
                            r.clone(),
                            JsonVal::Obj(vec![
                                ("label".into(), JsonVal::Str(rm.common_name.clone())),
                                ("species".into(), JsonVal::Str(rm.species.clone())),
                                ("category".into(), JsonVal::Str(rm.sub_cat.clone())),
                                ("accession".into(), JsonVal::Str(rm.accession.clone())),
                                ("notes".into(), JsonVal::Str(rm.notes.clone())),
                            ]),
                        )
                    })
                    .collect(),
            ),
        ),
    ]);
    if !out_poll_samples.is_empty() {
        write_out("pollutants.json", &pollutants_payload.to_compact_string())?;
    }

    // --- 8. Structured dashboard bundle: run_summary.json, barcodes.json, taxonomy.json, mapping.json, proteins.json, chunks.json ---
    let mut total_protein_hits = 0i64;
    for s in &active {
        for p in &s.pollutant_counts {
            total_protein_hits += p.count;
        }
    }
    let mean_len_all = if total_reads > 0 {
        ((total_bases as f64 / total_reads as f64) * 10.0).round() / 10.0
    } else {
        0.0
    };
    let run_summary = JsonVal::Obj(vec![
        ("schema_version".into(), JsonVal::Str("live-db-rs/1.0".into())),
        ("n_flowcells".into(), JsonVal::Int(n_flowcells as i64)),
        ("n_barcodes".into(), JsonVal::Int(active.len() as i64)),
        ("n_chunks".into(), JsonVal::Int(total_chunks as i64)),
        ("total_reads".into(), JsonVal::Int(total_reads)),
        ("total_bases".into(), JsonVal::Int(total_bases)),
        ("mean_read_length".into(), JsonVal::Float(mean_len_all)),
        ("total_kraken_classified".into(), JsonVal::Int(total_classified)),
        ("total_gtdb_classified".into(), JsonVal::Int(total_sketch_classified)),
        ("total_genes".into(), JsonVal::Int(total_genes)),
        ("total_mappings".into(), JsonVal::Int(total_mappings)),
        ("total_references".into(), JsonVal::Int(all_refs.len() as i64)),
        ("total_protein_gene_hits".into(), JsonVal::Int(total_protein_hits)),
        ("n_pollutant_features".into(), JsonVal::Int(features.len() as i64)),
    ]);
    write_out("run_summary.json", &run_summary.to_compact_string())?;

    let barcodes_bundle = JsonVal::Arr(
        active
            .iter()
            .map(|s| {
                let mut e = vec![
                    ("id".into(), JsonVal::Str(s.id.clone())),
                    ("flowcell".into(), JsonVal::Str(s.flowcell.clone())),
                    ("barcode".into(), JsonVal::Str(s.barcode.clone())),
                    ("read_count".into(), JsonVal::Int(s.read_count)),
                    ("total_bases".into(), JsonVal::Int(s.total_bases)),
                    ("avg_length".into(), JsonVal::Float(s.avg_length)),
                    ("gc".into(), JsonVal::Float(s.gc)),
                    ("n_classified".into(), JsonVal::Int(s.n_classified)),
                    ("n_gtdb_classified".into(), JsonVal::Int(s.n_sketch_classified)),
                    ("n_genes".into(), JsonVal::Int(s.n_genes)),
                    ("cds_count".into(), JsonVal::Int(s.function.cds_count)),
                    ("rrna_count".into(), JsonVal::Int(s.function.rrna_count)),
                    ("trna_count".into(), JsonVal::Int(s.function.trna_count)),
                    ("hypothetical_pct".into(), JsonVal::Float(s.function.hypothetical_pct)),
                    ("n_mappings".into(), JsonVal::Int(s.mappings.len() as i64)),
                    ("n_chunks".into(), JsonVal::Int(s.chunks.len() as i64)),
                    ("diversity".into(), JsonVal::Float(s.diversity)),
                ];
                if let Some(mq) = s.mean_q {
                    e.push(("mean_q".into(), JsonVal::Float(mq)));
                }
                if let Some(st) = s.start_time.as_ref() {
                    e.push(("start_time".into(), JsonVal::Str(st.clone())));
                }
                if let Some(dc) = s.dominant_class.as_ref() {
                    e.push(("dominant_class".into(), JsonVal::Str(dc.clone())));
                }
                if let Some(dp) = s.dominant_phylum.as_ref() {
                    e.push(("dominant_phylum".into(), JsonVal::Str(dp.clone())));
                }
                if let Some(g) = grid.get(&s.id) {
                    e.push((
                        "grid".into(),
                        JsonVal::Arr(vec![JsonVal::Float(g[0]), JsonVal::Float(g[1])]),
                    ));
                }
                JsonVal::Obj(e)
            })
            .collect(),
    );
    write_out("barcodes.json", &barcodes_bundle.to_compact_string())?;

    let lca_by_sample = JsonVal::Obj(
        active
            .iter()
            .map(|s| (s.id.clone(), JsonVal::from_btree_i64(&s.lca_ranks)))
            .collect(),
    );
    let taxonomy_bundle = JsonVal::Obj(vec![
        ("sample_taxonomy".into(), sample_taxonomy),
        ("sunburst".into(), taxonomy_sunburst),
        ("lca_ranks".into(), lca_by_sample),
    ]);
    write_out("taxonomy.json", &taxonomy_bundle.to_compact_string())?;

    let mapping_bundle = JsonVal::Obj(vec![
        ("n_references".into(), JsonVal::Int(all_refs.len() as i64)),
        ("total_hits".into(), JsonVal::Int(total_mappings)),
        ("references".into(), JsonVal::Obj(combined_mapping_refs)),
    ]);
    write_out("mapping.json", &mapping_bundle.to_compact_string())?;

    let proteins_bundle = JsonVal::Obj(vec![
        ("pollutants".into(), pollutants_payload),
        (
            "functional_summary".into(),
            JsonVal::Obj(
                active
                    .iter()
                    .map(|s| {
                        (
                            s.id.clone(),
                            JsonVal::Obj(vec![
                                ("cds_count".into(), JsonVal::Int(s.function.cds_count)),
                                ("rrna_count".into(), JsonVal::Int(s.function.rrna_count)),
                                ("trna_count".into(), JsonVal::Int(s.function.trna_count)),
                                ("hypothetical_pct".into(), JsonVal::Float(s.function.hypothetical_pct)),
                                (
                                    "ec_counts".into(),
                                    JsonVal::Obj(
                                        s.function
                                            .ec_counts
                                            .iter()
                                            .map(|(k, v)| (k.clone(), JsonVal::Int(*v)))
                                            .collect(),
                                    ),
                                ),
                                (
                                    "cog_counts".into(),
                                    JsonVal::Obj(
                                        s.function
                                            .cog_counts
                                            .iter()
                                            .map(|(k, v)| (k.clone(), JsonVal::Int(*v)))
                                            .collect(),
                                    ),
                                ),
                            ]),
                        )
                    })
                    .collect(),
            ),
        ),
    ]);
    write_out("proteins.json", &proteins_bundle.to_compact_string())?;

    // chunks.json with cumulative reads & bases per barcode
    let mut chunks_json = String::from("{\"barcodes\":{");
    for (si, s) in active.iter().enumerate() {
        if si > 0 {
            chunks_json.push(',');
        }
        push_json_str(&mut chunks_json, &s.id);
        chunks_json.push_str(":[");
        let mut cum_reads = 0i64;
        let mut cum_bases = 0i64;
        for (ci, c) in s.chunks.iter().enumerate() {
            cum_reads += c.n_reads;
            cum_bases += c.total_bases;
            if ci > 0 {
                chunks_json.push(',');
            }
            chunks_json.push_str("{\"chunk_id\":");
            push_json_str(&mut chunks_json, &c.chunk_id);
            use std::fmt::Write;
            let _ = write!(
                chunks_json,
                ",\"n_reads\":{},\"total_bases\":{},\"cum_reads\":{},\"cum_bases\":{},\"n_classified\":{},\"n_sketch_classified\":{},\"n_genes\":{},\"n_mappings\":{},\"n_protein_hits\":{}",
                c.n_reads,
                c.total_bases,
                cum_reads,
                cum_bases,
                c.n_classified,
                c.n_sketch_classified,
                c.n_genes,
                c.n_mappings,
                c.n_protein_hits
            );
            let cls_rate = if c.n_reads > 0 {
                (c.n_classified as f64 / c.n_reads as f64) * 100.0
            } else {
                0.0
            };
            chunks_json.push_str(",\"classified_pct\":");
            push_json_f64_round(&mut chunks_json, cls_rate, 2);
            chunks_json.push('}');
        }
        chunks_json.push(']');
    }
    chunks_json.push_str("},\"total_chunks\":");
    push_json_f64(&mut chunks_json, total_chunks as f64);
    chunks_json.push('}');
    write_out("chunks.json", &chunks_json)?;

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "[live-db-rs] viz-export: {} samples, {} reads ({:.2} Mb), {} refs, {} pollutant features, {} chunks, {} JSON files ({:.3}s)",
        active.len(),
        total_reads,
        total_bases as f64 / 1e6,
        all_refs.len(),
        features.len(),
        total_chunks,
        files_written.len(),
        elapsed
    );

    Ok(VizExportStats {
        n_samples: active.len(),
        total_reads,
        total_bases,
        n_refs: all_refs.len(),
        n_pollutant_features: features.len(),
        n_chunks: total_chunks,
        files_written,
        elapsed_secs: elapsed,
    })
}
