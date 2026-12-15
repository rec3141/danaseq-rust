//! Multi-run & multi-barcode aggregation (`47_merge_db.r` + `48_merge_all_db.r` + `49_kraken_table.r` replacement).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use crate::io::write_string_file;
use crate::json::{push_json_f64_round, push_json_str, JsonVal};
use crate::sqlite::SqliteDb;

#[derive(Debug, Clone)]
pub struct MergeRunsConfig {
    pub inputs: Vec<PathBuf>,
    pub output_dir: PathBuf,
    pub db_name: String,
    pub ranks: Vec<String>,
    pub threads: usize,
    pub filter_mode: String, // "none", "standard", "strict"
    pub min_reads: i64,
    pub min_rpm: f64,
    pub min_prevalence: f64,
    pub filter_contaminants: bool,
    pub merged_db: Option<PathBuf>,
}

#[derive(Debug, Clone)]
pub struct DiscoveredDb {
    pub project: String,
    pub flowcell: String,
    pub barcode: String,
    pub sample_id: String,
    pub db_path: PathBuf,
    pub barcode_dir: PathBuf,
}

#[derive(Debug, Clone, Default)]
pub struct TaxonSampleStat {
    pub rank: String,
    pub taxid: i64,
    pub name: String,
    pub taxonomy: String,
    pub reads: i64,
    pub direct: i64,
    pub bases: i64,
    pub mean_len: f64,
    pub mean_q: Option<f64>,
    pub rel_pct: f64,
    pub rpm: f64,
}

#[derive(Debug, Clone, Default)]
pub struct BarcodeRollup {
    pub project: String,
    pub flowcell: String,
    pub barcode: String,
    pub sample_id: String,
    pub total_reads: i64,
    pub total_bases: i64,
    pub mean_length: f64,
    pub mean_q: Option<f64>,
    pub n_classified: i64,
    pub n_genes: i64,
    pub n_mappings: i64,
    pub n_protein_hits: i64,
    pub lca_ranks: BTreeMap<String, i64>,
    pub taxa: Vec<TaxonSampleStat>,
}

#[derive(Debug, Clone)]
struct FilterLogEntry {
    step: String,
    taxa_before: usize,
    taxa_after: usize,
    reads_before: i64,
    reads_after: i64,
}

#[allow(dead_code)]
#[derive(Debug, Default, Clone)]
pub struct MergeRunsStats {
    pub n_barcodes: usize,
    pub n_taxa_rows: usize,
    pub n_matrices: usize,
    pub merged_db_rows: usize,
    pub elapsed_secs: f64,
}

/// Discover barcode SQLite DBs recursively (up to depth 4) under input paths.
pub fn discover_sqlite_dbs(inputs: &[PathBuf], db_name: &str) -> Vec<DiscoveredDb> {
    let mut found = Vec::new();
    let mut seen: BTreeSet<PathBuf> = BTreeSet::new();

    fn walk(dir: &Path, depth: usize, db_name: &str, out: &mut Vec<PathBuf>) {
        if depth > 4 {
            return;
        }
        let cand = dir.join(db_name);
        if cand.is_file() {
            out.push(cand);
            return;
        }
        let Ok(rd) = fs::read_dir(dir) else {
            return;
        };
        let mut children: Vec<PathBuf> =
            rd.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
        children.sort();
        for ch in children {
            let name = ch.file_name().and_then(|s| s.to_str()).unwrap_or("");
            if name.starts_with('.') || name == "viz" || name == "work" {
                continue;
            }
            walk(&ch, depth + 1, db_name, out);
        }
    }

    for inp in inputs {
        if inp.is_file() {
            if seen.insert(inp.clone()) {
                found.push(make_discovered(inp));
            }
        } else if inp.is_dir() {
            let mut paths = Vec::new();
            walk(inp, 0, db_name, &mut paths);
            for p in paths {
                if seen.insert(p.clone()) {
                    found.push(make_discovered(&p));
                }
            }
        }
    }
    found.sort_by(|a, b| a.sample_id.cmp(&b.sample_id));
    found
}

fn make_discovered(db_path: &Path) -> DiscoveredDb {
    let barcode_dir = db_path.parent().unwrap_or_else(|| Path::new(".")).to_path_buf();
    let barcode = barcode_dir
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("barcode00")
        .to_string();
    let flowcell = barcode_dir
        .parent()
        .and_then(|p| p.file_name())
        .and_then(|s| s.to_str())
        .unwrap_or("run")
        .to_string();
    let project = barcode_dir
        .parent()
        .and_then(|p| p.parent())
        .and_then(|p| p.file_name())
        .and_then(|s| s.to_str())
        .unwrap_or("default")
        .to_string();
    let sample_id = format!("{}:{}", flowcell, barcode);
    DiscoveredDb {
        project,
        flowcell,
        barcode,
        sample_id,
        db_path: db_path.to_path_buf(),
        barcode_dir,
    }
}

fn query_barcode_rollup(disc: &DiscoveredDb, rank_filter: &BTreeSet<String>) -> Result<BarcodeRollup, String> {
    let db = SqliteDb::open_readonly(&disc.db_path)?;
    let mut r = BarcodeRollup {
        project: disc.project.clone(),
        flowcell: disc.flowcell.clone(),
        barcode: disc.barcode.clone(),
        sample_id: disc.sample_id.clone(),
        ..Default::default()
    };

    // Total reads, bases, mean length, mean Q: prefer per-chunk reconciled `chunks`
    // totals so disjoint chunks with lengths-only vs annotation-only files all contribute.
    if db.table_exists("chunks") {
        let mut st = db.prepare("SELECT COALESCE(SUM(n_reads), 0), COALESCE(SUM(total_bases), 0) FROM chunks")?;
        if st.step_row()? {
            let c_reads = st.col_i64(0);
            let c_bases = st.col_i64(1);
            if c_reads > 0 {
                r.total_reads = c_reads;
                r.total_bases = c_bases;
                r.mean_length = (c_bases as f64) / (c_reads as f64);
            }
        }
    }
    if r.total_reads == 0 && db.table_exists("stats") {
        let mut st = db.prepare("SELECT COUNT(*), COALESCE(SUM(length), 0), COALESCE(AVG(length), 0.0) FROM stats")?;
        if st.step_row()? {
            r.total_reads = st.col_i64(0);
            r.total_bases = st.col_i64(1);
            r.mean_length = st.col_f64(2);
        }
    }
    if db.table_exists("read_lengths") {
        let mut st = db.prepare("SELECT COUNT(*), COALESCE(SUM(length), 0), COALESCE(AVG(length), 0.0), AVG(mean_q) FROM read_lengths")?;
        if st.step_row()? {
            let n = st.col_i64(0);
            if r.total_reads == 0 || (!db.table_exists("chunks") && n > r.total_reads) {
                r.total_reads = n;
                r.total_bases = st.col_i64(1);
                r.mean_length = st.col_f64(2);
            }
            r.mean_q = st.col_opt_f64(3);
        }
    }
    if db.table_exists("kraken") {
        r.n_classified = db.query_i64("SELECT COUNT(*) FROM kraken").unwrap_or(0);
    }
    if db.table_exists("prokka_annotations") {
        r.n_genes = db.query_i64("SELECT COUNT(*) FROM prokka_annotations").unwrap_or(0);
    }
    if db.table_exists("mapping") {
        r.n_mappings = db
            .query_i64("SELECT COUNT(*) FROM mapping WHERE flag IS NULL OR (flag & 2308) = 0")
            .unwrap_or(0);
    }
    if db.table_exists("protein_hits") {
        r.n_protein_hits = db.query_i64("SELECT COUNT(*) FROM protein_hits").unwrap_or(0);
    }

    // Per-taxid read length and mean_q stats from kraken JOIN read_lengths
    let mut taxid_read_stats: HashMap<i64, (i64, i64, f64, Option<f64>)> = HashMap::new();
    if db.table_exists("kraken") && db.table_exists("read_lengths") {
        if let Ok(mut st) = db.prepare(
            "SELECT k.taxid, COUNT(*), COALESCE(SUM(rl.length), 0), COALESCE(AVG(rl.length), 0.0), AVG(rl.mean_q) \
             FROM kraken k JOIN read_lengths rl ON rl.seqid = k.seqid \
             WHERE k.taxid IS NOT NULL GROUP BY k.taxid",
        ) {
            while let Ok(true) = st.step_row() {
                let tid = st.col_i64(0);
                taxid_read_stats.insert(
                    tid,
                    (st.col_i64(1), st.col_i64(2), st.col_f64(3), st.col_opt_f64(4)),
                );
            }
        }
    }

    // LCA rank breakdown and per-taxon clade/direct sums from krakenreport
    if db.table_exists("krakenreport") {
        let mut st_lca = db.prepare(
            "SELECT rank, COALESCE(SUM(direct), 0) FROM krakenreport GROUP BY rank",
        )?;
        let mut report_total_direct = 0i64;
        while st_lca.step_row()? {
            let rk = st_lca.col_string(0);
            let direct = st_lca.col_i64(1);
            report_total_direct += direct;
            let bucket = match rk.as_str() {
                "U" | "R" | "D" | "K" | "P" | "C" | "O" | "F" | "G" | "S" => rk,
                _ => "other".to_string(),
            };
            *r.lca_ranks.entry(bucket).or_insert(0) += direct;
        }

        let denom_reads = if r.total_reads > 0 {
            r.total_reads
        } else {
            report_total_direct.max(1)
        };

        let mut st_tax = db.prepare(
            "SELECT rank, taxid, name, MAX(taxonomy), COALESCE(SUM(reads), 0), COALESCE(SUM(direct), 0) \
             FROM krakenreport \
             GROUP BY rank, taxid, name",
        )?;
        while st_tax.step_row()? {
            let rank = st_tax.col_string(0);
            if !rank_filter.is_empty() && !rank_filter.contains(&rank) {
                continue;
            }
            let taxid = st_tax.col_i64(1);
            let name = st_tax.col_string(2).trim().to_string();
            let taxonomy = st_tax.col_string(3);
            let reads = st_tax.col_i64(4);
            let direct = st_tax.col_i64(5);
            if name.is_empty() || reads <= 0 {
                continue;
            }
            let (bases, mean_len, mean_q) = if let Some(&(_n, b, ml, mq)) = taxid_read_stats.get(&taxid) {
                if reads == _n {
                    (b, ml, mq)
                } else {
                    ((reads as f64 * ml).round() as i64, ml, mq)
                }
            } else {
                let ml = r.mean_length;
                ((reads as f64 * ml).round() as i64, ml, r.mean_q)
            };
            let rel_pct = (reads as f64 / denom_reads as f64) * 100.0;
            let rpm = (reads as f64 / denom_reads as f64) * 1_000_000.0;
            r.taxa.push(TaxonSampleStat {
                rank,
                taxid,
                name,
                taxonomy,
                reads,
                direct,
                bases,
                mean_len,
                mean_q,
                rel_pct,
                rpm,
            });
        }
    }

    Ok(r)
}

fn is_contaminant(name: &str, taxonomy: &str) -> bool {
    let nl = name.to_lowercase();
    let tl = taxonomy.to_lowercase();
    nl.contains("homo")
        || nl.contains("human")
        || nl.contains("unclassified")
        || tl.contains("root; unclassified")
}

/// Merge all barcode SQLite DBs into one unified SQLite DB (replaces `47_merge_db.r` & `48_merge_all_db.r`).
fn write_merged_sqlite(dbs: &[DiscoveredDb], out_path: &Path) -> Result<usize, String> {
    if out_path.exists() {
        let _ = fs::remove_file(out_path);
    }
    let dst = SqliteDb::open(out_path)?;
    dst.exec(
        "CREATE TABLE kraken (project TEXT, flowcell_src TEXT, barcode_src TEXT, seqid TEXT, taxid INTEGER, taxa_name TEXT);
         CREATE TABLE krakenreport (project TEXT, flowcell_src TEXT, barcode_src TEXT, percent REAL, reads INTEGER, direct INTEGER, rank TEXT, taxid INTEGER, name TEXT, level INTEGER, flowcell TEXT, barcode TEXT, taxonomy TEXT, rank_full TEXT);
         CREATE TABLE sendsketch (project TEXT, flowcell_src TEXT, barcode_src TEXT, read_id TEXT, status TEXT, ani REAL, ref_name TEXT, lineage TEXT);
         CREATE TABLE stats (project TEXT, flowcell_src TEXT, barcode_src TEXT, seqid TEXT, length INTEGER);
         CREATE TABLE prokka_annotations (project TEXT, flowcell_src TEXT, barcode_src TEXT, locus_tag TEXT, ftype TEXT, length_bp INTEGER, gene TEXT, ec_number TEXT, cog TEXT, product TEXT);
         CREATE TABLE mapping (project TEXT, flowcell_src TEXT, barcode_src TEXT, reference TEXT, qname TEXT, flag INTEGER, rname TEXT, pos INTEGER, mapq INTEGER, cigar TEXT, nm INTEGER, as_score INTEGER, de REAL, identity_pct REAL, aligned_len INTEGER);
         CREATE TABLE protein_hits (project TEXT, flowcell_src TEXT, barcode_src TEXT, db TEXT, chunk TEXT, gene_id TEXT, target TEXT, evalue REAL, score REAL, pident REAL, qcov REAL, scov REAL);
         CREATE TABLE chunks (project TEXT, flowcell_src TEXT, barcode_src TEXT, barcode TEXT, chunk_id TEXT, flowcell TEXT, n_reads INTEGER, total_bases INTEGER, n_classified INTEGER, n_sketch_classified INTEGER, n_genes INTEGER, n_mappings INTEGER, n_protein_hits INTEGER);",
    )?;

    let mut total_rows = 0usize;
    let tables = [
        ("kraken", 3),
        ("krakenreport", 11),
        ("sendsketch", 5),
        ("stats", 2),
        ("prokka_annotations", 7),
        ("mapping", 12),
        ("protein_hits", 9),
        ("chunks", 10),
    ];

    for disc in dbs {
        let escaped_path = disc.db_path.to_string_lossy().replace('\'', "''");
        dst.exec(&format!("ATTACH DATABASE '{}' AS src;", escaped_path))?;
        let src = SqliteDb::open_readonly(&disc.db_path)?;
        let p_esc = disc.project.replace('\'', "''");
        let f_esc = disc.flowcell.replace('\'', "''");
        let b_esc = disc.barcode.replace('\'', "''");

        dst.begin()?;
        let res = (|| -> Result<(), String> {
            for (tbl, _ncols) in &tables {
                if !src.table_exists(tbl) {
                    continue;
                }
                let n = src.query_i64(&format!("SELECT COUNT(*) FROM {}", tbl)).unwrap_or(0);
                if n == 0 {
                    continue;
                }
                dst.exec(&format!(
                    "INSERT INTO {} SELECT '{}', '{}', '{}', * FROM src.{};",
                    tbl, p_esc, f_esc, b_esc, tbl
                ))?;
                total_rows += n as usize;
            }
            Ok(())
        })();
        match res {
            Ok(()) => dst.commit()?,
            Err(e) => {
                dst.rollback();
                let _ = dst.exec("DETACH DATABASE src;");
                return Err(e);
            }
        }
        drop(src);
        dst.exec("DETACH DATABASE src;")?;
    }
    Ok(total_rows)
}

pub fn run_merge_runs(cfg: &MergeRunsConfig) -> Result<MergeRunsStats, String> {
    let t0 = Instant::now();
    fs::create_dir_all(&cfg.output_dir).map_err(|e| e.to_string())?;

    let dbs = discover_sqlite_dbs(&cfg.inputs, &cfg.db_name);
    if dbs.is_empty() {
        return Err(format!("No SQLite DBs named '{}' found under {:?}", cfg.db_name, cfg.inputs));
    }

    let rank_set: BTreeSet<String> = cfg.ranks.iter().cloned().collect();
    let n_threads = cfg.threads.max(1).min(dbs.len());
    let next = AtomicUsize::new(0);
    let rollups_mtx: Mutex<Vec<Option<BarcodeRollup>>> =
        Mutex::new((0..dbs.len()).map(|_| None).collect());
    let err_mtx: Mutex<Option<String>> = Mutex::new(None);

    std::thread::scope(|scope| {
        for _ in 0..n_threads {
            scope.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= dbs.len() {
                    break;
                }
                match query_barcode_rollup(&dbs[i], &rank_set) {
                    Ok(r) => {
                        rollups_mtx.lock().unwrap()[i] = Some(r);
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
    let rollups: Vec<BarcodeRollup> = rollups_mtx
        .into_inner()
        .unwrap()
        .into_iter()
        .flatten()
        .collect();

    // Optional merged SQLite DB
    let merged_db_rows = if let Some(mdb) = cfg.merged_db.as_ref() {
        write_merged_sqlite(&dbs, mdb)?
    } else {
        0
    };

    // 1. Write barcode_summary.tsv
    let mut bc_tsv = String::from(
        "sample_id\tproject\tflowcell\tbarcode\ttotal_reads\ttotal_bases\tmean_length\tmean_q\tn_classified\tclassified_pct\tn_genes\tn_mappings\tn_protein_hits\n",
    );
    for r in &rollups {
        use std::fmt::Write;
        let cls_pct = if r.total_reads > 0 {
            (r.n_classified as f64 / r.total_reads as f64) * 100.0
        } else {
            0.0
        };
        let mq = r.mean_q.map(|v| format!("{:.2}", v)).unwrap_or_default();
        let _ = writeln!(
            bc_tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{:.2}\t{}\t{}\t{}",
            r.sample_id,
            r.project,
            r.flowcell,
            r.barcode,
            r.total_reads,
            r.total_bases,
            r.mean_length,
            mq,
            r.n_classified,
            cls_pct,
            r.n_genes,
            r.n_mappings,
            r.n_protein_hits
        );
    }
    write_string_file(cfg.output_dir.join("barcode_summary.tsv"), &bc_tsv)
        .map_err(|e| e.to_string())?;

    // 2. Write lca_rank_breakdown.tsv
    let lca_cols = ["U", "R", "D", "K", "P", "C", "O", "F", "G", "S", "other"];
    let mut lca_tsv = format!("sample_id\t{}\n", lca_cols.join("\t"));
    for r in &rollups {
        use std::fmt::Write;
        let _ = write!(lca_tsv, "{}", r.sample_id);
        for c in &lca_cols {
            let v = r.lca_ranks.get(*c).copied().unwrap_or(0);
            let _ = write!(lca_tsv, "\t{}", v);
        }
        lca_tsv.push('\n');
    }
    write_string_file(cfg.output_dir.join("lca_rank_breakdown.tsv"), &lca_tsv)
        .map_err(|e| e.to_string())?;

    // 3. Apply optional 49_kraken_table.r quality filters and flatten taxon rows
    let mut flat: Vec<(&BarcodeRollup, &TaxonSampleStat)> = Vec::new();
    for r in &rollups {
        for t in &r.taxa {
            flat.push((r, t));
        }
    }
    let mut filter_log: Vec<FilterLogEntry> = Vec::new();
    let count_reads = |rows: &[(&BarcodeRollup, &TaxonSampleStat)]| -> i64 {
        rows.iter().map(|(_, t)| t.reads).sum()
    };

    if cfg.filter_mode == "standard" || cfg.filter_mode == "strict" || cfg.min_reads > 0 {
        let min_r = if cfg.min_reads > 0 {
            cfg.min_reads
        } else if cfg.filter_mode == "strict" {
            20
        } else {
            5
        };
        let tb = flat.len();
        let rb = count_reads(&flat);
        flat.retain(|(_, t)| t.reads >= min_r);
        filter_log.push(FilterLogEntry {
            step: format!("Min {} reads", min_r),
            taxa_before: tb,
            taxa_after: flat.len(),
            reads_before: rb,
            reads_after: count_reads(&flat),
        });
    }
    if cfg.filter_contaminants || cfg.filter_mode == "standard" || cfg.filter_mode == "strict" {
        let tb = flat.len();
        let rb = count_reads(&flat);
        flat.retain(|(_, t)| !is_contaminant(&t.name, &t.taxonomy));
        filter_log.push(FilterLogEntry {
            step: "Remove contaminants".to_string(),
            taxa_before: tb,
            taxa_after: flat.len(),
            reads_before: rb,
            reads_after: count_reads(&flat),
        });
    }
    if cfg.min_rpm > 0.0 || cfg.filter_mode == "strict" {
        let min_rpm = if cfg.min_rpm > 0.0 { cfg.min_rpm } else { 10.0 };
        let tb = flat.len();
        let rb = count_reads(&flat);
        flat.retain(|(_, t)| t.rpm >= min_rpm);
        filter_log.push(FilterLogEntry {
            step: format!("Min {:.1} RPM", min_rpm),
            taxa_before: tb,
            taxa_after: flat.len(),
            reads_before: rb,
            reads_after: count_reads(&flat),
        });
    }
    if cfg.min_prevalence > 0.0 {
        let tb = flat.len();
        let rb = count_reads(&flat);
        let min_samples = ((rollups.len() as f64) * cfg.min_prevalence).ceil().max(1.0) as usize;
        let mut taxon_samples: HashMap<(&str, &str), BTreeSet<&str>> = HashMap::new();
        for (r, t) in &flat {
            taxon_samples
                .entry((t.rank.as_str(), t.name.as_str()))
                .or_default()
                .insert(r.sample_id.as_str());
        }
        flat.retain(|(_, t)| {
            taxon_samples
                .get(&(t.rank.as_str(), t.name.as_str()))
                .map(|s| s.len() >= min_samples)
                .unwrap_or(false)
        });
        filter_log.push(FilterLogEntry {
            step: format!("Min prevalence {:.2}", cfg.min_prevalence),
            taxa_before: tb,
            taxa_after: flat.len(),
            reads_before: rb,
            reads_after: count_reads(&flat),
        });
    }

    if !filter_log.is_empty() {
        let mut fl_tsv = String::from("step\ttaxa_before\ttaxa_after\treads_before\treads_after\n");
        for e in &filter_log {
            use std::fmt::Write;
            let _ = writeln!(
                fl_tsv,
                "{}\t{}\t{}\t{}\t{}",
                e.step, e.taxa_before, e.taxa_after, e.reads_before, e.reads_after
            );
        }
        write_string_file(cfg.output_dir.join("filter_log.tsv"), &fl_tsv)
            .map_err(|e| e.to_string())?;
    }

    // 4. Write long-format taxon_summary.tsv
    let mut tax_tsv = String::from(
        "sample_id\tflowcell\tbarcode\trank\ttaxid\ttaxon\treads\tdirect_reads\tbases\trel_pct\trpm\tmean_length\tmean_q\ttaxonomy\n",
    );
    for (r, t) in &flat {
        use std::fmt::Write;
        let mq = t.mean_q.map(|v| format!("{:.2}", v)).unwrap_or_default();
        let _ = writeln!(
            tax_tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.2}\t{:.1}\t{}\t{}",
            r.sample_id,
            r.flowcell,
            r.barcode,
            t.rank,
            t.taxid,
            t.name,
            t.reads,
            t.direct,
            t.bases,
            t.rel_pct,
            t.rpm,
            t.mean_len,
            mq,
            t.taxonomy
        );
    }
    write_string_file(cfg.output_dir.join("taxon_summary.tsv"), &tax_tsv)
        .map_err(|e| e.to_string())?;

    // 5. Build wide barcode × taxon matrices for each rank
    let sample_ids: Vec<&str> = rollups.iter().map(|r| r.sample_id.as_str()).collect();
    let mut matrices_json = String::from("{");
    let mut n_matrices = 0usize;

    for (ri, rank) in cfg.ranks.iter().enumerate() {
        // Aggregate (sample_id, taxon) -> (reads, rel_pct, rpm, bases)
        let mut taxa_totals: HashMap<&str, i64> = HashMap::new();
        let mut cell: HashMap<(&str, &str), (i64, f64, f64, i64)> = HashMap::new();
        for (r, t) in &flat {
            if &t.rank != rank {
                continue;
            }
            *taxa_totals.entry(t.name.as_str()).or_insert(0) += t.reads;
            let e = cell.entry((r.sample_id.as_str(), t.name.as_str())).or_insert((0, 0.0, 0.0, 0));
            e.0 += t.reads;
            e.1 += t.rel_pct;
            e.2 += t.rpm;
            e.3 += t.bases;
        }
        let mut taxa_cols: Vec<&str> = taxa_totals.keys().copied().collect();
        taxa_cols.sort_by(|a, b| {
            taxa_totals[b]
                .cmp(&taxa_totals[a])
                .then_with(|| a.cmp(b))
        });

        let rlow = rank.to_lowercase();
        let mut tsv_reads = format!("sample_id\t{}\n", taxa_cols.join("\t"));
        let mut tsv_rel = format!("sample_id\t{}\n", taxa_cols.join("\t"));
        let mut tsv_rpm = format!("sample_id\t{}\n", taxa_cols.join("\t"));
        let mut tsv_bases = format!("sample_id\t{}\n", taxa_cols.join("\t"));

        for &sid in &sample_ids {
            use std::fmt::Write;
            let _ = write!(tsv_reads, "{}", sid);
            let _ = write!(tsv_rel, "{}", sid);
            let _ = write!(tsv_rpm, "{}", sid);
            let _ = write!(tsv_bases, "{}", sid);
            for &tx in &taxa_cols {
                let (rd, rp, rpm, bs) = cell.get(&(sid, tx)).copied().unwrap_or((0, 0.0, 0.0, 0));
                let _ = write!(tsv_reads, "\t{}", rd);
                let _ = write!(tsv_rel, "\t{:.4}", rp);
                let _ = write!(tsv_rpm, "\t{:.2}", rpm);
                let _ = write!(tsv_bases, "\t{}", bs);
            }
            tsv_reads.push('\n');
            tsv_rel.push('\n');
            tsv_rpm.push('\n');
            tsv_bases.push('\n');
        }

        write_string_file(
            cfg.output_dir.join(format!("matrix_{}_reads.tsv", rlow)),
            &tsv_reads,
        )
        .map_err(|e| e.to_string())?;
        write_string_file(
            cfg.output_dir.join(format!("matrix_{}_relpct.tsv", rlow)),
            &tsv_rel,
        )
        .map_err(|e| e.to_string())?;
        write_string_file(
            cfg.output_dir.join(format!("matrix_{}_rpm.tsv", rlow)),
            &tsv_rpm,
        )
        .map_err(|e| e.to_string())?;
        write_string_file(
            cfg.output_dir.join(format!("matrix_{}_bases.tsv", rlow)),
            &tsv_bases,
        )
        .map_err(|e| e.to_string())?;
        n_matrices += 4;

        // Add rank block to merged_abundance.json
        if ri > 0 {
            matrices_json.push(',');
        }
        push_json_str(&mut matrices_json, rank);
        matrices_json.push_str(":{\"taxa\":[");
        for (ti, &tx) in taxa_cols.iter().enumerate() {
            if ti > 0 {
                matrices_json.push(',');
            }
            push_json_str(&mut matrices_json, tx);
        }
        matrices_json.push_str("],\"samples\":{");
        for (si, &sid) in sample_ids.iter().enumerate() {
            if si > 0 {
                matrices_json.push(',');
            }
            push_json_str(&mut matrices_json, sid);
            matrices_json.push_str(":{\"reads\":[");
            for (ti, &tx) in taxa_cols.iter().enumerate() {
                if ti > 0 {
                    matrices_json.push(',');
                }
                let rd = cell.get(&(sid, tx)).map(|v| v.0).unwrap_or(0);
                use std::fmt::Write;
                let _ = write!(matrices_json, "{}", rd);
            }
            matrices_json.push_str("],\"rel_pct\":[");
            for (ti, &tx) in taxa_cols.iter().enumerate() {
                if ti > 0 {
                    matrices_json.push(',');
                }
                let rp = cell.get(&(sid, tx)).map(|v| v.1).unwrap_or(0.0);
                push_json_f64_round(&mut matrices_json, rp, 4);
            }
            matrices_json.push_str("],\"bases\":[");
            for (ti, &tx) in taxa_cols.iter().enumerate() {
                if ti > 0 {
                    matrices_json.push(',');
                }
                let bs = cell.get(&(sid, tx)).map(|v| v.3).unwrap_or(0);
                use std::fmt::Write;
                let _ = write!(matrices_json, "{}", bs);
            }
            matrices_json.push_str("]}");
        }
        matrices_json.push_str("}}");
    }
    matrices_json.push('}');

    // 6. Write merged_abundance.json
    let barcodes_json = JsonVal::Arr(
        rollups
            .iter()
            .map(|r| {
                let mut entries = vec![
                    ("sample_id".into(), JsonVal::Str(r.sample_id.clone())),
                    ("project".into(), JsonVal::Str(r.project.clone())),
                    ("flowcell".into(), JsonVal::Str(r.flowcell.clone())),
                    ("barcode".into(), JsonVal::Str(r.barcode.clone())),
                    ("total_reads".into(), JsonVal::Int(r.total_reads)),
                    ("total_bases".into(), JsonVal::Int(r.total_bases)),
                    (
                        "mean_length".into(),
                        JsonVal::Float((r.mean_length * 10.0).round() / 10.0),
                    ),
                    ("n_classified".into(), JsonVal::Int(r.n_classified)),
                    ("n_genes".into(), JsonVal::Int(r.n_genes)),
                    ("n_mappings".into(), JsonVal::Int(r.n_mappings)),
                    ("n_protein_hits".into(), JsonVal::Int(r.n_protein_hits)),
                    ("lca_ranks".into(), JsonVal::from_btree_i64(&r.lca_ranks)),
                ];
                if let Some(mq) = r.mean_q {
                    entries.push(("mean_q".into(), JsonVal::Float((mq * 100.0).round() / 100.0)));
                }
                JsonVal::Obj(entries)
            })
            .collect(),
    );

    let total_reads_all: i64 = rollups.iter().map(|r| r.total_reads).sum();
    let total_bases_all: i64 = rollups.iter().map(|r| r.total_bases).sum();
    let merged_json = format!(
        "{{\"n_barcodes\":{},\"total_reads\":{},\"total_bases\":{},\"filter_mode\":{},\"barcodes\":{},\"matrices\":{}}}",
        rollups.len(),
        total_reads_all,
        total_bases_all,
        JsonVal::Str(cfg.filter_mode.clone()).to_compact_string(),
        barcodes_json.to_compact_string(),
        matrices_json
    );
    write_string_file(cfg.output_dir.join("merged_abundance.json"), &merged_json)
        .map_err(|e| e.to_string())?;

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "[live-db-rs] merge-runs: {} barcodes, {} taxon rows, {} wide matrices, merged_db_rows={} ({:.3}s)",
        rollups.len(),
        flat.len(),
        n_matrices,
        merged_db_rows,
        elapsed
    );

    Ok(MergeRunsStats {
        n_barcodes: rollups.len(),
        n_taxa_rows: flat.len(),
        n_matrices,
        merged_db_rows,
        elapsed_secs: elapsed,
    })
}
