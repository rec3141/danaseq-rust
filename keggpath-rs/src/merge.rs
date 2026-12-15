//! `merge` subcommand (`MERGE_ANNOTATIONS`): single-pass hash-join merger for
//! KOfamScan, eggNOG-mapper, dbCAN, Bakta/Prokka TSV, and GFF3 annotations.

use std::collections::BTreeSet;
use std::io::Write;

use crate::io::{
    extract_contig_id, fx_hashmap_with_capacity, normalize_ko, open_reader, open_writer,
    push_unique, trim_line_end, FxHashMap,
};

const SRC_KOFAM: u8 = 1 << 0;
const SRC_EMAPPER: u8 = 1 << 1;
const SRC_DBCAN: u8 = 1 << 2;
const SRC_BAKTA: u8 = 1 << 3;
const SRC_GFF: u8 = 1 << 4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MergeSchema {
    Unified,
    Danaseq,
}

#[derive(Debug, Clone)]
pub struct MergeArgs {
    pub kofamscan: Option<String>,
    pub emapper: Option<String>,
    pub dbcan: Option<String>,
    pub bakta: Option<String>,
    pub gff: Option<String>,
    pub output: String,
    pub schema: MergeSchema,
    pub dbcan_min_tools: usize,
    pub kofam_all: bool,
}

impl Default for MergeArgs {
    fn default() -> Self {
        Self {
            kofamscan: None,
            emapper: None,
            dbcan: None,
            bakta: None,
            gff: None,
            output: "-".to_string(),
            schema: MergeSchema::Unified,
            dbcan_min_tools: 2,
            kofam_all: false,
        }
    }
}

#[derive(Debug, Default)]
struct GeneRecord {
    gene_id: String,
    contig_id: String,
    kofam_ko: Vec<String>,
    emapper_ko_raw: String,
    extra_ko: Vec<String>,
    cog: String,
    gos: String,
    ec: Vec<String>,
    kegg_pathway: String,
    pfam: Vec<String>,
    cazy_dbcan: Vec<String>,
    cazy_other: Vec<String>,
    emapper_desc: String,
    bakta_product: String,
    kofam_desc: String,
    sources: u8,
}

impl GeneRecord {
    fn write_sources(&self, buf: &mut String) {
        let mut first = true;
        let items: [(u8, &str); 5] = [
            (SRC_KOFAM, "kofamscan"),
            (SRC_EMAPPER, "emapper"),
            (SRC_DBCAN, "dbcan"),
            (SRC_BAKTA, "bakta"),
            (SRC_GFF, "gff"),
        ];
        for (bit, name) in items {
            if self.sources & bit != 0 {
                if !first {
                    buf.push(',');
                }
                buf.push_str(name);
                first = false;
            }
        }
    }
}

/// Dense gene table backed by `FxHashMap<String, u32>` for zero-alloc lookups on existing IDs.
struct GeneStore {
    index: FxHashMap<String, u32>,
    records: Vec<GeneRecord>,
}

impl GeneStore {
    fn with_capacity(cap: usize) -> Self {
        Self {
            index: fx_hashmap_with_capacity(cap),
            records: Vec::with_capacity(cap),
        }
    }

    #[inline]
    fn get_or_insert(&mut self, gene_id: &str) -> &mut GeneRecord {
        if let Some(&idx) = self.index.get(gene_id) {
            return &mut self.records[idx as usize];
        }
        let idx = self.records.len() as u32;
        let owned = gene_id.to_owned();
        self.index.insert(owned.clone(), idx);
        let mut rec = GeneRecord::default();
        rec.gene_id = owned;
        self.records.push(rec);
        &mut self.records[idx as usize]
    }
}

pub fn parse_merge_args(args: &[String]) -> Result<MergeArgs, String> {
    let mut cfg = MergeArgs::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--kofamscan" => {
                i += 1;
                cfg.kofamscan = Some(require_arg(args, i, "--kofamscan")?);
            }
            "--emapper" => {
                i += 1;
                cfg.emapper = Some(require_arg(args, i, "--emapper")?);
            }
            "--dbcan" => {
                i += 1;
                cfg.dbcan = Some(require_arg(args, i, "--dbcan")?);
            }
            "--bakta" | "--prokka" => {
                i += 1;
                cfg.bakta = Some(require_arg(args, i, "--bakta")?);
            }
            "--gff" | "--gff3" => {
                i += 1;
                cfg.gff = Some(require_arg(args, i, "--gff")?);
            }
            "-o" | "--output" => {
                i += 1;
                cfg.output = require_arg(args, i, "--output")?;
            }
            "--schema" => {
                i += 1;
                let s = require_arg(args, i, "--schema")?;
                cfg.schema = match s.as_str() {
                    "unified" => MergeSchema::Unified,
                    "danaseq" => MergeSchema::Danaseq,
                    other => {
                        return Err(format!(
                            "Unknown --schema '{other}' (expected 'unified' or 'danaseq')"
                        ))
                    }
                };
            }
            "--dbcan-min-tools" => {
                i += 1;
                let v = require_arg(args, i, "--dbcan-min-tools")?;
                cfg.dbcan_min_tools = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --dbcan-min-tools: {v}"))?;
            }
            "--kofam-all" => {
                cfg.kofam_all = true;
            }
            "--threads" | "-t" => {
                i += 1;
                let _ = require_arg(args, i, "--threads")?;
            }
            "-h" | "--help" => {
                print_merge_help();
                std::process::exit(0);
            }
            other => return Err(format!("Unknown argument for merge: {other}")),
        }
        i += 1;
    }

    if cfg.kofamscan.is_none()
        && cfg.emapper.is_none()
        && cfg.dbcan.is_none()
        && cfg.bakta.is_none()
        && cfg.gff.is_none()
    {
        return Err(
            "At least one annotation input (--kofamscan, --emapper, --dbcan, --bakta, --gff) is required"
                .to_string(),
        );
    }

    Ok(cfg)
}

pub fn print_merge_help() {
    eprintln!(
        "Usage: keggpath-rs merge [OPTIONS]\n\
         \n\
         Merge KOfamScan, eggNOG-mapper, dbCAN, Bakta/Prokka TSV, and GFF3 annotations.\n\
         \n\
         Options:\n\
           --kofamscan <FILE>        KOfamScan detail-tsv or detail file (.gz supported)\n\
           --emapper <FILE>          eggNOG-mapper .emapper.annotations file (.gz supported)\n\
           --dbcan <FILE>            dbCAN overview.txt file (.gz supported)\n\
           --bakta <FILE>            Bakta or Prokka .tsv annotation file (.gz supported)\n\
           --gff <FILE>              Bakta or Prokka .gff3 file (.gz supported)\n\
           -o, --output <FILE>       Output TSV (default: stdout '-')\n\
           --schema <MODE>           Output schema: unified (default) or danaseq\n\
           --dbcan-min-tools <INT>   Minimum dbCAN agreeing tools (default: 2)\n\
           --kofam-all               Keep non-'*' KOfamScan rows as well\n\
           -h, --help                Show help"
    );
}

fn require_arg(args: &[String], idx: usize, flag: &str) -> Result<String, String> {
    args.get(idx)
        .cloned()
        .ok_or_else(|| format!("Missing value for {flag}"))
}

#[inline]
fn write_joined(buf: &mut String, items: &[String]) {
    for (i, item) in items.iter().enumerate() {
        if i > 0 {
            buf.push(',');
        }
        buf.push_str(item);
    }
}

/// Runs the `merge` subcommand.
pub fn run_merge(cfg: &MergeArgs) -> Result<usize, String> {
    let mut store = GeneStore::with_capacity(65536);

    if let Some(ref path) = cfg.bakta {
        let n = parse_bakta_or_prokka(path, &mut store)?;
        eprintln!("[INFO] Bakta/Prokka: {n} genes parsed");
    }
    if let Some(ref path) = cfg.gff {
        let n = parse_gff(path, &mut store)?;
        eprintln!("[INFO] GFF3: {n} CDS records parsed");
    }
    if let Some(ref path) = cfg.kofamscan {
        let n = parse_kofamscan(
            path,
            cfg.kofam_all,
            cfg.schema == MergeSchema::Danaseq,
            &mut store,
        )?;
        eprintln!("[INFO] KOfamScan: {n} proteins with KO assignments");
    }
    if let Some(ref path) = cfg.emapper {
        let n = parse_emapper(path, &mut store)?;
        eprintln!("[INFO] eggNOG-mapper: {n} proteins annotated");
    }
    if let Some(ref path) = cfg.dbcan {
        let n = parse_dbcan(path, cfg.dbcan_min_tools, &mut store)?;
        eprintln!("[INFO] dbCAN: {n} proteins with CAZyme assignments");
    }

    let total = store.records.len();
    let mut order: Vec<usize> = (0..total).collect();
    order.sort_unstable_by(|&a, &b| store.records[a].gene_id.cmp(&store.records[b].gene_id));
    eprintln!("[INFO] Total unique genes: {total}");

    let mut out = open_writer(&cfg.output)?;
    let mut line_buf = String::with_capacity(512);

    match cfg.schema {
        MergeSchema::Unified => {
            out.write_all(
                b"gene_id\tcontig_id\tko_ids\tcog\tpfam\tcazy\tec\tproduct\tsource\n",
            )
            .map_err(|e| format!("Write error: {e}"))?;

            let mut kos: Vec<&str> = Vec::with_capacity(8);
            let mut cazys: Vec<&str> = Vec::with_capacity(8);

            for idx in order {
                let rec = &store.records[idx];
                let contig = if rec.contig_id.is_empty() {
                    extract_contig_id(&rec.gene_id)
                } else {
                    rec.contig_id.as_str()
                };

                kos.clear();
                for k in &rec.kofam_ko {
                    if !kos.contains(&k.as_str()) {
                        kos.push(k.as_str());
                    }
                }
                if !rec.emapper_ko_raw.is_empty() {
                    for part in rec.emapper_ko_raw.split(',') {
                        if let Some(k) = normalize_ko(part) {
                            if !kos.contains(&k) {
                                kos.push(k);
                            }
                        }
                    }
                }
                for k in &rec.extra_ko {
                    if !kos.contains(&k.as_str()) {
                        kos.push(k.as_str());
                    }
                }

                cazys.clear();
                for c in &rec.cazy_dbcan {
                    if !cazys.contains(&c.as_str()) {
                        cazys.push(c.as_str());
                    }
                }
                for c in &rec.cazy_other {
                    if !cazys.contains(&c.as_str()) {
                        cazys.push(c.as_str());
                    }
                }

                let product = if !rec.emapper_desc.is_empty() {
                    rec.emapper_desc.as_str()
                } else if !rec.bakta_product.is_empty() {
                    rec.bakta_product.as_str()
                } else {
                    rec.kofam_desc.as_str()
                };

                line_buf.clear();
                line_buf.push_str(&rec.gene_id);
                line_buf.push('\t');
                line_buf.push_str(contig);
                line_buf.push('\t');
                for (i, k) in kos.iter().enumerate() {
                    if i > 0 {
                        line_buf.push(',');
                    }
                    line_buf.push_str(k);
                }
                line_buf.push('\t');
                line_buf.push_str(&rec.cog);
                line_buf.push('\t');
                write_joined(&mut line_buf, &rec.pfam);
                line_buf.push('\t');
                for (i, c) in cazys.iter().enumerate() {
                    if i > 0 {
                        line_buf.push(',');
                    }
                    line_buf.push_str(c);
                }
                line_buf.push('\t');
                write_joined(&mut line_buf, &rec.ec);
                line_buf.push('\t');
                line_buf.push_str(product);
                line_buf.push('\t');
                rec.write_sources(&mut line_buf);
                line_buf.push('\n');
                out.write_all(line_buf.as_bytes())
                    .map_err(|e| format!("Write error: {e}"))?;
            }
        }
        MergeSchema::Danaseq => {
            out.write_all(
                b"protein_id\tcontig_id\tKO\tCOG_category\tGOs\tEC\tKEGG_Pathway\tPFAMs\tCAZy\tdescription\n",
            )
            .map_err(|e| format!("Write error: {e}"))?;

            for idx in order {
                let rec = &store.records[idx];
                let contig = if rec.contig_id.is_empty() {
                    extract_contig_id(&rec.gene_id)
                } else {
                    rec.contig_id.as_str()
                };

                let ko_str: &str = if let Some(first) = rec.kofam_ko.first() {
                    first.as_str()
                } else if !rec.emapper_ko_raw.is_empty() {
                    rec.emapper_ko_raw.as_str()
                } else if let Some(first) = rec.extra_ko.first() {
                    first.as_str()
                } else {
                    ""
                };

                let desc = if !rec.emapper_desc.is_empty() {
                    rec.emapper_desc.as_str()
                } else {
                    rec.bakta_product.as_str()
                };

                line_buf.clear();
                line_buf.push_str(&rec.gene_id);
                line_buf.push('\t');
                line_buf.push_str(contig);
                line_buf.push('\t');
                line_buf.push_str(ko_str);
                line_buf.push('\t');
                line_buf.push_str(&rec.cog);
                line_buf.push('\t');
                line_buf.push_str(&rec.gos);
                line_buf.push('\t');
                write_joined(&mut line_buf, &rec.ec);
                line_buf.push('\t');
                line_buf.push_str(&rec.kegg_pathway);
                line_buf.push('\t');
                write_joined(&mut line_buf, &rec.pfam);
                line_buf.push('\t');
                write_joined(&mut line_buf, &rec.cazy_dbcan);
                line_buf.push('\t');
                line_buf.push_str(desc);
                line_buf.push('\n');
                out.write_all(line_buf.as_bytes())
                    .map_err(|e| format!("Write error: {e}"))?;
            }
        }
    }

    out.finish().map_err(|e| format!("Finalize error: {e}"))?;
    eprintln!("[INFO] Wrote {total} merged annotations to {}", cfg.output);
    Ok(total)
}

fn parse_kofamscan(
    path: &str,
    keep_all: bool,
    first_hit_only: bool,
    store: &mut GeneStore,
) -> Result<usize, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(256);
    let mut seen_proteins = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        let bytes = line.as_bytes();
        if bytes.is_empty() || bytes[0] == b'#' {
            continue;
        }
        // Fast skip non-significant lines when only '*' hits are kept.
        if !keep_all && !line.trim_start().starts_with('*') {
            continue;
        }

        let mut it = line.split('\t');
        let (sig, protein_id, ko, desc_opt) = match (
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
        ) {
            (Some(c0), Some(c1), Some(c2), Some(_), Some(_), _, c6) => {
                (c0.trim(), c1.trim(), c2.trim(), c6)
            }
            _ => {
                let mut ws = line.split_whitespace();
                let (Some(c0), Some(c1), Some(c2), Some(_), Some(_)) =
                    (ws.next(), ws.next(), ws.next(), ws.next(), ws.next())
                else {
                    continue;
                };
                let _ = ws.next();
                (c0, c1, c2, ws.next())
            }
        };

        if !keep_all && sig != "*" {
            continue;
        }
        if protein_id.is_empty() || ko.is_empty() {
            continue;
        }

        let rec = store.get_or_insert(protein_id);
        if rec.sources & SRC_KOFAM == 0 {
            seen_proteins += 1;
        }
        rec.sources |= SRC_KOFAM;

        if first_hit_only {
            if rec.kofam_ko.is_empty() {
                rec.kofam_ko.push(ko.to_owned());
                if let Some(d) = desc_opt {
                    if rec.kofam_desc.is_empty() {
                        rec.kofam_desc = d.trim().to_owned();
                    }
                }
            }
        } else {
            push_unique(&mut rec.kofam_ko, ko);
            if let Some(d) = desc_opt {
                if rec.kofam_desc.is_empty() {
                    rec.kofam_desc = d.trim().to_owned();
                }
            }
        }
    }

    Ok(seen_proteins)
}

fn parse_emapper(path: &str, store: &mut GeneStore) -> Result<usize, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut count = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        if line.starts_with('#') {
            continue;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }

        let mut it = line.split('\t');
        let c0 = match it.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        // Advance through columns 1..=20 without allocating a Vec.
        let mut cols = [""; 21];
        cols[0] = c0;
        let mut n_cols = 1usize;
        for slot in cols.iter_mut().skip(1) {
            match it.next() {
                Some(v) => {
                    *slot = v;
                    n_cols += 1;
                }
                None => break,
            }
        }
        if n_cols < 21 || c0.is_empty() {
            continue;
        }

        let rec = store.get_or_insert(c0);
        rec.sources |= SRC_EMAPPER;
        count += 1;

        if cols[6] != "-" && !cols[6].is_empty() {
            rec.cog.clear();
            rec.cog.push_str(cols[6]);
        }
        if cols[7] != "-" && !cols[7].is_empty() {
            rec.emapper_desc.clear();
            rec.emapper_desc.push_str(cols[7]);
        }
        if cols[9] != "-" && !cols[9].is_empty() {
            rec.gos.clear();
            rec.gos.push_str(cols[9]);
        }
        if cols[10] != "-" && !cols[10].is_empty() {
            for e in cols[10].split(',') {
                push_unique(&mut rec.ec, e);
            }
        }
        if cols[11] != "-" && !cols[11].is_empty() {
            rec.emapper_ko_raw.clear();
            rec.emapper_ko_raw.push_str(cols[11]);
        }
        if cols[12] != "-" && !cols[12].is_empty() {
            rec.kegg_pathway.clear();
            rec.kegg_pathway.push_str(cols[12]);
        }
        if cols[18] != "-" && !cols[18].is_empty() {
            for c in cols[18].split(',') {
                push_unique(&mut rec.cazy_other, c);
            }
        }
        if cols[20] != "-" && !cols[20].is_empty() {
            for p in cols[20].split(',') {
                push_unique(&mut rec.pfam, p);
            }
        }
    }

    Ok(count)
}

fn parse_dbcan(
    path: &str,
    min_tools: usize,
    store: &mut GeneStore,
) -> Result<usize, String> {
    let mut reader = open_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Read error in {path}: {e}"))?;
    if n == 0 {
        return Ok(0);
    }
    trim_line_end(&mut header);
    let cols: Vec<&str> = header.split('\t').collect();

    let idx_gene = cols.iter().position(|&c| c.trim() == "Gene ID");
    let idx_tools = cols.iter().position(|&c| c.trim() == "#ofTools");
    let tool_cols: Vec<usize> = ["HMMER", "dbCAN_hmm", "dbCAN_sub", "DIAMOND"]
        .iter()
        .filter_map(|&name| cols.iter().position(|&c| c.trim() == name))
        .collect();

    let (Some(idx_gene), Some(idx_tools)) = (idx_gene, idx_tools) else {
        return Err(format!(
            "dbCAN file {path} missing required 'Gene ID' or '#ofTools' header"
        ));
    };

    let mut line = String::with_capacity(256);
    let mut count = 0usize;
    let mut fams: BTreeSet<String> = BTreeSet::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }
        let mut parts_arr = [""; 12];
        let mut n_parts = 0usize;
        for p in line.split('\t') {
            if n_parts < parts_arr.len() {
                parts_arr[n_parts] = p;
                n_parts += 1;
            }
        }
        let parts = &parts_arr[..n_parts];
        if parts.len() <= idx_gene || parts.len() <= idx_tools {
            continue;
        }

        let gene_id = parts[idx_gene].trim();
        if gene_id.is_empty() {
            continue;
        }
        let n_tools: usize = match parts[idx_tools].trim().parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        if n_tools < min_tools {
            continue;
        }

        fams.clear();
        for &col_idx in &tool_cols {
            if let Some(&raw) = parts.get(col_idx) {
                let val = raw.trim();
                if !val.is_empty() && val != "-" {
                    for fam in val.split('+') {
                        let f = fam.trim();
                        if !f.is_empty() && f != "-" {
                            fams.insert(f.to_owned());
                        }
                    }
                }
            }
        }

        if !fams.is_empty() {
            let rec = store.get_or_insert(gene_id);
            rec.sources |= SRC_DBCAN;
            rec.cazy_dbcan.clear();
            rec.cazy_dbcan.extend(fams.iter().cloned());
            count += 1;
        }
    }

    Ok(count)
}

fn parse_bakta_or_prokka(path: &str, store: &mut GeneStore) -> Result<usize, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut is_prokka = false;
    let mut header_seen = false;
    let mut count = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }

        if line.starts_with('#') {
            if !header_seen {
                let lower = line.to_ascii_lowercase();
                if lower.contains("sequence id") && lower.contains("locus tag") {
                    header_seen = true;
                    is_prokka = false;
                }
            }
            continue;
        }

        if !header_seen {
            let lower = line.to_ascii_lowercase();
            if lower.starts_with("locus_tag\t") {
                header_seen = true;
                is_prokka = true;
                continue;
            }
            if lower.starts_with("sequence id\t") {
                header_seen = true;
                is_prokka = false;
                continue;
            }
            header_seen = true;
        }

        let mut it = line.split('\t');
        if is_prokka {
            let (Some(c0), Some(c1), Some(_), Some(_), Some(c4), Some(c5), Some(c6)) = (
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
            ) else {
                continue;
            };
            if !c1.trim().eq_ignore_ascii_case("CDS") {
                continue;
            }
            let gene_id = c0.trim();
            if gene_id.is_empty() {
                continue;
            }
            let rec = store.get_or_insert(gene_id);
            rec.sources |= SRC_BAKTA;
            count += 1;
            if !c4.trim().is_empty() {
                for ec in c4.split(',') {
                    push_unique(&mut rec.ec, ec);
                }
            }
            if !c5.trim().is_empty() && rec.cog.is_empty() {
                rec.cog = c5.trim().to_owned();
            }
            if !c6.trim().is_empty() && rec.bakta_product.is_empty() {
                rec.bakta_product = c6.trim().to_owned();
            }
        } else {
            // Bakta TSV: Sequence Id, Type, Start, Stop, Strand, Locus Tag, Gene, Product, DbXrefs
            let (Some(c0), Some(c1), Some(_), Some(_), Some(_), Some(c5), Some(_), Some(c7)) = (
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
                it.next(),
            ) else {
                continue;
            };
            if !c1.trim().eq_ignore_ascii_case("cds") {
                continue;
            }
            let locus_tag = c5.trim();
            if locus_tag.is_empty() {
                continue;
            }
            let c8 = it.next();

            let rec = store.get_or_insert(locus_tag);
            rec.sources |= SRC_BAKTA;
            count += 1;
            let contig_id = c0.trim();
            if rec.contig_id.is_empty() && !contig_id.is_empty() {
                rec.contig_id = contig_id.to_owned();
            }
            let product = c7.trim();
            if !product.is_empty() && rec.bakta_product.is_empty() {
                rec.bakta_product = product.to_owned();
            }
            if let Some(dbxrefs) = c8 {
                if !dbxrefs.is_empty() {
                    parse_dbxrefs(dbxrefs, rec);
                }
            }
        }
    }

    Ok(count)
}

fn parse_gff(path: &str, store: &mut GeneStore) -> Result<usize, String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(512);
    let mut count = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        let b = line.as_bytes();
        if b[0] == b'#' {
            if line.starts_with("##FASTA") {
                break;
            }
            continue;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }

        let mut it = line.split('\t');
        let Some(contig_id) = it.next() else { continue };
        let _ = it.next();
        let Some(ftype) = it.next() else { continue };
        if ftype != "CDS" {
            continue;
        }
        let attrs = match it.nth(5) {
            Some(a) => a,
            None => continue,
        };

        let mut id_attr = "";
        let mut locus_tag = "";
        let mut product = "";
        let mut dbxref = "";
        let mut ec_attr = "";
        let mut ko_attr = "";

        for kv in attrs.split(';') {
            if let Some((k, v)) = kv.split_once('=') {
                match k {
                    "ID" => id_attr = v,
                    "locus_tag" => locus_tag = v,
                    "product" => product = v,
                    "Dbxref" | "dbxref" => dbxref = v,
                    "eC_number" | "EC" => ec_attr = v,
                    "KO" | "ko" => ko_attr = v,
                    _ => {}
                }
            }
        }

        let gene_id = if !locus_tag.is_empty() {
            locus_tag
        } else {
            id_attr
        };
        if gene_id.is_empty() {
            continue;
        }

        let rec = store.get_or_insert(gene_id);
        rec.sources |= SRC_GFF;
        count += 1;
        if rec.contig_id.is_empty() && !contig_id.is_empty() {
            rec.contig_id = contig_id.to_owned();
        }
        if !product.is_empty() && rec.bakta_product.is_empty() {
            rec.bakta_product = product.to_owned();
        }
        if !ec_attr.is_empty() {
            for e in ec_attr.split(',') {
                push_unique(&mut rec.ec, e);
            }
        }
        if !ko_attr.is_empty() {
            for k in ko_attr.split(',') {
                if let Some(norm) = normalize_ko(k) {
                    push_unique(&mut rec.extra_ko, norm);
                }
            }
        }
        if !dbxref.is_empty() {
            parse_dbxrefs(dbxref, rec);
        }
    }

    Ok(count)
}

fn parse_dbxrefs(raw: &str, rec: &mut GeneRecord) {
    for token in raw.split(',') {
        let t = token.trim();
        if let Some(rest) = t.strip_prefix("PFAM:").or_else(|| t.strip_prefix("Pfam:")) {
            let acc = rest.split('.').next().unwrap_or(rest).trim();
            push_unique(&mut rec.pfam, acc);
        } else if let Some(rest) = t.strip_prefix("EC:") {
            push_unique(&mut rec.ec, rest);
        } else if let Some(rest) = t.strip_prefix("COG:") {
            if rec.cog.is_empty() {
                rec.cog = rest.trim().to_owned();
            }
        } else if let Some(rest) = t
            .strip_prefix("KEGG:")
            .or_else(|| t.strip_prefix("KO:"))
        {
            if let Some(ko) = normalize_ko(rest) {
                push_unique(&mut rec.extra_ko, ko);
            }
        } else if let Some(rest) = t.strip_prefix("GO:") {
            if rec.gos.is_empty() {
                rec.gos = format!("GO:{}", rest.trim());
            } else {
                rec.gos.push_str(",GO:");
                rec.gos.push_str(rest.trim());
            }
        }
    }
}
