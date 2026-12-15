//! `map-bins` subcommand (`MAP_TO_BINS`): single-pass join of merged gene annotations,
//! contig-to-bin assignments, optional GFF3 gene->contig map, and optional gene depths.

use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::io::{
    for_each_ko, fx_hashmap_with_capacity, open_reader, open_writer, trim_line_end, FxHashMap,
    FxHashSet,
};

#[derive(Debug, Clone)]
pub struct MapBinsArgs {
    pub annotations: String,
    pub contig2bin: Vec<String>,
    pub gff: Option<String>,
    pub depths: Option<String>,
    pub outdir: String,
    pub community: Option<String>,
    pub summary: Option<String>,
    pub cazy_matrix: Option<String>,
    pub ko_table: Option<String>,
    pub threads: usize,
}

impl Default for MapBinsArgs {
    fn default() -> Self {
        Self {
            annotations: String::new(),
            contig2bin: Vec::new(),
            gff: None,
            depths: None,
            outdir: String::new(),
            community: None,
            summary: None,
            cazy_matrix: None,
            ko_table: None,
            threads: 2,
        }
    }
}

#[derive(Default)]
struct BinAccum {
    rows_buf: Vec<u8>,
    n_genes: usize,
    contigs: FxHashSet<String>,
    n_ko_genes: usize,
    n_cazy_genes: usize,
    n_pfam_genes: usize,
    n_ec_genes: usize,
    ko_counts: BTreeMap<String, (usize, f64)>,
    cazy_counts: BTreeMap<String, usize>,
    sum_depth: f64,
    depth_genes: usize,
}

pub fn parse_map_bins_args(args: &[String]) -> Result<MapBinsArgs, String> {
    let mut cfg = MapBinsArgs::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--annotations" | "-a" => {
                i += 1;
                cfg.annotations = require_arg(args, i, "--annotations")?;
            }
            "--contig2bin" | "-c" => {
                i += 1;
                cfg.contig2bin.push(require_arg(args, i, "--contig2bin")?);
            }
            "--gff" | "--gff3" => {
                i += 1;
                cfg.gff = Some(require_arg(args, i, "--gff")?);
            }
            "--depths" | "--gene-depths" => {
                i += 1;
                cfg.depths = Some(require_arg(args, i, "--depths")?);
            }
            "--outdir" | "-o" => {
                i += 1;
                cfg.outdir = require_arg(args, i, "--outdir")?;
            }
            "--community" => {
                i += 1;
                cfg.community = Some(require_arg(args, i, "--community")?);
            }
            "--summary" => {
                i += 1;
                cfg.summary = Some(require_arg(args, i, "--summary")?);
            }
            "--cazy-matrix" => {
                i += 1;
                cfg.cazy_matrix = Some(require_arg(args, i, "--cazy-matrix")?);
            }
            "--ko-table" => {
                i += 1;
                cfg.ko_table = Some(require_arg(args, i, "--ko-table")?);
            }
            "--threads" | "-t" => {
                i += 1;
                let s = require_arg(args, i, "--threads")?;
                cfg.threads = s
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --threads: {s}"))?
                    .max(1);
            }
            "-h" | "--help" => {
                print_map_bins_help();
                std::process::exit(0);
            }
            other => return Err(format!("Unknown argument for map-bins: {other}")),
        }
        i += 1;
    }

    if cfg.annotations.is_empty() {
        return Err("Missing required --annotations <merged.tsv>".to_string());
    }
    if cfg.contig2bin.is_empty() {
        return Err("Missing required --contig2bin <tsv>".to_string());
    }
    if cfg.outdir.is_empty() && cfg.community.is_none() && cfg.summary.is_none() {
        return Err("At least one of --outdir, --community, or --summary is required".to_string());
    }
    Ok(cfg)
}

pub fn print_map_bins_help() {
    eprintln!(
        "Usage: keggpath-rs map-bins [OPTIONS]\n\
         \n\
         Map gene-level annotations to MAG bins with optional GFF3 and gene depths.\n\
         \n\
         Options:\n\
           --annotations <FILE>     Merged annotations TSV (unified or danaseq schema)\n\
           --contig2bin <FILE>      Contig-to-bin TSV (repeatable; order sets priority)\n\
           --gff <FILE>             Optional GFF3 for authoritative gene->contig map\n\
           --depths <FILE>          Optional gene depths TSV (gene_id/locus_tag + depth)\n\
           --outdir <DIR>           Output directory for per-MAG TSVs + pseudo-MAGs\n\
           --community <FILE>       Output community-wide TSV with bin_id column\n\
           --summary <FILE>         Output per-bin metabolic summary TSV\n\
           --cazy-matrix <FILE>     Output per-bin CAZyme family count matrix TSV\n\
           --ko-table <FILE>        Output compact bin_id/ko_id/count/sum_depth TSV\n\
           --threads <INT>          Worker threads for per-MAG file writing (default: 2)\n\
           -h, --help               Show help"
    );
}

fn require_arg(args: &[String], idx: usize, flag: &str) -> Result<String, String> {
    args.get(idx)
        .cloned()
        .ok_or_else(|| format!("Missing value for {flag}"))
}

/// Statistics returned from `run_map_bins`.
#[derive(Debug, Clone)]
pub struct MapBinsStats {
    pub total_genes: usize,
    pub binned_assignments: usize,
    pub unbinned_genes: usize,
    pub n_bins: usize,
}

pub fn run_map_bins(cfg: &MapBinsArgs) -> Result<MapBinsStats, String> {
    // 1. Load contig2bin (1:many, preserving order so first bin wins for community TSV).
    let mut bin_names: Vec<String> = Vec::new();
    let mut bin_name_to_id: FxHashMap<String, u32> = fx_hashmap_with_capacity(256);
    let mut contig2bin: FxHashMap<String, Vec<u32>> = fx_hashmap_with_capacity(16384);
    let mut total_c2b = 0usize;

    for path in &cfg.contig2bin {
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
            if let Some((contig, rest)) = line.split_once('\t') {
                let bin = rest.split('\t').next().unwrap_or("").trim();
                let contig = contig.trim();
                if contig.is_empty() || bin.is_empty() {
                    continue;
                }
                let bid = match bin_name_to_id.get(bin) {
                    Some(&id) => id,
                    None => {
                        let id = bin_names.len() as u32;
                        bin_names.push(bin.to_owned());
                        bin_name_to_id.insert(bin.to_owned(), id);
                        id
                    }
                };
                if let Some(v) = contig2bin.get_mut(contig) {
                    v.push(bid);
                } else {
                    contig2bin.insert(contig.to_owned(), vec![bid]);
                }
                total_c2b += 1;
            }
        }
    }
    eprintln!(
        "[INFO] Loaded {} contigs with {} bin assignments across {} bins",
        contig2bin.len(),
        total_c2b,
        bin_names.len()
    );

    // 2. Optional GFF3 gene->contig map (interned contig IDs for compact memory & speed).
    let mut gff_contigs: Vec<String> = Vec::new();
    let mut gff_map: FxHashMap<String, u32> = fx_hashmap_with_capacity(0);
    if let Some(ref gff_path) = cfg.gff {
        parse_gff_gene_contigs(gff_path, &mut gff_contigs, &mut gff_map)?;
        eprintln!("[INFO] GFF gene-to-contig map: {} entries", gff_map.len());
    }

    // 3. Optional gene depths map.
    let mut depth_map: FxHashMap<String, f64> = fx_hashmap_with_capacity(0);
    if let Some(ref depth_path) = cfg.depths {
        parse_gene_depths(depth_path, &mut depth_map)?;
        eprintln!("[INFO] Loaded gene depths for {} genes", depth_map.len());
    }
    let has_depths = !depth_map.is_empty();

    // 4. Open annotations and inspect header columns.
    let mut reader = open_reader(&cfg.annotations)?;
    let mut header_line = String::new();
    let n = reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Read error in {}: {e}", cfg.annotations))?;
    if n == 0 {
        return Err(format!("Empty annotations file: {}", cfg.annotations));
    }
    trim_line_end(&mut header_line);
    let headers: Vec<&str> = header_line.split('\t').collect();

    let idx_gene = find_col(&headers, &["protein_id", "gene_id", "locus_tag"])
        .ok_or_else(|| "Annotations TSV missing protein_id/gene_id column".to_string())?;
    let idx_contig = find_col(&headers, &["contig_id", "contig", "sequence_id"]);
    let idx_ko = find_col(&headers, &["KO", "ko_ids", "ko"]);
    let idx_cazy = find_col(&headers, &["CAZy", "cazy"]);
    let idx_pfam = find_col(&headers, &["PFAMs", "pfam", "Pfam"]);
    let idx_ec = find_col(&headers, &["EC", "ec"]);

    let mut out_header = header_line.clone();
    out_header.push_str("\tbin_id");
    if has_depths {
        out_header.push_str("\tmean_depth");
    }
    out_header.push('\n');

    let write_per_mag = !cfg.outdir.is_empty();
    if write_per_mag {
        fs::create_dir_all(&cfg.outdir)
            .map_err(|e| format!("Failed to create {}: {e}", cfg.outdir))?;
    }

    let mut community_writer = match &cfg.community {
        Some(path) => {
            let mut w = open_writer(path)?;
            w.write_all(out_header.as_bytes())
                .map_err(|e| format!("Write error: {e}"))?;
            Some(w)
        }
        None => None,
    };

    let mut community_mag_writer = if write_per_mag {
        let p = Path::new(&cfg.outdir).join("_community.tsv");
        let f = File::create(&p)
            .map_err(|e| format!("Failed to create {}: {e}", p.display()))?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        w.write_all(out_header.as_bytes())
            .map_err(|e| format!("Write error: {e}"))?;
        Some(w)
    } else {
        None
    };

    let mut bins: Vec<BinAccum> = (0..bin_names.len()).map(|_| BinAccum::default()).collect();
    let mut unbinned_buf: Vec<u8> = Vec::new();
    let mut unbinned_count = 0usize;
    let mut total_genes = 0usize;
    let mut binned_assignments = 0usize;

    let mut line = String::with_capacity(512);
    let mut row_scratch = String::with_capacity(512);

    // 5. Single streaming pass over merged annotations.
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in {}: {e}", cfg.annotations))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }
        total_genes += 1;

        let fields: Vec<&str> = line.split('\t').collect();
        let gene_id = fields.get(idx_gene).copied().unwrap_or("");
        let orig_contig = idx_contig
            .and_then(|idx| fields.get(idx).copied())
            .unwrap_or("");

        let (contig_id, contig_overridden) = match gff_map.get(gene_id) {
            Some(&cid) => {
                let c = gff_contigs[cid as usize].as_str();
                (c, c != orig_contig)
            }
            None => (orig_contig, false),
        };

        let depth_opt = if has_depths {
            depth_map.get(gene_id).copied()
        } else {
            None
        };

        // Rebuild base row only when contig was overridden by GFF3.
        let base_row: &str = if contig_overridden && idx_contig.is_some() {
            let cidx = idx_contig.unwrap();
            row_scratch.clear();
            for (fi, f) in fields.iter().enumerate() {
                if fi > 0 {
                    row_scratch.push('\t');
                }
                if fi == cidx {
                    row_scratch.push_str(contig_id);
                } else {
                    row_scratch.push_str(f);
                }
            }
            row_scratch.as_str()
        } else {
            line.as_str()
        };

        let assigned_bins = contig2bin.get(contig_id);
        let primary_bin_name = assigned_bins
            .and_then(|v| v.first())
            .map(|&bid| bin_names[bid as usize].as_str())
            .unwrap_or("");

        // Write community outputs in the same pass.
        if community_writer.is_some() || community_mag_writer.is_some() {
            let depth_suffix = format_depth_suffix(has_depths, depth_opt);
            if let Some(ref mut w) = community_writer {
                write_annotated_row(w, base_row, primary_bin_name, &depth_suffix)?;
            }
            if let Some(ref mut w) = community_mag_writer {
                write_annotated_row(w, base_row, primary_bin_name, &depth_suffix)?;
            }
        }

        if let Some(bids) = assigned_bins {
            let mut ko_list: Vec<&str> = Vec::new();
            if let Some(kidx) = idx_ko {
                if let Some(&kval) = fields.get(kidx) {
                    if !kval.is_empty() {
                        for_each_ko(kval, |ko| ko_list.push(ko));
                    }
                }
            }
            let cazy_val = idx_cazy
                .and_then(|i| fields.get(i).copied())
                .unwrap_or("")
                .trim();
            let pfam_nonempty = idx_pfam
                .and_then(|i| fields.get(i).copied())
                .map(|s| !s.trim().is_empty())
                .unwrap_or(false);
            let ec_nonempty = idx_ec
                .and_then(|i| fields.get(i).copied())
                .map(|s| !s.trim().is_empty())
                .unwrap_or(false);
            let depth_val = depth_opt.unwrap_or(0.0);
            let depth_suffix = format_depth_suffix(has_depths, depth_opt);

            for &bid in bids {
                let acc = &mut bins[bid as usize];
                binned_assignments += 1;
                acc.n_genes += 1;
                if !contig_id.is_empty() {
                    acc.contigs.insert(contig_id.to_owned());
                }
                if let Some(d) = depth_opt {
                    acc.sum_depth += d;
                    acc.depth_genes += 1;
                }
                if !ko_list.is_empty() {
                    acc.n_ko_genes += 1;
                    for &ko in &ko_list {
                        let e = acc.ko_counts.entry(ko.to_owned()).or_insert((0, 0.0));
                        e.0 += 1;
                        e.1 += depth_val;
                    }
                }
                if !cazy_val.is_empty() {
                    acc.n_cazy_genes += 1;
                    for fam in cazy_val.split(',') {
                        let f = fam.trim();
                        if !f.is_empty() && f != "-" {
                            *acc.cazy_counts.entry(f.to_owned()).or_insert(0) += 1;
                        }
                    }
                }
                if pfam_nonempty {
                    acc.n_pfam_genes += 1;
                }
                if ec_nonempty {
                    acc.n_ec_genes += 1;
                }

                if write_per_mag {
                    acc.rows_buf.extend_from_slice(base_row.as_bytes());
                    acc.rows_buf.push(b'\t');
                    acc.rows_buf
                        .extend_from_slice(bin_names[bid as usize].as_bytes());
                    acc.rows_buf.extend_from_slice(depth_suffix.as_bytes());
                    acc.rows_buf.push(b'\n');
                }
            }
        } else {
            unbinned_count += 1;
            if write_per_mag {
                let depth_suffix = format_depth_suffix(has_depths, depth_opt);
                unbinned_buf.extend_from_slice(base_row.as_bytes());
                unbinned_buf.push(b'\t');
                unbinned_buf.extend_from_slice(depth_suffix.as_bytes());
                unbinned_buf.push(b'\n');
            }
        }
    }

    if let Some(w) = community_writer {
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }
    if let Some(ref mut w) = community_mag_writer {
        w.flush().map_err(|e| format!("Flush error: {e}"))?;
    }

    // 6. Flush per-MAG TSVs in parallel across configured threads.
    let active_bins: Vec<usize> = (0..bins.len())
        .filter(|&i| bins[i].n_genes > 0)
        .collect();

    if write_per_mag {
        let outdir = cfg.outdir.as_str();
        let header_bytes = out_header.as_bytes();
        let n_threads = cfg.threads.min(active_bins.len().max(1));

        if n_threads <= 1 {
            for &bi in &active_bins {
                let p = Path::new(outdir).join(format!("{}.tsv", bin_names[bi]));
                let mut f = File::create(&p)
                    .map_err(|e| format!("Failed to create {}: {e}", p.display()))?;
                f.write_all(header_bytes)
                    .and_then(|_| f.write_all(&bins[bi].rows_buf))
                    .map_err(|e| format!("Write error in {}: {e}", p.display()))?;
            }
        } else {
            let chunk_size = active_bins.len().div_ceil(n_threads);
            let mut errors: Vec<String> = Vec::new();
            std::thread::scope(|s| {
                let mut handles = Vec::new();
                for chunk in active_bins.chunks(chunk_size) {
                    let bin_names_ref = &bin_names;
                    let bins_ref = &bins;
                    handles.push(s.spawn(move || -> Result<(), String> {
                        for &bi in chunk {
                            let p = Path::new(outdir).join(format!("{}.tsv", bin_names_ref[bi]));
                            let mut f = File::create(&p)
                                .map_err(|e| format!("Failed to create {}: {e}", p.display()))?;
                            f.write_all(header_bytes)
                                .and_then(|_| f.write_all(&bins_ref[bi].rows_buf))
                                .map_err(|e| format!("Write error in {}: {e}", p.display()))?;
                        }
                        Ok(())
                    }));
                }
                for h in handles {
                    if let Ok(Err(e)) = h.join() {
                        errors.push(e);
                    }
                }
            });
            if let Some(err) = errors.into_iter().next() {
                return Err(err);
            }
        }

        if unbinned_count > 0 {
            let p = Path::new(outdir).join("_unbinned.tsv");
            let mut f = File::create(&p)
                .map_err(|e| format!("Failed to create {}: {e}", p.display()))?;
            f.write_all(header_bytes)
                .and_then(|_| f.write_all(&unbinned_buf))
                .map_err(|e| format!("Write error in {}: {e}", p.display()))?;
        }
    }

    // 7. Sort active bins by name for deterministic summary outputs.
    let mut sorted_bins: Vec<usize> = active_bins;
    sorted_bins.sort_by(|&a, &b| bin_names[a].cmp(&bin_names[b]));

    if let Some(ref summary_path) = cfg.summary {
        let mut w = open_writer(summary_path)?;
        w.write_all(
            b"bin_id\tn_contigs\tn_genes\tn_ko_genes\tn_unique_kos\tn_cazy_genes\tn_pfam_genes\tn_ec_genes\tmean_depth\tko_list\tcazy_counts\n",
        )
        .map_err(|e| format!("Write error: {e}"))?;

        for &bi in &sorted_bins {
            let acc = &bins[bi];
            let mean_depth = if acc.depth_genes > 0 {
                acc.sum_depth / acc.depth_genes as f64
            } else {
                0.0
            };
            let ko_list: Vec<&str> = acc.ko_counts.keys().map(|s| s.as_str()).collect();
            let cazy_str: Vec<String> = acc
                .cazy_counts
                .iter()
                .map(|(k, v)| format!("{k}:{v}"))
                .collect();
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}",
                bin_names[bi],
                acc.contigs.len(),
                acc.n_genes,
                acc.n_ko_genes,
                acc.ko_counts.len(),
                acc.n_cazy_genes,
                acc.n_pfam_genes,
                acc.n_ec_genes,
                mean_depth,
                ko_list.join(","),
                cazy_str.join(","),
            )
            .map_err(|e| format!("Write error: {e}"))?;
        }
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }

    if let Some(ref cazy_path) = cfg.cazy_matrix {
        let mut all_fams: BTreeSet<&str> = BTreeSet::new();
        for &bi in &sorted_bins {
            for fam in bins[bi].cazy_counts.keys() {
                all_fams.insert(fam.as_str());
            }
        }
        let fams: Vec<&str> = all_fams.into_iter().collect();
        let mut w = open_writer(cazy_path)?;
        write!(w, "bin_id").map_err(|e| format!("Write error: {e}"))?;
        for f in &fams {
            write!(w, "\t{f}").map_err(|e| format!("Write error: {e}"))?;
        }
        writeln!(w).map_err(|e| format!("Write error: {e}"))?;

        for &bi in &sorted_bins {
            write!(w, "{}", bin_names[bi]).map_err(|e| format!("Write error: {e}"))?;
            for &f in &fams {
                let cnt = bins[bi].cazy_counts.get(f).copied().unwrap_or(0);
                write!(w, "\t{cnt}").map_err(|e| format!("Write error: {e}"))?;
            }
            writeln!(w).map_err(|e| format!("Write error: {e}"))?;
        }
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }

    if let Some(ref ko_path) = cfg.ko_table {
        let mut w = open_writer(ko_path)?;
        w.write_all(b"bin_id\tko_id\tgene_count\tsum_depth\n")
            .map_err(|e| format!("Write error: {e}"))?;
        for &bi in &sorted_bins {
            for (ko, &(cnt, depth)) in &bins[bi].ko_counts {
                writeln!(w, "{}\t{}\t{}\t{:.3}", bin_names[bi], ko, cnt, depth)
                    .map_err(|e| format!("Write error: {e}"))?;
            }
        }
        w.finish().map_err(|e| format!("Finalize error: {e}"))?;
    }

    let stats = MapBinsStats {
        total_genes,
        binned_assignments,
        unbinned_genes: unbinned_count,
        n_bins: sorted_bins.len(),
    };
    eprintln!(
        "[INFO] Mapped {} genes: {} binned assignments across {} MAGs, {} unbinned",
        stats.total_genes, stats.binned_assignments, stats.n_bins, stats.unbinned_genes
    );
    Ok(stats)
}

#[inline]
fn format_depth_suffix(has_depths: bool, depth_opt: Option<f64>) -> String {
    if !has_depths {
        String::new()
    } else if let Some(d) = depth_opt {
        format!("\t{d:.3}")
    } else {
        "\t".to_string()
    }
}

#[inline]
fn write_annotated_row<W: Write + ?Sized>(
    w: &mut W,
    base_row: &str,
    bin_id: &str,
    depth_suffix: &str,
) -> Result<(), String> {
    w.write_all(base_row.as_bytes())
        .and_then(|_| w.write_all(b"\t"))
        .and_then(|_| w.write_all(bin_id.as_bytes()))
        .and_then(|_| w.write_all(depth_suffix.as_bytes()))
        .and_then(|_| w.write_all(b"\n"))
        .map_err(|e| format!("Write error: {e}"))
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

fn parse_gff_gene_contigs(
    path: &str,
    contigs: &mut Vec<String>,
    map: &mut FxHashMap<String, u32>,
) -> Result<(), String> {
    let mut reader = open_reader(path)?;
    let mut line = String::with_capacity(256);
    let mut contig_to_id: FxHashMap<String, u32> = fx_hashmap_with_capacity(8192);
    let mut last_contig = String::new();
    let mut last_cid: u32 = 0;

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
        let mut it = line.split('\t');
        let Some(contig) = it.next() else { continue };
        let _ = it.next();
        let Some(ftype) = it.next() else { continue };
        if ftype != "CDS" {
            continue;
        }
        let Some(attrs) = it.nth(5) else { continue };

        let cid = if contig == last_contig {
            last_cid
        } else if let Some(&id) = contig_to_id.get(contig) {
            last_contig.clear();
            last_contig.push_str(contig);
            last_cid = id;
            id
        } else {
            let id = contigs.len() as u32;
            contigs.push(contig.to_owned());
            contig_to_id.insert(contig.to_owned(), id);
            last_contig.clear();
            last_contig.push_str(contig);
            last_cid = id;
            id
        };

        let mut id_val = "";
        let mut lt_val = "";
        for kv in attrs.split(';') {
            if let Some((k, v)) = kv.split_once('=') {
                if k == "ID" {
                    id_val = v;
                } else if k == "locus_tag" {
                    lt_val = v;
                }
            }
        }
        if !id_val.is_empty() {
            map.insert(id_val.to_owned(), cid);
        }
        if !lt_val.is_empty() && lt_val != id_val {
            map.insert(lt_val.to_owned(), cid);
        }
    }
    Ok(())
}

fn parse_gene_depths(path: &str, map: &mut FxHashMap<String, f64>) -> Result<(), String> {
    let mut reader = open_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Read error in {path}: {e}"))?;
    if n == 0 {
        return Ok(());
    }
    trim_line_end(&mut header);
    let cols: Vec<&str> = header.split('\t').collect();
    let idx_gene = find_col(&cols, &["locus_tag", "gene_id", "protein_id"]).unwrap_or(0);
    let idx_depth = find_col(&cols, &["mean_depth", "depth", "cov", "coverage"])
        .unwrap_or_else(|| cols.len().saturating_sub(1));

    let mut line = String::with_capacity(128);
    if cols.get(idx_depth).and_then(|s| s.parse::<f64>().ok()).is_some() {
        if let (Some(&g), Some(Ok(d))) = (
            cols.get(idx_gene),
            cols.get(idx_depth).map(|s| s.parse::<f64>()),
        ) {
            map.insert(g.trim().to_owned(), d);
        }
    }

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
        let mut g_val = "";
        let mut d_val = "";
        for (ci, field) in line.split('\t').enumerate() {
            if ci == idx_gene {
                g_val = field;
            }
            if ci == idx_depth {
                d_val = field;
            }
        }
        if !g_val.is_empty() && !d_val.is_empty() {
            if let Ok(d) = d_val.trim().parse::<f64>() {
                map.insert(g_val.trim().to_owned(), d);
            }
        }
    }
    Ok(())
}
