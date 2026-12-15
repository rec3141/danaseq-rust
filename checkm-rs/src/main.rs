//! `checkm-rs`: zero-dependency pure-Rust fast MAG quality, contamination, strain heterogeneity,
//! domain (`Bacteria`/`Archaea`/`Likely_Eukarya`), and MIMAG rRNA/tRNA completeness scorer.

mod clans;
mod io;
mod json;
mod markers;
mod orf;
mod rrna;
mod trna;

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::io::{
    bin_name_from_path, collect_bin_fastas, load_bins_tsv, load_contigs_meta_tsv,
    load_custom_marker_sets, load_diamond_tsv, load_hmmer_tblout, load_markers_json,
    read_fasta_all, read_fasta_filtered, ContigRecord,
};
use crate::markers::{MarkerHit, MarkerModel, MarkerScore};
use crate::orf::{
    analyze_bin_sequences, classify_domain, compute_length_only_stats, AssemblyOrfStats, DomainCall,
};
use crate::rrna::{RrnaHit, RrnaScanner, RrnaSummary};
use crate::trna::{scan_bin_trnas, TrnaHit, TrnaSummary};

#[derive(Debug)]
struct CliConfig {
    bins_dir: Option<PathBuf>,
    bin_files: Vec<PathBuf>,
    assembly: Option<PathBuf>,
    contigs_meta: Option<PathBuf>,
    bins_tsv: Option<PathBuf>,
    markers_json: Option<PathBuf>,
    hmm_tblout: Option<PathBuf>,
    diamond_tsv: Option<PathBuf>,
    marker_sets: Option<PathBuf>,
    out_dir: PathBuf,
    rna_gff: Option<PathBuf>,
    mimag: bool,
    threads: usize,
    max_evalue: f64,
    min_score: f64,
    use_model_cutoffs: bool,
}

enum BinInput {
    FastaFile { name: String, path: PathBuf },
    InMemorySeqs { name: String, contigs: Vec<ContigRecord> },
    MetaOnly { name: String, contig_ids: Vec<String>, lengths: Vec<u64> },
}

impl BinInput {
    fn name(&self) -> &str {
        match self {
            BinInput::FastaFile { name, .. } => name,
            BinInput::InMemorySeqs { name, .. } => name,
            BinInput::MetaOnly { name, .. } => name,
        }
    }
}

#[derive(Debug)]
struct BinResult {
    name: String,
    stats: AssemblyOrfStats,
    markers: MarkerScore,
    domain: DomainCall,
    domain_note: Option<String>,
    rrna: RrnaSummary,
    trna: TrnaSummary,
    mimag_tier: &'static str,
    has_sequence: bool,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("[checkm-rs] ERROR: {}", e);
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let t_start = Instant::now();
    let cfg = parse_args()?;

    // 1. Load marker model (embedded CheckM1 207-marker collocated model by default).
    let model = match &cfg.marker_sets {
        Some(p) => load_custom_marker_sets(p)?,
        None => MarkerModel::embedded_checkm1(),
    };

    // 2. Load optional contig marker hits from JSON, HMMER tblout, and/or DIAMOND TSV.
    let mut contig_markers: HashMap<String, Vec<MarkerHit>> = HashMap::new();
    let mut has_marker_source = false;
    let t_markers = Instant::now();
    if let Some(p) = &cfg.markers_json {
        let m = load_markers_json(p, &model)?;
        merge_marker_maps(&mut contig_markers, m);
        has_marker_source = true;
    }
    if let Some(p) = &cfg.hmm_tblout {
        let m = load_hmmer_tblout(
            p,
            &model,
            cfg.max_evalue,
            cfg.min_score,
            cfg.use_model_cutoffs,
        )?;
        merge_marker_maps(&mut contig_markers, m);
        has_marker_source = true;
    }
    if let Some(p) = &cfg.diamond_tsv {
        let m = load_diamond_tsv(p, &model, cfg.max_evalue, cfg.min_score)?;
        merge_marker_maps(&mut contig_markers, m);
        has_marker_source = true;
    }
    let dt_markers = t_markers.elapsed().as_secs_f64();

    // 3. Prepare bin inputs.
    let t_load = Instant::now();
    let bin_inputs = build_bin_inputs(&cfg)?;
    let dt_load = t_load.elapsed().as_secs_f64();
    if bin_inputs.is_empty() {
        return Err("no bins found to evaluate".to_string());
    }

    // 4. Score all bins in parallel using bounded worker threads.
    let t_eval = Instant::now();
    let rrna_scanner = RrnaScanner::new();
    let n_bins = bin_inputs.len();
    let n_threads = cfg.threads.max(1).min(n_bins);
    let next_idx = AtomicUsize::new(0);

    let mut per_thread_results: Vec<Vec<(usize, BinResult)>> =
        (0..n_threads).map(|_| Vec::new()).collect();
    let mut first_err: Option<String> = None;

    std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            let inputs_ref = &bin_inputs;
            let model_ref = &model;
            let markers_ref = &contig_markers;
            let rrna_ref = &rrna_scanner;
            let mimag_flag = cfg.mimag;

            handles.push(scope.spawn(move || -> Result<Vec<(usize, BinResult)>, String> {
                let mut local = Vec::new();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= inputs_ref.len() {
                        break;
                    }
                    let res = evaluate_bin(
                        &inputs_ref[idx],
                        model_ref,
                        markers_ref,
                        has_marker_source,
                        mimag_flag,
                        rrna_ref,
                    )?;
                    local.push((idx, res));
                }
                Ok(local)
            }));
        }

        for (t_i, h) in handles.into_iter().enumerate() {
            match h.join() {
                Ok(Ok(vec)) => per_thread_results[t_i] = vec,
                Ok(Err(e)) => {
                    if first_err.is_none() {
                        first_err = Some(e);
                    }
                }
                Err(_) => {
                    if first_err.is_none() {
                        first_err = Some("worker thread panicked".to_string());
                    }
                }
            }
        }
    });

    if let Some(e) = first_err {
        return Err(e);
    }

    let mut indexed: Vec<(usize, BinResult)> =
        per_thread_results.into_iter().flatten().collect();
    indexed.sort_by_key(|(idx, _)| *idx);
    let results: Vec<BinResult> = indexed.into_iter().map(|(_, r)| r).collect();
    let dt_eval = t_eval.elapsed().as_secs_f64();

    // 5. Write CheckM2-compatible quality_report.tsv, mimag_report.tsv, and optional GFF3.
    let t_write = Instant::now();
    fs::create_dir_all(&cfg.out_dir).map_err(|e| {
        format!(
            "failed to create output directory {}: {}",
            cfg.out_dir.display(),
            e
        )
    })?;

    write_quality_report(
        &cfg.out_dir.join("quality_report.tsv"),
        &results,
        &model.model_label,
    )?;
    write_mimag_report(&cfg.out_dir.join("mimag_report.tsv"), &results)?;

    if let Some(gff_path) = &cfg.rna_gff {
        write_rna_gff(gff_path, &results)?;
    }
    let dt_write = t_write.elapsed().as_secs_f64();
    let dt_total = t_start.elapsed().as_secs_f64();

    // Summary stats on stderr.
    let mut n_hq = 0usize;
    let mut n_mq = 0usize;
    let mut n_lq = 0usize;
    let mut n_euk = 0usize;
    for r in &results {
        match r.mimag_tier {
            "HQ" => n_hq += 1,
            "MQ" => n_mq += 1,
            "Eukarya" => n_euk += 1,
            _ => n_lq += 1,
        }
    }
    eprintln!(
        "[checkm-rs] bins={} markers={} mimag={} threads={} | HQ={} MQ={} LQ={} Eukarya={}",
        results.len(),
        model.num_markers,
        cfg.mimag,
        n_threads,
        n_hq,
        n_mq,
        n_lq,
        n_euk
    );
    eprintln!(
        "[checkm-rs] timing_s: total={:.3} (markers={:.3}, load={:.3}, eval={:.3}, write={:.3})",
        dt_total, dt_markers, dt_load, dt_eval, dt_write
    );

    Ok(())
}

fn evaluate_bin(
    input: &BinInput,
    model: &MarkerModel,
    contig_markers: &HashMap<String, Vec<MarkerHit>>,
    has_marker_source: bool,
    mimag: bool,
    rrna_scanner: &RrnaScanner,
) -> Result<BinResult, String> {
    let name = input.name().to_owned();
    let owned_contigs: Vec<ContigRecord>;
    let contigs_slice: Option<&[ContigRecord]> = match input {
        BinInput::FastaFile { path, .. } => {
            owned_contigs = read_fasta_all(path)?;
            Some(&owned_contigs)
        }
        BinInput::InMemorySeqs { contigs, .. } => Some(contigs.as_slice()),
        BinInput::MetaOnly { .. } => None,
    };

    let has_sequence = contigs_slice.is_some();
    let stats = match contigs_slice {
        Some(slice) => analyze_bin_sequences(slice),
        None => match input {
            BinInput::MetaOnly { lengths, .. } => compute_length_only_stats(lengths),
            _ => unreachable!(),
        },
    };

    // Collect marker hits attached to contigs in this bin, pairing with contig GC when known.
    let mut hits: Vec<(MarkerHit, f32)> = Vec::new();
    if has_marker_source {
        match contigs_slice {
            Some(slice) => {
                for (i, c) in slice.iter().enumerate() {
                    if let Some(ms) = contig_markers.get(&c.id) {
                        let gc = stats.contig_gcs.get(i).copied().unwrap_or(-1.0);
                        for &h in ms {
                            hits.push((h, gc));
                        }
                    }
                }
            }
            None => {
                if let BinInput::MetaOnly { contig_ids, .. } = input {
                    for cid in contig_ids {
                        if let Some(ms) = contig_markers.get(cid) {
                            for &h in ms {
                                hits.push((h, -1.0));
                            }
                        }
                    }
                }
            }
        }
    }

    let marker_score = model.score_hits(&hits);
    let (domain, domain_note) =
        classify_domain(&stats, &marker_score, has_sequence, has_marker_source);

    let (rrna, trna) = if mimag {
        if let Some(slice) = contigs_slice {
            (rrna_scanner.scan_bin(slice), scan_bin_trnas(slice))
        } else {
            (RrnaSummary::default(), TrnaSummary::default())
        }
    } else {
        (RrnaSummary::default(), TrnaSummary::default())
    };

    let mimag_tier = assign_mimag_tier(
        &domain,
        marker_score.completeness,
        marker_score.contamination,
        mimag && has_sequence,
        rrna.has_16s,
        rrna.has_23s,
        rrna.has_5s,
        trna.unique_aa,
    );

    Ok(BinResult {
        name,
        stats,
        markers: marker_score,
        domain,
        domain_note,
        rrna,
        trna,
        mimag_tier,
        has_sequence,
    })
}

/// Assigns MIMAG quality tier (`HQ`, `MQ`, `LQ`, or `Eukarya`).
#[allow(clippy::too_many_arguments)]
pub fn assign_mimag_tier(
    domain: &DomainCall,
    completeness: f64,
    contamination: f64,
    require_rna: bool,
    has_16s: bool,
    has_23s: bool,
    has_5s: bool,
    unique_trna_aa: usize,
) -> &'static str {
    if *domain == DomainCall::LikelyEukarya {
        return "Eukarya";
    }
    if completeness > 90.0 && contamination < 5.0 {
        if !require_rna || (has_16s && has_23s && has_5s && unique_trna_aa >= 18) {
            return "HQ";
        }
        // Complete/clean draft missing full rRNA operon or <18 unique tRNA AAs stays MQ under strict MIMAG.
        return "MQ";
    }
    if completeness >= 50.0 && contamination < 10.0 {
        return "MQ";
    }
    "LQ"
}

fn build_bin_inputs(cfg: &CliConfig) -> Result<Vec<BinInput>, String> {
    let mut out = Vec::new();
    let mut seen: HashMap<String, String> = HashMap::new();
    let mut register_id = |name: &str, source: String| -> Result<(), String> {
        if let Some(prev) = seen.insert(name.to_owned(), source.clone()) {
            return Err(format!(
                "duplicate bin ID '{}': '{}' collides with '{}'",
                name, prev, source
            ));
        }
        Ok(())
    };

    if let Some(dir) = &cfg.bins_dir {
        for (name, path) in collect_bin_fastas(dir)? {
            register_id(&name, path.display().to_string())?;
            out.push(BinInput::FastaFile { name, path });
        }
    }
    for path in &cfg.bin_files {
        let name = bin_name_from_path(path);
        register_id(&name, path.display().to_string())?;
        out.push(BinInput::FastaFile {
            name,
            path: path.clone(),
        });
    }

    if let Some(tsv_path) = &cfg.bins_tsv {
        let bins_map = load_bins_tsv(tsv_path)?;
        if let Some(asm_path) = &cfg.assembly {
            // Stream only contigs that belong to at least one bin to keep RAM bounded.
            let mut needed: HashSet<String> = HashSet::new();
            for cids in bins_map.values() {
                for cid in cids {
                    needed.insert(cid.clone());
                }
            }
            let records = read_fasta_filtered(asm_path, Some(&needed))?;
            let mut seq_by_id: HashMap<String, ContigRecord> =
                HashMap::with_capacity(records.len());
            for rec in records {
                seq_by_id.insert(rec.id.clone(), rec);
            }
            for (bin_id, cids) in bins_map {
                let mut contigs = Vec::with_capacity(cids.len());
                for cid in cids {
                    if let Some(rec) = seq_by_id.get(&cid) {
                        contigs.push(rec.clone());
                    }
                }
                if !contigs.is_empty() {
                    register_id(&bin_id, format!("{} (bin '{}')", tsv_path.display(), bin_id))?;
                    out.push(BinInput::InMemorySeqs {
                        name: bin_id,
                        contigs,
                    });
                }
            }
        } else if let Some(meta_path) = &cfg.contigs_meta {
            let meta = load_contigs_meta_tsv(meta_path)?;
            for (bin_id, cids) in bins_map {
                let mut lengths = Vec::with_capacity(cids.len());
                for cid in &cids {
                    lengths.push(meta.get(cid).copied().unwrap_or(0));
                }
                register_id(&bin_id, format!("{} (bin '{}')", tsv_path.display(), bin_id))?;
                out.push(BinInput::MetaOnly {
                    name: bin_id,
                    contig_ids: cids,
                    lengths,
                });
            }
        } else {
            return Err(
                "--bins-tsv requires either --assembly <assembly.fa> or --contigs-meta <meta.tsv>"
                    .to_string(),
            );
        }
    }

    Ok(out)
}

fn merge_marker_maps(
    dst: &mut HashMap<String, Vec<MarkerHit>>,
    src: HashMap<String, Vec<MarkerHit>>,
) {
    for (k, v) in src {
        dst.entry(k).or_default().extend(v);
    }
}

fn write_quality_report(
    path: &Path,
    results: &[BinResult],
    model_label: &str,
) -> Result<(), String> {
    let file = File::create(path)
        .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    writeln!(
        w,
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes"
    )
    .map_err(|e| format!("write error: {}", e))?;

    for r in results {
        let notes = if let Some(note) = &r.domain_note {
            note.clone()
        } else if r.markers.duplicated_markers > 0 {
            format!(
                "Domain={};Q5={:.2};Strain_Het={:.2}",
                r.domain.as_str(),
                r.markers.q5,
                r.markers.strain_heterogeneity
            )
        } else {
            format!("Domain={};Q5={:.2}", r.domain.as_str(), r.markers.q5)
        };
        let gc_str = if r.has_sequence {
            format!("{:.4}", r.stats.gc_content)
        } else {
            "0.0000".to_string()
        };
        writeln!(
            w,
            "{}\t{:.2}\t{:.2}\t{}\t11\t{:.4}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.name,
            r.markers.completeness,
            r.markers.contamination,
            model_label,
            r.stats.coding_density,
            r.stats.contig_n50,
            r.stats.average_gene_length_aa,
            r.stats.total_bp,
            gc_str,
            r.stats.total_coding_sequences,
            r.stats.total_contigs,
            r.stats.max_contig_length,
            notes
        )
        .map_err(|e| format!("write error: {}", e))?;
    }
    w.flush().map_err(|e| format!("flush error: {}", e))
}

fn write_mimag_report(path: &Path, results: &[BinResult]) -> Result<(), String> {
    let file = File::create(path)
        .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    writeln!(
        w,
        "Name\tCompleteness\tContamination\tDomain\tCoding_Density\tGenome_Size\tContigs\tN50\tGC\tHas_16S\tHas_23S\tHas_5S\tUnique_tRNA_AA\tTotal_tRNA\tMIMAG_Tier"
    )
    .map_err(|e| format!("write error: {}", e))?;

    for r in results {
        writeln!(
            w,
            "{}\t{:.2}\t{:.2}\t{}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.name,
            r.markers.completeness,
            r.markers.contamination,
            r.domain.as_str(),
            r.stats.coding_density,
            r.stats.total_bp,
            r.stats.total_contigs,
            r.stats.contig_n50,
            r.stats.gc_content,
            r.rrna.has_16s,
            r.rrna.has_23s,
            r.rrna.has_5s,
            r.trna.unique_aa,
            r.trna.total_trna,
            r.mimag_tier
        )
        .map_err(|e| format!("write error: {}", e))?;
    }
    w.flush().map_err(|e| format!("flush error: {}", e))
}

fn write_rna_gff(path: &Path, results: &[BinResult]) -> Result<(), String> {
    let file = File::create(path)
        .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(128 * 1024, file);
    writeln!(w, "##gff-version 3").map_err(|e| format!("write error: {}", e))?;

    for r in results {
        for h in &r.rrna.hits {
            write_rrna_gff_row(&mut w, &r.name, h)?;
        }
        for h in &r.trna.hits {
            write_trna_gff_row(&mut w, &r.name, h)?;
        }
    }
    w.flush().map_err(|e| format!("flush error: {}", e))
}

fn write_rrna_gff_row<W: Write>(w: &mut W, bin: &str, h: &RrnaHit) -> Result<(), String> {
    writeln!(
        w,
        "{}\tcheckm-rs\trRNA\t{}\t{}\t{:.1}\t{}\t.\tBin={};Name={};Motifs={}",
        h.contig_id,
        h.start,
        h.end,
        h.score,
        h.strand,
        bin,
        h.kind.as_str(),
        h.matched_motifs
    )
    .map_err(|e| format!("write error: {}", e))
}

fn write_trna_gff_row<W: Write>(w: &mut W, bin: &str, h: &TrnaHit) -> Result<(), String> {
    let ac = std::str::from_utf8(&h.anticodon).unwrap_or("NNN");
    writeln!(
        w,
        "{}\tcheckm-rs\ttRNA\t{}\t{}\t{:.1}\t{}\t.\tBin={};Name=tRNA-{};Anticodon={}",
        h.contig_id, h.start, h.end, h.score, h.strand, bin, h.amino_acid, ac
    )
    .map_err(|e| format!("write error: {}", e))
}

fn parse_args() -> Result<CliConfig, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        std::process::exit(0);
    }

    let mut cfg = CliConfig {
        bins_dir: None,
        bin_files: Vec::new(),
        assembly: None,
        contigs_meta: None,
        bins_tsv: None,
        markers_json: None,
        hmm_tblout: None,
        diamond_tsv: None,
        marker_sets: None,
        out_dir: PathBuf::from("checkm_rs_out"),
        rna_gff: None,
        mimag: false,
        threads: 2,
        max_evalue: 1e-5,
        min_score: 30.0,
        use_model_cutoffs: true,
    };
    let mut explicit_model_cutoffs = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--bins-dir" | "-i" => {
                i += 1;
                cfg.bins_dir = Some(PathBuf::from(req_arg(&args, i, "--bins-dir")?));
            }
            "--bins" => {
                i += 1;
                while i < args.len() && !args[i].starts_with('-') {
                    cfg.bin_files.push(PathBuf::from(&args[i]));
                    i += 1;
                }
                continue;
            }
            "--assembly" | "-a" => {
                i += 1;
                cfg.assembly = Some(PathBuf::from(req_arg(&args, i, "--assembly")?));
            }
            "--contigs-meta" => {
                i += 1;
                cfg.contigs_meta = Some(PathBuf::from(req_arg(&args, i, "--contigs-meta")?));
            }
            "--bins-tsv" | "-b" => {
                i += 1;
                cfg.bins_tsv = Some(PathBuf::from(req_arg(&args, i, "--bins-tsv")?));
            }
            "--markers" => {
                i += 1;
                cfg.markers_json = Some(PathBuf::from(req_arg(&args, i, "--markers")?));
            }
            "--hmm-tblout" => {
                i += 1;
                cfg.hmm_tblout = Some(PathBuf::from(req_arg(&args, i, "--hmm-tblout")?));
            }
            "--diamond-tsv" => {
                i += 1;
                cfg.diamond_tsv = Some(PathBuf::from(req_arg(&args, i, "--diamond-tsv")?));
            }
            "--marker-sets" => {
                i += 1;
                cfg.marker_sets = Some(PathBuf::from(req_arg(&args, i, "--marker-sets")?));
            }
            "--out-dir" | "-o" => {
                i += 1;
                cfg.out_dir = PathBuf::from(req_arg(&args, i, "--out-dir")?);
            }
            "--rna-gff" => {
                i += 1;
                cfg.rna_gff = Some(PathBuf::from(req_arg(&args, i, "--rna-gff")?));
            }
            "--mimag" => {
                cfg.mimag = true;
            }
            "--threads" | "-t" => {
                i += 1;
                let s = req_arg(&args, i, "--threads")?;
                cfg.threads = s
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads value: {}", s))?;
            }
            "--max-evalue" => {
                i += 1;
                let s = req_arg(&args, i, "--max-evalue")?;
                cfg.max_evalue = s
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --max-evalue value: {}", s))?;
                if !explicit_model_cutoffs {
                    cfg.use_model_cutoffs = false;
                }
            }
            "--min-score" => {
                i += 1;
                let s = req_arg(&args, i, "--min-score")?;
                cfg.min_score = s
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-score value: {}", s))?;
                if !explicit_model_cutoffs {
                    cfg.use_model_cutoffs = false;
                }
            }
            "--no-model-cutoffs" => {
                cfg.use_model_cutoffs = false;
                explicit_model_cutoffs = true;
            }
            "--model-cutoffs" => {
                cfg.use_model_cutoffs = true;
                explicit_model_cutoffs = true;
            }
            other => return Err(format!("unknown argument: {}", other)),
        }
        i += 1;
    }

    if cfg.bins_dir.is_none() && cfg.bin_files.is_empty() && cfg.bins_tsv.is_none() {
        return Err(
            "provide one of --bins-dir <dir>, --bins <fa...>, or --bins-tsv <c2b.tsv> with --assembly/--contigs-meta"
                .to_string(),
        );
    }
    Ok(cfg)
}

fn req_arg<'a>(args: &'a [String], i: usize, flag: &str) -> Result<&'a str, String> {
    args.get(i)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn print_usage() {
    eprintln!(
        "checkm-rs — Pure-Rust fast MAG quality, domain, and MIMAG rRNA/tRNA scorer

USAGE:
  checkm-rs (--bins-dir <DIR> | --bins <FA...> | --bins-tsv <TSV> (--assembly <FA> | --contigs-meta <TSV>)) [OPTIONS]

OPTIONS:
  --bins-dir, -i <DIR>        Directory of bin FASTA files (.fa/.fna/.fasta[.gz])
  --bins <FA...>              Explicit list of bin FASTA files
  --assembly, -a <FA>         Assembly FASTA (.fa[.gz]) paired with --bins-tsv
  --contigs-meta <TSV>        Contig lengths TSV (`contig_id\\tlength`) paired with --bins-tsv
  --bins-tsv, -b <TSV>        Contig-to-bin mapping TSV (`contig_id\\tbin_id`)
  --markers <JSON>            Per-contig markers JSON (`{{\"contig\": [\"PF...\"]}}`)
  --hmm-tblout <TBL>          HMMER3 --tblout / --domtblout file
  --diamond-tsv <TSV>         DIAMOND BLASTP outfmt 6 file
  --marker-sets <JSON|TSV>    Custom marker sets (defaults to embedded CheckM1 207-marker sets)
  --mimag                     Enable native pure-Rust tRNA + 16S/23S/5S rRNA MIMAG scan
  --rna-gff <PATH>            Write detected rRNA and tRNA loci as GFF3
  --out-dir, -o <DIR>         Output directory for quality_report.tsv and mimag_report.tsv
  --threads, -t <N>           Worker threads (default: 2)
  --max-evalue <F64>          Max E-value for HMMER/DIAMOND hits (disables per-model cutoffs; default: 1e-5)
  --min-score <F64>           Min bit-score for HMMER/DIAMOND hits (disables per-model cutoffs; default: 30.0)
  --no-model-cutoffs          Disable CheckM1 per-model GA/TC/NC cutoffs for --hmm-tblout

NOTES:
  - MIMAG High-Quality (HQ) requires completeness > 90% and contamination < 5%
    (plus 16S, 23S, 5S rRNAs and >= 18 unique tRNA amino acids when --mimag is set).
  - Strain heterogeneity (`Strain_Het` in Additional_Notes) is estimated using a
    marker bitscore (<= 5% relative difference) and contig GC (<= 0.03) proxy (or
    DIAMOND pident >= 90% when --diamond-tsv is provided), rather than CheckM1's
    >= 90% pairwise amino-acid identity (AAI) over aligned marker proteins."
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mimag_tiering() {
        // Complete + clean + full rRNA + >=18 unique tRNA AAs -> HQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 95.0, 1.5, true, true, true, true, 20),
            "HQ"
        );
        // Complete + clean but missing 23S under strict --mimag -> MQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 95.0, 1.5, true, true, false, true, 20),
            "MQ"
        );
        // Complete + clean with <18 unique tRNA AAs under strict --mimag -> MQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Archaea, 92.0, 2.0, true, true, true, true, 15),
            "MQ"
        );
        // MIMAG HQ requires completeness > 90.0 (not >= 90.0): exact 90.0 -> MQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 90.0, 1.5, true, true, true, true, 20),
            "MQ"
        );
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 90.0, 1.5, false, false, false, false, 0),
            "MQ"
        );
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 90.01, 1.5, true, true, true, true, 20),
            "HQ"
        );
        // Marker-only mode (require_rna=false): C>90, X<5 -> HQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 92.0, 2.0, false, false, false, false, 0),
            "HQ"
        );
        // Medium quality: C>=50, X<10 -> MQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 65.0, 8.0, true, false, false, false, 5),
            "MQ"
        );
        // Contaminated: X>=10 -> LQ.
        assert_eq!(
            assign_mimag_tier(&DomainCall::Bacteria, 95.0, 12.0, true, true, true, true, 20),
            "LQ"
        );
        // Likely_Eukarya -> Eukarya (never prokaryotic HQ/MQ).
        assert_eq!(
            assign_mimag_tier(&DomainCall::LikelyEukarya, 96.0, 2.0, true, true, true, true, 20),
            "Eukarya"
        );
    }

    #[test]
    fn test_build_bin_inputs_rejects_same_basename_file_list_and_dir_collisions() {
        let root = std::env::temp_dir().join(format!(
            "checkm_rs_bin_collisions_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        let dir_a = root.join("dir_a");
        let dir_b = root.join("dir_b");
        fs::create_dir_all(&dir_a).unwrap();
        fs::create_dir_all(&dir_b).unwrap();

        let file_a = dir_a.join("sample.fna");
        let file_b = dir_b.join("sample.fna");
        fs::write(&file_a, ">c1\nACGT\n").unwrap();
        fs::write(&file_b, ">c2\nTGCA\n").unwrap();

        let base_cfg = || CliConfig {
            bins_dir: None,
            bin_files: Vec::new(),
            assembly: None,
            contigs_meta: None,
            bins_tsv: None,
            markers_json: None,
            hmm_tblout: None,
            diamond_tsv: None,
            marker_sets: None,
            out_dir: root.join("out"),
            rna_gff: None,
            mimag: false,
            threads: 1,
            max_evalue: 1e-5,
            min_score: 30.0,
            use_model_cutoffs: true,
        };

        // Explicit file list with matching basenames across directories must fail.
        let mut cfg_list = base_cfg();
        cfg_list.bin_files = vec![file_a.clone(), file_b.clone()];
        let err_list = match build_bin_inputs(&cfg_list) {
            Ok(_) => panic!("expected duplicate bin ID error for same-basename file list"),
            Err(e) => e,
        };
        assert!(err_list.contains("sample"));
        assert!(err_list.contains(&file_a.display().to_string()));
        assert!(err_list.contains(&file_b.display().to_string()));

        // Collision between --bins-dir and --bins must also fail identifying both paths.
        let mut cfg_mixed = base_cfg();
        cfg_mixed.bins_dir = Some(dir_a.clone());
        cfg_mixed.bin_files = vec![file_b.clone()];
        let err_mixed = match build_bin_inputs(&cfg_mixed) {
            Ok(_) => panic!("expected duplicate bin ID error across --bins-dir and --bins"),
            Err(e) => e,
        };
        assert!(err_mixed.contains("sample"));
        assert!(err_mixed.contains(&file_a.display().to_string()));
        assert!(err_mixed.contains(&file_b.display().to_string()));

        let _ = fs::remove_dir_all(&root);
    }
}
