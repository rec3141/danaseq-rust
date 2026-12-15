//! CLI entrypoint for `plasmid-link-rs`: zero-dependency plasmid & phage host-MAG linker
//! and pre-binning MGE extraction evaluator.

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use plasmid_link_rs::bam_gfa::{scan_bams, scan_gfa};
use plasmid_link_rs::coabund_tnf::{build_host_profiles, build_mge_profiles, TnfTables};
use plasmid_link_rs::crispr::{collect_host_spacers, match_spacers_to_mges, CrisprConfig};
use plasmid_link_rs::fasta::{detect_dtr_len, load_fasta_filtered, Contig};
use plasmid_link_rs::inputs::{
    load_bins, load_depths, load_gff3_features, load_mge_candidates, GffCrisprRegion,
    GffTrnaRegion, MgeMeta,
};
use plasmid_link_rs::kmer_anchor::find_kmer_anchors;
use plasmid_link_rs::scorer::{
    evaluate_prebinning, link_all_mges, write_links_tsv, ScoringConfig,
};

struct CliArgs {
    contigs: Option<PathBuf>,
    bins: PathBuf,
    mge: Option<PathBuf>,
    depths: Option<PathBuf>,
    crispr_gff: Option<PathBuf>,
    bams: Vec<PathBuf>,
    gfa: Option<PathBuf>,
    out_dir: Option<PathBuf>,
    out_links: Option<PathBuf>,
    eval_out: Option<PathBuf>,
    dtr_only: bool,
    mge_classes: HashSet<String>,
    min_mge_len: usize,
    min_spacer_len: usize,
    crispr_max_mm: usize,
    no_denovo_crispr: bool,
    min_anchor_bp: usize,
    max_shared_mags: usize,
    min_mapq: u8,
    min_pe_bridges: usize,
    max_hub_degree: usize,
    min_copy_ratio: f64,
    min_score: f64,
    top_k: usize,
    threads: usize,
}

fn print_usage() {
    eprintln!(
        "plasmid-link-rs v0.1.0 — pure-Rust plasmid & phage host-MAG linker + pre-binning MGE evaluator\n\
         \n\
         USAGE:\n\
           plasmid-link-rs --bins <bins.tsv|mag_dir> [OPTIONS]\n\
         \n\
         INPUTS:\n\
           -c, --contigs <fasta[.gz]>     Assembly contigs FASTA (required unless --bins is a MAG dir and --mge is FASTA)\n\
           -b, --bins <tsv|dir>           Host MAG assignments (`contig\\tmag` TSV or directory of MAG FASTAs)\n\
           -m, --mge <tsv|list|fasta>     Candidate MGEs (mge-scan-rs TSV, contig list, or FASTA; omit to auto-detect DTRs)\n\
           -d, --depths <depths.txt>      JGI or plain multi-sample depth matrix\n\
           --crispr, --gff <annot.gff3>   Bakta/bakta-annot-rs/minced GFF3 with CRISPR & tRNA annotations\n\
           --bam <aln.bam>                Paired-end BAM file for cross-contig mate-pair bridges (repeatable)\n\
           --gfa <graph.gfa[.gz]>         Assembly graph GFA for direct & 2-hop MGE-to-MAG links\n\
         \n\
         OUTPUTS:\n\
           -o, --out <mge_host_links.tsv> Output links TSV (default: <out-dir>/mge_host_links.tsv or ./mge_host_links.tsv)\n\
           --out-dir <dir>                Output directory (writes mge_host_links.tsv and prebinning_eval.tsv)\n\
           --eval-out <path.tsv>          Write per-MAG pre-binning MGE extraction evaluation TSV\n\
         \n\
         PARAMETERS:\n\
           --dtr-only                     Restrict mge-scan-rs candidates to DTR circular contigs\n\
           --mge-classes <csv>            Classes from mge-scan-rs TSV (default: plasmid,virus)\n\
           --min-mge-len <bp>             Minimum MGE length (default: 1000)\n\
           --min-spacer-len <bp>          Minimum CRISPR spacer length (default: 24)\n\
           --crispr-max-mm <int>          Maximum CRISPR protospacer mismatches (default: 2)\n\
           --no-denovo-crispr             Use only --crispr GFF3 arrays (skip de novo CRISPR scan)\n\
           --min-anchor-bp <bp>           Minimum exact k-mer/tRNA anchor length (default: 25)\n\
           --max-shared-mags <int>        Max host MAGs sharing a k-mer anchor (default: 3)\n\
           --min-mapq <int>               Minimum BAM MAPQ for mate-pair bridges (default: 20)\n\
           --min-pe-bridges <int>         Minimum paired-end bridges for PE channel (default: 2)\n\
           --max-hub-degree <int>         Maximum intermediate node degree for 2-hop GFA links (default: 20)\n\
           --min-copy-ratio <float>       Minimum MGE/host depth ratio for co-abundance (default: 0.80)\n\
           --min-score <float>            Minimum combined link score to emit (default: 0.30)\n\
           --top-k <int>                  Maximum host MAG links emitted per MGE (default: 1)\n\
           -t, --threads <int>            Worker threads (default: 2)"
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = env::args().collect();
    if args.len() <= 1 {
        print_usage();
        process::exit(1);
    }

    let mut contigs = None;
    let mut bins = None;
    let mut mge = None;
    let mut depths = None;
    let mut crispr_gff = None;
    let mut bams = Vec::new();
    let mut gfa = None;
    let mut out_dir = None;
    let mut out_links = None;
    let mut eval_out = None;
    let mut dtr_only = false;
    let mut mge_classes: HashSet<String> =
        ["plasmid", "virus"].iter().map(|s| s.to_string()).collect();
    let mut min_mge_len = 1000usize;
    let mut min_spacer_len = 24usize;
    let mut crispr_max_mm = 2usize;
    let mut no_denovo_crispr = false;
    let mut min_anchor_bp = 25usize;
    let mut max_shared_mags = 3usize;
    let mut min_mapq = 20u8;
    let mut min_pe_bridges = 2usize;
    let mut max_hub_degree = 20usize;
    let mut min_copy_ratio = 0.80f64;
    let mut min_score = 0.30f64;
    let mut top_k = 1usize;
    let mut threads = 2usize;

    let mut i = 1usize;
    // Allow optional `link` subcommand for ergonomics.
    if args.get(1).map(|s| s.as_str()) == Some("link") {
        i = 2;
    }

    while i < args.len() {
        let a = args[i].as_str();
        let next = |idx: &mut usize, flag: &str| -> Result<String, String> {
            *idx += 1;
            args.get(*idx)
                .cloned()
                .ok_or_else(|| format!("missing value for {}", flag))
        };
        match a {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("plasmid-link-rs 0.1.0");
                process::exit(0);
            }
            "-c" | "--contigs" | "--fasta" => contigs = Some(PathBuf::from(next(&mut i, a)?)),
            "-b" | "--bins" | "--mags" => bins = Some(PathBuf::from(next(&mut i, a)?)),
            "-m" | "--mge" | "--mges" => mge = Some(PathBuf::from(next(&mut i, a)?)),
            "-d" | "--depths" | "--abundance" => depths = Some(PathBuf::from(next(&mut i, a)?)),
            "--crispr" | "--gff" | "--gff3" => crispr_gff = Some(PathBuf::from(next(&mut i, a)?)),
            "--bam" => bams.push(PathBuf::from(next(&mut i, a)?)),
            "--gfa" => gfa = Some(PathBuf::from(next(&mut i, a)?)),
            "-o" | "--out" | "--output" => out_links = Some(PathBuf::from(next(&mut i, a)?)),
            "--out-dir" => out_dir = Some(PathBuf::from(next(&mut i, a)?)),
            "--eval-out" => eval_out = Some(PathBuf::from(next(&mut i, a)?)),
            "--dtr-only" => dtr_only = true,
            "--no-denovo-crispr" => no_denovo_crispr = true,
            "--mge-classes" => {
                let v = next(&mut i, a)?;
                mge_classes = v
                    .split(',')
                    .map(|s| s.trim().to_ascii_lowercase())
                    .filter(|s| !s.is_empty())
                    .collect();
            }
            "--min-mge-len" => {
                min_mge_len = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-mge-len")?;
            }
            "--min-spacer-len" => {
                min_spacer_len = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-spacer-len")?;
            }
            "--crispr-max-mm" => {
                crispr_max_mm = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --crispr-max-mm")?;
            }
            "--min-anchor-bp" => {
                min_anchor_bp = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-anchor-bp")?;
            }
            "--max-shared-mags" => {
                max_shared_mags = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --max-shared-mags")?;
            }
            "--min-mapq" => {
                min_mapq = next(&mut i, a)?.parse().map_err(|_| "invalid --min-mapq")?;
            }
            "--min-pe-bridges" => {
                min_pe_bridges = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-pe-bridges")?;
            }
            "--max-hub-degree" => {
                max_hub_degree = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --max-hub-degree")?;
            }
            "--min-copy-ratio" => {
                min_copy_ratio = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-copy-ratio")?;
            }
            "--min-score" => {
                min_score = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-score")?;
            }
            "--top-k" => {
                top_k = next(&mut i, a)?.parse().map_err(|_| "invalid --top-k")?;
            }
            "-t" | "--threads" => {
                threads = next(&mut i, a)?
                    .parse()
                    .map_err(|_| "invalid --threads")?;
            }
            other => return Err(format!("unknown argument: {}", other)),
        }
        i += 1;
    }

    let bins = bins.ok_or_else(|| "missing required --bins <tsv|dir>".to_string())?;
    Ok(CliArgs {
        contigs,
        bins,
        mge,
        depths,
        crispr_gff,
        bams,
        gfa,
        out_dir,
        out_links,
        eval_out,
        dtr_only,
        mge_classes,
        min_mge_len,
        min_spacer_len,
        crispr_max_mm,
        no_denovo_crispr,
        min_anchor_bp: min_anchor_bp.max(25),
        max_shared_mags: max_shared_mags.max(1),
        min_mapq,
        min_pe_bridges: min_pe_bridges.max(1),
        max_hub_degree: max_hub_degree.max(1),
        min_copy_ratio,
        min_score,
        top_k: top_k.max(1),
        threads: threads.max(1),
    })
}

fn run() -> Result<(), String> {
    let t0 = Instant::now();
    let cli = parse_args()?;

    // 1. Load host MAG assignments (TSV or directory of MAG FASTAs).
    let (contig_to_mag, mag_names, bin_dir_contigs) =
        load_bins(&cli.bins).map_err(|e| format!("failed to load --bins: {}", e))?;
    if mag_names.is_empty() {
        return Err("no host MAGs found in --bins".to_string());
    }

    // 2. Load candidate MGE definitions (TSV / list / FASTA) or prepare DTR auto-detection.
    let (mut mge_metas, mge_fasta_contigs) = if let Some(ref mpath) = cli.mge {
        load_mge_candidates(mpath, cli.dtr_only, &cli.mge_classes, cli.min_mge_len)
            .map_err(|e| format!("failed to load --mge: {}", e))?
    } else {
        (Vec::new(), Vec::new())
    };

    // 3. Load required contig sequences into a single map (streaming FASTA with ID filtering when MGE list is known).
    let mut seq_map: HashMap<String, Contig> = HashMap::new();
    for c in bin_dir_contigs {
        seq_map.insert(c.id.clone(), c);
    }
    for c in mge_fasta_contigs {
        seq_map.insert(c.id.clone(), c);
    }

    if let Some(ref cpath) = cli.contigs {
        if cli.mge.is_some() {
            // Stream only contigs belonging to host MAGs or candidate MGEs to keep RSS minimal.
            let mut keep_ids: HashSet<String> = HashSet::with_capacity(
                contig_to_mag.len() + mge_metas.len(),
            );
            for cid in contig_to_mag.keys() {
                if !seq_map.contains_key(cid) {
                    keep_ids.insert(cid.clone());
                }
            }
            for m in &mge_metas {
                if !seq_map.contains_key(&m.id) {
                    keep_ids.insert(m.id.clone());
                }
            }
            if !keep_ids.is_empty() {
                let (loaded, _seen) = load_fasta_filtered(cpath, Some(&keep_ids), 1)
                    .map_err(|e| format!("failed to load --contigs: {}", e))?;
                for c in loaded {
                    seq_map.insert(c.id.clone(), c);
                }
            }
        } else {
            // Auto-detect DTR circular MGEs directly from the assembly FASTA.
            let (loaded, _seen) = load_fasta_filtered(cpath, None, 1)
                .map_err(|e| format!("failed to load --contigs: {}", e))?;
            for c in loaded {
                if c.len() >= cli.min_mge_len {
                    if let Some(dtr_len) = detect_dtr_len(&c.seq, 20, 500) {
                        mge_metas.push(MgeMeta {
                            id: c.id.clone(),
                            mge_type: "dtr_circular".to_string(),
                            topology: format!("DTR({})", dtr_len),
                        });
                    }
                }
                if contig_to_mag.contains_key(&c.id)
                    || mge_metas.last().map_or(false, |m| m.id == c.id)
                {
                    seq_map.insert(c.id.clone(), c);
                }
            }
        }
    }

    // Filter candidate MGEs to those with loaded sequences meeting `--min-mge-len`.
    let mut active_mge_metas: Vec<MgeMeta> = Vec::new();
    let mut mge_id_to_idx: HashMap<String, usize> = HashMap::new();
    for m in mge_metas {
        if let Some(c) = seq_map.get(&m.id) {
            if c.len() >= cli.min_mge_len && !mge_id_to_idx.contains_key(&m.id) {
                let idx = active_mge_metas.len();
                mge_id_to_idx.insert(m.id.clone(), idx);
                active_mge_metas.push(m);
            }
        }
    }

    let mge_contigs: Vec<&Contig> = active_mge_metas
        .iter()
        .map(|m| seq_map.get(&m.id).unwrap())
        .collect();
    let mge_id_set: HashSet<String> = active_mge_metas.iter().map(|m| m.id.clone()).collect();

    let mut host_contigs: Vec<&Contig> = Vec::with_capacity(contig_to_mag.len());
    for cid in contig_to_mag.keys() {
        if let Some(c) = seq_map.get(cid) {
            host_contigs.push(c);
        }
    }
    host_contigs.sort_by(|a, b| a.id.cmp(&b.id));

    // 4. Load optional depth matrix (filtered to loaded host + MGE contigs).
    let depth_matrix = if let Some(ref dpath) = cli.depths {
        let mut keep_d: HashSet<String> = HashSet::with_capacity(seq_map.len());
        for cid in seq_map.keys() {
            keep_d.insert(cid.clone());
        }
        Some(
            load_depths(dpath, Some(&keep_d))
                .map_err(|e| format!("failed to load --depths: {}", e))?,
        )
    } else {
        None
    };
    let n_samples = depth_matrix.as_ref().map_or(0, |d| d.n_samples());

    // 5. Load optional GFF3 annotations (CRISPR arrays & tRNA coordinates).
    let (gff_crisprs, gff_trnas): (Vec<GffCrisprRegion>, Vec<GffTrnaRegion>) =
        if let Some(ref gpath) = cli.crispr_gff {
            load_gff3_features(gpath).map_err(|e| format!("failed to load --crispr GFF3: {}", e))?
        } else {
            (Vec::new(), Vec::new())
        };

    // 6. Channel 1: CRISPR spacer extraction + protospacer matching.
    let crispr_cfg = CrisprConfig {
        min_spacer_len: cli.min_spacer_len,
        max_mismatches: cli.crispr_max_mm,
        ..Default::default()
    };
    let run_denovo = !cli.no_denovo_crispr;
    let (host_spacers, n_crispr_arrays) = collect_host_spacers(
        &host_contigs,
        &contig_to_mag,
        &gff_crisprs,
        &crispr_cfg,
        run_denovo,
        cli.threads,
    );
    let crispr_map = match_spacers_to_mges(&host_spacers, &mge_contigs, &crispr_cfg, cli.threads);

    // 7. Channel 2: tRNA / exact 25-31+ bp k-mer anchor sharing.
    let kmer_map = find_kmer_anchors(
        &mge_contigs,
        &host_contigs,
        &contig_to_mag,
        &gff_trnas,
        cli.min_anchor_bp,
        cli.max_shared_mags,
        cli.threads,
    );

    // 8. Channel 3: Paired-end BAM bridges & GFA assembly-graph linkage.
    let (pe_map, bam_records) = if !cli.bams.is_empty() {
        scan_bams(&cli.bams, &mge_id_to_idx, &contig_to_mag, cli.min_mapq)
            .map_err(|e| format!("failed to scan --bam: {}", e))?
    } else {
        (HashMap::new(), 0)
    };
    let (graph_map, gfa_links) = if let Some(ref gfa_path) = cli.gfa {
        scan_gfa(gfa_path, &mge_id_to_idx, &contig_to_mag, cli.max_hub_degree)
            .map_err(|e| format!("failed to scan --gfa: {}", e))?
    } else {
        (HashMap::new(), 0)
    };

    // 9. Channel 4: Host & MGE CLR-TNF + 5-mer Markov + multi-sample co-abundance profiles.
    let tables = TnfTables::new();
    let host_profiles = build_host_profiles(
        &mag_names,
        &host_contigs,
        &contig_to_mag,
        &mge_id_set,
        depth_matrix.as_ref(),
        &tables,
    );
    let mge_profiles =
        build_mge_profiles(&mge_contigs, depth_matrix.as_ref(), &tables, cli.threads);

    // 10. Calibrated multi-evidence scoring and output writing.
    let score_cfg = ScoringConfig {
        min_score: cli.min_score,
        top_k: cli.top_k,
        min_pe_bridges: cli.min_pe_bridges,
        min_copy_ratio: cli.min_copy_ratio,
    };
    let links = link_all_mges(
        &mge_contigs,
        &active_mge_metas,
        &mge_profiles,
        &host_profiles,
        &contig_to_mag,
        &crispr_map,
        &kmer_map,
        &graph_map,
        &pe_map,
        n_samples,
        &score_cfg,
        cli.threads,
    );

    if let Some(ref dir) = cli.out_dir {
        fs::create_dir_all(dir)
            .map_err(|e| format!("failed to create --out-dir {}: {}", dir.display(), e))?;
    }
    let links_path = match (&cli.out_links, &cli.out_dir) {
        (Some(p), _) => p.clone(),
        (None, Some(d)) => d.join("mge_host_links.tsv"),
        (None, None) => PathBuf::from("mge_host_links.tsv"),
    };
    if let Some(parent) = links_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create output directory: {}", e))?;
        }
    }
    let mut links_writer = BufWriter::new(
        File::create(&links_path)
            .map_err(|e| format!("failed to create {}: {}", links_path.display(), e))?,
    );
    write_links_tsv(&mut links_writer, &links)
        .map_err(|e| format!("failed to write links TSV: {}", e))?;
    links_writer
        .flush()
        .map_err(|e| format!("failed to flush {}: {}", links_path.display(), e))?;

    let eval_path = match (&cli.eval_out, &cli.out_dir) {
        (Some(p), _) => Some(p.clone()),
        (None, Some(d)) => Some(d.join("prebinning_eval.tsv")),
        (None, None) => None,
    };
    let summary = if let Some(ep) = eval_path {
        if let Some(parent) = ep.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create output directory: {}", e))?;
            }
        }
        let mut ew = BufWriter::new(
            File::create(&ep).map_err(|e| format!("failed to create {}: {}", ep.display(), e))?,
        );
        let summary = evaluate_prebinning(
            Some(&mut ew),
            &mge_contigs,
            &mge_profiles,
            &host_profiles,
            &contig_to_mag,
            &links,
        )
        .map_err(|e| format!("failed to write pre-binning eval TSV: {}", e))?;
        ew.flush()
            .map_err(|e| format!("failed to flush {}: {}", ep.display(), e))?;
        summary
    } else {
        evaluate_prebinning::<Vec<u8>>(
            None,
            &mge_contigs,
            &mge_profiles,
            &host_profiles,
            &contig_to_mag,
            &links,
        )
        .map_err(|e| format!("failed to evaluate pre-binning stats: {}", e))?
    };

    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    eprintln!(
        "[plasmid-link-rs] mags={} host_contigs={} mges={} samples={} crispr_arrays={} spacers={} crispr_pairs={} kmer_pairs={} gfa_links={} graph_pairs={} bam_reads={} pe_pairs={} | linked(high={} medium={} low={}) binned={} binned_ge2x={} unbinned_relinked_hi_med={} elapsed={:.1}ms",
        mag_names.len(),
        host_contigs.len(),
        mge_contigs.len(),
        n_samples,
        n_crispr_arrays,
        host_spacers.len(),
        crispr_map.len(),
        kmer_map.len(),
        gfa_links,
        graph_map.len(),
        bam_records,
        pe_map.len(),
        summary.total_linked_high,
        summary.total_linked_medium,
        summary.total_linked_low,
        summary.mges_currently_binned,
        summary.binned_high_copy_ge2x,
        summary.unbinned_relinked_high + summary.unbinned_relinked_medium,
        elapsed_ms
    );

    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("[plasmid-link-rs] error: {}", err);
        process::exit(1);
    }
}
