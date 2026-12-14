//! CLI entrypoint for `gtdb-place-rs`: `build`, `build-gtdb-r232`, `classify`, and `inspect`.

use std::collections::HashMap;
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

use gtdb_place_rs::classify::{
    classify_genome_file, ClassifyConfig, PlacementResult, SummaryFormat,
};
use gtdb_place_rs::db::{GtdbDatabase, SketchedRef};
use gtdb_place_rs::io::{
    collect_fasta_files, collect_protein_files, read_fasta, read_radii_tsv, read_taxonomy_tsv,
};
use gtdb_place_rs::orf::call_orfs;
use gtdb_place_rs::r232::{
    build_gtdb_r232, classify_genome_file_r232, is_v2_database, BuildR232Config, GtdbR232Database,
};
use gtdb_place_rs::sketch::{sketch_dna_ref, sketch_proteins};
use gtdb_place_rs::taxonomy::{Domain, RankThresholds, TaxLineage};

fn print_usage() {
    eprintln!(
        "gtdb-place-rs 0.2.0 — pure-Rust GTDB-Tk-style MAG taxonomic placement (full GTDB r232)

USAGE:
  gtdb-place-rs build [OPTIONS]
  gtdb-place-rs build-gtdb-r232 [OPTIONS]
  gtdb-place-rs classify [OPTIONS]
  gtdb-place-rs inspect --db <file.gtdb|file.gtdb232>

BUILD OPTIONS (custom FASTA reference set -> .gtdb v1):
  --genome-dir <DIR>     Directory of reference genome FASTAs (.fa/.fna/.fasta[.gz]) [required]
  --taxonomy <TSV>       2-column GTDB taxonomy TSV (genome_id<TAB>d__...;s__...)    [required]
  --out <FILE.gtdb>      Output binary database path                                 [required]
  --proteins-dir <DIR>   Optional directory of marker/proteome .faa[.gz] files
  --radii <TSV>          Optional GTDB species ANI radii TSV (default radius 95.0)
  --kmer <INT>           Canonical DNA k-mer size (1..=31, default: 31)
  --scale <INT>          DNA FracMinHash scale (default: 500)
  --aa-scale <INT>       Protein FracMinHash scale (default: 25)
  --min-orf-aa <INT>     Minimum ORF length in aa for built-in ORF caller (default: 80)
  --threads <INT>        Worker threads (default: 2)

BUILD-GTDB-R232 OPTIONS (full GTDB r232 199,923 species reps -> .gtdb232 v2):
  --gtdbtk-db <DIR>      GTDB-Tk r232 reference directory (with taxonomy/, radii/,
                         metadata/, skani/database/markers.bin, msa/)                [required]
  --out <FILE.gtdb232>   Output compact binary .gtdb232 index path                   [required]
  --dna-sub <INT>        Subsample divisor on skani 1/1000 21-mer markers (default: 3)
  --aa-scale-bac <INT>   FracMinHash scale for bac120 marker proteins (default: 50)
  --aa-scale-arc <INT>   FracMinHash scale for ar53 marker proteins (default: 12)
  --threads <INT>        Worker threads (default: 2)

CLASSIFY OPTIONS (auto-detects .gtdb v1 and .gtdb232 v2):
  --db <FILE>            Binary reference database (.gtdb or .gtdb232)               [required]
  --genome-dir <DIR>     Directory of query MAG FASTA files                          [required]
  --out-dir <DIR>        Output directory for GTDB-Tk summary TSVs                   [required]
  --extension <EXT>      Optional FASTA extension filter (e.g., fa, fna, fasta)
  --proteins-dir <DIR>   Optional directory of pre-called query .faa[.gz] files
  --format <v24|compact> Summary column schema: v24 (20-col phylogeny.nf, default) or compact (11-col)
  --ani-threshold <FLT>  Minimum ANI (%) for Stage-1 species assignment (default: 95.0)
  --af-threshold <FLT>   Minimum AF (0..1) for Stage-1 species assignment (default: 0.50)
  --top-k <INT>          Top-k neighbors for Stage-2 AAI clade LCA (default: 5; min 8 on v2)
  --min-orf-aa <INT>     Minimum ORF length in aa for built-in ORF caller (default: 80)
  --compat-pplacer-col   Populate pplacer_taxonomy with assigned taxonomy (default: N/A)
  --json <FILE>          Optional JSON summary output path
  --threads <INT>        Worker threads (default: 2)

INSPECT OPTIONS:
  --db <FILE>            Inspect a binary .gtdb or .gtdb232 reference database

NOTES:
  - Stage-1 ANI screening estimates ANI from 21-mer survival (K_EFF_DNA21 = 18.2 on
    subsampled skani markers) rather than base-level alignment; expect ~0.5-1% lineage-
    dependent variance around the 95% species boundary relative to alignment-based skani.
  - Stage-2 novel-species placement uses k-mer marker AAI, top-k clade LCA, and piecewise-
    linear RED interpolation rather than pplacer phylogenetic tree placement. By default,
    pplacer_taxonomy is set to \"N/A\" (opt in with --compat-pplacer-col) and warnings
    includes \"RED estimated from marker AAI (not phylogenetic tree)\".
  - Built-in ORF calling tests NCBI translation tables 11 and 4 and selects table 4 when
    cd4 - cd11 > 0.05 and cd4 > 0.7."
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    let res = match args[1].as_str() {
        "build" => cmd_build(&args[2..]),
        "build-gtdb-r232" | "build_gtdb_r232" => cmd_build_r232(&args[2..]),
        "classify" => cmd_classify(&args[2..]),
        "inspect" => cmd_inspect(&args[2..]),
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("gtdb-place-rs 0.2.0");
            Ok(())
        }
        other => Err(format!("unknown subcommand '{}'", other)),
    };

    if let Err(e) = res {
        eprintln!("[ERROR] {}", e);
        process::exit(1);
    }
}

fn next_arg<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, String> {
    *i += 1;
    args.get(*i)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("missing value for {}", flag))
}

fn cmd_build(args: &[String]) -> Result<(), String> {
    let mut genome_dir: Option<PathBuf> = None;
    let mut taxonomy_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut proteins_dir: Option<PathBuf> = None;
    let mut radii_path: Option<PathBuf> = None;
    let mut dna_k: u32 = 31;
    let mut dna_scale: u64 = 500;
    let mut aa_scale: u64 = 25;
    let mut min_orf_aa: usize = 80;
    let mut threads: usize = 2;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--genome-dir" | "--genome_dir" => {
                genome_dir = Some(PathBuf::from(next_arg(args, &mut i, "--genome-dir")?));
            }
            "--taxonomy" => {
                taxonomy_path = Some(PathBuf::from(next_arg(args, &mut i, "--taxonomy")?));
            }
            "--out" | "-o" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")?));
            }
            "--proteins-dir" | "--proteins_dir" => {
                proteins_dir = Some(PathBuf::from(next_arg(args, &mut i, "--proteins-dir")?));
            }
            "--radii" => {
                radii_path = Some(PathBuf::from(next_arg(args, &mut i, "--radii")?));
            }
            "--kmer" | "-k" => {
                dna_k = next_arg(args, &mut i, "--kmer")?
                    .parse()
                    .map_err(|_| "invalid --kmer".to_string())?;
            }
            "--scale" => {
                dna_scale = next_arg(args, &mut i, "--scale")?
                    .parse()
                    .map_err(|_| "invalid --scale".to_string())?;
            }
            "--aa-scale" => {
                aa_scale = next_arg(args, &mut i, "--aa-scale")?
                    .parse()
                    .map_err(|_| "invalid --aa-scale".to_string())?;
            }
            "--min-orf-aa" => {
                min_orf_aa = next_arg(args, &mut i, "--min-orf-aa")?
                    .parse()
                    .map_err(|_| "invalid --min-orf-aa".to_string())?;
            }
            "--threads" | "--cpus" | "-t" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("unknown build flag '{}'", other)),
        }
        i += 1;
    }

    let genome_dir = genome_dir.ok_or("build requires --genome-dir")?;
    let taxonomy_path = taxonomy_path.ok_or("build requires --taxonomy")?;
    let out_path = out_path.ok_or("build requires --out")?;
    if !(1..=31).contains(&dna_k) {
        return Err("--kmer must be between 1 and 31".to_string());
    }

    let t0 = Instant::now();
    let tax_map = read_taxonomy_tsv(&taxonomy_path)?;
    let (radii_by_genome, radii_by_species) = match &radii_path {
        Some(p) => read_radii_tsv(p)?,
        None => (HashMap::new(), HashMap::new()),
    };
    let prot_map = match &proteins_dir {
        Some(d) => collect_protein_files(d)?,
        None => HashMap::new(),
    };

    let all_genomes = collect_fasta_files(&genome_dir, None)?;
    if all_genomes.is_empty() {
        return Err(format!(
            "no FASTA files found in {}",
            genome_dir.display()
        ));
    }

    // Match genomes to taxonomy entries.
    let mut jobs: Vec<(String, PathBuf, TaxLineage, f32, Option<PathBuf>)> = Vec::new();
    let mut skipped = 0usize;
    for (gid, gpath) in all_genomes {
        let tax_str = match tax_map.get(&gid) {
            Some(t) => t,
            None => {
                skipped += 1;
                continue;
            }
        };
        let lineage = TaxLineage::parse(tax_str)?;
        let radius = radii_by_genome
            .get(&gid)
            .copied()
            .or_else(|| radii_by_species.get(&lineage.ranks[6]).copied())
            .unwrap_or(95.0);
        let ppath = prot_map.get(&gid).cloned();
        jobs.push((gid, gpath, lineage, radius, ppath));
    }
    if jobs.is_empty() {
        return Err("no genomes in --genome-dir matched IDs in --taxonomy".to_string());
    }
    if skipped > 0 {
        eprintln!(
            "[INFO] Skipped {} genomes without matching taxonomy IDs",
            skipped
        );
    }

    let n_jobs = jobs.len();
    let n_workers = threads.min(n_jobs).max(1);
    let next_idx = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<SketchedRef>>> =
        Mutex::new((0..n_jobs).map(|_| None).collect());
    let first_err: Mutex<Option<String>> = Mutex::new(None);

    thread::scope(|s| {
        for _ in 0..n_workers {
            s.spawn(|| loop {
                if first_err.lock().unwrap().is_some() {
                    break;
                }
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                if idx >= n_jobs {
                    break;
                }
                let (gid, gpath, lineage, radius, ppath) = &jobs[idx];
                let res: Result<SketchedRef, String> = (|| {
                    let contigs = read_fasta(gpath)?;
                    let dna = sketch_dna_ref(&contigs, dna_k as usize, dna_scale);
                    let protein = if let Some(pp) = ppath {
                        let precs = read_fasta(pp)?;
                        let seqs: Vec<&[u8]> = precs.iter().map(|r| r.seq.as_slice()).collect();
                        sketch_proteins(&seqs, aa_scale)
                    } else {
                        let called = call_orfs(&contigs, min_orf_aa);
                        sketch_proteins(&called.proteins, aa_scale)
                    };
                    Ok(SketchedRef {
                        genome_id: gid.clone(),
                        taxonomy: lineage.clone(),
                        ani_radius: *radius,
                        dna,
                        protein,
                    })
                })();
                match res {
                    Ok(sk) => {
                        results.lock().unwrap()[idx] = Some(sk);
                    }
                    Err(e) => {
                        let mut guard = first_err.lock().unwrap();
                        if guard.is_none() {
                            *guard = Some(format!("genome '{}': {}", gid, e));
                        }
                        break;
                    }
                }
            });
        }
    });

    if let Some(e) = first_err.into_inner().unwrap() {
        return Err(e);
    }

    let sketched: Vec<SketchedRef> = results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|opt| opt.unwrap())
        .collect();

    let db = GtdbDatabase::build(dna_k, dna_scale, aa_scale, sketched);
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
        }
    }
    db.save(&out_path)?;

    let size_bytes = fs::metadata(&out_path).map(|m| m.len()).unwrap_or(0);
    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "[INFO] Built {} ({:.2} MB) in {:.3}s: {} refs, {} DNA hashes, {} AA7 keys, {} AAr10 keys (mode={})",
        out_path.display(),
        size_bytes as f64 / (1024.0 * 1024.0),
        elapsed,
        db.refs.len(),
        db.dna_index.keys.len(),
        db.aa_exact_index.keys.len(),
        db.aa_red_index.keys.len(),
        if db.marker_mode { "marker" } else { "proteome" }
    );
    Ok(())
}

fn cmd_build_r232(args: &[String]) -> Result<(), String> {
    let mut gtdbtk_db: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut cfg = BuildR232Config::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--gtdbtk-db" | "--gtdbtk_db" => {
                gtdbtk_db = Some(PathBuf::from(next_arg(args, &mut i, "--gtdbtk-db")?));
            }
            "--out" | "-o" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")?));
            }
            "--dna-sub" => {
                cfg.dna_sub = next_arg(args, &mut i, "--dna-sub")?
                    .parse::<u64>()
                    .map_err(|_| "invalid --dna-sub".to_string())?
                    .max(1);
            }
            "--aa-scale-bac" => {
                cfg.aa_scale_bac = next_arg(args, &mut i, "--aa-scale-bac")?
                    .parse::<u64>()
                    .map_err(|_| "invalid --aa-scale-bac".to_string())?
                    .max(1);
            }
            "--aa-scale-arc" => {
                cfg.aa_scale_arc = next_arg(args, &mut i, "--aa-scale-arc")?
                    .parse::<u64>()
                    .map_err(|_| "invalid --aa-scale-arc".to_string())?
                    .max(1);
            }
            "--threads" | "--cpus" | "-t" => {
                cfg.threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("unknown build-gtdb-r232 flag '{}'", other)),
        }
        i += 1;
    }

    let gtdbtk_db = gtdbtk_db.ok_or("build-gtdb-r232 requires --gtdbtk-db")?;
    let out_path = out_path.ok_or("build-gtdb-r232 requires --out")?;

    let stats = build_gtdb_r232(&gtdbtk_db, &out_path, &cfg)?;
    eprintln!(
        "[INFO] Built {} ({:.2} MB) in {:.2}s: {} refs ({} Bacteria, {} Archaea), DNA=({} keys, {} post), bac120=({}/{} keys), ar53=({}/{} keys)",
        out_path.display(),
        stats.size_bytes as f64 / (1024.0 * 1024.0),
        stats.elapsed_s,
        stats.num_refs,
        stats.num_bac,
        stats.num_arc,
        stats.dna_keys,
        stats.dna_postings,
        stats.bac7_keys,
        stats.bac9_keys,
        stats.arc7_keys,
        stats.arc9_keys
    );
    Ok(())
}

fn cmd_classify(args: &[String]) -> Result<(), String> {
    let mut db_path: Option<PathBuf> = None;
    let mut genome_dir: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut ext_filter: Option<String> = None;
    let mut proteins_dir: Option<PathBuf> = None;
    let mut json_out: Option<PathBuf> = None;
    let mut threads: usize = 2;
    let mut cfg = ClassifyConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--db" => {
                db_path = Some(PathBuf::from(next_arg(args, &mut i, "--db")?));
            }
            "--genome-dir" | "--genome_dir" => {
                genome_dir = Some(PathBuf::from(next_arg(args, &mut i, "--genome-dir")?));
            }
            "--out-dir" | "--out_dir" | "-o" => {
                out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir")?));
            }
            "--extension" | "-x" => {
                ext_filter = Some(next_arg(args, &mut i, "--extension")?.to_string());
            }
            "--proteins-dir" | "--proteins_dir" => {
                proteins_dir = Some(PathBuf::from(next_arg(args, &mut i, "--proteins-dir")?));
            }
            "--format" => {
                let v = next_arg(args, &mut i, "--format")?;
                cfg.format = match v {
                    "v24" | "gtdbtk" | "full" => SummaryFormat::V24,
                    "compact" | "v21" | "legacy" => SummaryFormat::Compact,
                    _ => return Err(format!("invalid --format '{}' (expected v24|compact)", v)),
                };
            }
            "--ani-threshold" => {
                cfg.ani_threshold = next_arg(args, &mut i, "--ani-threshold")?
                    .parse()
                    .map_err(|_| "invalid --ani-threshold".to_string())?;
            }
            "--af-threshold" => {
                cfg.af_threshold = next_arg(args, &mut i, "--af-threshold")?
                    .parse()
                    .map_err(|_| "invalid --af-threshold".to_string())?;
            }
            "--top-k" => {
                cfg.top_k = next_arg(args, &mut i, "--top-k")?
                    .parse()
                    .map_err(|_| "invalid --top-k".to_string())?;
            }
            "--min-orf-aa" => {
                cfg.min_orf_aa = next_arg(args, &mut i, "--min-orf-aa")?
                    .parse()
                    .map_err(|_| "invalid --min-orf-aa".to_string())?;
            }
            "--compat-pplacer-col" | "--compat_pplacer_col" => {
                cfg.compat_pplacer_col = true;
            }
            "--genus-aai" => {
                cfg.thresholds.genus_aai = next_arg(args, &mut i, "--genus-aai")?
                    .parse()
                    .map_err(|_| "invalid --genus-aai".to_string())?;
            }
            "--family-aai" => {
                cfg.thresholds.family_aai = next_arg(args, &mut i, "--family-aai")?
                    .parse()
                    .map_err(|_| "invalid --family-aai".to_string())?;
            }
            "--order-aai" => {
                cfg.thresholds.order_aai = next_arg(args, &mut i, "--order-aai")?
                    .parse()
                    .map_err(|_| "invalid --order-aai".to_string())?;
            }
            "--class-aai" => {
                cfg.thresholds.class_aai = next_arg(args, &mut i, "--class-aai")?
                    .parse()
                    .map_err(|_| "invalid --class-aai".to_string())?;
            }
            "--phylum-aai" => {
                cfg.thresholds.phylum_aai = next_arg(args, &mut i, "--phylum-aai")?
                    .parse()
                    .map_err(|_| "invalid --phylum-aai".to_string())?;
            }
            "--json" => {
                json_out = Some(PathBuf::from(next_arg(args, &mut i, "--json")?));
            }
            "--threads" | "--cpus" | "-t" => {
                threads = next_arg(args, &mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("unknown classify flag '{}'", other)),
        }
        i += 1;
    }

    let db_path = db_path.ok_or("classify requires --db")?;
    let genome_dir = genome_dir.ok_or("classify requires --genome-dir")?;
    let out_dir = out_dir.ok_or("classify requires --out-dir")?;

    let t0 = Instant::now();
    let is_v2 = is_v2_database(&db_path)?;

    let genomes = collect_fasta_files(&genome_dir, ext_filter.as_deref())?;
    if genomes.is_empty() {
        return Err(format!(
            "no query genome FASTA files found in {}",
            genome_dir.display()
        ));
    }
    let prot_map = match &proteins_dir {
        Some(d) => collect_protein_files(d)?,
        None => HashMap::new(),
    };

    let n_jobs = genomes.len();
    let n_workers = threads.min(n_jobs).max(1);
    let next_idx = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<PlacementResult>>> =
        Mutex::new((0..n_jobs).map(|_| None).collect());
    let first_err: Mutex<Option<String>> = Mutex::new(None);

    let (t_load, t_cls) = if is_v2 {
        let db = GtdbR232Database::load(&db_path)?;
        let t_load = t0.elapsed().as_secs_f64();
        let t_cls0 = Instant::now();
        thread::scope(|s| {
            for _ in 0..n_workers {
                s.spawn(|| loop {
                    if first_err.lock().unwrap().is_some() {
                        break;
                    }
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_jobs {
                        break;
                    }
                    let (gid, gpath) = &genomes[idx];
                    let ppath = prot_map.get(gid).map(|p| p.as_path());
                    match classify_genome_file_r232(&db, gid, gpath, ppath, &cfg) {
                        Ok(res) => {
                            results.lock().unwrap()[idx] = Some(res);
                        }
                        Err(e) => {
                            let mut guard = first_err.lock().unwrap();
                            if guard.is_none() {
                                *guard = Some(format!("query '{}': {}", gid, e));
                            }
                            break;
                        }
                    }
                });
            }
        });
        (t_load, t_cls0.elapsed().as_secs_f64())
    } else {
        let db = GtdbDatabase::load(&db_path)?;
        let t_load = t0.elapsed().as_secs_f64();
        let t_cls0 = Instant::now();
        thread::scope(|s| {
            for _ in 0..n_workers {
                s.spawn(|| loop {
                    if first_err.lock().unwrap().is_some() {
                        break;
                    }
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_jobs {
                        break;
                    }
                    let (gid, gpath) = &genomes[idx];
                    let ppath = prot_map.get(gid).map(|p| p.as_path());
                    match classify_genome_file(&db, gid, gpath, ppath, &cfg) {
                        Ok(res) => {
                            results.lock().unwrap()[idx] = Some(res);
                        }
                        Err(e) => {
                            let mut guard = first_err.lock().unwrap();
                            if guard.is_none() {
                                *guard = Some(format!("query '{}': {}", gid, e));
                            }
                            break;
                        }
                    }
                });
            }
        });
        (t_load, t_cls0.elapsed().as_secs_f64())
    };

    if let Some(e) = first_err.into_inner().unwrap() {
        return Err(e);
    }

    let placed: Vec<PlacementResult> = results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|o| o.unwrap())
        .collect();

    fs::create_dir_all(&out_dir)
        .map_err(|e| format!("failed to create {}: {}", out_dir.display(), e))?;

    let bac_rows: Vec<&PlacementResult> = placed
        .iter()
        .filter(|r| r.domain == Domain::Bacteria)
        .collect();
    let arc_rows: Vec<&PlacementResult> = placed
        .iter()
        .filter(|r| r.domain == Domain::Archaea)
        .collect();
    let all_rows: Vec<&PlacementResult> = placed.iter().collect();

    write_summary_tsv(
        &out_dir.join("gtdbtk.bac120.summary.tsv"),
        &bac_rows,
        cfg.format,
    )?;
    write_summary_tsv(
        &out_dir.join("gtdbtk.ar53.summary.tsv"),
        &arc_rows,
        cfg.format,
    )?;
    write_summary_tsv(
        &out_dir.join("gtdbtk_taxonomy.tsv"),
        &all_rows,
        cfg.format,
    )?;

    if let Some(jp) = json_out {
        write_json_summary(&jp, &placed, t_load, t_cls)?;
    }

    let total_s = t0.elapsed().as_secs_f64();
    let mags_per_s = if t_cls > 0.0 {
        n_jobs as f64 / t_cls
    } else {
        0.0
    };
    eprintln!(
        "[INFO] Classified {} MAGs ({} bac120, {} ar53, {} other) in {:.3}s (load {:.3}s, classify {:.3}s, {:.2} MAGs/s)",
        n_jobs,
        bac_rows.len(),
        arc_rows.len(),
        n_jobs - bac_rows.len() - arc_rows.len(),
        total_s,
        t_load,
        t_cls,
        mags_per_s
    );
    Ok(())
}

fn cmd_inspect(args: &[String]) -> Result<(), String> {
    let mut db_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--db" => db_path = Some(PathBuf::from(next_arg(args, &mut i, "--db")?)),
            other => return Err(format!("unknown inspect flag '{}'", other)),
        }
        i += 1;
    }
    let db_path = db_path.ok_or("inspect requires --db")?;
    let size_bytes = fs::metadata(&db_path).map(|m| m.len()).unwrap_or(0);
    if is_v2_database(&db_path)? {
        let db = GtdbR232Database::load(&db_path)?;
        println!("database: {}", db_path.display());
        println!("format: gtdb232 v2");
        println!("size_bytes: {}", size_bytes);
        println!(
            "dna_k: {}  dna_base_scale: {}  dna_sub: {}  effective_dna_scale: {}",
            db.dna_k,
            db.dna_base_scale,
            db.dna_sub,
            db.dna_base_scale * db.dna_sub
        );
        println!(
            "aa_scale_bac: {}  aa_scale_arc: {}",
            db.aa_scale_bac, db.aa_scale_arc
        );
        println!(
            "references: {} (Bacteria={}, Archaea={})",
            db.refs.len(),
            db.num_bac,
            db.num_arc
        );
        println!(
            "dna_index: {} unique 21-mers, {} postings, bloom_words={}",
            db.dna_index.key_lo.len(),
            db.dna_index.postings.len(),
            db.dna_index.bloom.len()
        );
        println!(
            "bac120_index: exact7=({} keys, {} post), red9=({} keys, {} post)",
            db.bac7_index.keys.len(),
            db.bac7_index.postings.len(),
            db.bac9_index.keys.len(),
            db.bac9_index.postings.len()
        );
        println!(
            "ar53_index: exact7=({} keys, {} post), red9=({} keys, {} post)",
            db.arc7_index.keys.len(),
            db.arc7_index.postings.len(),
            db.arc9_index.keys.len(),
            db.arc9_index.postings.len()
        );
        return Ok(());
    }
    let db = GtdbDatabase::load(&db_path)?;

    let mut n_bac = 0usize;
    let mut n_arc = 0usize;
    let mut n_euk = 0usize;
    let mut n_unk = 0usize;
    for r in &db.refs {
        match r.domain {
            Domain::Bacteria => n_bac += 1,
            Domain::Archaea => n_arc += 1,
            Domain::Eukaryota => n_euk += 1,
            Domain::Unknown => n_unk += 1,
        }
    }
    println!("database: {}", db_path.display());
    println!("size_bytes: {}", size_bytes);
    println!("dna_k: {}  dna_scale: {}", db.dna_k, db.dna_scale);
    println!(
        "aa_exact_k: {}  aa_red_k: {}  aa_scale: {}  mode: {}",
        db.aa_exact_k,
        db.aa_red_k,
        db.aa_scale,
        if db.marker_mode { "marker" } else { "proteome" }
    );
    println!(
        "references: {} (Bacteria={}, Archaea={}, Eukaryota={}, Unknown={})",
        db.refs.len(),
        n_bac,
        n_arc,
        n_euk,
        n_unk
    );
    println!(
        "dna_index: {} unique keys, {} postings",
        db.dna_index.keys.len(),
        db.dna_index.postings.len()
    );
    println!(
        "aa_exact_index: {} unique keys, {} postings",
        db.aa_exact_index.keys.len(),
        db.aa_exact_index.postings.len()
    );
    println!(
        "aa_red_index: {} unique keys, {} postings",
        db.aa_red_index.keys.len(),
        db.aa_red_index.postings.len()
    );
    Ok(())
}

fn write_summary_tsv(
    path: &Path,
    rows: &[&PlacementResult],
    format: SummaryFormat,
) -> Result<(), String> {
    let file = File::create(path)
        .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(w, "{}", format.header()).map_err(|e| format!("write error: {}", e))?;
    for r in rows {
        writeln!(w, "{}", r.to_tsv_row(format)).map_err(|e| format!("write error: {}", e))?;
    }
    w.flush().map_err(|e| format!("flush error: {}", e))?;
    Ok(())
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn opt_f64_json(v: Option<f64>) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{:.4}", x),
        _ => "null".to_string(),
    }
}

fn write_json_summary(
    path: &Path,
    rows: &[PlacementResult],
    load_s: f64,
    classify_s: f64,
) -> Result<(), String> {
    let file = File::create(path)
        .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(w, "{{").map_err(|e| format!("write error: {}", e))?;
    writeln!(w, "  \"db_load_s\": {:.6},", load_s).map_err(|e| format!("write error: {}", e))?;
    writeln!(w, "  \"classify_s\": {:.6},", classify_s)
        .map_err(|e| format!("write error: {}", e))?;
    writeln!(w, "  \"total_mags\": {},", rows.len()).map_err(|e| format!("write error: {}", e))?;
    writeln!(w, "  \"results\": [").map_err(|e| format!("write error: {}", e))?;
    for (idx, r) in rows.iter().enumerate() {
        let comma = if idx + 1 < rows.len() { "," } else { "" };
        writeln!(
            w,
            "    {{\"user_genome\": {}, \"domain\": {}, \"classification\": {}, \"classification_method\": {}, \"closest_genome_reference\": {}, \"closest_placement_reference\": {}, \"best_ani\": {}, \"best_af\": {}, \"best_aai\": {}, \"red_value\": {}, \"msa_percent\": {:.2}, \"bac_marker_hits\": {}, \"arc_marker_hits\": {}, \"coding_density\": {:.4}, \"warnings\": {}}}{}",
            json_escape(&r.user_genome),
            json_escape(r.domain.gtdb_label()),
            json_escape(&r.classification),
            json_escape(&r.classification_method),
            json_escape(&r.closest_genome_reference),
            json_escape(&r.closest_placement_reference),
            opt_f64_json(r.best_ani),
            opt_f64_json(r.best_af),
            opt_f64_json(r.best_aai),
            opt_f64_json(r.red_numeric),
            r.msa_numeric,
            r.bac_marker_hits,
            r.arc_marker_hits,
            r.coding_density,
            json_escape(&r.warnings),
            comma
        )
        .map_err(|e| format!("write error: {}", e))?;
    }
    writeln!(w, "  ]").map_err(|e| format!("write error: {}", e))?;
    writeln!(w, "}}").map_err(|e| format!("write error: {}", e))?;
    w.flush().map_err(|e| format!("flush error: {}", e))?;
    Ok(())
}

#[allow(dead_code)]
fn _keep_rank_thresholds_import(_: RankThresholds) {}
