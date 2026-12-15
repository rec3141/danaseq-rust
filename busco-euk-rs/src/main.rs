//! CLI entry point for `busco-euk-rs`.

use std::collections::{BTreeMap, HashSet};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use busco_euk_rs::assess::{
    evaluate_hits, hits_from_tblout, validate_tblout_hits_against_odb, AssessmentResult,
};
use busco_euk_rs::fasta::{compute_assembly_stats, read_fasta, FastaRecord};
use busco_euk_rs::hmm::{parse_hmmer_domtblout, parse_hmmer_tblout};
use busco_euk_rs::odb::{build_from_hmms, build_odb, BuildOdbConfig, EukOdb};
use busco_euk_rs::output::{
    write_busco_svg, write_full_table_tsv, write_summary_json, write_summary_tsv,
};
use busco_euk_rs::search::{
    search_genome_spliced, search_genome_via_metaeuk, search_proteins, PreparedOdb,
};

const VERSION: &str = "0.1.0";

fn main() {
    if let Err(e) = run() {
        eprintln!("[busco-euk-rs] ERROR: {}", e);
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 || matches!(args[1].as_str(), "-h" | "--help" | "help") {
        print_usage();
        return Ok(());
    }
    if matches!(args[1].as_str(), "-V" | "--version") {
        println!("busco-euk-rs {}", VERSION);
        return Ok(());
    }

    match args[1].as_str() {
        "build-odb" => run_build_odb(&args[2..]),
        "assess" => run_assess(&args[2..]),
        "info" => run_info(&args[2..]),
        other => Err(format!(
            "Unknown subcommand '{}'. Expected 'assess', 'build-odb', or 'info'.",
            other
        )),
    }
}

fn print_usage() {
    eprintln!(
        "busco-euk-rs {} — Zero-dependency pure-Rust eukaryotic MAG completeness & ploidy-vs-chimera assessment\n\
\n\
USAGE:\n\
  busco-euk-rs assess -i <genome.fa|proteins.faa|dir> [OPTIONS]\n\
  busco-euk-rs build-odb (--hmms <file|dir> | --proteomes <dir|files>) -o <out.eukodb> [OPTIONS]\n\
  busco-euk-rs info --odb <file.eukodb>\n\
\n\
ASSESS OPTIONS:\n\
  -i, --input <PATH>          Input FASTA/FAA (.gz supported) or directory of MAGs (repeatable)\n\
  -m, --mode <MODE>           genome | proteins | auto (default: auto)\n\
  -o, --outdir <DIR>          Output directory (default: ./busco_euk_out)\n\
      --odb <FILE>            External .eukodb marker database (or set BUSCO_EUK_ODB env var)\n\
      --hmms <FILE|DIR>       External BUSCO/Pfam/KOfam .hmm file or directory\n\
      --scores-cutoff <FILE>  BUSCO scores_cutoff file (used with --hmms)\n\
      --lengths-cutoff <FILE> BUSCO lengths_cutoff file (used with --hmms)\n\
      --ko-list <FILE>        KOfam ko_list metadata table (used with --hmms)\n\
      --tblout <FILE>         Precomputed hmmsearch/hmmscan-rs --tblout (or --domtblout) table\n\
      --domtblout <FILE>      Precomputed hmmsearch --domtblout domain hit table\n\
      --metaeuk-bin <PATH>    Optional metaeuk-rs binary for ab initio multi-exon gene calling\n\
      --ploidy-check          Enable diploid-vs-chimera discrimination (default: enabled)\n\
      --no-ploidy-check       Disable diploid-vs-chimera discrimination\n\
      --svg <FILE>            Output standalone SVG stacked horizontal BUSCO chart\n\
  -t, --threads <N>           Number of worker threads (default: 2)\n\
  -q, --quiet                 Suppress progress logging\n\
\n\
BUILD-ODB OPTIONS:\n\
      --hmms <FILE|DIR>       Input .hmm file or directory\n\
      --scores-cutoff <FILE>  BUSCO scores_cutoff file\n\
      --lengths-cutoff <FILE> BUSCO lengths_cutoff file\n\
      --ko-list <FILE>        KOfam ko_list metadata table\n\
      --proteomes <PATH>      Input eukaryotic reference proteome FASTA or directory (repeatable)\n\
      --neg-proteomes <FILE>  Prokaryotic (bacteria+archaea) negative-control FAA for cutoff calibration\n\
      --name <STR>            ODB lineage name (default: custom_euk_odb)\n\
      --min-presence <FLOAT>  Min proteome presence fraction for ortholog clustering (default: 0.8)\n\
      --max-markers <N>       Max markers to extract in proteome mode (default: 200)\n\
  -o, --out <FILE>            Output .eukodb file path\n\
  -t, --threads <N>           Worker threads (default: 2)\n",
        VERSION
    );
}

fn run_info(args: &[String]) -> Result<(), String> {
    let mut odb_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--odb" => {
                i += 1;
                odb_path = Some(PathBuf::from(args.get(i).ok_or("--odb requires a path")?));
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => return Err(format!("Unknown info argument: {}", other)),
        }
        i += 1;
    }

    let odb = EukOdb::load_from_path_or_env(odb_path.as_deref())?;
    println!(
        "ODB: {} v{} ({} markers)",
        odb.name,
        odb.version,
        odb.markers.len()
    );
    let mut cats: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for m in &odb.markers {
        *cats.entry(m.category.as_str()).or_insert(0) += 1;
    }
    for (c, n) in cats {
        println!("  {:24} : {}", c, n);
    }
    Ok(())
}

fn run_build_odb(args: &[String]) -> Result<(), String> {
    let mut name = "custom_euk_odb".to_string();
    let mut hmms_path: Option<PathBuf> = None;
    let mut scores_cutoff: Option<PathBuf> = None;
    let mut lengths_cutoff: Option<PathBuf> = None;
    let mut ko_list: Option<PathBuf> = None;
    let mut proteomes: Vec<PathBuf> = Vec::new();
    let mut neg_proteomes: Option<PathBuf> = None;
    let mut min_presence_frac = 0.80_f32;
    let mut max_markers = 200usize;
    let mut threads = 2usize;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "--name" => {
                i += 1;
                name = args.get(i).ok_or("--name requires a value")?.clone();
            }
            "--hmms" => {
                i += 1;
                hmms_path = Some(PathBuf::from(args.get(i).ok_or("--hmms requires a path")?));
            }
            "--scores-cutoff" => {
                i += 1;
                scores_cutoff = Some(PathBuf::from(
                    args.get(i).ok_or("--scores-cutoff requires a path")?,
                ));
            }
            "--lengths-cutoff" => {
                i += 1;
                lengths_cutoff = Some(PathBuf::from(
                    args.get(i).ok_or("--lengths-cutoff requires a path")?,
                ));
            }
            "--ko-list" => {
                i += 1;
                ko_list = Some(PathBuf::from(args.get(i).ok_or("--ko-list requires a path")?));
            }
            "--proteomes" => {
                i += 1;
                proteomes.push(PathBuf::from(
                    args.get(i).ok_or("--proteomes requires a path")?,
                ));
            }
            "--neg-proteomes" => {
                i += 1;
                neg_proteomes = Some(PathBuf::from(
                    args.get(i).ok_or("--neg-proteomes requires a path")?,
                ));
            }
            "--min-presence" => {
                i += 1;
                min_presence_frac = args
                    .get(i)
                    .ok_or("--min-presence requires a float")?
                    .parse()
                    .map_err(|_| "Invalid --min-presence")?;
            }
            "--max-markers" => {
                i += 1;
                max_markers = args
                    .get(i)
                    .ok_or("--max-markers requires an integer")?
                    .parse()
                    .map_err(|_| "Invalid --max-markers")?;
            }
            "-o" | "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(args.get(i).ok_or("-o/--out requires a path")?));
            }
            "-t" | "--threads" => {
                i += 1;
                threads = args
                    .get(i)
                    .ok_or("-t/--threads requires an integer")?
                    .parse()
                    .map_err(|_| "Invalid --threads")?;
            }
            other => return Err(format!("Unknown build-odb argument: {}", other)),
        }
        i += 1;
    }

    let out = out_path.ok_or("build-odb requires -o/--out <file.eukodb>")?;
    let t0 = Instant::now();
    let cfg = BuildOdbConfig {
        name,
        hmms_path,
        scores_cutoff,
        lengths_cutoff,
        ko_list,
        proteomes,
        neg_proteomes,
        min_presence_frac,
        max_markers,
        threads: threads.max(1),
        out_path: out.clone(),
    };
    let odb = build_odb(&cfg)?;
    let size = fs::metadata(&out).map(|m| m.len()).unwrap_or(0);
    eprintln!(
        "[busco-euk-rs] Built ODB '{}' with {} markers -> {} ({:.1} KB) in {:.2}s",
        odb.name,
        odb.markers.len(),
        out.display(),
        size as f64 / 1024.0,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn run_assess(args: &[String]) -> Result<(), String> {
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut mode = "auto".to_string();
    let mut outdir = PathBuf::from("busco_euk_out");
    let mut odb_path: Option<PathBuf> = None;
    let mut hmms_path: Option<PathBuf> = None;
    let mut scores_cutoff: Option<PathBuf> = None;
    let mut lengths_cutoff: Option<PathBuf> = None;
    let mut ko_list: Option<PathBuf> = None;
    let mut tblout_path: Option<PathBuf> = None;
    let mut domtblout_path: Option<PathBuf> = None;
    let mut metaeuk_bin: Option<PathBuf> = None;
    let mut ploidy_check = true;
    let mut svg_path: Option<PathBuf> = None;
    let mut threads = 2usize;
    let mut quiet = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-i" | "--input" => {
                i += 1;
                inputs.push(PathBuf::from(args.get(i).ok_or("-i/--input requires a path")?));
            }
            "-m" | "--mode" => {
                i += 1;
                mode = args.get(i).ok_or("-m/--mode requires a value")?.to_ascii_lowercase();
                if !matches!(mode.as_str(), "genome" | "proteins" | "auto") {
                    return Err(format!("Invalid --mode '{}': use genome, proteins, or auto", mode));
                }
            }
            "-o" | "--outdir" => {
                i += 1;
                outdir = PathBuf::from(args.get(i).ok_or("-o/--outdir requires a directory")?);
            }
            "--odb" => {
                i += 1;
                odb_path = Some(PathBuf::from(args.get(i).ok_or("--odb requires a path")?));
            }
            "--hmms" => {
                i += 1;
                hmms_path = Some(PathBuf::from(args.get(i).ok_or("--hmms requires a path")?));
            }
            "--scores-cutoff" => {
                i += 1;
                scores_cutoff = Some(PathBuf::from(
                    args.get(i).ok_or("--scores-cutoff requires a path")?,
                ));
            }
            "--lengths-cutoff" => {
                i += 1;
                lengths_cutoff = Some(PathBuf::from(
                    args.get(i).ok_or("--lengths-cutoff requires a path")?,
                ));
            }
            "--ko-list" => {
                i += 1;
                ko_list = Some(PathBuf::from(args.get(i).ok_or("--ko-list requires a path")?));
            }
            "--tblout" => {
                i += 1;
                tblout_path = Some(PathBuf::from(args.get(i).ok_or("--tblout requires a path")?));
            }
            "--domtblout" => {
                i += 1;
                domtblout_path = Some(PathBuf::from(
                    args.get(i).ok_or("--domtblout requires a path")?,
                ));
            }
            "--metaeuk-bin" => {
                i += 1;
                metaeuk_bin = Some(PathBuf::from(
                    args.get(i).ok_or("--metaeuk-bin requires a path")?,
                ));
            }
            "--ploidy-check" => ploidy_check = true,
            "--no-ploidy-check" => ploidy_check = false,
            "--svg" => {
                i += 1;
                svg_path = Some(PathBuf::from(args.get(i).ok_or("--svg requires a path")?));
            }
            "-t" | "--threads" => {
                i += 1;
                threads = args
                    .get(i)
                    .ok_or("-t/--threads requires an integer")?
                    .parse()
                    .map_err(|_| "Invalid --threads")?;
            }
            "-q" | "--quiet" => quiet = true,
            other => {
                if !other.starts_with('-') {
                    inputs.push(PathBuf::from(other));
                } else {
                    return Err(format!("Unknown assess argument: {}", other));
                }
            }
        }
        i += 1;
    }

    if inputs.is_empty() && tblout_path.is_none() && domtblout_path.is_none() {
        return Err(
            "assess requires -i/--input <fasta|dir> (or --tblout/--domtblout <file>)".to_string(),
        );
    }

    // Load marker ODB from explicit --odb, --hmms, or BUSCO_EUK_ODB environment variable
    let odb = if let Some(p) = &odb_path {
        EukOdb::load(p).map_err(|e| format!("Failed to load ODB {}: {}", p.display(), e))?
    } else if let Some(hp) = &hmms_path {
        build_from_hmms(
            "external_hmms",
            hp,
            scores_cutoff.as_deref(),
            lengths_cutoff.as_deref(),
            ko_list.as_deref(),
        )?
    } else {
        EukOdb::load_from_path_or_env(None)?
    };

    let prepared = PreparedOdb::from_odb(&odb);
    let sample_files = collect_input_files(&inputs)?;

    let mut results: Vec<AssessmentResult> = Vec::new();

    let table_spec = match (&domtblout_path, &tblout_path) {
        (Some(p), _) => Some((p.as_path(), true)),
        (None, Some(p)) => Some((p.as_path(), false)),
        (None, None) => None,
    };

    if let Some((tbl_p, force_dom)) = table_spec {
        let tbl_hits = if force_dom {
            parse_hmmer_domtblout(tbl_p)
                .map_err(|e| format!("Failed to parse domtblout {}: {}", tbl_p.display(), e))?
        } else {
            parse_hmmer_tblout(tbl_p)
                .map_err(|e| format!("Failed to parse tblout {}: {}", tbl_p.display(), e))?
        };
        validate_tblout_hits_against_odb(&odb, &tbl_hits)?;
        let has_coords = tbl_hits.iter().all(|h| h.hmm_from.is_some() && h.hmm_to.is_some());
        let mode_label = if force_dom || (has_coords && !tbl_hits.is_empty()) {
            "domtblout"
        } else {
            "tblout"
        };

        if sample_files.is_empty() {
            let t0 = Instant::now();
            if !has_coords && !tbl_hits.is_empty() {
                eprintln!(
                    "[busco-euk-rs] WARNING: --tblout lacks domain coordinates and no -i protein FASTA was supplied; \
                     aligned lengths are unknown (pass --domtblout or -i <proteins.faa> for accurate Complete vs Fragmented classification)."
                );
            }
            let sample_name = stem_name(tbl_p);
            let hits = hits_from_tblout(&odb, &tbl_hits, None);
            let res = evaluate_hits(
                &sample_name,
                mode_label,
                &odb,
                &hits,
                Default::default(),
                None,
                ploidy_check,
                t0.elapsed().as_secs_f64(),
            );
            results.push(res);
        } else {
            // Load all supplied -i proteomes up front so target membership is enforced identically
            // for 1 or N samples and ambiguous cross-sample target IDs are rejected before output.
            let mut loaded_samples: Vec<(String, Vec<FastaRecord>, HashSet<String>)> =
                Vec::with_capacity(sample_files.len());
            for sf in &sample_files {
                let prots = read_fasta(sf)
                    .map_err(|e| format!("Failed to read {}: {}", sf.display(), e))?;
                let id_set: HashSet<String> = prots.iter().map(|p| p.id.clone()).collect();
                loaded_samples.push((stem_name(sf), prots, id_set));
            }

            if loaded_samples.len() > 1 && !tbl_hits.is_empty() {
                let tbl_targets: HashSet<&str> =
                    tbl_hits.iter().map(|h| h.target_name.as_str()).collect();
                let mut target_owners: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
                for (sname, _, id_set) in &loaded_samples {
                    for &t in &tbl_targets {
                        if id_set.contains(t) {
                            target_owners.entry(t).or_default().push(sname.as_str());
                        }
                    }
                }
                let mut conflicts: Vec<String> = Vec::new();
                for (target, owners) in target_owners {
                    if owners.len() > 1 {
                        conflicts.push(format!("'{}' in [{}]", target, owners.join(", ")));
                    }
                }
                if !conflicts.is_empty() {
                    return Err(format!(
                        "Ambiguous table target ownership across -i inputs: {}; use unique target IDs across samples or supply per-sample tables",
                        conflicts.join("; ")
                    ));
                }
            }

            for (sample_name, prots, id_set) in &loaded_samples {
                let t0 = Instant::now();
                let sample_hits: Vec<_> = tbl_hits
                    .iter()
                    .filter(|h| id_set.contains(h.target_name.as_str()))
                    .cloned()
                    .collect();
                let stats = compute_assembly_stats(prots, false);
                let hits = hits_from_tblout(&odb, &sample_hits, Some(prots));
                let res = evaluate_hits(
                    sample_name,
                    mode_label,
                    &odb,
                    &hits,
                    stats,
                    None,
                    ploidy_check,
                    t0.elapsed().as_secs_f64(),
                );
                if !quiet {
                    eprintln!(
                        "[busco-euk-rs] {:28} | {:14} | {} | contam={:.1}% [{}] ({:.2}s)",
                        res.name,
                        res.domain_call,
                        res.busco_notation,
                        res.est_contamination_pct,
                        res.diploid_flag,
                        res.wall_sec
                    );
                }
                results.push(res);
            }
        }
    } else {
        for sf in &sample_files {
            let t0 = Instant::now();
            let sample_name = stem_name(sf);
            let recs = read_fasta(sf)
                .map_err(|e| format!("Failed to read {}: {}", sf.display(), e))?;
            let eff_mode = resolve_mode(&mode, sf, &recs);
            let is_dna = eff_mode == "genome";
            let stats = compute_assembly_stats(&recs, is_dna);

            let hits = if is_dna {
                if let Some(me_bin) = &metaeuk_bin {
                    search_genome_via_metaeuk(me_bin, sf, &recs, &prepared, threads.max(1))?
                } else {
                    search_genome_spliced(&prepared, &recs, threads.max(1))
                }
            } else {
                search_proteins(&prepared, &recs, threads.max(1), true)
            };

            let res = evaluate_hits(
                &sample_name,
                eff_mode,
                &odb,
                &hits,
                stats,
                if is_dna { Some(&recs) } else { None },
                ploidy_check,
                t0.elapsed().as_secs_f64(),
            );
            if !quiet {
                eprintln!(
                    "[busco-euk-rs] {:28} | {:14} | {} | contam={:.1}% [{}] ({:.2}s)",
                    res.name,
                    res.domain_call,
                    res.busco_notation,
                    res.est_contamination_pct,
                    res.diploid_flag,
                    res.wall_sec
                );
            }
            results.push(res);
        }
    }

    fs::create_dir_all(&outdir)
        .map_err(|e| format!("Failed to create output directory {}: {}", outdir.display(), e))?;
    write_summary_tsv(&outdir.join("busco_euk_summary.tsv"), &results)
        .map_err(|e| format!("Failed to write busco_euk_summary.tsv: {}", e))?;
    write_full_table_tsv(&outdir.join("full_table.tsv"), &results, &odb)
        .map_err(|e| format!("Failed to write full_table.tsv: {}", e))?;
    write_summary_json(&outdir.join("summary.json"), &results, &odb)
        .map_err(|e| format!("Failed to write summary.json: {}", e))?;

    let svg_out = svg_path.unwrap_or_else(|| outdir.join("busco_euk_summary.svg"));
    write_busco_svg(&svg_out, &results, &odb.name)
        .map_err(|e| format!("Failed to write SVG {}: {}", svg_out.display(), e))?;

    Ok(())
}

fn collect_input_files(inputs: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
    let mut files = Vec::new();
    for p in inputs {
        if p.is_dir() {
            let entries = fs::read_dir(p)
                .map_err(|e| format!("Failed to read input directory {}: {}", p.display(), e))?;
            let mut dir_files = Vec::new();
            for e in entries.flatten() {
                let ep = e.path();
                if ep.is_file() && is_fasta_filename(&ep) {
                    dir_files.push(ep);
                }
            }
            dir_files.sort();
            files.extend(dir_files);
        } else if p.exists() {
            files.push(p.clone());
        } else {
            return Err(format!("Input path does not exist: {}", p.display()));
        }
    }
    Ok(files)
}

fn is_fasta_filename(p: &Path) -> bool {
    let s = p.to_string_lossy().to_ascii_lowercase();
    let base = s.strip_suffix(".gz").unwrap_or(&s);
    base.ends_with(".fa")
        || base.ends_with(".fna")
        || base.ends_with(".fasta")
        || base.ends_with(".faa")
        || base.ends_with(".fas")
}

fn stem_name(p: &Path) -> String {
    let fname = p
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "sample".to_string());
    let no_gz = fname.strip_suffix(".gz").unwrap_or(&fname);
    for ext in [".fasta", ".fna", ".faa", ".fas", ".fa", ".tbl", ".tblout"] {
        if let Some(stem) = no_gz.strip_suffix(ext) {
            return stem.to_string();
        }
    }
    no_gz.to_string()
}

/// Automatically infers `genome` vs `proteins` mode from filename extension and sequence alphabet.
fn resolve_mode(requested: &str, path: &Path, recs: &[FastaRecord]) -> &'static str {
    if requested == "genome" {
        return "genome";
    }
    if requested == "proteins" {
        return "proteins";
    }
    let s = path.to_string_lossy().to_ascii_lowercase();
    let base = s.strip_suffix(".gz").unwrap_or(&s);
    if base.ends_with(".faa") {
        return "proteins";
    }
    if base.ends_with(".fna") {
        return "genome";
    }
    // Alphabet inspection on first 2000 residues
    let mut sampled = 0usize;
    let mut non_dna = 0usize;
    'outer: for r in recs {
        for &b in &r.seq {
            sampled += 1;
            if !matches!(b, b'A' | b'C' | b'G' | b'T' | b'N' | b'U') {
                non_dna += 1;
            }
            if sampled >= 2000 {
                break 'outer;
            }
        }
    }
    if sampled > 0 && non_dna * 20 > sampled {
        "proteins"
    } else {
        "genome"
    }
}
