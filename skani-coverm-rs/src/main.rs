use std::env;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process;

use skani_coverm_rs::ani::{
    compute_dist_parallel, compute_triangle_parallel, format_phylip_triangle, format_skani_tsv,
    sketch_files_parallel, AniConfig,
};
use skani_coverm_rs::cluster::{
    cluster_genomes, format_clusters_tsv, load_quality_tsv, AfCriterion, ClusterConfig,
    LinkageMethod,
};
use skani_coverm_rs::coverm::{
    format_coverm_tsv, load_bins_from_dir, load_bins_from_files, load_bins_from_tsv,
    profile_multi_bam, validate_unique_bin_names, CovermConfig, CovermMethod, MinIdentityPolicy,
};
use skani_coverm_rs::skdb::{load_skdb, save_skdb};

fn print_main_help() {
    eprintln!(
        "skani-coverm-rs 0.1.0 — Pure-Rust metagenomic ANI/AF/clustering (skani) & multi-BAM abundance profiler (CoverM)

USAGE:
  skani-coverm-rs <SUBCOMMAND> [OPTIONS]
  skani <sketch|dist|triangle|search|cluster> [OPTIONS]
  coverm <genome|contig> [OPTIONS]

SUBCOMMANDS:
  ani-sketch     Build a binary .skdb genome sketch database
  ani-dist       Compute pairwise ANI and Aligned Fraction between reference and query genomes
  ani-triangle   Compute all-vs-all pairwise ANI and AF across genomes (PHYLIP lower-triangular ANI matrix; -E/--sparse for 7-col TSV)
  ani-search     Search query genomes against a pre-sketched .skdb database
  ani-cluster    Cluster genomes at species/strain ANI+AF thresholds with quality representative selection
  coverm-genome  Quantify MAG/genome abundance across one or more BAM/SAM files
  coverm-contig  Quantify per-contig abundance across one or more BAM/SAM files"
    );
}

fn collect_fastas_in_dir(dir: &Path, ext_filter: Option<&str>) -> io::Result<Vec<String>> {
    let mut files = Vec::new();
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let p = entry.path();
        if !p.is_file() {
            continue;
        }
        let Some(fname) = p.file_name().and_then(|s| s.to_str()) else {
            continue;
        };
        if let Some(ext) = ext_filter {
            let dot_ext = if ext.starts_with('.') {
                ext.to_string()
            } else {
                format!(".{}", ext)
            };
            if fname.ends_with(&dot_ext) {
                files.push(p.to_string_lossy().into_owned());
            }
        } else {
            let lc = fname.to_ascii_lowercase();
            if lc.ends_with(".fa")
                || lc.ends_with(".fna")
                || lc.ends_with(".fasta")
                || lc.ends_with(".fa.gz")
                || lc.ends_with(".fna.gz")
                || lc.ends_with(".fasta.gz")
            {
                files.push(p.to_string_lossy().into_owned());
            }
        }
    }
    files.sort();
    Ok(files)
}

fn read_list_file(path: &Path) -> io::Result<Vec<String>> {
    let f = File::open(path)?;
    let r = BufReader::new(f);
    let mut out = Vec::new();
    for line in r.lines() {
        let line = line?;
        let t = line.trim();
        if !t.is_empty() && !t.starts_with('#') {
            out.push(t.to_string());
        }
    }
    Ok(out)
}

fn open_output(path: Option<&str>) -> io::Result<Box<dyn Write>> {
    match path {
        Some(p) if p != "-" => Ok(Box::new(BufWriter::with_capacity(262144, File::create(p)?))),
        _ => Ok(Box::new(BufWriter::with_capacity(262144, io::stdout()))),
    }
}

fn parse_pct_or_frac(s: &str, name: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("invalid float for {}: {}", name, s))?;
    if !v.is_finite() || !(0.0..=100.0).contains(&v) {
        return Err(format!("{} must be in [0, 100], got {}", name, s));
    }
    if v > 0.0 && v < 1.0 {
        Ok(v * 100.0)
    } else {
        Ok(v)
    }
}

fn parse_frac_or_pct(s: &str, name: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("invalid float for {}: {}", name, s))?;
    if !v.is_finite() || !(0.0..=100.0).contains(&v) {
        return Err(format!("{} must be in [0, 100], got {}", name, s));
    }
    if v >= 1.0 {
        Ok(v / 100.0)
    } else {
        Ok(v)
    }
}

fn parse_ani_threshold(s: &str, name: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("invalid float for {}: {}", name, s))?;
    if !v.is_finite() || v <= 0.0 || v > 100.0 {
        return Err(format!("{} must be in (0, 100], got {}", name, s));
    }
    if v <= 1.0 {
        Ok(v * 100.0)
    } else {
        Ok(v)
    }
}

fn parse_pct_0_100(s: &str, name: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("invalid float for {}: {}", name, s))?;
    if !v.is_finite() || !(0.0..=100.0).contains(&v) {
        return Err(format!("{} must be a finite value in [0, 100], got {}", name, s));
    }
    Ok(v)
}

fn parse_af_threshold(s: &str, name: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("invalid float for {}: {}", name, s))?;
    if !v.is_finite() || !(0.0..=100.0).contains(&v) {
        return Err(format!("{} must be in [0, 100], got {}", name, s));
    }
    if v > 0.0 && v < 1.0 {
        Ok(v * 100.0)
    } else {
        Ok(v)
    }
}

fn take_multi_values(args: &[String], i: &mut usize) -> Vec<String> {
    let mut vals = Vec::new();
    while *i + 1 < args.len() && !args[*i + 1].starts_with('-') {
        *i += 1;
        vals.push(args[*i].clone());
    }
    vals
}

fn run_ani_sketch(args: &[String]) -> Result<(), String> {
    let mut cfg = AniConfig::default();
    let mut out_path: Option<String> = None;
    let mut inputs: Vec<String> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!("USAGE: skani-coverm-rs ani-sketch -o <db.skdb> [OPTIONS] <fasta...>");
                return Ok(());
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args.get(i).ok_or("-o requires a path")?.clone());
            }
            "-l" | "--list" => {
                i += 1;
                let p = args.get(i).ok_or("-l requires a list file")?;
                inputs.extend(read_list_file(Path::new(p)).map_err(|e| e.to_string())?);
            }
            "-d" | "--dir" => {
                i += 1;
                let p = args.get(i).ok_or("-d requires a directory")?;
                inputs.extend(
                    collect_fastas_in_dir(Path::new(p), None).map_err(|e| e.to_string())?,
                );
            }
            "-k" => {
                i += 1;
                cfg.k = args
                    .get(i)
                    .ok_or("-k requires a value")?
                    .parse()
                    .map_err(|_| "invalid -k")?;
            }
            "-c" => {
                i += 1;
                cfg.c = args
                    .get(i)
                    .ok_or("-c requires a value")?
                    .parse()
                    .map_err(|_| "invalid -c")?;
            }
            "-m" => {
                i += 1;
                cfg.m = args
                    .get(i)
                    .ok_or("-m requires a value")?
                    .parse()
                    .map_err(|_| "invalid -m")?;
            }
            "--fast" => cfg.c = 200,
            "--medium" => cfg.c = 70,
            "--slow" => cfg.c = 30,
            "--no-flanks" => cfg.verify_flanks = false,
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("-t requires a value")?
                    .parse()
                    .map_err(|_| "invalid -t")?;
            }
            other if !other.starts_with('-') => inputs.push(other.to_string()),
            other => return Err(format!("unknown option for ani-sketch: {}", other)),
        }
        i += 1;
    }

    let out = out_path.ok_or("ani-sketch requires -o <db.skdb>")?;
    if inputs.is_empty() {
        return Err("ani-sketch requires at least one genome FASTA".to_string());
    }
    let sketches = sketch_files_parallel(&inputs, &cfg).map_err(|e| e.to_string())?;
    save_skdb(Path::new(&out), &sketches).map_err(|e| e.to_string())?;
    Ok(())
}

fn run_ani_dist(args: &[String]) -> Result<(), String> {
    let mut cfg = AniConfig::default();
    let mut ref_files: Vec<String> = Vec::new();
    let mut qry_files: Vec<String> = Vec::new();
    let mut ref_lists: Vec<String> = Vec::new();
    let mut qry_lists: Vec<String> = Vec::new();
    let mut pos_files: Vec<String> = Vec::new();
    let mut out_path: Option<String> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: skani-coverm-rs ani-dist [-r <ref...> -q <query...> | <ref> <query>] [OPTIONS]"
                );
                return Ok(());
            }
            "-r" | "--ref" => ref_files.extend(take_multi_values(args, &mut i)),
            "-q" | "--query" => qry_files.extend(take_multi_values(args, &mut i)),
            "--rl" => {
                i += 1;
                let p = args.get(i).ok_or("--rl requires a file")?;
                ref_lists.push(p.clone());
            }
            "--ql" => {
                i += 1;
                let p = args.get(i).ok_or("--ql requires a file")?;
                qry_lists.push(p.clone());
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args.get(i).ok_or("-o requires a path")?.clone());
            }
            "-k" => {
                i += 1;
                cfg.k = args
                    .get(i)
                    .ok_or("-k requires a value")?
                    .parse()
                    .map_err(|_| "invalid -k")?;
            }
            "-c" => {
                i += 1;
                cfg.c = args
                    .get(i)
                    .ok_or("-c requires a value")?
                    .parse()
                    .map_err(|_| "invalid -c")?;
            }
            "-m" => {
                i += 1;
                cfg.m = args
                    .get(i)
                    .ok_or("-m requires a value")?
                    .parse()
                    .map_err(|_| "invalid -m")?;
            }
            "-s" | "--screen" => {
                i += 1;
                let v = args.get(i).ok_or("-s requires a value")?;
                cfg.screen_s = parse_pct_0_100(v, "-s")?;
            }
            "--min-af" => {
                i += 1;
                let v = args.get(i).ok_or("--min-af requires a value")?;
                cfg.min_af = parse_pct_0_100(v, "--min-af")?;
            }
            "--both-min-af" => {
                i += 1;
                let v = args.get(i).ok_or("--both-min-af requires a value")?;
                cfg.both_min_af = Some(parse_pct_0_100(v, "--both-min-af")?);
            }
            "--fast" => cfg.c = 200,
            "--medium" => cfg.c = 70,
            "--slow" => cfg.c = 30,
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("-t requires a value")?
                    .parse()
                    .map_err(|_| "invalid -t")?;
            }
            other if !other.starts_with('-') => pos_files.push(other.to_string()),
            other => return Err(format!("unknown option for ani-dist: {}", other)),
        }
        i += 1;
    }

    for p in &ref_lists {
        ref_files.extend(read_list_file(Path::new(p)).map_err(|e| e.to_string())?);
    }
    for p in &qry_lists {
        qry_files.extend(read_list_file(Path::new(p)).map_err(|e| e.to_string())?);
    }

    if ref_files.is_empty() && qry_files.is_empty() && pos_files.len() >= 2 {
        ref_files.push(pos_files[0].clone());
        qry_files.extend_from_slice(&pos_files[1..]);
    }
    if ref_files.is_empty() || qry_files.is_empty() {
        return Err("ani-dist requires reference (-r) and query (-q) FASTA files".to_string());
    }

    let refs = sketch_files_parallel(&ref_files, &cfg).map_err(|e| e.to_string())?;
    let queries = sketch_files_parallel(&qry_files, &cfg).map_err(|e| e.to_string())?;
    let results = compute_dist_parallel(&refs, &queries, &cfg);
    let mut w = open_output(out_path.as_deref()).map_err(|e| e.to_string())?;
    format_skani_tsv(&mut w, &refs, &queries, &results).map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())
}

fn run_ani_triangle(args: &[String]) -> Result<(), String> {
    let mut cfg = AniConfig::default();
    let mut inputs: Vec<String> = Vec::new();
    let mut list_paths: Vec<String> = Vec::new();
    let mut dir_paths: Vec<String> = Vec::new();
    let mut out_path: Option<String> = None;
    let mut phylip_path: Option<String> = None;
    let mut phylip_stdout = true;
    let mut as_distance = false;
    let mut include_diagonal = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: skani-coverm-rs ani-triangle [OPTIONS] [-d <dir> | -l <list> | <fastas...>]"
                );
                return Ok(());
            }
            "-l" | "--list" => {
                i += 1;
                let p = args.get(i).ok_or("-l requires a list file")?;
                list_paths.push(p.clone());
            }
            "-d" | "--dir" => {
                i += 1;
                let p = args.get(i).ok_or("-d requires a directory")?;
                dir_paths.push(p.clone());
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args.get(i).ok_or("-o requires a path")?.clone());
            }
            "--phylip" => {
                i += 1;
                phylip_path = Some(args.get(i).ok_or("--phylip requires a path")?.clone());
            }
            "--matrix" => phylip_stdout = true,
            "--distance" => {
                as_distance = true;
                phylip_stdout = true;
            }
            "-E" | "--sparse" => phylip_stdout = false,
            "--diagonal" => include_diagonal = true,
            "-k" => {
                i += 1;
                cfg.k = args
                    .get(i)
                    .ok_or("-k requires a value")?
                    .parse()
                    .map_err(|_| "invalid -k")?;
            }
            "-c" => {
                i += 1;
                cfg.c = args
                    .get(i)
                    .ok_or("-c requires a value")?
                    .parse()
                    .map_err(|_| "invalid -c")?;
            }
            "-m" => {
                i += 1;
                cfg.m = args
                    .get(i)
                    .ok_or("-m requires a value")?
                    .parse()
                    .map_err(|_| "invalid -m")?;
            }
            "-s" | "--screen" => {
                i += 1;
                let v = args.get(i).ok_or("-s requires a value")?;
                cfg.screen_s = parse_pct_0_100(v, "-s")?;
            }
            "--min-af" => {
                i += 1;
                let v = args.get(i).ok_or("--min-af requires a value")?;
                cfg.min_af = parse_pct_0_100(v, "--min-af")?;
            }
            "--both-min-af" => {
                i += 1;
                let v = args.get(i).ok_or("--both-min-af requires a value")?;
                cfg.both_min_af = Some(parse_pct_0_100(v, "--both-min-af")?);
            }
            "--fast" => cfg.c = 200,
            "--medium" => cfg.c = 70,
            "--slow" => cfg.c = 30,
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("-t requires a value")?
                    .parse()
                    .map_err(|_| "invalid -t")?;
            }
            other if !other.starts_with('-') => inputs.push(other.to_string()),
            other => return Err(format!("unknown option for ani-triangle: {}", other)),
        }
        i += 1;
    }

    for p in &list_paths {
        inputs.extend(read_list_file(Path::new(p)).map_err(|e| e.to_string())?);
    }
    for p in &dir_paths {
        inputs.extend(collect_fastas_in_dir(Path::new(p), None).map_err(|e| e.to_string())?);
    }

    if inputs.is_empty() {
        return Err("ani-triangle requires at least one genome FASTA".to_string());
    }

    let sketches = sketch_files_parallel(&inputs, &cfg).map_err(|e| e.to_string())?;
    let results = compute_triangle_parallel(&sketches, &cfg, include_diagonal);

    let mut w = open_output(out_path.as_deref()).map_err(|e| e.to_string())?;
    if phylip_stdout && phylip_path.is_none() {
        format_phylip_triangle(&mut w, &sketches, &results, as_distance, include_diagonal)
            .map_err(|e| e.to_string())?;
    } else {
        format_skani_tsv(&mut w, &sketches, &sketches, &results).map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())?;

    if let Some(pp) = phylip_path {
        let mut pw = open_output(Some(&pp)).map_err(|e| e.to_string())?;
        format_phylip_triangle(&mut pw, &sketches, &results, as_distance, include_diagonal)
            .map_err(|e| e.to_string())?;
        pw.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn run_ani_search(args: &[String]) -> Result<(), String> {
    let mut cfg = AniConfig::default();
    let mut db_path: Option<String> = None;
    let mut qry_files: Vec<String> = Vec::new();
    let mut qry_lists: Vec<String> = Vec::new();
    let mut out_path: Option<String> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: skani-coverm-rs ani-search -d <db.skdb> [-q <query...> | <query...>] [OPTIONS]"
                );
                return Ok(());
            }
            "-d" | "--db" => {
                i += 1;
                db_path = Some(args.get(i).ok_or("-d requires a .skdb path")?.clone());
            }
            "-q" | "--query" => qry_files.extend(take_multi_values(args, &mut i)),
            "--ql" => {
                i += 1;
                let p = args.get(i).ok_or("--ql requires a file")?;
                qry_lists.push(p.clone());
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args.get(i).ok_or("-o requires a path")?.clone());
            }
            "-s" | "--screen" => {
                i += 1;
                let v = args.get(i).ok_or("-s requires a value")?;
                cfg.screen_s = parse_pct_0_100(v, "-s")?;
            }
            "--min-af" => {
                i += 1;
                let v = args.get(i).ok_or("--min-af requires a value")?;
                cfg.min_af = parse_pct_0_100(v, "--min-af")?;
            }
            "--both-min-af" => {
                i += 1;
                let v = args.get(i).ok_or("--both-min-af requires a value")?;
                cfg.both_min_af = Some(parse_pct_0_100(v, "--both-min-af")?);
            }
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("-t requires a value")?
                    .parse()
                    .map_err(|_| "invalid -t")?;
            }
            other if !other.starts_with('-') => qry_files.push(other.to_string()),
            other => return Err(format!("unknown option for ani-search: {}", other)),
        }
        i += 1;
    }

    for p in &qry_lists {
        qry_files.extend(read_list_file(Path::new(p)).map_err(|e| e.to_string())?);
    }

    let db = db_path.ok_or("ani-search requires -d <db.skdb>")?;
    if qry_files.is_empty() {
        return Err("ani-search requires at least one query FASTA".to_string());
    }

    let refs = load_skdb(Path::new(&db)).map_err(|e| e.to_string())?;
    if let Some(first) = refs.first() {
        cfg.k = first.k;
        cfg.c = first.c;
        cfg.m = first.m;
    }
    let queries = sketch_files_parallel(&qry_files, &cfg).map_err(|e| e.to_string())?;
    let results = compute_dist_parallel(&refs, &queries, &cfg);
    let mut w = open_output(out_path.as_deref()).map_err(|e| e.to_string())?;
    format_skani_tsv(&mut w, &refs, &queries, &results).map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())
}

fn run_ani_cluster(args: &[String]) -> Result<(), String> {
    let mut ani_cfg = AniConfig::default();
    let mut cl_cfg = ClusterConfig::default();
    let mut inputs: Vec<String> = Vec::new();
    let mut quality_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut reps_out: Option<String> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: skani-coverm-rs ani-cluster [OPTIONS] [-d <dir> | -l <list> | <fastas...>]"
                );
                return Ok(());
            }
            "-l" | "--list" => {
                i += 1;
                let p = args.get(i).ok_or("-l requires a list file")?;
                inputs.extend(read_list_file(Path::new(p)).map_err(|e| e.to_string())?);
            }
            "-d" | "--dir" => {
                i += 1;
                let p = args.get(i).ok_or("-d requires a directory")?;
                inputs.extend(
                    collect_fastas_in_dir(Path::new(p), None).map_err(|e| e.to_string())?,
                );
            }
            "--ani" => {
                i += 1;
                let s = args.get(i).ok_or("--ani requires a value")?;
                cl_cfg.ani_threshold = parse_ani_threshold(s, "--ani")?;
            }
            "--af" | "--min-af" => {
                i += 1;
                let s = args.get(i).ok_or("--af requires a value")?;
                cl_cfg.af_threshold = parse_af_threshold(s, "--af")?;
            }
            "--both-af" => cl_cfg.af_criterion = AfCriterion::Both,
            "--method" => {
                i += 1;
                let m = args.get(i).ok_or("--method requires single|average")?;
                cl_cfg.method = match m.to_ascii_lowercase().as_str() {
                    "single" | "single-linkage" => LinkageMethod::Single,
                    "average" | "average-linkage" | "upgma" => LinkageMethod::Average,
                    _ => return Err(format!("unknown linkage method: {}", m)),
                };
            }
            "--quality" => {
                i += 1;
                quality_path = Some(args.get(i).ok_or("--quality requires a TSV path")?.clone());
            }
            "-o" | "--output" => {
                i += 1;
                out_path = Some(args.get(i).ok_or("-o requires a path")?.clone());
            }
            "--reps-out" => {
                i += 1;
                reps_out = Some(args.get(i).ok_or("--reps-out requires a path")?.clone());
            }
            "-k" => {
                i += 1;
                ani_cfg.k = args
                    .get(i)
                    .ok_or("-k requires a value")?
                    .parse()
                    .map_err(|_| "invalid -k")?;
            }
            "-c" => {
                i += 1;
                ani_cfg.c = args
                    .get(i)
                    .ok_or("-c requires a value")?
                    .parse()
                    .map_err(|_| "invalid -c")?;
            }
            "-m" => {
                i += 1;
                ani_cfg.m = args
                    .get(i)
                    .ok_or("-m requires a value")?
                    .parse()
                    .map_err(|_| "invalid -m")?;
            }
            "--fast" => ani_cfg.c = 200,
            "--medium" => ani_cfg.c = 70,
            "--slow" => ani_cfg.c = 30,
            "-t" | "--threads" => {
                i += 1;
                ani_cfg.threads = args
                    .get(i)
                    .ok_or("-t requires a value")?
                    .parse()
                    .map_err(|_| "invalid -t")?;
            }
            other if !other.starts_with('-') => inputs.push(other.to_string()),
            other => return Err(format!("unknown option for ani-cluster: {}", other)),
        }
        i += 1;
    }

    if inputs.is_empty() {
        return Err("ani-cluster requires at least one genome FASTA".to_string());
    }

    // Ensure pairwise comparison retains all edges meeting the clustering ANI/AF thresholds.
    ani_cfg.min_af = cl_cfg.af_threshold.min(ani_cfg.min_af);
    if cl_cfg.ani_threshold < ani_cfg.screen_s {
        ani_cfg.screen_s = cl_cfg.ani_threshold;
    }

    let sketches = sketch_files_parallel(&inputs, &ani_cfg).map_err(|e| e.to_string())?;
    let pairs = compute_triangle_parallel(&sketches, &ani_cfg, false);
    let qmap = match quality_path {
        Some(qp) => Some(load_quality_tsv(Path::new(&qp)).map_err(|e| e.to_string())?),
        None => None,
    };
    let assignments = cluster_genomes(&sketches, &pairs, &cl_cfg, qmap.as_ref());

    let mut w = open_output(out_path.as_deref()).map_err(|e| e.to_string())?;
    format_clusters_tsv(&mut w, &sketches, &assignments).map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())?;

    if let Some(rp) = reps_out {
        let mut rw = open_output(Some(&rp)).map_err(|e| e.to_string())?;
        for a in &assignments {
            if a.is_representative {
                writeln!(rw, "{}", sketches[a.genome_idx].file_path).map_err(|e| e.to_string())?;
            }
        }
        rw.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn run_coverm(args: &[String], is_genome_mode: bool) -> Result<(), String> {
    let mut cfg = CovermConfig::default();
    let mut methods_set = false;
    let mut min_cov_set = false;
    let mut bam_paths: Vec<PathBuf> = Vec::new();
    let mut bins_dir: Option<PathBuf> = None;
    let mut bin_ext: Option<String> = None;
    let mut bin_files: Vec<PathBuf> = Vec::new();
    let mut bins_tsv: Option<PathBuf> = None;
    let mut out_path: Option<String> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                if is_genome_mode {
                    eprintln!(
                        "USAGE: skani-coverm-rs coverm-genome -b <b1.bam...> (-d <bins_dir> | -f <g.fa...> | --bins <tsv>) [OPTIONS]"
                    );
                } else {
                    eprintln!(
                        "USAGE: skani-coverm-rs coverm-contig -b <b1.bam...> [OPTIONS]"
                    );
                }
                return Ok(());
            }
            "-b" | "--bam-files" => {
                let vals = take_multi_values(args, &mut i);
                if vals.is_empty() {
                    return Err("-b/--bam-files requires at least one path".to_string());
                }
                for v in vals {
                    for part in v.split(',') {
                        if !part.is_empty() {
                            bam_paths.push(PathBuf::from(part));
                        }
                    }
                }
            }
            "-d" | "--genome-fasta-directory" => {
                i += 1;
                bins_dir = Some(PathBuf::from(args.get(i).ok_or("-d requires a directory")?));
            }
            "-x" | "--genome-fasta-extension" => {
                i += 1;
                bin_ext = Some(args.get(i).ok_or("-x requires an extension")?.clone());
            }
            "-f" | "--genome-fasta-files" => {
                let vals = take_multi_values(args, &mut i);
                for v in vals {
                    bin_files.push(PathBuf::from(v));
                }
            }
            "--bins" | "--genome-definition" => {
                i += 1;
                bins_tsv = Some(PathBuf::from(args.get(i).ok_or("--bins requires a TSV")?));
            }
            "-m" | "--methods" => {
                let vals = take_multi_values(args, &mut i);
                if vals.is_empty() {
                    return Err("-m/--methods requires at least one method".to_string());
                }
                if !methods_set {
                    cfg.methods.clear();
                    methods_set = true;
                }
                for v in vals {
                    for part in v.split(',') {
                        if part.is_empty() {
                            continue;
                        }
                        let m = CovermMethod::from_str(part)
                            .ok_or_else(|| format!("unknown CoverM method: {}", part))?;
                        cfg.methods.push(m);
                    }
                }
            }
            "--min-read-percent-identity" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or("--min-read-percent-identity requires a value")?;
                if s.eq_ignore_ascii_case("auto") {
                    cfg.min_read_percent_identity = MinIdentityPolicy::Auto;
                } else {
                    cfg.min_read_percent_identity = MinIdentityPolicy::Fixed(parse_pct_or_frac(
                        s,
                        "--min-read-percent-identity",
                    )?);
                }
            }
            "--min-read-aligned-percent" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or("--min-read-aligned-percent requires a value")?;
                cfg.min_read_aligned_percent =
                    parse_pct_or_frac(s, "--min-read-aligned-percent")?;
            }
            "--min-read-aligned-length" => {
                i += 1;
                cfg.min_read_aligned_length = args
                    .get(i)
                    .ok_or("--min-read-aligned-length requires a value")?
                    .parse()
                    .map_err(|_| "invalid --min-read-aligned-length")?;
            }
            "--min-covered-fraction" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or("--min-covered-fraction requires a value")?;
                cfg.min_covered_fraction = parse_frac_or_pct(s, "--min-covered-fraction")?;
                min_cov_set = true;
            }
            "--trim-min" => {
                i += 1;
                let v = args.get(i).ok_or("--trim-min requires a value")?;
                cfg.trim_min = parse_pct_0_100(v, "--trim-min")?;
            }
            "--trim-max" => {
                i += 1;
                let v = args.get(i).ok_or("--trim-max requires a value")?;
                cfg.trim_max = parse_pct_0_100(v, "--trim-max")?;
            }
            "--contig-end-exclusion" => {
                i += 1;
                cfg.contig_end_exclusion = args
                    .get(i)
                    .ok_or("--contig-end-exclusion requires a value")?
                    .parse()
                    .map_err(|_| "invalid --contig-end-exclusion")?;
            }
            "--exclude-supplementary" => cfg.exclude_supplementary = true,
            "--include-secondary" => cfg.include_secondary = true,
            "--proper-pairs-only" => cfg.proper_pairs_only = true,
            "--min-mapq" => {
                i += 1;
                cfg.min_mapq = args
                    .get(i)
                    .ok_or("--min-mapq requires a value")?
                    .parse()
                    .map_err(|_| "invalid --min-mapq")?;
            }
            "-o" | "--output-file" | "--output" => {
                i += 1;
                out_path = Some(args.get(i).ok_or("-o requires a path")?.clone());
            }
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("-t requires a value")?
                    .parse()
                    .map_err(|_| "invalid -t")?;
            }
            other if !other.starts_with('-') => bam_paths.push(PathBuf::from(other)),
            other => return Err(format!("unknown option for coverm: {}", other)),
        }
        i += 1;
    }

    if !methods_set && !is_genome_mode {
        cfg.methods = vec![CovermMethod::Mean];
    }
    if !min_cov_set && !is_genome_mode {
        cfg.min_covered_fraction = 0.0;
    }

    if bam_paths.is_empty() {
        return Err("coverm requires at least one BAM/SAM file via -b".to_string());
    }

    let bins = if is_genome_mode {
        let mut loaded = Vec::new();
        if let Some(dir) = bins_dir {
            loaded.extend(load_bins_from_dir(&dir, bin_ext.as_deref()).map_err(|e| e.to_string())?);
        }
        if !bin_files.is_empty() {
            loaded.extend(load_bins_from_files(&bin_files).map_err(|e| e.to_string())?);
        }
        if let Some(tsv) = bins_tsv {
            loaded.extend(load_bins_from_tsv(&tsv).map_err(|e| e.to_string())?);
        }
        if loaded.is_empty() {
            return Err("coverm-genome requires bins via -d, -f, or --bins".to_string());
        }
        validate_unique_bin_names(&loaded).map_err(|e| e.to_string())?;
        Some(loaded)
    } else {
        None
    };

    let (entity_names, profiles) =
        profile_multi_bam(&bam_paths, bins.as_deref(), &cfg).map_err(|e| e.to_string())?;
    let mut w = open_output(out_path.as_deref()).map_err(|e| e.to_string())?;
    format_coverm_tsv(&mut w, &entity_names, &profiles, &cfg.methods, is_genome_mode)
        .map_err(|e| e.to_string())?;
    w.flush().map_err(|e| e.to_string())
}

fn main() {
    let all_args: Vec<String> = env::args().collect();
    let exe_name = all_args
        .first()
        .and_then(|a| Path::new(a).file_name())
        .and_then(|s| s.to_str())
        .unwrap_or("skani-coverm-rs")
        .to_ascii_lowercase();

    if all_args.len() < 2 {
        print_main_help();
        process::exit(1);
    }

    let sub = all_args[1].as_str();
    let rest = &all_args[2..];

    if matches!(sub, "-h" | "--help" | "help") {
        print_main_help();
        return;
    }
    if matches!(sub, "-V" | "--version") {
        println!("skani-coverm-rs 0.1.0");
        return;
    }

    // Dispatch seamlessly based on argv[0] (`skani`, `coverm`, or `skani-coverm-rs`).
    let result = match (exe_name.as_str(), sub) {
        (_, "ani-sketch") | ("skani", "sketch") | (_, "sketch") => run_ani_sketch(rest),
        (_, "ani-dist") | ("skani", "dist") | (_, "dist") => run_ani_dist(rest),
        (_, "ani-triangle") | ("skani", "triangle") | (_, "triangle") => run_ani_triangle(rest),
        (_, "ani-search") | ("skani", "search") | (_, "search") => run_ani_search(rest),
        (_, "ani-cluster") | ("skani", "cluster") | (_, "cluster") => run_ani_cluster(rest),
        (_, "coverm-genome") | ("coverm", "genome") | (_, "genome") => run_coverm(rest, true),
        (_, "coverm-contig") | ("coverm", "contig") | (_, "contig") => run_coverm(rest, false),
        _ => Err(format!("unknown subcommand: {}", sub)),
    };

    if let Err(err) = result {
        eprintln!("[skani-coverm-rs] error: {}", err);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::{parse_frac_or_pct, parse_pct_or_frac};

    #[test]
    fn coverm_percent_parsers_treat_exact_one_as_one_percent() {
        assert!((parse_pct_or_frac("0", "--flag").unwrap() - 0.0).abs() < 1e-12);
        assert!((parse_pct_or_frac("0.95", "--flag").unwrap() - 95.0).abs() < 1e-12);
        assert!((parse_pct_or_frac("1", "--flag").unwrap() - 1.0).abs() < 1e-12);
        assert!((parse_pct_or_frac("1.0", "--flag").unwrap() - 1.0).abs() < 1e-12);
        assert!((parse_pct_or_frac("95", "--flag").unwrap() - 95.0).abs() < 1e-12);
        assert!((parse_pct_or_frac("100", "--flag").unwrap() - 100.0).abs() < 1e-12);
        assert!(parse_pct_or_frac("-1", "--flag").is_err());
        assert!(parse_pct_or_frac("101", "--flag").is_err());

        assert!((parse_frac_or_pct("0", "--flag").unwrap() - 0.0).abs() < 1e-12);
        assert!((parse_frac_or_pct("0.1", "--flag").unwrap() - 0.1).abs() < 1e-12);
        assert!((parse_frac_or_pct("1", "--flag").unwrap() - 0.01).abs() < 1e-12);
        assert!((parse_frac_or_pct("1.0", "--flag").unwrap() - 0.01).abs() < 1e-12);
        assert!((parse_frac_or_pct("10", "--flag").unwrap() - 0.10).abs() < 1e-12);
        assert!((parse_frac_or_pct("100", "--flag").unwrap() - 1.0).abs() < 1e-12);
        assert!(parse_frac_or_pct("-0.5", "--flag").is_err());
        assert!(parse_frac_or_pct("100.1", "--flag").is_err());
    }
}
