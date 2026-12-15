mod classify;
mod db;
mod dist;
mod io;
mod kmer;
mod taxonomy;

use std::collections::HashMap;
use std::fs::File;
use std::io::{self as stdio, BufWriter, Write};
use std::path::PathBuf;
use std::process;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use classify::{classify_file, ClassifyConfig};
use db::{GenomeMeta, SketchDb};
use dist::{dist_from_db, dist_from_files, DistConfig};
use io::{collect_seq_files, genome_id_from_path, SeqReader};
use kmer::{Sketch, SketchBuilder, SketchMode};
use taxonomy::{load_taxonomy_tsv, Lineage};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    let result = match args[1].as_str() {
        "build" => cmd_build(&args[2..]),
        "classify" => cmd_classify(&args[2..]),
        "dist" => cmd_dist(&args[2..]),
        "info" => cmd_info(&args[2..]),
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("sketch-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        other => Err(format!("Unknown subcommand '{}'. Run 'sketch-rs --help'.", other)),
    };

    if let Err(err) = result {
        eprintln!("[ERROR] {}", err);
        process::exit(1);
    }
}

fn print_usage() {
    eprintln!(
        "sketch-rs {} — pure-Rust offline MinHash/FracMinHash sketcher and classifier\n\
         \n\
         USAGE:\n\
         \tsketch-rs <SUBCOMMAND> [OPTIONS]\n\
         \n\
         SUBCOMMANDS:\n\
         \tbuild      Build a compact binary inverted-index sketch DB (.skdb)\n\
         \tclassify   Classify query contigs/MAGs/reads against a .skdb database\n\
         \tdist       Compute all-vs-all pairwise genome ANI & containment matrix\n\
         \tinfo       Display summary metadata for a .skdb database\n",
        env!("CARGO_PKG_VERSION")
    );
}

fn cmd_build(args: &[String]) -> Result<(), String> {
    let mut ref_dirs: Vec<PathBuf> = Vec::new();
    let mut ref_files: Vec<PathBuf> = Vec::new();
    let mut tax_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut k: u8 = 31;
    let mut scaled: Option<u64> = None;
    let mut sketch_size: Option<usize> = None;
    let mut per_contig = false;
    let mut window_bp: usize = 0;
    let mut threads: usize = 1;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: sketch-rs build --ref-dir <DIR>... [--ref <FILE>...] --out <DB.skdb> [OPTIONS]\n\
                     OPTIONS:\n\
                     \t--ref-dir <DIR>       Reference genome directory (repeatable)\n\
                     \t--ref <FILE>          Reference genome FASTA/FASTQ file (repeatable)\n\
                     \t--taxonomy <TSV>      Optional taxonomy TSV (genome_id\\tlineage)\n\
                     \t-o, --out <FILE>      Output .skdb binary path\n\
                     \t-k, --kmer <INT>      K-mer size 1..=32 [default: 31]\n\
                     \t--scaled <INT>        FracMinHash scale factor [default: 1000]\n\
                     \t--sketch-size <INT>   Bottom-K sketch size (mutually exclusive with --scaled)\n\
                     \t--per-contig          Index each reference contig separately\n\
                     \t--window <BP>         Index non-overlapping windows of <BP> bp per contig\n\
                     \t-t, --threads <INT>   Worker threads [default: 1]"
                );
                return Ok(());
            }
            "--ref-dir" | "-d" => {
                i += 1;
                ref_dirs.push(PathBuf::from(need_arg(args, i, "--ref-dir")?));
            }
            "--ref" | "-r" => {
                i += 1;
                ref_files.push(PathBuf::from(need_arg(args, i, "--ref")?));
            }
            "--taxonomy" | "--tax" => {
                i += 1;
                tax_path = Some(PathBuf::from(need_arg(args, i, "--taxonomy")?));
            }
            "--out" | "-o" => {
                i += 1;
                out_path = Some(PathBuf::from(need_arg(args, i, "--out")?));
            }
            "-k" | "--kmer" => {
                i += 1;
                k = need_arg(args, i, "-k")?
                    .parse::<u8>()
                    .map_err(|_| "Invalid -k value")?;
            }
            "--scaled" => {
                i += 1;
                scaled = Some(
                    need_arg(args, i, "--scaled")?
                        .parse::<u64>()
                        .map_err(|_| "Invalid --scaled value")?,
                );
            }
            "--sketch-size" | "-s" => {
                i += 1;
                sketch_size = Some(
                    need_arg(args, i, "--sketch-size")?
                        .parse::<usize>()
                        .map_err(|_| "Invalid --sketch-size value")?,
                );
            }
            "--per-contig" => per_contig = true,
            "--window" => {
                i += 1;
                window_bp = need_arg(args, i, "--window")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid --window value")?;
            }
            "-t" | "--threads" => {
                i += 1;
                threads = need_arg(args, i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid --threads value")?;
            }
            other => return Err(format!("Unknown build argument: {}", other)),
        }
        i += 1;
    }

    if !(1..=32).contains(&k) {
        return Err(format!("k must be in 1..=32, got {}", k));
    }
    if scaled.is_some() && sketch_size.is_some() {
        return Err("Specify either --scaled (FracMinHash) or --sketch-size (BottomK), not both".to_string());
    }
    let mode = if let Some(sz) = sketch_size {
        if sz == 0 {
            return Err("--sketch-size must be >= 1".to_string());
        }
        SketchMode::BottomK { size: sz }
    } else {
        let sc = scaled.unwrap_or(1000);
        if sc == 0 {
            return Err("--scaled must be >= 1".to_string());
        }
        SketchMode::FracMinHash { scaled: sc }
    };

    let out_path = out_path.ok_or("Missing required --out <DB.skdb>")?;
    let files = collect_seq_files(&ref_dirs, &ref_files)?;
    if files.is_empty() {
        return Err("No reference genome files found".to_string());
    }

    let (tax_map, name_map): (HashMap<String, Lineage>, HashMap<String, String>) =
        if let Some(tp) = &tax_path {
            load_taxonomy_tsv(tp)?
        } else {
            (HashMap::new(), HashMap::new())
        };

    let t0 = Instant::now();
    let n_files = files.len();
    let n_threads = threads.max(1).min(n_files);
    let next_idx = AtomicUsize::new(0);
    let mut per_file_entries: Vec<Option<Vec<(GenomeMeta, Sketch)>>> = vec![None; n_files];
    let mut errors: Vec<String> = Vec::new();

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            let files_ref = &files;
            let tax_ref = &tax_map;
            let name_ref = &name_map;
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                let mut rec_id = String::new();
                let mut rec_seq = Vec::new();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_files {
                        break;
                    }
                    let path = &files_ref[idx];
                    let res = sketch_reference_file(
                        path,
                        k,
                        mode,
                        per_contig,
                        window_bp,
                        tax_ref,
                        name_ref,
                        &mut rec_id,
                        &mut rec_seq,
                    );
                    local.push((idx, res));
                }
                local
            }));
        }
        for h in handles {
            for (idx, res) in h.join().expect("build worker panicked") {
                match res {
                    Ok(v) => per_file_entries[idx] = Some(v),
                    Err(e) => errors.push(e),
                }
            }
        }
    });

    if let Some(err) = errors.into_iter().next() {
        return Err(err);
    }

    let mut entries = Vec::new();
    for item in per_file_entries.into_iter().flatten() {
        entries.extend(item);
    }

    let db = SketchDb::build(k, mode, entries);
    db.save(&out_path)?;

    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    eprintln!(
        "[INFO] Built {} ({} entries from {} files, {} unique hashes, {} postings) in {:.1} ms",
        out_path.display(),
        db.genomes.len(),
        n_files,
        db.unique_hashes.len(),
        db.postings.len(),
        elapsed_ms
    );
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn sketch_reference_file(
    path: &PathBuf,
    k: u8,
    mode: SketchMode,
    per_contig: bool,
    window_bp: usize,
    tax_map: &HashMap<String, Lineage>,
    name_map: &HashMap<String, String>,
    rec_id: &mut String,
    rec_seq: &mut Vec<u8>,
) -> Result<Vec<(GenomeMeta, Sketch)>, String> {
    let gid = genome_id_from_path(path);
    let lineage = tax_map.get(&gid).cloned().unwrap_or_default();
    let display_name = name_map
        .get(&gid)
        .cloned()
        .unwrap_or_else(|| gid.clone());

    let mut reader = SeqReader::open(path)?;
    let mut out = Vec::new();

    if window_bp > 0 {
        let mut contig_idx = 0usize;
        while reader.next_record(rec_id, rec_seq)? {
            contig_idx += 1;
            if rec_seq.len() < k as usize {
                continue;
            }
            let mut start = 0usize;
            let mut win_idx = 0usize;
            while start < rec_seq.len() {
                let end = (start + window_bp).min(rec_seq.len());
                let slice = &rec_seq[start..end];
                if slice.len() >= k as usize {
                    let mut builder = SketchBuilder::new(k, mode);
                    builder.add_sequence(slice);
                    let sketch = builder.finish();
                    if !sketch.hashes.is_empty() {
                        win_idx += 1;
                        let entry_id = format!("{}|c{}|w{}", gid, contig_idx, win_idx);
                        out.push((
                            GenomeMeta {
                                id: entry_id,
                                name: display_name.clone(),
                                lineage: lineage.clone(),
                                seq_len: sketch.seq_len,
                                sketch_len: sketch.hashes.len() as u32,
                                max_hash: sketch.max_hash,
                            },
                            sketch,
                        ));
                    }
                }
                start = end;
            }
        }
    } else if per_contig {
        while reader.next_record(rec_id, rec_seq)? {
            let mut builder = SketchBuilder::new(k, mode);
            builder.add_sequence(rec_seq);
            let sketch = builder.finish();
            if !sketch.hashes.is_empty() {
                let entry_id = format!("{}|{}", gid, rec_id);
                out.push((
                    GenomeMeta {
                        id: entry_id,
                        name: display_name.clone(),
                        lineage: lineage.clone(),
                        seq_len: sketch.seq_len,
                        sketch_len: sketch.hashes.len() as u32,
                        max_hash: sketch.max_hash,
                    },
                    sketch,
                ));
            }
        }
    } else {
        let mut builder = SketchBuilder::new(k, mode);
        while reader.next_record(rec_id, rec_seq)? {
            builder.add_sequence(rec_seq);
        }
        let sketch = builder.finish();
        out.push((
            GenomeMeta {
                id: gid,
                name: display_name,
                lineage,
                seq_len: sketch.seq_len,
                sketch_len: sketch.hashes.len() as u32,
                max_hash: sketch.max_hash,
            },
            sketch,
        ));
    }

    Ok(out)
}

fn cmd_classify(args: &[String]) -> Result<(), String> {
    let mut db_path: Option<PathBuf> = None;
    let mut in_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut cfg = ClassifyConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: sketch-rs classify --db <DB.skdb> --in <CONTIGS.fa[.gz]> [--out <TSV>] [OPTIONS]\n\
                     OPTIONS:\n\
                     \t--db <FILE>               Prebuilt .skdb database\n\
                     \t-i, --in <FILE>           Query FASTA/FASTQ (plain or .gz)\n\
                     \t-o, --out <FILE>          Output TSV path [default: stdout]\n\
                     \t--min-hits <INT>          Minimum shared sketch hashes [default: 2]\n\
                     \t--min-ani <FLOAT>         Minimum containment ANI (%) [default: 75.0]\n\
                     \t--min-containment <FLOAT> Minimum k-mer containment [default: 0.01]\n\
                     \t--lca-margin <FLOAT>      ANI window (%) below best hit for LCA [default: 1.0]\n\
                     \t--id-col <NAME>           First header column name [default: contig_id]\n\
                     \t--extended                Include hits, sketch_len, containment, n_lca_hits, best_ref\n\
                     \t-t, --threads <INT>       Worker threads [default: 1]"
                );
                return Ok(());
            }
            "--db" | "-d" => {
                i += 1;
                db_path = Some(PathBuf::from(need_arg(args, i, "--db")?));
            }
            "--in" | "-i" => {
                i += 1;
                in_path = Some(PathBuf::from(need_arg(args, i, "--in")?));
            }
            "--out" | "-o" => {
                i += 1;
                out_path = Some(PathBuf::from(need_arg(args, i, "--out")?));
            }
            "--min-hits" => {
                i += 1;
                cfg.min_hits = need_arg(args, i, "--min-hits")?
                    .parse::<u32>()
                    .map_err(|_| "Invalid --min-hits value")?;
            }
            "--min-ani" => {
                i += 1;
                cfg.min_ani = need_arg(args, i, "--min-ani")?
                    .parse::<f64>()
                    .map_err(|_| "Invalid --min-ani value")?;
            }
            "--min-containment" => {
                i += 1;
                cfg.min_containment = need_arg(args, i, "--min-containment")?
                    .parse::<f64>()
                    .map_err(|_| "Invalid --min-containment value")?;
            }
            "--lca-margin" => {
                i += 1;
                cfg.lca_margin = need_arg(args, i, "--lca-margin")?
                    .parse::<f64>()
                    .map_err(|_| "Invalid --lca-margin value")?;
            }
            "--id-col" => {
                i += 1;
                cfg.id_col = need_arg(args, i, "--id-col")?.to_string();
            }
            "--extended" => cfg.extended = true,
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = need_arg(args, i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid --threads value")?;
            }
            other => return Err(format!("Unknown classify argument: {}", other)),
        }
        i += 1;
    }

    let db_path = db_path.ok_or("Missing required --db <DB.skdb>")?;
    let in_path = in_path.ok_or("Missing required --in <CONTIGS.fa>")?;

    let t0 = Instant::now();
    let db = SketchDb::load(&db_path)?;
    let load_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let t1 = Instant::now();
    let (n_classified, n_total) = if let Some(op) = out_path {
        let f = File::create(&op)
            .map_err(|e| format!("Failed to create output {}: {}", op.display(), e))?;
        let mut w = BufWriter::with_capacity(1 << 18, f);
        classify_file(&db, &in_path, &mut w, &cfg)?
    } else {
        let stdout = stdio::stdout();
        let mut w = BufWriter::with_capacity(1 << 18, stdout.lock());
        classify_file(&db, &in_path, &mut w, &cfg)?
    };
    let classify_ms = t1.elapsed().as_secs_f64() * 1000.0;

    eprintln!(
        "[INFO] sketch-rs: {}/{} sequences classified (db load {:.1} ms, classify {:.1} ms)",
        n_classified, n_total, load_ms, classify_ms
    );
    Ok(())
}

fn cmd_dist(args: &[String]) -> Result<(), String> {
    let mut dirs: Vec<PathBuf> = Vec::new();
    let mut files: Vec<PathBuf> = Vec::new();
    let mut db_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut scaled: Option<u64> = None;
    let mut sketch_size: Option<usize> = None;
    let mut cfg = DistConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: sketch-rs dist (--in-dir <DIR>... | --in <FILE>... | --db <DB.skdb>) [--out <TSV>] [OPTIONS]\n\
                     OPTIONS:\n\
                     \t--in-dir <DIR>        Directory of genome FASTAs (repeatable)\n\
                     \t-i, --in <FILE>       Genome FASTA file (repeatable)\n\
                     \t--db <FILE>           Compute all-vs-all distances directly from a .skdb\n\
                     \t-o, --out <FILE>      Output TSV path [default: stdout]\n\
                     \t-k, --kmer <INT>      K-mer size [default: 31]\n\
                     \t--scaled <INT>        FracMinHash scale factor [default: 1000]\n\
                     \t--sketch-size <INT>   Bottom-K sketch size\n\
                     \t--min-ani <FLOAT>     Minimum ANI (%) to report [default: 0.0]\n\
                     \t--include-self        Include self comparisons (i == j)\n\
                     \t-t, --threads <INT>   Worker threads [default: 1]"
                );
                return Ok(());
            }
            "--in-dir" | "--ref-dir" | "-d" => {
                i += 1;
                dirs.push(PathBuf::from(need_arg(args, i, "--in-dir")?));
            }
            "--in" | "-i" => {
                i += 1;
                files.push(PathBuf::from(need_arg(args, i, "--in")?));
            }
            "--db" => {
                i += 1;
                db_path = Some(PathBuf::from(need_arg(args, i, "--db")?));
            }
            "--out" | "-o" => {
                i += 1;
                out_path = Some(PathBuf::from(need_arg(args, i, "--out")?));
            }
            "-k" | "--kmer" => {
                i += 1;
                cfg.k = need_arg(args, i, "-k")?
                    .parse::<u8>()
                    .map_err(|_| "Invalid -k value")?;
            }
            "--scaled" => {
                i += 1;
                scaled = Some(
                    need_arg(args, i, "--scaled")?
                        .parse::<u64>()
                        .map_err(|_| "Invalid --scaled value")?,
                );
            }
            "--sketch-size" | "-s" => {
                i += 1;
                sketch_size = Some(
                    need_arg(args, i, "--sketch-size")?
                        .parse::<usize>()
                        .map_err(|_| "Invalid --sketch-size value")?,
                );
            }
            "--min-ani" => {
                i += 1;
                cfg.min_ani = need_arg(args, i, "--min-ani")?
                    .parse::<f64>()
                    .map_err(|_| "Invalid --min-ani value")?;
            }
            "--include-self" => cfg.include_self = true,
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = need_arg(args, i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "Invalid --threads value")?;
            }
            other => return Err(format!("Unknown dist argument: {}", other)),
        }
        i += 1;
    }

    if scaled.is_some() && sketch_size.is_some() {
        return Err("Specify either --scaled or --sketch-size, not both".to_string());
    }
    cfg.mode = if let Some(sz) = sketch_size {
        SketchMode::BottomK { size: sz }
    } else {
        SketchMode::FracMinHash {
            scaled: scaled.unwrap_or(1000),
        }
    };

    let t0 = Instant::now();
    let mut writer: Box<dyn Write> = if let Some(op) = out_path {
        let f = File::create(&op)
            .map_err(|e| format!("Failed to create output {}: {}", op.display(), e))?;
        Box::new(BufWriter::with_capacity(1 << 18, f))
    } else {
        Box::new(BufWriter::with_capacity(1 << 18, stdio::stdout()))
    };

    let n_pairs = if let Some(dp) = db_path {
        let db = SketchDb::load(&dp)?;
        dist_from_db(&db, &mut writer, &cfg)?
    } else {
        let all_files = collect_seq_files(&dirs, &files)?;
        if all_files.is_empty() {
            return Err("No input genomes provided to dist".to_string());
        }
        dist_from_files(&all_files, &mut writer, &cfg)?
    };

    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    eprintln!(
        "[INFO] sketch-rs dist: wrote {} pairs in {:.1} ms",
        n_pairs, elapsed_ms
    );
    Ok(())
}

fn cmd_info(args: &[String]) -> Result<(), String> {
    if args.is_empty() {
        return Err("USAGE: sketch-rs info <DB.skdb>".to_string());
    }
    let db_path = PathBuf::from(&args[0]);
    let db = SketchDb::load(&db_path)?;
    let mode_str = match db.mode {
        SketchMode::FracMinHash { scaled } => format!("FracMinHash(scaled={})", scaled),
        SketchMode::BottomK { size } => format!("BottomK(size={})", size),
    };
    let n_with_tax = db.genomes.iter().filter(|g| !g.lineage.is_empty()).count();
    println!("path: {}", db_path.display());
    println!("k: {}", db.k);
    println!("mode: {}", mode_str);
    println!("entries: {}", db.genomes.len());
    println!("entries_with_taxonomy: {}", n_with_tax);
    println!("unique_hashes: {}", db.unique_hashes.len());
    println!("postings: {}", db.postings.len());
    Ok(())
}

fn need_arg<'a>(args: &'a [String], idx: usize, flag: &str) -> Result<&'a str, String> {
    args.get(idx)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("Missing value for {}", flag))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::classify::{classify_sequence, ClassifyScratch};
    use crate::kmer::{compare_sketches, hash64, sketch_below_threshold};
    use std::fs;
    use std::process::Command;

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0
        }
    }

    fn random_dna(seed: u64, len: usize) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut rng = Lcg(seed);
        (0..len)
            .map(|_| bases[((rng.next() >> 62) & 3) as usize])
            .collect()
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                other => other,
            })
            .collect()
    }

    fn mutate_dna(seq: &[u8], sub_rate: f64, seed: u64) -> Vec<u8> {
        let mut rng = Lcg(seed);
        let bases = [b'A', b'C', b'G', b'T'];
        seq.iter()
            .map(|&b| {
                let u = ((rng.next() >> 11) as f64) / ((1u64 << 53) as f64);
                if u < sub_rate {
                    let cur = match b {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        _ => 3,
                    };
                    let offset = 1 + ((rng.next() >> 61) as usize % 3);
                    bases[(cur + offset) % 4]
                } else {
                    b
                }
            })
            .collect()
    }

    #[test]
    fn canonical_kmer_revcomp_invariance() {
        let seq = random_dna(42, 5000);
        let rc = revcomp(&seq);
        let thresh = SketchMode::frac_threshold(10);
        let mut h1 = Vec::new();
        let mut h2 = Vec::new();
        sketch_below_threshold(&seq, 31, thresh, &mut h1);
        sketch_below_threshold(&rc, 31, thresh, &mut h2);
        assert!(!h1.is_empty());
        assert_eq!(h1, h2);
        assert_ne!(hash64(1), hash64(2));
    }

    #[test]
    fn skdb_roundtrip_frac_and_bottomk() {
        let g1 = random_dna(101, 200_000);
        let g2 = random_dna(202, 200_000);
        let tmp = std::env::temp_dir().join(format!("sketch_rs_rt_{}", process::id()));
        fs::create_dir_all(&tmp).unwrap();

        for (tag, mode) in [
            ("frac", SketchMode::FracMinHash { scaled: 100 }),
            ("botk", SketchMode::BottomK { size: 1000 }),
        ] {
            let mut b1 = SketchBuilder::new(31, mode);
            b1.add_sequence(&g1);
            let s1 = b1.finish();

            let mut b2 = SketchBuilder::new(31, mode);
            b2.add_sequence(&g2);
            let s2 = b2.finish();

            let db = SketchDb::build(
                31,
                mode,
                vec![
                    (
                        GenomeMeta {
                            id: "g1".into(),
                            name: "Genome_One".into(),
                            lineage: Lineage::parse(
                                "d__Bacteria;p__Firmicutes;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis",
                            ),
                            seq_len: s1.seq_len,
                            sketch_len: s1.hashes.len() as u32,
                            max_hash: s1.max_hash,
                        },
                        s1,
                    ),
                    (
                        GenomeMeta {
                            id: "g2".into(),
                            name: "Genome_Two".into(),
                            lineage: Lineage::parse(
                                "d:Bacteria;k:Pseudomonadati;p:Pseudomonadota;c:Gammaproteobacteria;o:Enterobacterales;f:Enterobacteriaceae;g:Escherichia;s:Escherichia coli",
                            ),
                            seq_len: s2.seq_len,
                            sketch_len: s2.hashes.len() as u32,
                            max_hash: s2.max_hash,
                        },
                        s2,
                    ),
                ],
            );

            let db_path = tmp.join(format!("{}.skdb", tag));
            db.save(&db_path).unwrap();
            let loaded = SketchDb::load(&db_path).unwrap();

            assert_eq!(loaded.k, 31);
            assert_eq!(loaded.mode, mode);
            assert_eq!(loaded.genomes.len(), 2);
            assert_eq!(loaded.unique_hashes, db.unique_hashes);
            assert_eq!(loaded.offsets, db.offsets);
            assert_eq!(loaded.postings, db.postings);
            assert_eq!(
                loaded.genomes[1].lineage.format_gtdb(),
                "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli"
            );

            for &h in loaded.unique_hashes.iter().take(50) {
                assert!(!loaded.lookup(h).is_empty());
            }
        }
        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn exact_and_mutated_ani_accuracy() {
        let g1 = random_dna(1001, 400_000);
        let g2 = random_dna(2002, 400_000);

        for mode in [
            SketchMode::FracMinHash { scaled: 100 },
            SketchMode::BottomK { size: 2000 },
        ] {
            let mut b1 = SketchBuilder::new(31, mode);
            b1.add_sequence(&g1);
            let s1 = b1.finish();
            let mut b2 = SketchBuilder::new(31, mode);
            b2.add_sequence(&g2);
            let s2 = b2.finish();

            let db = SketchDb::build(
                31,
                mode,
                vec![
                    (
                        GenomeMeta {
                            id: "ecoli".into(),
                            name: "Escherichia_coli".into(),
                            lineage: Lineage::parse(
                                "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli",
                            ),
                            seq_len: s1.seq_len,
                            sketch_len: s1.hashes.len() as u32,
                            max_hash: s1.max_hash,
                        },
                        s1,
                    ),
                    (
                        GenomeMeta {
                            id: "bsub".into(),
                            name: "Bacillus_subtilis".into(),
                            lineage: Lineage::parse(
                                "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis",
                            ),
                            seq_len: s2.seq_len,
                            sketch_len: s2.hashes.len() as u32,
                            max_hash: s2.max_hash,
                        },
                        s2,
                    ),
                ],
            );

            let cfg = ClassifyConfig::default();
            let mut scratch = ClassifyScratch::new(db.genomes.len());

            // Exact 100% ANI contig (100 kb slice)
            let contig = &g1[50_000..150_000];
            let res_exact = classify_sequence(&db, "c_exact", contig, &cfg, &mut scratch);
            assert!(res_exact.classified);
            assert_eq!(res_exact.ref_name, "Escherichia_coli");
            assert!((res_exact.ani - 100.0).abs() < 0.05, "exact ANI={}", res_exact.ani);

            // 95% ANI mutated contig (5% substitution rate)
            let mut95 = mutate_dna(contig, 0.05, 777);
            let res_95 = classify_sequence(&db, "c_95", &mut95, &cfg, &mut scratch);
            assert!(res_95.classified);
            assert_eq!(res_95.ref_name, "Escherichia_coli");
            assert!(
                (res_95.ani - 95.0).abs() <= 1.0,
                "mode={:?} expected ~95% ANI, got {:.2}%",
                mode,
                res_95.ani
            );

            // 90% ANI mutated contig (10% substitution rate)
            let mut90 = mutate_dna(contig, 0.10, 888);
            let res_90 = classify_sequence(&db, "c_90", &mut90, &cfg, &mut scratch);
            assert!(res_90.classified);
            assert_eq!(res_90.ref_name, "Escherichia_coli");
            assert!(
                (res_90.ani - 90.0).abs() <= 1.0,
                "mode={:?} expected ~90% ANI, got {:.2}%",
                mode,
                res_90.ani
            );

            // Unrelated sequence -> Unclassified
            let unrel = random_dna(9999, 50_000);
            let res_u = classify_sequence(&db, "c_unrel", &unrel, &cfg, &mut scratch);
            assert!(!res_u.classified);
            assert_eq!(res_u.ref_name, "Unclassified");
            assert_eq!(res_u.lineage, "Unclassified");
        }
    }

    #[test]
    fn lca_resolves_shared_sequences_across_ranks() {
        let shared = random_dna(555, 60_000);
        let uniq_ec1 = random_dna(556, 60_000);
        let uniq_ec2 = random_dna(557, 60_000);
        let uniq_se = random_dna(558, 60_000);
        let uniq_yeast = random_dna(559, 60_000);

        let mode = SketchMode::FracMinHash { scaled: 100 };
        let build_one = |parts: &[&[u8]]| {
            let mut b = SketchBuilder::new(31, mode);
            for p in parts {
                b.add_sequence(p);
            }
            b.finish()
        };

        // Case 1: Two E. coli strains share `shared`, plus S. enterica also shares `shared`
        let s_ec1 = build_one(&[&shared, &uniq_ec1]);
        let s_ec2 = build_one(&[&shared, &uniq_ec2]);
        let s_se = build_one(&[&shared, &uniq_se]);

        let lin_ec = Lineage::parse(
            "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli",
        );
        let lin_se = Lineage::parse(
            "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Salmonella;s__Salmonella enterica",
        );

        let db = SketchDb::build(
            31,
            mode,
            vec![
                (
                    GenomeMeta {
                        id: "ec1".into(),
                        name: "Escherichia_coli_B1109".into(),
                        lineage: lin_ec.clone(),
                        seq_len: s_ec1.seq_len,
                        sketch_len: s_ec1.hashes.len() as u32,
                        max_hash: s_ec1.max_hash,
                    },
                    s_ec1,
                ),
                (
                    GenomeMeta {
                        id: "ec2".into(),
                        name: "Escherichia_coli_B766".into(),
                        lineage: lin_ec.clone(),
                        seq_len: s_ec2.seq_len,
                        sketch_len: s_ec2.hashes.len() as u32,
                        max_hash: s_ec2.max_hash,
                    },
                    s_ec2,
                ),
                (
                    GenomeMeta {
                        id: "se".into(),
                        name: "Salmonella_enterica".into(),
                        lineage: lin_se.clone(),
                        seq_len: s_se.seq_len,
                        sketch_len: s_se.hashes.len() as u32,
                        max_hash: s_se.max_hash,
                    },
                    s_se,
                ),
            ],
        );

        let cfg = ClassifyConfig::default();
        let mut scratch = ClassifyScratch::new(db.genomes.len());

        // Querying `shared` hits E. coli AND S. enterica at 100% -> LCA = f__Enterobacteriaceae!
        let res_fam = classify_sequence(&db, "shared_fam", &shared, &cfg, &mut scratch);
        assert!(res_fam.classified);
        assert_eq!(res_fam.ref_name, "Enterobacteriaceae");
        assert_eq!(
            res_fam.lineage,
            "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__;s__"
        );
        assert_eq!(res_fam.n_lca_hits, 3);

        // Querying `uniq_ec1` hits only ec1 -> resolves cleanly to species
        let res_sp = classify_sequence(&db, "ec1_only", &uniq_ec1, &cfg, &mut scratch);
        assert!(res_sp.classified);
        assert_eq!(res_sp.ref_name, "Escherichia_coli_B1109");
        assert!(res_sp.lineage.ends_with("s__Escherichia coli"));

        // Case 2: Two strains of SAME species sharing a sequence -> stays at species level
        let s_a = build_one(&[&shared, &uniq_ec1]);
        let s_b = build_one(&[&shared, &uniq_ec2]);
        let db_same_sp = SketchDb::build(
            31,
            mode,
            vec![
                (
                    GenomeMeta {
                        id: "ec1".into(),
                        name: "Escherichia_coli_B1109".into(),
                        lineage: lin_ec.clone(),
                        seq_len: s_a.seq_len,
                        sketch_len: s_a.hashes.len() as u32,
                        max_hash: s_a.max_hash,
                    },
                    s_a,
                ),
                (
                    GenomeMeta {
                        id: "ec2".into(),
                        name: "Escherichia_coli_B766".into(),
                        lineage: lin_ec.clone(),
                        seq_len: s_b.seq_len,
                        sketch_len: s_b.hashes.len() as u32,
                        max_hash: s_b.max_hash,
                    },
                    s_b,
                ),
            ],
        );
        let mut scratch2 = ClassifyScratch::new(db_same_sp.genomes.len());
        let res_same = classify_sequence(&db_same_sp, "shared_sp", &shared, &cfg, &mut scratch2);
        assert!(res_same.classified);
        assert!(res_same.lineage.ends_with("s__Escherichia coli"));

        // Case 3: Bacteria + Eukaryota sharing a sequence -> conflicting domains -> Unclassified
        let s_bac = build_one(&[&shared, &uniq_ec1]);
        let s_euk = build_one(&[&shared, &uniq_yeast]);
        let lin_euk = Lineage::parse(
            "d__Eukaryota;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__Saccharomycetaceae;g__Saccharomyces;s__Saccharomyces cerevisiae",
        );
        let db_dom = SketchDb::build(
            31,
            mode,
            vec![
                (
                    GenomeMeta {
                        id: "ec1".into(),
                        name: "Escherichia_coli".into(),
                        lineage: lin_ec,
                        seq_len: s_bac.seq_len,
                        sketch_len: s_bac.hashes.len() as u32,
                        max_hash: s_bac.max_hash,
                    },
                    s_bac,
                ),
                (
                    GenomeMeta {
                        id: "sc".into(),
                        name: "Saccharomyces_cerevisiae".into(),
                        lineage: lin_euk,
                        seq_len: s_euk.seq_len,
                        sketch_len: s_euk.hashes.len() as u32,
                        max_hash: s_euk.max_hash,
                    },
                    s_euk,
                ),
            ],
        );
        let mut scratch3 = ClassifyScratch::new(db_dom.genomes.len());
        let res_dom = classify_sequence(&db_dom, "shared_dom", &shared, &cfg, &mut scratch3);
        assert!(!res_dom.classified);
        assert_eq!(res_dom.lineage, "Unclassified");
    }

    #[test]
    fn pairwise_dist_and_gzip_fasta_io() {
        let g1 = random_dna(303, 250_000);
        let g1_95 = mutate_dna(&g1, 0.05, 404);
        let g_other = random_dna(505, 250_000);

        let mode = SketchMode::FracMinHash { scaled: 100 };
        let sketch_of = |s: &[u8]| {
            let mut b = SketchBuilder::new(31, mode);
            b.add_sequence(s);
            b.finish()
        };
        let s1 = sketch_of(&g1);
        let s95 = sketch_of(&g1_95);
        let s_other = sketch_of(&g_other);

        let m_self = compare_sketches(&s1, &s1, 31, mode);
        assert!((m_self.mash_ani - 100.0).abs() < 1e-6);
        assert!((m_self.containment_ani - 100.0).abs() < 1e-6);

        let m_95 = compare_sketches(&s1, &s95, 31, mode);
        assert!(
            (m_95.mash_ani - 95.0).abs() <= 1.0,
            "mash_ani={:.2}",
            m_95.mash_ani
        );
        assert!(
            (m_95.containment_ani - 95.0).abs() <= 1.0,
            "containment_ani={:.2}",
            m_95.containment_ani
        );

        let m_unrel = compare_sketches(&s1, &s_other, 31, mode);
        assert_eq!(m_unrel.shared_hashes, 0);
        assert_eq!(m_unrel.mash_ani, 0.0);

        // Verify transparent libz gzipped FASTA reading via SeqReader
        let tmp = std::env::temp_dir().join(format!("sketch_rs_gz_{}", process::id()));
        fs::create_dir_all(&tmp).unwrap();
        let fa_path = tmp.join("test.fa");
        let seq_str = String::from_utf8(g1[..2000].to_vec()).unwrap();
        fs::write(&fa_path, format!(">contig_1 desc\n{}\n", seq_str)).unwrap();
        let status = Command::new("gzip")
            .args(["-f", fa_path.to_str().unwrap()])
            .status()
            .unwrap();
        assert!(status.success());

        let gz_path = tmp.join("test.fa.gz");
        let mut reader = SeqReader::open(&gz_path).unwrap();
        let mut id = String::new();
        let mut seq = Vec::new();
        assert!(reader.next_record(&mut id, &mut seq).unwrap());
        assert_eq!(id, "contig_1");
        assert_eq!(seq, &g1[..2000]);
        assert!(!reader.next_record(&mut id, &mut seq).unwrap());

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn danaseq_tsv_format_and_parallel_order() {
        let g1 = random_dna(601, 100_000);
        let g2 = random_dna(602, 100_000);
        let mode = SketchMode::FracMinHash { scaled: 100 };

        let mut b1 = SketchBuilder::new(31, mode);
        b1.add_sequence(&g1);
        let s1 = b1.finish();
        let mut b2 = SketchBuilder::new(31, mode);
        b2.add_sequence(&g2);
        let s2 = b2.finish();

        let db = SketchDb::build(
            31,
            mode,
            vec![
                (
                    GenomeMeta {
                        id: "g1".into(),
                        name: "Escherichia_coli".into(),
                        lineage: Lineage::parse(
                            "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli",
                        ),
                        seq_len: s1.seq_len,
                        sketch_len: s1.hashes.len() as u32,
                        max_hash: s1.max_hash,
                    },
                    s1,
                ),
                (
                    GenomeMeta {
                        id: "g2".into(),
                        name: "Bacillus_subtilis".into(),
                        lineage: Lineage::parse(
                            "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus subtilis",
                        ),
                        seq_len: s2.seq_len,
                        sketch_len: s2.hashes.len() as u32,
                        max_hash: s2.max_hash,
                    },
                    s2,
                ),
            ],
        );

        let tmp = std::env::temp_dir().join(format!("sketch_rs_tsv_{}", process::id()));
        fs::create_dir_all(&tmp).unwrap();
        let query_fa = tmp.join("queries.fa");
        let unrel = random_dna(603, 20_000);
        let mut fa_text = String::new();
        for idx in 0..10 {
            let seq = match idx % 3 {
                0 => &g1[idx * 5000..idx * 5000 + 20_000],
                1 => &g2[idx * 5000..idx * 5000 + 20_000],
                _ => &unrel[..],
            };
            fa_text.push_str(&format!(">contig_{}\n{}\n", idx, String::from_utf8_lossy(seq)));
        }
        fs::write(&query_fa, fa_text).unwrap();

        let mut cfg = ClassifyConfig::default();
        cfg.threads = 2;
        let mut out_buf = Vec::new();
        let (n_cls, n_tot) = classify_file(&db, &query_fa, &mut out_buf, &cfg).unwrap();
        assert_eq!(n_tot, 10);
        assert_eq!(n_cls, 7);

        let out_str = String::from_utf8(out_buf).unwrap();
        let lines: Vec<&str> = out_str.lines().collect();
        assert_eq!(lines[0], "contig_id\tstatus\tANI\tref_name\tlineage");
        assert_eq!(lines.len(), 11);
        for idx in 0..10 {
            let cols: Vec<&str> = lines[idx + 1].split('\t').collect();
            assert_eq!(cols.len(), 5);
            assert_eq!(cols[0], format!("contig_{}", idx));
            match idx % 3 {
                0 => {
                    assert_eq!(cols[1], "C");
                    assert_eq!(cols[3], "Escherichia_coli");
                    assert!(cols[4].ends_with("s__Escherichia coli"));
                }
                1 => {
                    assert_eq!(cols[1], "C");
                    assert_eq!(cols[3], "Bacillus_subtilis");
                    assert!(cols[4].ends_with("s__Bacillus subtilis"));
                }
                _ => {
                    assert_eq!(cols[1], "U");
                    assert_eq!(cols[2], "0");
                    assert_eq!(cols[3], "Unclassified");
                    assert_eq!(cols[4], "Unclassified");
                }
            }
        }

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn fastq_reader_and_window_build() {
        let g1 = random_dna(701, 50_000);
        let tmp = std::env::temp_dir().join(format!("sketch_rs_fq_{}", process::id()));
        fs::create_dir_all(&tmp).unwrap();
        let fq = tmp.join("reads.fq");
        let seq_s = String::from_utf8(g1[..10_000].to_vec()).unwrap();
        let qual_s = "I".repeat(10_000);
        fs::write(&fq, format!("@read_1 extra\n{}\n+\n{}\n", seq_s, qual_s)).unwrap();

        let mut reader = SeqReader::open(&fq).unwrap();
        let mut id = String::new();
        let mut seq = Vec::new();
        assert!(reader.next_record(&mut id, &mut seq).unwrap());
        assert_eq!(id, "read_1");
        assert_eq!(seq.len(), 10_000);
        assert!(!reader.next_record(&mut id, &mut seq).unwrap());

        // Test windowed reference building
        let ref_fa = tmp.join("ref_genome.fa");
        fs::write(&ref_fa, format!(">chr1\n{}\n", String::from_utf8_lossy(&g1))).unwrap();
        let entries = sketch_reference_file(
            &ref_fa,
            31,
            SketchMode::FracMinHash { scaled: 100 },
            false,
            10_000,
            &HashMap::new(),
            &HashMap::new(),
            &mut id,
            &mut seq,
        )
        .unwrap();
        assert_eq!(entries.len(), 5);

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn seq_reader_rejects_malformed_fastq_and_mixed_fasta() {
        let tmp = std::env::temp_dir().join(format!("sketch_rs_malformed_{}", process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();

        let seq35 = "ACGTACGTACGTACGTACGTACGTACGTACGTACG";
        let bad_sep = tmp.join("bad_sep.fq");
        fs::write(&bad_sep, format!("@r1\n{seq35}\nBAD\nI\n")).unwrap();
        let mut r1 = SeqReader::open(&bad_sep).unwrap();
        let mut id = String::new();
        let mut seq = Vec::new();
        let err1 = r1
            .next_record(&mut id, &mut seq)
            .expect_err("FASTQ with BAD separator must fail");
        assert!(err1.contains("'+'"), "unexpected error: {err1}");

        let bad_len = tmp.join("bad_len.fq");
        fs::write(&bad_len, format!("@r1\n{seq35}\n+\nI\n")).unwrap();
        let mut r2 = SeqReader::open(&bad_len).unwrap();
        let err2 = r2
            .next_record(&mut id, &mut seq)
            .expect_err("FASTQ with mismatched quality length must fail");
        assert!(err2.contains("length"), "unexpected error: {err2}");

        let mixed_fa = tmp.join("mixed.fa");
        fs::write(&mixed_fa, ">r1\nAAAAA\n@Q\nCCCCC\n+\nIIIII\n").unwrap();
        let mut r3 = SeqReader::open(&mixed_fa).unwrap();
        let err3 = r3
            .next_record(&mut id, &mut seq)
            .expect_err("FASTA containing concatenated FASTQ record must fail");
        assert!(err3.contains("FASTA"), "unexpected error: {err3}");

        let _ = fs::remove_dir_all(&tmp);
    }
}
