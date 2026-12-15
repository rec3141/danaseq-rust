//! `quickclade-rs`: 100% offline zero-dependency pure-Rust multi-signal taxonomic classifier.
//!
//! Inspired by BBTools QuickClade k=1..5 composition spectra, with custom offline binary `.qcdb`
//! databases (not compatible with `.spectra`), a 28-column calibrated TSV output, rRNA-masked
//! 25-mer FracMinHash sketching, built-in 16S/18S SSU rRNA detection, and default `--mode contig`
//! granularity (pass `--mode bin` for per-file/MAG classification matching upstream `perfile`).

mod classify;
mod db;
mod fastx;
mod gzip;
mod sketch;
mod spectra;
mod ssu;

#[cfg(test)]
mod tests;

use std::env;
use std::io;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use classify::{
    run_classify, write_consistency_tsv, write_results_tsv, ClassifyConfig, ClassifyMode,
};
use db::{build_db, load_dir_with_taxonomy, load_manifest, QuickCladeDb};
use sketch::DEFAULT_SCALE;

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_usage() {
    eprintln!(
        "quickclade-rs {VERSION} — 100% offline multi-signal taxonomic classifier (1-5-mer spectra + 25-mer FracMinHash + 16S/18S SSU)\n\
         \n\
         USAGE:\n\
           quickclade-rs build    --manifest <tsv> --out <ref.qcdb> [--scale 500] [--threads 2]\n\
           quickclade-rs build    --genomes <dir> --taxonomy <tsv> --out <ref.qcdb> [--allow-unmatched] [--scale 500] [--threads 2]\n\
           quickclade-rs classify --db <ref.qcdb> --in <fasta_or_dir>... --out <tsv> [OPTIONS]\n\
           quickclade-rs inspect  --db <ref.qcdb>\n\
         \n\
         NOTES (differences from BBTools quickclade.sh):\n\
           - Default granularity is --mode contig (upstream defaults to perfile; pass --mode bin for per-file/MAG mode).\n\
           - Uses custom offline binary .qcdb indexes (cannot read BBTools .spectra files) and a 28-column calibrated TSV.\n\
         \n\
         BUILD OPTIONS:\n\
           --allow-unmatched            Warn and skip genomes missing from --taxonomy TSV (default: error)\n\
         \n\
         CLASSIFY OPTIONS:\n\
           --mode <contig|bin>          Classification mode (default: contig; use bin for per-file MAGs)\n\
           --c2b <contig_to_bin.tsv>    Group assembly contigs into bins (bin mode)\n\
           --min-len <bp>               Minimum contig length in contig mode (default: 0)\n\
           --threads <N>                Worker threads (default: 2)\n\
           --shortlist <M>              4-mer coarse shortlist size before exact 5-mer distance (default: 16)\n\
           --min-conf <0..1>            Minimum per-rank confidence to assign rank (default: 0.50)\n\
           --no-sketch                  Disable Signal 1 (25-mer FracMinHash)\n\
           --no-ssu                     Disable Signal 2 (16S/18S SSU rRNA)\n\
           --check-bin-consistency      Audit intra-bin contig family/phylum consistency (bin mode)\n\
           --consistency-out <tsv>      Path for bin consistency TSV (default: <out>.consistency.tsv)\n\
           --min-contig-len <bp>        Minimum contig length for consistency audit (default: 2000)"
    );
}

fn cmd_build(args: &[String]) -> io::Result<()> {
    let mut manifest: Option<PathBuf> = None;
    let mut genomes_dir: Option<String> = None;
    let mut taxonomy_tsv: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut allow_unmatched = false;
    let mut scale: u32 = DEFAULT_SCALE;
    let mut threads: usize = 2;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--manifest" | "-m" => {
                i += 1;
                manifest = args.get(i).map(PathBuf::from);
            }
            "--genomes" | "-g" => {
                i += 1;
                genomes_dir = args.get(i).cloned();
            }
            "--taxonomy" | "-x" => {
                i += 1;
                taxonomy_tsv = args.get(i).map(PathBuf::from);
            }
            "--out" | "-o" => {
                i += 1;
                out_path = args.get(i).map(PathBuf::from);
            }
            "--allow-unmatched" => {
                allow_unmatched = true;
            }
            "--scale" => {
                i += 1;
                scale = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .unwrap_or(DEFAULT_SCALE);
            }
            "--threads" | "-t" => {
                i += 1;
                threads = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(2);
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown build flag: {other}"),
                ));
            }
        }
        i += 1;
    }

    let out = out_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "build requires --out <ref.qcdb>")
    })?;

    let entries = if let Some(mp) = manifest {
        load_manifest(mp)?
    } else if let (Some(gdir), Some(ttsv)) = (genomes_dir, taxonomy_tsv) {
        load_dir_with_taxonomy(&gdir, ttsv, allow_unmatched)?
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "build requires --manifest <tsv> or (--genomes <dir> --taxonomy <tsv>)",
        ));
    };

    if entries.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no reference genomes found to index",
        ));
    }

    let t0 = Instant::now();
    let db = build_db(&entries, scale, threads)?;
    db.save(&out)?;
    let elapsed = t0.elapsed().as_secs_f64();

    eprintln!(
        "[quickclade-rs] built {} ({} refs, {} centroids, {} 25-mer keys, {} SSU 15-mer keys) in {:.3}s",
        out.display(),
        db.refs.len(),
        db.centroids.len(),
        db.dna_index.keys.len(),
        db.ssu_index.keys.len(),
        elapsed
    );
    Ok(())
}

fn cmd_inspect(args: &[String]) -> io::Result<()> {
    let mut db_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--db" | "-d" => {
                i += 1;
                db_path = args.get(i).map(PathBuf::from);
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => {
                if db_path.is_none() && !other.starts_with('-') {
                    db_path = Some(PathBuf::from(other));
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("unknown inspect flag: {other}"),
                    ));
                }
            }
        }
        i += 1;
    }
    let dbp = db_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "inspect requires --db <ref.qcdb>")
    })?;
    let db = QuickCladeDb::load(&dbp)?;
    println!("{}", db.inspect_summary(&dbp));
    Ok(())
}

fn cmd_classify(args: &[String]) -> io::Result<()> {
    let mut db_path: Option<PathBuf> = None;
    let mut inputs: Vec<String> = Vec::new();
    let mut out_path: Option<PathBuf> = None;
    let mut c2b_path: Option<PathBuf> = None;
    let mut consistency_out: Option<PathBuf> = None;
    let mut cfg = ClassifyConfig::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--db" | "-d" => {
                i += 1;
                db_path = args.get(i).map(PathBuf::from);
            }
            "--in" | "-i" => {
                i += 1;
                while i < args.len() && !args[i].starts_with('-') {
                    inputs.push(args[i].clone());
                    i += 1;
                }
                continue;
            }
            "--out" | "-o" => {
                i += 1;
                out_path = args.get(i).map(PathBuf::from);
            }
            "--c2b" => {
                i += 1;
                c2b_path = args.get(i).map(PathBuf::from);
            }
            "--mode" => {
                i += 1;
                if let Some(m) = args.get(i) {
                    cfg.mode = match m.as_str() {
                        "contig" | "contigs" => ClassifyMode::Contig,
                        "bin" | "bins" | "genome" | "genomes" => ClassifyMode::Bin,
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!("invalid --mode '{m}' (expected contig or bin)"),
                            ));
                        }
                    };
                }
            }
            "--min-len" => {
                i += 1;
                cfg.min_len = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(0);
            }
            "--min-contig-len" => {
                i += 1;
                cfg.min_contig_len = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(2000);
            }
            "--threads" | "-t" => {
                i += 1;
                cfg.threads = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(2);
            }
            "--shortlist" => {
                i += 1;
                cfg.shortlist = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(16);
            }
            "--min-conf" => {
                i += 1;
                cfg.min_conf = args.get(i).and_then(|s| s.parse().ok()).unwrap_or(0.50);
            }
            "--no-sketch" => {
                cfg.use_sketch = false;
            }
            "--no-ssu" => {
                cfg.use_ssu = false;
            }
            "--check-bin-consistency" => {
                cfg.check_bin_consistency = true;
            }
            "--consistency-out" => {
                i += 1;
                consistency_out = args.get(i).map(PathBuf::from);
            }
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown classify flag: {other}"),
                ));
            }
        }
        i += 1;
    }

    let dbp = db_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "classify requires --db <ref.qcdb>")
    })?;
    if inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "classify requires --in <fasta_or_dir>",
        ));
    }
    let out = out_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "classify requires --out <tsv>")
    })?;

    let t0 = Instant::now();
    let db = QuickCladeDb::load(&dbp)?;
    let t_load = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let (results, consistency) = run_classify(&db, &inputs, c2b_path.as_deref(), &cfg)?;
    let t_cls = t1.elapsed().as_secs_f64();

    write_results_tsv(&out, &results)?;
    if cfg.check_bin_consistency && !consistency.is_empty() {
        let cout = consistency_out.unwrap_or_else(|| {
            let mut s = out.as_os_str().to_os_string();
            s.push(".consistency.tsv");
            PathBuf::from(s)
        });
        write_consistency_tsv(&cout, &consistency)?;
    }

    let unit = match cfg.mode {
        ClassifyMode::Contig => "contigs",
        ClassifyMode::Bin => "bins",
    };
    let rate = if t_cls > 0.0 {
        results.len() as f64 / t_cls
    } else {
        0.0
    };
    eprintln!(
        "[quickclade-rs] db_load={:.4}s classify={:.4}s ({} {}, {:.1} {}/s, total={:.4}s)",
        t_load,
        t_cls,
        results.len(),
        unit,
        rate,
        unit,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || matches!(args[0].as_str(), "-h" | "--help") {
        print_usage();
        return;
    }
    if matches!(args[0].as_str(), "-V" | "--version") {
        println!("quickclade-rs {VERSION}");
        return;
    }

    let res = match args[0].as_str() {
        "build" => cmd_build(&args[1..]),
        "classify" => cmd_classify(&args[1..]),
        "inspect" => cmd_inspect(&args[1..]),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unknown subcommand '{other}'"),
        )),
    };

    if let Err(e) = res {
        eprintln!("[quickclade-rs] error: {e}");
        process::exit(1);
    }
}
