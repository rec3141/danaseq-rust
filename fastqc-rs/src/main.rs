//! fastqc-rs: zero-dependency pure-Rust streaming replacement for FastQC.

mod adapters;
mod fastq;
mod gzip;
mod html;
mod stats;
mod text_out;
mod zip;

#[cfg(test)]
mod tests;

use std::collections::HashMap;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::time::Instant;

use fastq::{for_each_record_in_chunk, FastqReader};
use gzip::AutoSource;
use html::render_html_report;
use stats::{FastqcReport, GroupingMode, QcAccumulator};
use text_out::{
    format_combined_json, format_fastqc_data, format_summary_json, format_summary_txt,
};
use zip::ZipWriter;

const VERSION: &str = env!("CARGO_PKG_VERSION");

struct CliConfig {
    inputs: Vec<PathBuf>,
    outdir: PathBuf,
    threads: usize,
    interleaved: bool,
    prefix: Option<String>,
    json_out: Option<PathBuf>,
    extract: bool,
    write_zip: bool,
    grouping: GroupingMode,
    max_reads: Option<u64>,
    quiet: bool,
}

fn print_help() {
    eprintln!(
        "fastqc-rs {VERSION} — zero-dependency pure-Rust streaming FastQC replacement\n\
         \n\
         USAGE:\n\
           fastqc-rs [OPTIONS] <INPUT_FASTQ...>\n\
         \n\
         OPTIONS:\n\
           -o, --outdir <DIR>     Output directory for reports [default: .]\n\
           -t, --threads <N>      Worker threads for multi-file or interleaved pipeline [default: 2]\n\
               --interleaved      Input FASTQ is interleaved paired-end; emits R1 + R2 reports in one pass\n\
               --prefix <NAME>    Sample ID prefix prepended to output filenames (e.g. <prefix>.r1_fastqc.html)\n\
               --json <PATH>      Write combined JSON summary across all reports to PATH\n\
               --extract          Also write extracted <stem>_fastqc/ directory [default]\n\
               --noextract        Emit only <stem>_fastqc.html and <stem>_fastqc.zip (FastQC --noextract)\n\
               --no-zip           Skip writing <stem>_fastqc.zip archive\n\
               --nogroup          Disable grouping of bases for reads >50 bp (one row per base)\n\
               --expgroup         Use exponential base grouping instead of linear grouping\n\
               --nano             Nanopore compatibility flag (linear base grouping active by default)\n\
               --max-reads <N>    Stop after N reads (or N pairs with --interleaved)\n\
           -q, --quiet            Suppress progress messages on stderr\n\
           -h, --help             Print this help message\n\
           -V, --version          Print version"
    );
}

fn parse_args() -> Result<CliConfig, String> {
    let mut cfg = CliConfig {
        inputs: Vec::new(),
        outdir: PathBuf::from("."),
        threads: 2,
        interleaved: false,
        prefix: None,
        json_out: None,
        extract: true,
        write_zip: true,
        grouping: GroupingMode::Linear,
        max_reads: None,
        quiet: false,
    };

    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print_help();
                std::process::exit(0);
            }
            "-V" | "--version" => {
                println!("fastqc-rs {VERSION}");
                std::process::exit(0);
            }
            "-o" | "--outdir" => {
                let v = args.next().ok_or("missing argument for --outdir")?;
                cfg.outdir = PathBuf::from(v);
            }
            "-t" | "--threads" => {
                let v = args.next().ok_or("missing argument for --threads")?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads value: {v}"))?
                    .max(1);
            }
            "--interleaved" => cfg.interleaved = true,
            "--prefix" => {
                let v = args.next().ok_or("missing argument for --prefix")?;
                cfg.prefix = Some(v);
            }
            "--json" => {
                let v = args.next().ok_or("missing argument for --json")?;
                cfg.json_out = Some(PathBuf::from(v));
            }
            "--extract" => cfg.extract = true,
            "--noextract" => cfg.extract = false,
            "--no-zip" => cfg.write_zip = false,
            "--max-reads" => {
                let v = args.next().ok_or("missing argument for --max-reads")?;
                cfg.max_reads = Some(
                    v.parse::<u64>()
                        .map_err(|_| format!("invalid --max-reads value: {v}"))?,
                );
            }
            "-q" | "--quiet" => cfg.quiet = true,
            "--nogroup" => cfg.grouping = GroupingMode::Ungrouped,
            "--expgroup" => cfg.grouping = GroupingMode::Exponential,
            "--nano" => cfg.grouping = GroupingMode::Linear,
            "--casava" | "--nofilter" => {}
            s if s.starts_with('-') && s != "-" => {
                return Err(format!("unknown option: {s}"));
            }
            _ => cfg.inputs.push(PathBuf::from(arg)),
        }
    }

    if cfg.inputs.is_empty() {
        return Err("no input FASTQ files specified (use --help for usage)".to_string());
    }
    Ok(cfg)
}

/// Derive FastQC output stem from an input path (strip `.gz`/`.bz2`, then `.fastq`/`.fq`).
pub fn derive_stem(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("stdin");
    let mut s = fname;
    for ext in [".gz", ".bz2", ".bgz"] {
        if let Some(stripped) = s.strip_suffix(ext) {
            s = stripped;
            break;
        }
    }
    for ext in [".fastq", ".fq", ".txt"] {
        if let Some(stripped) = s.strip_suffix(ext) {
            s = stripped;
            break;
        }
    }
    if s.is_empty() {
        "reads".to_string()
    } else {
        s.to_string()
    }
}

/// Analyze a single FASTQ stream (plain or gzipped) in one pass using default linear grouping.
#[allow(dead_code)]
pub fn analyze_single_file(path: &Path, max_reads: Option<u64>) -> io::Result<FastqcReport> {
    analyze_single_file_with_grouping(path, max_reads, GroupingMode::Linear)
}

/// Analyze a single FASTQ stream (plain or gzipped) in one pass with explicit base grouping mode.
pub fn analyze_single_file_with_grouping(
    path: &Path,
    max_reads: Option<u64>,
    grouping: GroupingMode,
) -> io::Result<FastqcReport> {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("stdin")
        .to_string();
    let src = AutoSource::open(path)?;
    let mut reader = FastqReader::new(src);
    let mut acc = QcAccumulator::with_grouping(fname, grouping);
    let mut n = 0u64;
    while let Some(rec) = reader.next_record()? {
        acc.process_record(rec);
        n += 1;
        if let Some(limit) = max_reads {
            if n >= limit {
                break;
            }
        }
    }
    Ok(acc.finalize())
}

/// Analyze an interleaved paired-end FASTQ stream in a single pass using default linear grouping.
#[allow(dead_code)]
pub fn analyze_interleaved_file(
    path: &Path,
    r1_name: String,
    r2_name: String,
    threads: usize,
    max_pairs: Option<u64>,
) -> io::Result<(FastqcReport, FastqcReport)> {
    analyze_interleaved_file_with_grouping(
        path,
        r1_name,
        r2_name,
        threads,
        max_pairs,
        GroupingMode::Linear,
    )
}

/// Analyze an interleaved paired-end FASTQ stream in a single pass, emitting separate R1 and R2 reports.
/// When `threads >= 2`, overlaps gzip decompression with QC computation via a bounded channel.
pub fn analyze_interleaved_file_with_grouping(
    path: &Path,
    r1_name: String,
    r2_name: String,
    threads: usize,
    max_pairs: Option<u64>,
    grouping: GroupingMode,
) -> io::Result<(FastqcReport, FastqcReport)> {
    if threads <= 1 {
        let src = AutoSource::open(path)?;
        let mut reader = FastqReader::new(src);
        let mut acc1 = QcAccumulator::with_grouping(r1_name, grouping);
        let mut acc2 = QcAccumulator::with_grouping(r2_name, grouping);
        let mut pairs = 0u64;
        while let Some(r1) = reader.next_record()? {
            acc1.process_record(r1);
            let r2 = reader.next_record()?.ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "interleaved FASTQ ended with an unpaired R1 record",
                )
            })?;
            acc2.process_record(r2);
            pairs += 1;
            if let Some(limit) = max_pairs {
                if pairs >= limit {
                    break;
                }
            }
        }
        return Ok((acc1.finalize(), acc2.finalize()));
    }

    // Bounded 4-chunk pipeline keeps peak memory O(1) while overlapping libz decompression with QC.
    let (tx, rx) = mpsc::sync_channel::<Vec<u8>>(4);
    let path_owned = path.to_path_buf();

    std::thread::scope(|scope| {
        let reader_handle = scope.spawn(move || -> io::Result<()> {
            let src = AutoSource::open(&path_owned)?;
            let mut reader = FastqReader::new(src);
            let mut pairs_read = 0u64;
            let chunk_records = 4096usize; // 2048 pairs per chunk (~1.2 MiB)
            loop {
                let want_recs = match max_pairs {
                    Some(lim) => {
                        let rem = lim.saturating_sub(pairs_read);
                        if rem == 0 {
                            break;
                        }
                        ((rem as usize).saturating_mul(2)).min(chunk_records)
                    }
                    None => chunk_records,
                };
                let mut buf = Vec::with_capacity(1024 * 1024);
                let got = reader.next_raw_chunk(want_recs, true, &mut buf)?;
                if got == 0 {
                    break;
                }
                if got % 2 != 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "interleaved FASTQ ended with an unpaired R1 record",
                    ));
                }
                pairs_read += (got / 2) as u64;
                if tx.send(buf).is_err() {
                    break;
                }
                if let Some(lim) = max_pairs {
                    if pairs_read >= lim {
                        break;
                    }
                }
            }
            Ok(())
        });

        let mut acc1 = QcAccumulator::with_grouping(r1_name, grouping);
        let mut acc2 = QcAccumulator::with_grouping(r2_name, grouping);
        let mut worker_err: Option<io::Error> = None;

        for chunk in rx {
            let mut is_r1 = true;
            if let Err(e) = for_each_record_in_chunk(&chunk, |rec| {
                if is_r1 {
                    acc1.process_record(rec);
                } else {
                    acc2.process_record(rec);
                }
                is_r1 = !is_r1;
            }) {
                worker_err = Some(e);
                break;
            }
        }

        let reader_res = reader_handle.join().unwrap();
        if let Some(e) = worker_err {
            return Err(e);
        }
        reader_res?;

        Ok((acc1.finalize(), acc2.finalize()))
    })
}

/// Write HTML, ZIP, and optional extracted directory (`fastqc_data.txt`, `summary.txt`, `fastqc_summary.json`).
pub fn write_report_outputs(
    outdir: &Path,
    stem: &str,
    report: &FastqcReport,
    extract: bool,
    write_zip: bool,
) -> io::Result<()> {
    fs::create_dir_all(outdir)?;

    let data_txt = format_fastqc_data(report);
    let summary_txt = format_summary_txt(report);
    let summary_json = format_summary_json(report);
    let html_str = render_html_report(report);

    let html_path = outdir.join(format!("{stem}_fastqc.html"));
    fs::write(&html_path, html_str.as_bytes())?;

    if write_zip {
        let zip_path = outdir.join(format!("{stem}_fastqc.zip"));
        let folder = format!("{stem}_fastqc");
        let mut zw = ZipWriter::create(&zip_path)?;
        zw.add_file(&format!("{folder}/fastqc_data.txt"), data_txt.as_bytes())?;
        zw.add_file(&format!("{folder}/summary.txt"), summary_txt.as_bytes())?;
        zw.add_file(&format!("{folder}/fastqc_report.html"), html_str.as_bytes())?;
        zw.add_file(&format!("{folder}/fastqc_summary.json"), summary_json.as_bytes())?;
        zw.finish()?;
    }

    if extract {
        let dir = outdir.join(format!("{stem}_fastqc"));
        fs::create_dir_all(&dir)?;
        fs::write(dir.join("fastqc_data.txt"), data_txt.as_bytes())?;
        fs::write(dir.join("summary.txt"), summary_txt.as_bytes())?;
        fs::write(dir.join("fastqc_summary.json"), summary_json.as_bytes())?;
    }

    Ok(())
}

/// Compute planned output stems for every input and reject any collision before writing.
fn validate_output_stems(cfg: &CliConfig) -> Result<(), String> {
    let mut seen: HashMap<String, &Path> = HashMap::new();
    for input in &cfg.inputs {
        let base_stem = derive_stem(input);
        let stems: Vec<String> = if cfg.interleaved {
            match &cfg.prefix {
                Some(p) => vec![format!("{p}.r1"), format!("{p}.r2")],
                None => vec![format!("{base_stem}_R1"), format!("{base_stem}_R2")],
            }
        } else {
            let s = match &cfg.prefix {
                Some(p) => format!("{p}.{base_stem}"),
                None => base_stem,
            };
            vec![s]
        };
        for stem in stems {
            if let Some(prev) = seen.insert(stem.clone(), input.as_path()) {
                return Err(format!(
                    "output stem collision '{stem}': inputs {:?} and {:?} map to the same report stem; use distinct filenames or separate --outdir directories",
                    prev, input
                ));
            }
        }
    }
    Ok(())
}

fn main() {
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(msg) => {
            eprintln!("error: {msg}");
            std::process::exit(2);
        }
    };

    if let Err(msg) = validate_output_stems(&cfg) {
        eprintln!("error: {msg}");
        std::process::exit(2);
    }

    if let Err(e) = fs::create_dir_all(&cfg.outdir) {
        eprintln!("error: cannot create output directory {:?}: {e}", cfg.outdir);
        std::process::exit(1);
    }

    let t0 = Instant::now();
    let mut results: Vec<(String, FastqcReport)> = Vec::new();

    if cfg.interleaved {
        for input in &cfg.inputs {
            let base_stem = derive_stem(input);
            let (r1_stem, r2_stem) = match &cfg.prefix {
                Some(p) => (format!("{p}.r1"), format!("{p}.r2")),
                None => (format!("{base_stem}_R1"), format!("{base_stem}_R2")),
            };
            let r1_fname = format!("{r1_stem}.fq.gz");
            let r2_fname = format!("{r2_stem}.fq.gz");
            match analyze_interleaved_file_with_grouping(
                input,
                r1_fname,
                r2_fname,
                cfg.threads,
                cfg.max_reads,
                cfg.grouping,
            ) {
                Ok((rep1, rep2)) => {
                    if let Err(e) = write_report_outputs(
                        &cfg.outdir,
                        &r1_stem,
                        &rep1,
                        cfg.extract,
                        cfg.write_zip,
                    ) {
                        eprintln!("error writing {r1_stem} report: {e}");
                        std::process::exit(1);
                    }
                    if let Err(e) = write_report_outputs(
                        &cfg.outdir,
                        &r2_stem,
                        &rep2,
                        cfg.extract,
                        cfg.write_zip,
                    ) {
                        eprintln!("error writing {r2_stem} report: {e}");
                        std::process::exit(1);
                    }
                    results.push((r1_stem, rep1));
                    results.push((r2_stem, rep2));
                }
                Err(e) => {
                    eprintln!("error processing interleaved {:?}: {e}", input);
                    std::process::exit(1);
                }
            }
        }
    } else if cfg.inputs.len() == 1 || cfg.threads == 1 {
        for input in &cfg.inputs {
            let base_stem = derive_stem(input);
            let stem = match &cfg.prefix {
                Some(p) => format!("{p}.{base_stem}"),
                None => base_stem,
            };
            match analyze_single_file_with_grouping(input, cfg.max_reads, cfg.grouping) {
                Ok(rep) => {
                    if let Err(e) = write_report_outputs(
                        &cfg.outdir,
                        &stem,
                        &rep,
                        cfg.extract,
                        cfg.write_zip,
                    ) {
                        eprintln!("error writing {stem} report: {e}");
                        std::process::exit(1);
                    }
                    results.push((stem, rep));
                }
                Err(e) => {
                    eprintln!("error processing {:?}: {e}", input);
                    std::process::exit(1);
                }
            }
        }
    } else {
        // Process multiple split input files concurrently across up to `cfg.threads` workers.
        let n_workers = cfg.threads.min(cfg.inputs.len());
        let next_idx = std::sync::atomic::AtomicUsize::new(0);
        let out_slots: Vec<std::sync::Mutex<Option<io::Result<(String, FastqcReport)>>>> =
            (0..cfg.inputs.len())
                .map(|_| std::sync::Mutex::new(None))
                .collect();

        std::thread::scope(|scope| {
            for _ in 0..n_workers {
                scope.spawn(|| loop {
                    let idx = next_idx.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if idx >= cfg.inputs.len() {
                        break;
                    }
                    let input = &cfg.inputs[idx];
                    let base_stem = derive_stem(input);
                    let stem = match &cfg.prefix {
                        Some(p) => format!("{p}.{base_stem}"),
                        None => base_stem,
                    };
                    let res = analyze_single_file_with_grouping(
                        input,
                        cfg.max_reads,
                        cfg.grouping,
                    )
                    .and_then(|rep| {
                        write_report_outputs(&cfg.outdir, &stem, &rep, cfg.extract, cfg.write_zip)?;
                        Ok((stem, rep))
                    });
                    *out_slots[idx].lock().unwrap() = Some(res);
                });
            }
        });

        for slot in out_slots {
            match slot.into_inner().unwrap().unwrap() {
                Ok(pair) => results.push(pair),
                Err(e) => {
                    eprintln!("error: {e}");
                    std::process::exit(1);
                }
            }
        }
    }

    if let Some(ref json_path) = cfg.json_out {
        let refs: Vec<(&str, &FastqcReport)> =
            results.iter().map(|(s, r)| (s.as_str(), r)).collect();
        let json_str = format_combined_json(&refs);
        if let Some(parent) = json_path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        if let Err(e) = fs::write(json_path, json_str.as_bytes()) {
            eprintln!("error writing combined JSON {:?}: {e}", json_path);
            std::process::exit(1);
        }
    }

    if !cfg.quiet {
        let elapsed = t0.elapsed().as_secs_f64();
        let total_reads: u64 = results.iter().map(|(_, r)| r.basic_stats.total_sequences).sum();
        let total_bases: u64 = results.iter().map(|(_, r)| r.basic_stats.total_bases).sum();
        let m_reads_s = if elapsed > 0.0 {
            (total_reads as f64) / 1e6 / elapsed
        } else {
            0.0
        };
        eprintln!(
            "[fastqc-rs] analyzed {} reads ({:.2} Mbp) across {} report(s) in {:.3}s ({:.2} M reads/s)",
            total_reads,
            (total_bases as f64) / 1e6,
            results.len(),
            elapsed,
            m_reads_s
        );
    }
}
