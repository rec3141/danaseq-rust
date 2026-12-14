use std::env;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::process;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

use covdepth_rs::bam::process_bam;
use covdepth_rs::depth::{
    write_breadth_tsv, write_jgi_depths, ContigMeta, DepthConfig, MinIdPolicy, SampleDepthResult,
};
use covdepth_rs::kmer::extract_fasta_features;
use covdepth_rs::sam_paf::{process_paf, process_sam};
use covdepth_rs::zlib::open_bam_stream;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AlignFormat {
    Bam,
    Sam,
    Paf,
}

fn detect_format(path: &Path) -> io::Result<AlignFormat> {
    let lower = path.to_string_lossy().to_ascii_lowercase();
    if lower.ends_with(".bam") {
        return Ok(AlignFormat::Bam);
    }
    if lower.ends_with(".paf") || lower.ends_with(".paf.gz") {
        return Ok(AlignFormat::Paf);
    }
    if lower.ends_with(".sam") || lower.ends_with(".sam.gz") {
        return Ok(AlignFormat::Sam);
    }

    let mut stream = open_bam_stream(path, 1)?;
    let mut magic = [0u8; 4];
    let n = stream.read(&mut magic)?;
    if n == 4 && &magic == b"BAM\x01" {
        return Ok(AlignFormat::Bam);
    }
    if n > 0 && magic[0] == b'@' {
        return Ok(AlignFormat::Sam);
    }
    Ok(AlignFormat::Paf)
}

struct CliArgs {
    inputs: Vec<PathBuf>,
    output: Option<PathBuf>,
    breadth_out: Option<PathBuf>,
    fasta: Option<PathBuf>,
    tnf_out: Option<PathBuf>,
    k5_out: Option<PathBuf>,
    cfg: DepthConfig,
    threads: usize,
}

fn print_help() {
    eprintln!(
        "covdepth-rs 0.1.0 - Zero-dependency multi-threaded BAM/SAM/PAF depth + FASTA TNF/k-mer extractor

USAGE:
    covdepth-rs [OPTIONS] [ALIGNMENTS...]

ARGS:
    [ALIGNMENTS...]              One or more BAM, SAM(.gz), or PAF(.gz) files

OPTIONS:
    -b, --bam <PATH>             Add an alignment input file (repeatable)
    -o, --output, --outputDepth <PATH>
                                 Output JGI MetaBAT2-compatible depths.txt (default: stdout)
    --min-id <FLOAT|auto>        Minimum alignment identity in [0,1] (or 0..100%), or 'auto' [default: 97]
                                 ('auto' inspects first 2000 aligned reads: selects 0.80 if median_len>=1000
                                 or median_id<0.95, else 0.97)
    --end-trim, --maxEdgeBases <N>
                                 Fixed bases excluded from each contig end for mean/var [default: 75]
                                 (classic MetaBAT2 jgi 2.12-2.15 behavior; falls back to full length
                                 when contig_len <= 2 * end_trim + 1)
    --includeEdgeBases           Alias for --end-trim 0
    --min-mapq, --minMapQual <N> Minimum MAPQ threshold [default: 0]
    --min-contig-len <N>         Minimum contig length to emit [default: 0]
    --exclude-supplementary      Exclude supplementary (0x800) alignments
    --breadth-out <PATH>         Write per-contig breadth TSV (>=1x, >=5x, >=10x)
    --fasta <PATH>               Assembly FASTA (.fa/.fasta/.fa.gz) for TNF/k5 & PAF ordering
    --tnf-out <PATH>             Write length, GC, and 136 canonical 4-mer frequencies (.tsv or .bin)
    --k5-out <PATH>              Write length, GC, and 512 canonical 5-mer frequencies (.tsv or .bin)
    -t, --threads <N>            Worker threads [default: 4]
    -h, --help                   Print help
    -V, --version                Print version

COMPATIBILITY NOTES:
    Targets classic MetaBAT2 jgi_summarize_bam_contig_depths (2.12-2.15) conventions:
    fixed 75 bp contig edge trim, input-filename column headers (<file>, <file>-var),
    97% default minimum alignment identity, and trimmed 6-decimal numeric formatting."
    );
}

fn parse_min_id(s: &str) -> Result<MinIdPolicy, String> {
    if s.eq_ignore_ascii_case("auto") {
        return Ok(MinIdPolicy::Auto);
    }
    let mut v: f64 = s
        .parse()
        .map_err(|_| format!("invalid --min-id value '{}'", s))?;
    if v > 1.0 && v <= 100.0 {
        v /= 100.0;
    }
    if !(0.0..=1.0).contains(&v) {
        return Err(format!("--min-id must be in [0, 1] or [0, 100], got '{}'", s));
    }
    Ok(MinIdPolicy::Fixed(v))
}

fn parse_args() -> Result<CliArgs, String> {
    let mut args = env::args().skip(1);
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut output: Option<PathBuf> = None;
    let mut breadth_out: Option<PathBuf> = None;
    let mut fasta: Option<PathBuf> = None;
    let mut tnf_out: Option<PathBuf> = None;
    let mut k5_out: Option<PathBuf> = None;
    let mut cfg = DepthConfig::default();
    let mut threads: usize = 4;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print_help();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("covdepth-rs 0.1.0");
                process::exit(0);
            }
            "-b" | "--bam" => {
                let v = args.next().ok_or("missing value for --bam")?;
                inputs.push(PathBuf::from(v));
            }
            "-o" | "--output" | "--outputDepth" => {
                let v = args.next().ok_or("missing value for --output")?;
                output = Some(PathBuf::from(v));
            }
            "--min-id" | "--percentIdentity" => {
                let v = args.next().ok_or("missing value for --min-id")?;
                cfg.min_id = parse_min_id(&v)?;
            }
            "--end-trim" | "--maxEdgeBases" => {
                let v = args.next().ok_or("missing value for --end-trim")?;
                cfg.end_trim = v
                    .parse()
                    .map_err(|_| format!("invalid --end-trim '{}'", v))?;
            }
            "--includeEdgeBases" => {
                cfg.end_trim = 0;
            }
            "--min-mapq" | "--minMapQual" => {
                let v = args.next().ok_or("missing value for --min-mapq")?;
                cfg.min_mapq = v
                    .parse()
                    .map_err(|_| format!("invalid --min-mapq '{}'", v))?;
            }
            "--min-contig-len" | "--minContigLength" => {
                let v = args.next().ok_or("missing value for --min-contig-len")?;
                cfg.min_contig_len = v
                    .parse()
                    .map_err(|_| format!("invalid --min-contig-len '{}'", v))?;
            }
            "--exclude-supplementary" => {
                cfg.exclude_supplementary = true;
            }
            "--breadth-out" => {
                let v = args.next().ok_or("missing value for --breadth-out")?;
                breadth_out = Some(PathBuf::from(v));
            }
            "--fasta" => {
                let v = args.next().ok_or("missing value for --fasta")?;
                fasta = Some(PathBuf::from(v));
            }
            "--tnf-out" => {
                let v = args.next().ok_or("missing value for --tnf-out")?;
                tnf_out = Some(PathBuf::from(v));
            }
            "--k5-out" => {
                let v = args.next().ok_or("missing value for --k5-out")?;
                k5_out = Some(PathBuf::from(v));
            }
            "-t" | "--threads" => {
                let v = args.next().ok_or("missing value for --threads")?;
                threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
            }
            other if other.starts_with('-') => {
                return Err(format!("unknown option '{}'", other));
            }
            pos => {
                inputs.push(PathBuf::from(pos));
            }
        }
    }

    if inputs.is_empty() && fasta.is_none() {
        return Err("provide at least one alignment file or --fasta".to_string());
    }
    if (tnf_out.is_some() || k5_out.is_some()) && fasta.is_none() {
        return Err("--tnf-out and --k5-out require --fasta <asm.fa>".to_string());
    }

    Ok(CliArgs {
        inputs,
        output,
        breadth_out,
        fasta,
        tnf_out,
        k5_out,
        cfg,
        threads,
    })
}

fn process_one_alignment(
    path: &Path,
    cfg: DepthConfig,
    bgzf_threads: usize,
    ref_contigs: Option<&[ContigMeta]>,
) -> io::Result<SampleDepthResult> {
    match detect_format(path)? {
        AlignFormat::Bam => process_bam(path, cfg, bgzf_threads),
        AlignFormat::Sam => process_sam(path, cfg),
        AlignFormat::Paf => process_paf(path, cfg, ref_contigs),
    }
}

fn run(cli: CliArgs) -> io::Result<()> {
    let ref_contigs: Option<Vec<ContigMeta>> = if let Some(fa) = cli.fasta.as_deref() {
        let metas = extract_fasta_features(
            fa,
            cli.tnf_out.as_deref(),
            cli.k5_out.as_deref(),
            cli.cfg.min_contig_len,
            cli.threads,
        )?;
        Some(metas)
    } else {
        None
    };

    if cli.inputs.is_empty() {
        return Ok(());
    }

    let n_files = cli.inputs.len();
    let file_workers = cli.threads.min(n_files).max(1);
    let bgzf_threads_per_file = (cli.threads / file_workers).max(1);

    let results: Vec<SampleDepthResult> = if file_workers == 1 {
        let mut out = Vec::with_capacity(n_files);
        for p in &cli.inputs {
            out.push(process_one_alignment(
                p,
                cli.cfg,
                bgzf_threads_per_file,
                ref_contigs.as_deref(),
            )?);
        }
        out
    } else {
        let next_idx = AtomicUsize::new(0);
        let slots: Vec<Mutex<Option<io::Result<SampleDepthResult>>>> =
            (0..n_files).map(|_| Mutex::new(None)).collect();

        let inputs_ref = &cli.inputs;
        let ref_contigs_slice = ref_contigs.as_deref();
        let slots_ref = &slots;
        let next_ref = &next_idx;
        let cfg = cli.cfg;

        thread::scope(|scope| {
            for _ in 0..file_workers {
                scope.spawn(move || loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= inputs_ref.len() {
                        break;
                    }
                    let res = process_one_alignment(
                        &inputs_ref[idx],
                        cfg,
                        bgzf_threads_per_file,
                        ref_contigs_slice,
                    );
                    *slots_ref[idx].lock().unwrap() = Some(res);
                });
            }
        });

        let mut out = Vec::with_capacity(n_files);
        for slot in slots {
            let res = slot.into_inner().unwrap().unwrap()?;
            out.push(res);
        }
        out
    };

    write_jgi_depths(&results, cli.cfg.min_contig_len, cli.output.as_deref())?;
    if let Some(breadth_path) = cli.breadth_out.as_deref() {
        write_breadth_tsv(&results, cli.cfg.min_contig_len, breadth_path)?;
    }

    Ok(())
}

fn main() {
    let cli = match parse_args() {
        Ok(c) => c,
        Err(msg) => {
            eprintln!("error: {}\n", msg);
            print_help();
            process::exit(2);
        }
    };
    if let Err(e) = run(cli) {
        eprintln!("error: {}", e);
        process::exit(1);
    }
}
