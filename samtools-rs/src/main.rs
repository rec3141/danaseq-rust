use std::env;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process;

use samtools_rs::bai::{build_bai, find_bai_for_bam, BaiIndex};
use samtools_rs::bam::BamHeader;
use samtools_rs::bgzf::BgzfReader;
use samtools_rs::cmd_coverage::{parse_coverage_args, run_coverage};
use samtools_rs::cmd_faidx::run_faidx_cli;
use samtools_rs::cmd_fastq::{parse_fastq_args, run_fastq};
use samtools_rs::cmd_flagstat::run_flagstat_cli;
use samtools_rs::cmd_quickcheck::run_quickcheck_cli;
use samtools_rs::cmd_sort::{parse_sort_args, run_sort};
use samtools_rs::cmd_view::{parse_view_args, run_view};

fn print_usage() {
    eprintln!(
        "samtools-rs 0.2.0 (zero-dependency Rust samtools core replacement with system libdeflate)\n\
         Usage: samtools-rs <command> [options]\n\n\
         Commands:\n\
         \x20 view        SAM<->BAM conversion, filtering, counting, indexed region extraction\n\
         \x20 sort        Multi-threaded coordinate / queryname (-n/-N) sort with external merge\n\
         \x20 index       Build BAI v1 (.bam.bai) index for coordinate-sorted BAM\n\
         \x20 idxstats    Print mapped/unmapped counts per reference from BAM + BAI\n\
         \x20 flagstat    Exact samtools flagstat alignment QC summary\n\
         \x20 coverage    Exact 9-column per-contig coverage table (O(max_len) difference arrays)\n\
         \x20 quickcheck  Fast BGZF EOF block and BAM/SAM header integrity check\n\
         \x20 faidx       Build FASTA .fai index and extract regions in O(1) seek time\n\
         \x20 fastq       Convert BAM/SAM to paired, singleton, or interleaved FASTQ"
    );
}

fn run_index_cli(args: &[String]) -> io::Result<()> {
    let mut threads: usize = 1;
    let mut output_opt: Option<String> = None;
    let mut positional: Vec<String> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-b" => {} // BAI v1 is default
            "-o" => {
                i += 1;
                output_opt = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-o requires arg"))?
                        .clone(),
                );
            }
            "-@" | "--threads" => {
                i += 1;
                threads = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-@ requires arg"))?
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            s if s.starts_with("-@") => {
                threads = s[2..]
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unrecognized index option '{}'", s),
                ));
            }
            s => positional.push(s.to_string()),
        }
        i += 1;
    }

    if positional.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "index requires <in.bam> [out.bai]",
        ));
    }

    let bam_path = Path::new(&positional[0]);
    let bai_path = if let Some(o) = output_opt {
        PathBuf::from(o)
    } else if positional.len() >= 2 {
        PathBuf::from(&positional[1])
    } else {
        let mut s = bam_path.as_os_str().to_os_string();
        s.push(".bai");
        PathBuf::from(s)
    };

    build_bai(bam_path, &bai_path, threads)
}

fn run_idxstats_cli(args: &[String]) -> io::Result<()> {
    let bam_str = args
        .iter()
        .find(|a| !a.starts_with('-'))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "idxstats requires <in.bam>"))?;
    let bam_path = Path::new(bam_str);
    let bai_path = find_bai_for_bam(bam_path).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::NotFound,
            format!("BAI index not found for '{}'", bam_str),
        )
    })?;

    let f = File::open(bam_path)?;
    let mut bgzf = BgzfReader::new(f, 1)?;
    let header = BamHeader::read_from(&mut bgzf)?;
    let bai = BaiIndex::read_from_path(&bai_path)?;

    let mut w = BufWriter::new(io::stdout().lock());
    for (i, (name, len)) in header.targets.iter().enumerate() {
        let (mapped, unmapped) = bai
            .refs
            .get(i)
            .map(|r| (r.n_mapped, r.n_unmapped))
            .unwrap_or((0, 0));
        writeln!(w, "{}\t{}\t{}\t{}", name, len, mapped, unmapped)?;
    }
    writeln!(w, "*\t0\t0\t{}", bai.n_no_coor.unwrap_or(0))?;
    w.flush()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }

    let cmd = args[1].as_str();
    let rest = &args[2..];

    let res: io::Result<i32> = match cmd {
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(0)
        }
        "-V" | "--version" | "version" => {
            println!("samtools-rs 0.2.0");
            Ok(0)
        }
        "view" => parse_view_args(rest).and_then(|c| run_view(&c)).map(|_| 0),
        "sort" => parse_sort_args(rest).and_then(|c| run_sort(&c)).map(|_| 0),
        "index" => run_index_cli(rest).map(|_| 0),
        "idxstats" => run_idxstats_cli(rest).map(|_| 0),
        "flagstat" => run_flagstat_cli(rest).map(|_| 0),
        "coverage" => parse_coverage_args(rest)
            .and_then(|c| run_coverage(&c))
            .map(|_| 0),
        "quickcheck" => run_quickcheck_cli(rest),
        "faidx" => run_faidx_cli(rest).map(|_| 0),
        "fastq" => parse_fastq_args(rest)
            .and_then(|c| run_fastq(&c))
            .map(|_| 0),
        other => {
            eprintln!("[samtools-rs] unknown command '{}'", other);
            print_usage();
            process::exit(1);
        }
    };

    match res {
        Ok(code) => process::exit(code),
        Err(e) => {
            if e.kind() == io::ErrorKind::BrokenPipe {
                process::exit(0);
            }
            eprintln!("[samtools-rs] error: {}", e);
            process::exit(1);
        }
    }
}
