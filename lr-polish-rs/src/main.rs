use std::env;
use std::fs;
use std::path::{Component, Path, PathBuf};
use std::process;

use lr_polish_rs::fasta::{read_fasta, write_fasta};
use lr_polish_rs::polish::{polish_assembly, AlignInput, PolishConfig, PolishMode};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_usage() {
    eprintln!(
        "lr-polish-rs {} — Zero-dependency pure-Rust long-read consensus polisher\n\
         \n\
         USAGE:\n\
           lr-polish-rs --draft <assembly.fa[.gz]> (--bam <mapped.bam> | --sam <mapped.sam>) -o <polished.fa> [OPTIONS]\n\
         \n\
         REQUIRED:\n\
           --draft <FILE>          Draft assembly FASTA (plain or .gz)\n\
           --bam <FILE>            Mapped alignments in BGZF BAM format\n\
           --sam <FILE>            Mapped alignments in plain-text SAM format\n\
           -o, --output <FILE>     Output polished FASTA file\n\
         \n\
         OPTIONS:\n\
           --min-cov <INT>         Minimum coverage to polish a position [default: 3]\n\
           --min-mapq <INT>        Minimum alignment MAPQ [default: 10]\n\
           --window <INT>          Window size in bp [default: 500]\n\
           --overlap <INT>         POA flank overlap in bp [default: 50]\n\
           --max-depth <INT>       Maximum read slices per POA window [default: 40]\n\
           --poa-threshold <FLOAT> Indel discordance threshold to trigger POA in auto mode [default: 0.05]\n\
           --mode <MODE>           Consensus mode: auto | pileup | poa [default: auto]\n\
           --threads <INT>         Worker threads [default: 2]\n\
           --stats <FILE>          Write polishing statistics JSON to FILE\n\
           -h, --help              Show this help message\n\
           -V, --version           Show version",
        VERSION
    );
}

struct CliArgs {
    draft: PathBuf,
    bam: Option<PathBuf>,
    sam: Option<PathBuf>,
    output: PathBuf,
    stats: Option<PathBuf>,
    cfg: PolishConfig,
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn resolve_output_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir()
            .map(|cwd| cwd.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let target = if let Ok(meta) = fs::symlink_metadata(&abs) {
        if meta.file_type().is_symlink() {
            if let Ok(link_target) = fs::read_link(&abs) {
                if link_target.is_absolute() {
                    link_target
                } else {
                    abs.parent()
                        .map(|p| p.join(&link_target))
                        .unwrap_or(link_target)
                }
            } else {
                abs
            }
        } else {
            abs
        }
    } else {
        abs
    };
    if let Ok(canon) = fs::canonicalize(&target) {
        return canon;
    }
    if let (Some(parent), Some(name)) = (target.parent(), target.file_name()) {
        if let Ok(canon_parent) = fs::canonicalize(parent) {
            return canon_parent.join(name);
        }
    }
    let normalized = normalize_lexical(&target);
    let mut suffix = Vec::new();
    let mut cur = normalized.as_path();
    loop {
        if let Ok(canon) = fs::canonicalize(cur) {
            let mut resolved = canon;
            for part in suffix.into_iter().rev() {
                resolved.push(part);
            }
            return resolved;
        }
        match (cur.parent(), cur.file_name()) {
            (Some(parent), Some(name)) => {
                suffix.push(name.to_os_string());
                cur = parent;
            }
            _ => return normalized,
        }
    }
}

fn paths_overlap(a: &Path, b: &Path) -> bool {
    if a == b {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(ma), Ok(mb)) = (fs::metadata(a), fs::metadata(b)) {
            if ma.dev() == mb.dev() && ma.ino() == mb.ino() {
                return true;
            }
        }
    }
    resolve_output_path(a) == resolve_output_path(b)
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_usage();
        process::exit(1);
    }

    let mut draft: Option<PathBuf> = None;
    let mut bam: Option<PathBuf> = None;
    let mut sam: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut stats: Option<PathBuf> = None;
    let mut cfg = PolishConfig::default();

    let mut i = 0usize;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("lr-polish-rs {}", VERSION);
                process::exit(0);
            }
            "--draft" => {
                i += 1;
                draft = Some(PathBuf::from(
                    args.get(i).ok_or("--draft requires a file path")?,
                ));
            }
            "--bam" => {
                i += 1;
                bam = Some(PathBuf::from(
                    args.get(i).ok_or("--bam requires a file path")?,
                ));
            }
            "--sam" => {
                i += 1;
                sam = Some(PathBuf::from(
                    args.get(i).ok_or("--sam requires a file path")?,
                ));
            }
            "-o" | "--output" => {
                i += 1;
                output = Some(PathBuf::from(
                    args.get(i).ok_or("-o/--output requires a file path")?,
                ));
            }
            "--stats" => {
                i += 1;
                stats = Some(PathBuf::from(
                    args.get(i).ok_or("--stats requires a file path")?,
                ));
            }
            "--min-cov" => {
                i += 1;
                let v = args.get(i).ok_or("--min-cov requires an integer")?;
                cfg.min_cov = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --min-cov '{}'", v))?;
            }
            "--min-mapq" => {
                i += 1;
                let v = args.get(i).ok_or("--min-mapq requires an integer")?;
                cfg.min_mapq = v
                    .parse::<u8>()
                    .map_err(|_| format!("invalid --min-mapq '{}'", v))?;
            }
            "--window" => {
                i += 1;
                let v = args.get(i).ok_or("--window requires an integer")?;
                cfg.window = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --window '{}'", v))?;
                if cfg.window == 0 || cfg.window > u32::MAX as usize {
                    return Err(format!(
                        "--window must be in 1..={}",
                        u32::MAX
                    ));
                }
            }
            "--overlap" => {
                i += 1;
                let v = args.get(i).ok_or("--overlap requires an integer")?;
                cfg.overlap = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --overlap '{}'", v))?;
            }
            "--max-depth" => {
                i += 1;
                let v = args.get(i).ok_or("--max-depth requires an integer")?;
                cfg.max_depth = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --max-depth '{}'", v))?;
            }
            "--poa-threshold" => {
                i += 1;
                let v = args.get(i).ok_or("--poa-threshold requires a float")?;
                cfg.poa_threshold = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --poa-threshold '{}'", v))?;
            }
            "--mode" => {
                i += 1;
                let v = args.get(i).ok_or("--mode requires auto|pileup|poa")?;
                cfg.mode = match v.as_str() {
                    "auto" => PolishMode::Auto,
                    "pileup" => PolishMode::Pileup,
                    "poa" => PolishMode::Poa,
                    _ => return Err(format!("invalid --mode '{}' (expected auto, pileup, or poa)", v)),
                };
            }
            "--threads" | "-t" => {
                i += 1;
                let v = args.get(i).ok_or("--threads requires an integer")?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
            }
            other => return Err(format!("unknown argument '{}'", other)),
        }
        i += 1;
    }

    let draft = draft.ok_or("missing required argument --draft")?;
    let output = output.ok_or("missing required argument -o/--output")?;
    if bam.is_some() && sam.is_some() {
        return Err("specify either --bam or --sam, not both".to_string());
    }
    if bam.is_none() && sam.is_none() {
        return Err("missing required alignment input (--bam or --sam)".to_string());
    }
    if let Some(ref stats_path) = stats {
        if paths_overlap(&output, stats_path) {
            return Err(format!(
                "-o/--output '{}' and --stats '{}' refer to the same file",
                output.display(),
                stats_path.display()
            ));
        }
    }

    Ok(CliArgs {
        draft,
        bam,
        sam,
        output,
        stats,
        cfg,
    })
}

fn main() {
    let cli = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("[lr-polish-rs] error: {}", e);
            process::exit(2);
        }
    };

    let drafts = match read_fasta(&cli.draft) {
        Ok(d) => d,
        Err(e) => {
            eprintln!(
                "[lr-polish-rs] error reading draft {}: {}",
                cli.draft.display(),
                e
            );
            process::exit(1);
        }
    };

    let input = if let Some(ref b) = cli.bam {
        AlignInput::Bam(b.as_path())
    } else {
        AlignInput::Sam(cli.sam.as_ref().unwrap().as_path())
    };

    let (polished, stats) = match polish_assembly(&drafts, input, &cli.cfg) {
        Ok(res) => res,
        Err(e) => {
            eprintln!("[lr-polish-rs] polishing failed: {}", e);
            process::exit(1);
        }
    };

    if let Err(e) = write_fasta(&cli.output, &polished, 80) {
        eprintln!(
            "[lr-polish-rs] error writing output {}: {}",
            cli.output.display(),
            e
        );
        process::exit(1);
    }

    if let Some(ref stats_path) = cli.stats {
        if let Err(e) = fs::write(stats_path, stats.to_json()) {
            eprintln!(
                "[lr-polish-rs] error writing stats {}: {}",
                stats_path.display(),
                e
            );
            process::exit(1);
        }
    }

    let total_edits =
        stats.total_snps_fixed + stats.total_dels_fixed + stats.total_ins_events_fixed;
    eprintln!(
        "[lr-polish-rs] mode={} contigs={}/{} reads={} (filtered={}) draft_bp={} polished_bp={} edits={} (snp={} del={} ins={} hp={}) poa_win={}/{} time={:.3}s ({:.2} Mbp/s)",
        stats.mode,
        stats.contigs_with_reads,
        stats.contigs_total,
        stats.reads_accepted,
        stats.reads_filtered,
        stats.total_draft_bases,
        stats.total_polished_bases,
        total_edits,
        stats.total_snps_fixed,
        stats.total_dels_fixed,
        stats.total_ins_events_fixed,
        stats.total_homopolymer_edits,
        stats.poa_windows_triggered,
        stats.total_windows,
        stats.elapsed_secs,
        stats.throughput_mbp_per_s
    );
}
