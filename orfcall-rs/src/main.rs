//! CLI entry point for `orfcall-rs`.

use std::env;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

use orfcall_rs::dp::{call_all_auto, call_all_auto_fast, call_all_fixed, CallConfig};
use orfcall_rs::fasta::read_fasta;
use orfcall_rs::genetic_code::{CodeMode, GeneticCode};
use orfcall_rs::output::{write_faa, write_fna, write_gff3, VERSION};
use orfcall_rs::prodigal_meta::{call_all_prodigal_meta, call_all_prodigal_meta_table};
use orfcall_rs::zlib::open_maybe_gz;

struct Cli {
    input: String,
    out_faa: Option<String>,
    out_fna: Option<String>,
    out_gff: Option<String>,
    code_mode: CodeMode,
    fast_mode: bool,
    cfg: CallConfig,
    quiet: bool,
}

fn print_help() {
    eprintln!(
        "orfcall-rs v{} - Pure-Rust metagenomic prokaryotic gene caller\n\n\
         USAGE:\n\
           orfcall-rs -i <contigs.fa[.gz]> [-a <proteins.faa>] [-d <genes.fna>] [-o <genes.gff3>] [OPTIONS]\n\n\
         OPTIONS:\n\
           -i, --input <FILE>          Input FASTA or FASTA.gz ('-' for stdin)\n\
           -a, --proteins <FILE>       Write translated proteins FASTA (.faa)\n\
           -d, --nucleotides <FILE>    Write gene nucleotide sequences FASTA (.fna)\n\
           -o, --gff <FILE>            Write gene coordinates in GFF3 format (.gff3)\n\
           -g, --code <CODE>           Genetic code: 11, 4, 15, 25, 111, or auto (default: 11)\n\
                                       Default -g 11, -g 4, and --auto-code (codes 11/4) use the\n\
                                       Prodigal-meta-exact caller; codes 15/25/111 and --fast use\n\
                                       the custom DP/EM caller (beta)\n\
               --auto-code             Alias for -g auto (detect 11/4/15/111 automatically)\n\
               --fast                  Use the custom DP/EM caller (beta) instead of the\n\
                                       Prodigal-meta-exact 50-model caller\n\
               --min-gene-bp <N>       Minimum complete gene length in bp (default: 90)\n\
               --min-edge-bp <N>       Minimum partial edge gene length in bp (default: 60)\n\
           -t, --threads <N>           Number of worker threads (default: 2)\n\
           -c, --closed-ends           Disallow partial genes at contig edges\n\
           -m, --mask-n                Mask runs of >= 50 N's (do not build genes across them)\n\
               --no-em                 Disable unsupervised assembly EM dicodon refinement (--fast)\n\
           -p <MODE>                   Procedure (meta, default)\n\
           -f <FMT>                    Output format (gff, default)\n\
           -q, --quiet                 Suppress progress logging to stderr\n\
           -V, --version               Print version and exit\n\
           -h, --help                  Print this help message and exit",
        VERSION
    );
}

fn parse_args() -> Result<Cli, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_help();
        process::exit(0);
    }

    let mut input: Option<String> = None;
    let mut out_faa: Option<String> = None;
    let mut out_fna: Option<String> = None;
    let mut out_gff: Option<String> = None;
    let mut code_mode = CodeMode::Fixed(GeneticCode::Code11);
    let mut fast_mode = false;
    let mut cfg = CallConfig::default();
    let mut quiet = false;

    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        let next_val = |idx: &mut usize, flag: &str| -> Result<String, String> {
            *idx += 1;
            if *idx >= args.len() {
                Err(format!("missing value for {}", flag))
            } else {
                Ok(args[*idx].clone())
            }
        };

        match arg {
            "-h" | "--help" => {
                print_help();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("orfcall-rs {}", VERSION);
                process::exit(0);
            }
            "-i" | "--input" => {
                input = Some(next_val(&mut i, arg)?);
            }
            "-a" | "--proteins" => {
                out_faa = Some(next_val(&mut i, arg)?);
            }
            "-d" | "--nucleotides" => {
                out_fna = Some(next_val(&mut i, arg)?);
            }
            "-o" | "--gff" => {
                out_gff = Some(next_val(&mut i, arg)?);
            }
            "-g" | "--code" => {
                let v = next_val(&mut i, arg)?;
                code_mode = GeneticCode::from_str(&v)?;
            }
            "--auto-code" => {
                code_mode = CodeMode::Auto;
            }
            "--fast" => {
                fast_mode = true;
            }
            "--min-gene-bp" => {
                let v = next_val(&mut i, arg)?;
                cfg.min_gene_bp = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --min-gene-bp '{}'", v))?;
            }
            "--min-edge-bp" => {
                let v = next_val(&mut i, arg)?;
                cfg.min_edge_gene_bp = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --min-edge-bp '{}'", v))?;
            }
            "-t" | "--threads" => {
                let v = next_val(&mut i, arg)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
            }
            "-c" | "--closed-ends" => {
                cfg.closed_ends = true;
            }
            "-m" | "--mask-n" => {
                cfg.mask_n = true;
            }
            "--no-em" => {
                cfg.use_em = false;
            }
            "-q" | "--quiet" => {
                quiet = true;
            }
            "-p" => {
                let v = next_val(&mut i, arg)?;
                if !matches!(v.as_str(), "meta" | "anon") {
                    return Err(format!(
                        "unsupported procedure '-p {}' (only 'meta'/'anon' is supported)",
                        v
                    ));
                }
            }
            "-f" => {
                let v = next_val(&mut i, arg)?;
                if !matches!(v.as_str(), "gff" | "gff3") {
                    return Err(format!(
                        "unsupported output format '-f {}' (only 'gff'/'gff3' is supported)",
                        v
                    ));
                }
            }
            other => {
                return Err(format!("unrecognized argument '{}'", other));
            }
        }
        i += 1;
    }

    let input = input.unwrap_or_else(|| "-".to_string());
    if out_faa.is_none() && out_fna.is_none() && out_gff.is_none() {
        out_gff = Some("-".to_string());
    }

    Ok(Cli {
        input,
        out_faa,
        out_fna,
        out_gff,
        code_mode,
        fast_mode,
        cfg,
        quiet,
    })
}

#[derive(Debug, Clone)]
struct PathIdentity {
    #[cfg(unix)]
    dev_ino: Option<(u64, u64)>,
    resolved: Option<PathBuf>,
}

impl PathIdentity {
    fn from_path(path_str: &str) -> Self {
        let p = Path::new(path_str);
        #[cfg(unix)]
        let dev_ino = {
            use std::os::unix::fs::MetadataExt;
            fs::metadata(p).ok().map(|m| (m.dev(), m.ino()))
        };
        let resolved = resolve_path_identity(p);
        Self {
            #[cfg(unix)]
            dev_ino,
            resolved,
        }
    }

    fn aliases(&self, other: &Self) -> bool {
        #[cfg(unix)]
        if let (Some(a), Some(b)) = (self.dev_ino, other.dev_ino) {
            if a == b {
                return true;
            }
        }
        if let (Some(ref a), Some(ref b)) = (&self.resolved, &other.resolved) {
            if a == b {
                return true;
            }
        }
        false
    }
}

/// Resolves symlinks (including dangling symlinks) and parent directory aliases so
/// direct, relative, and symlinked paths normalize to the same canonical target path.
fn resolve_path_identity(path: &Path) -> Option<PathBuf> {
    if let Ok(c) = fs::canonicalize(path) {
        return Some(c);
    }
    let mut cur = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir().ok()?.join(path)
    };
    for _ in 0..40 {
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                let target = fs::read_link(&cur).ok()?;
                cur = if target.is_absolute() {
                    target
                } else {
                    cur.parent().unwrap_or_else(|| Path::new("/")).join(target)
                };
                if let Ok(c) = fs::canonicalize(&cur) {
                    return Some(c);
                }
            }
            _ => break,
        }
    }
    // Canonicalize the deepest existing ancestor and re-append the non-existent tail.
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    let mut probe = cur.as_path();
    loop {
        if let Ok(c) = fs::canonicalize(probe) {
            let mut out = c;
            for comp in tail.into_iter().rev() {
                out.push(comp);
            }
            return Some(out);
        }
        let name = probe.file_name()?;
        tail.push(name.to_os_string());
        probe = probe.parent()?;
    }
}

/// Rejects input/output and output/output path aliases before opening any output file.
fn validate_path_collisions(cli: &Cli) -> io::Result<()> {
    let input_id = if cli.input != "-" {
        Some((cli.input.as_str(), PathIdentity::from_path(&cli.input)))
    } else {
        None
    };

    let outputs: Vec<(&str, &str)> = [
        cli.out_faa.as_deref().map(|p| ("-a/--proteins", p)),
        cli.out_fna.as_deref().map(|p| ("-d/--nucleotides", p)),
        cli.out_gff.as_deref().map(|p| ("-o/--gff", p)),
    ]
    .into_iter()
    .flatten()
    .collect();

    let mut seen_stdout: Option<&str> = None;
    let mut seen_outputs: Vec<(&str, &str, PathIdentity)> = Vec::with_capacity(outputs.len());

    for (flag, path) in outputs {
        if path == "-" {
            if let Some(prev_flag) = seen_stdout {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("output collision: {} and {} both target stdout ('-')", prev_flag, flag),
                ));
            }
            seen_stdout = Some(flag);
            continue;
        }
        let id = PathIdentity::from_path(path);
        if let Some((in_path, ref in_id)) = input_id {
            if id.aliases(in_id) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output collision: {} ('{}') aliases input file '{}'",
                        flag, path, in_path
                    ),
                ));
            }
        }
        for (prev_flag, prev_path, prev_id) in &seen_outputs {
            if id.aliases(prev_id) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output collision: {} ('{}') aliases {} ('{}')",
                        flag, path, prev_flag, prev_path
                    ),
                ));
            }
        }
        seen_outputs.push((flag, path, id));
    }

    Ok(())
}

fn open_writer(path: &str) -> io::Result<Box<dyn Write>> {
    if path == "-" {
        Ok(Box::new(BufWriter::with_capacity(256 * 1024, io::stdout())))
    } else {
        let f = File::create(path)?;
        Ok(Box::new(BufWriter::with_capacity(256 * 1024, f)))
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let cli = parse_args().map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    validate_path_collisions(&cli)?;
    let t0 = Instant::now();

    let reader = open_maybe_gz(&cli.input)?;
    let contigs = read_fasta(reader)?;
    let total_bp: usize = contigs.iter().map(|c| c.len()).sum();

    let results = match (cli.code_mode, cli.fast_mode) {
        (CodeMode::Fixed(GeneticCode::Code11), false) => {
            call_all_prodigal_meta(&contigs, &cli.cfg)
        }
        (CodeMode::Fixed(GeneticCode::Code4), false) => {
            call_all_prodigal_meta_table(&contigs, 4, &cli.cfg)
        }
        (CodeMode::Fixed(code), _) => call_all_fixed(&contigs, code, &cli.cfg),
        (CodeMode::Auto, false) => call_all_auto(&contigs, &cli.cfg),
        (CodeMode::Auto, true) => call_all_auto_fast(&contigs, &cli.cfg),
    };

    if let Some(ref faa_path) = cli.out_faa {
        let mut w = open_writer(faa_path)?;
        write_faa(&mut w, &contigs, &results)?;
        w.flush()?;
    }
    if let Some(ref fna_path) = cli.out_fna {
        let mut w = open_writer(fna_path)?;
        write_fna(&mut w, &contigs, &results)?;
        w.flush()?;
    }
    if let Some(ref gff_path) = cli.out_gff {
        let mut w = open_writer(gff_path)?;
        write_gff3(&mut w, &contigs, &results)?;
        w.flush()?;
    }

    if !cli.quiet {
        let total_genes: usize = results.iter().map(|r| r.genes.len()).sum();
        let coding_bp: usize = results
            .iter()
            .flat_map(|r| r.genes.iter())
            .map(|g| g.end - g.start)
            .sum();
        let density = if total_bp > 0 {
            100.0 * coding_bp as f64 / total_bp as f64
        } else {
            0.0
        };
        let elapsed = t0.elapsed().as_secs_f64();
        eprintln!(
            "[orfcall-rs] contigs={} bp={} genes={} coding_density={:.1}% threads={} elapsed={:.3}s",
            contigs.len(),
            total_bp,
            total_genes,
            density,
            cli.cfg.threads,
            elapsed
        );
    }

    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("[orfcall-rs] error: {}", err);
        process::exit(1);
    }
}
