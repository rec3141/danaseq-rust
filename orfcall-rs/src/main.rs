//! CLI entry point for `orfcall-rs`.

use std::env;
use std::fs::File;
use std::io::{self, BufWriter, Write};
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
            // Accept Prodigal-style `-p meta` / `-f gff` flags gracefully for drop-in use.
            "-p" | "-f" => {
                let _ = next_val(&mut i, arg)?;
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
