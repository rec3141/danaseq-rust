//! CLI entry point for `bakta-annot-rs`.

use std::env;
use std::io;
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use bakta_annot_rs::annotate::{parse_hmm_tblout, ProteinDb};
use bakta_annot_rs::fasta::read_fasta;
use bakta_annot_rs::genetic_code::{CodeMode, GeneticCode};
use bakta_annot_rs::output::VERSION;
use bakta_annot_rs::pipeline::{annotate_contigs, write_output_suite, AnnotateConfig};
use bakta_annot_rs::zlib::open_maybe_gz;

struct Cli {
    input: String,
    outdir: PathBuf,
    proteins_path: Option<String>,
    hmm_tblout_path: Option<String>,
    hmm_evalue: f64,
    cfg: AnnotateConfig,
    quiet: bool,
}

fn print_help() {
    eprintln!(
        "bakta-annot-rs v{} - Zero-dependency pure-Rust prokaryotic genome & metagenome annotator\n\n\
         USAGE:\n\
           bakta-annot-rs annotate [OPTIONS] <genome.fa[.gz]>\n\
           bakta-annot-rs annotate -i <genome.fa[.gz]> --outdir <DIR> [OPTIONS]\n\n\
         OPTIONS:\n\
           -i, --input <FILE>          Input genome/metagenome FASTA or FASTA.gz\n\
           -o, --outdir <DIR>          Output directory (default: .)\n\
               --prefix <STR>          Output filename prefix (default: annotation)\n\
               --locus-tag <STR>       Locus tag prefix or seed, e.g. MAG or MAG_00001 (default: BAKTA)\n\
               --proteins <FILE>       Optional reference protein FASTA (.faa[.gz]) for functional transfer\n\
               --hmm-tblout <FILE>     Optional HMMER --tblout file for PFAM/TIGRFAM/COG/EC transfer\n\
           -g, --code <CODE>           Genetic code: 11, 4, 15, 25, 111, or auto (default: 11)\n\
               --auto-code             Alias for --code auto\n\
           -t, --threads <N>           Worker threads (default: 2)\n\
               --min-gene-bp <N>       Minimum complete CDS length in bp (default: 90)\n\
               --min-ident <PCT>       Minimum protein alignment % identity (default: 30.0)\n\
               --min-cov <PCT>         Minimum protein query coverage % (default: 50.0)\n\
               --evalue <VAL>          Maximum E-value for protein/HMM hits (default: 1e-6)\n\
           -c, --closed-ends           Disallow partial CDS truncated at contig edges\n\
               --no-em                 Disable EM dicodon refinement during CDS calling\n\
               --include-fasta         Append ##FASTA contig sequences to <prefix>.gff3\n\
               --skip-rrna             Skip 16S/23S/5S rRNA detection\n\
               --skip-trna             Skip cloverleaf tRNA detection\n\
               --skip-tmrna            Skip tmRNA detection\n\
               --skip-crispr           Skip CRISPR array detection\n\
               --skip-gbff             Do not write <prefix>.gbff\n\
               --skip-fna              Do not write <prefix>.fna\n\
               --meta                  Metagenome mode compatibility flag\n\
               --force                 Overwrite existing output files (default behavior)\n\
           -q, --quiet                 Suppress progress logging to stderr\n\
           -V, --version               Print version and exit\n\
           -h, --help                  Print help and exit",
        VERSION
    );
}

fn parse_args() -> Result<Cli, String> {
    let raw_args: Vec<String> = env::args().skip(1).collect();
    if raw_args.is_empty() {
        print_help();
        process::exit(0);
    }

    let mut i = 0usize;
    if raw_args[0] == "annotate" {
        i = 1;
    } else if raw_args[0] == "-h" || raw_args[0] == "--help" {
        print_help();
        process::exit(0);
    } else if raw_args[0] == "-V" || raw_args[0] == "--version" {
        println!("bakta-annot-rs {}", VERSION);
        process::exit(0);
    }

    let mut input: Option<String> = None;
    let mut outdir = PathBuf::from(".");
    let mut proteins_path: Option<String> = None;
    let mut hmm_tblout_path: Option<String> = None;
    let mut hmm_evalue = 1e-5f64;
    let mut cfg = AnnotateConfig::default();
    let mut quiet = false;

    while i < raw_args.len() {
        let arg = raw_args[i].as_str();
        let next_val = |idx: &mut usize, flag: &str| -> Result<String, String> {
            *idx += 1;
            if *idx >= raw_args.len() {
                Err(format!("missing value for {}", flag))
            } else {
                Ok(raw_args[*idx].clone())
            }
        };

        match arg {
            "-h" | "--help" => {
                print_help();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("bakta-annot-rs {}", VERSION);
                process::exit(0);
            }
            "-i" | "--input" => {
                input = Some(next_val(&mut i, arg)?);
            }
            "-o" | "--outdir" | "--output" => {
                outdir = PathBuf::from(next_val(&mut i, arg)?);
            }
            "--prefix" => {
                cfg.prefix = next_val(&mut i, arg)?;
            }
            "--locus-tag" => {
                cfg.locus_tag = next_val(&mut i, arg)?;
            }
            "--proteins" => {
                proteins_path = Some(next_val(&mut i, arg)?);
            }
            "--hmm-tblout" => {
                hmm_tblout_path = Some(next_val(&mut i, arg)?);
            }
            "-g" | "--code" | "--translation-table" => {
                let v = next_val(&mut i, arg)?;
                cfg.code_mode = GeneticCode::from_str(&v)?;
            }
            "--auto-code" => {
                cfg.code_mode = CodeMode::Auto;
            }
            "-t" | "--threads" | "--cpus" => {
                let v = next_val(&mut i, arg)?;
                let t = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
                cfg.threads = t;
                cfg.cds_cfg.threads = t;
            }
            "--min-gene-bp" => {
                let v = next_val(&mut i, arg)?;
                cfg.cds_cfg.min_gene_bp = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --min-gene-bp '{}'", v))?;
            }
            "--min-ident" => {
                let v = next_val(&mut i, arg)?;
                cfg.prot_cfg.min_identity_pct = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-ident '{}'", v))?;
            }
            "--min-cov" => {
                let v = next_val(&mut i, arg)?;
                cfg.prot_cfg.min_query_cov_pct = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-cov '{}'", v))?;
            }
            "--evalue" => {
                let v = next_val(&mut i, arg)?;
                let ev = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --evalue '{}'", v))?;
                cfg.prot_cfg.max_evalue = ev;
                hmm_evalue = ev;
            }
            "-c" | "--closed-ends" => {
                cfg.cds_cfg.closed_ends = true;
            }
            "--no-em" => {
                cfg.cds_cfg.use_em = false;
            }
            "--include-fasta" => {
                cfg.include_gff_fasta = true;
            }
            "--skip-rrna" => cfg.skip_rrna = true,
            "--skip-trna" => cfg.skip_trna = true,
            "--skip-tmrna" => cfg.skip_tmrna = true,
            "--skip-crispr" => cfg.skip_crispr = true,
            "--skip-gbff" => cfg.write_gbff = false,
            "--skip-fna" => cfg.write_fna = false,
            "--meta" | "--force" | "--keep-contig-headers" => {}
            "-q" | "--quiet" => quiet = true,
            other if !other.starts_with('-') && input.is_none() => {
                input = Some(other.to_string());
            }
            other => {
                return Err(format!("unrecognized argument '{}'", other));
            }
        }
        i += 1;
    }

    let input = input.ok_or_else(|| "missing input FASTA file (use -i <FILE> or positional path)".to_string())?;

    Ok(Cli {
        input,
        outdir,
        proteins_path,
        hmm_tblout_path,
        hmm_evalue,
        cfg,
        quiet,
    })
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let cli = parse_args().map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    let t0 = Instant::now();

    let reader = open_maybe_gz(&cli.input)?;
    let contigs = read_fasta(reader)?;

    let protein_db = if let Some(ref ppath) = cli.proteins_path {
        let r = open_maybe_gz(ppath)?;
        Some(ProteinDb::from_reader(r)?)
    } else {
        None
    };

    let hmm_hits = if let Some(ref hpath) = cli.hmm_tblout_path {
        let r = open_maybe_gz(hpath)?;
        Some(parse_hmm_tblout(r, cli.hmm_evalue)?)
    } else {
        None
    };

    let res = annotate_contigs(
        &contigs,
        &cli.cfg,
        protein_db.as_ref(),
        hmm_hits.as_ref(),
    );

    let _files = write_output_suite(&cli.outdir, &contigs, &res, &cli.cfg)?;

    if !cli.quiet {
        let s = &res.summary;
        let st = s.stats.as_ref().unwrap();
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        eprintln!(
            "[bakta-annot-rs] contigs={} bp={} GC={:.2}% N50={} coding_density={:.2}% \
             rRNA={} (16S={} 23S={} 5S={}) tRNA={} tmRNA={} CRISPR={} CDS={} \
             annotated={} hypothetical={} elapsed={:.1}ms",
            st.contig_count,
            st.total_bp,
            st.gc_pct,
            st.n50,
            s.coding_density_pct,
            s.n_rrna,
            s.n_16s,
            s.n_23s,
            s.n_5s,
            s.n_trna,
            s.n_tmrna,
            s.n_crispr,
            s.n_cds,
            s.n_annotated,
            s.n_hypothetical,
            elapsed_ms
        );
    }

    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("[bakta-annot-rs] error: {}", err);
        process::exit(1);
    }
}
