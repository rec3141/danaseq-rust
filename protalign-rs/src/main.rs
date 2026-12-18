//! CLI entry point for `protalign-rs` (`makedb` and `blastp`).

use std::env;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use protalign_rs::fasta::read_fasta_file;
use protalign_rs::index::{build_index_parallel, PdbIndexMeta};
use protalign_rs::marferret::{
    build_marferret_rollup, load_pfam, load_taxonomy, write_marferret_contigs,
    write_marferret_proteins,
};
use protalign_rs::search::{
    default_outfmt_fields, search_queries, validate_search_options, write_outfmt6_line, OutField,
    SearchOptions,
};
use protalign_rs::seeds::{default_shapes, sensitive_shapes};

fn print_usage() {
    eprintln!(
        "protalign-rs v{}\n\
         Zero-dependency pure-Rust DIAMOND-style protein aligner\n\n\
         USAGE:\n\
         \x20 protalign-rs makedb --in <ref.faa[.gz]> --db <ref.pdbidx> [--sensitive] [--max-seed-freq 2000]\n\
         \x20 protalign-rs blastp --db <ref.pdbidx> --query <q.faa[.gz]> -o <hits.tsv> [OPTIONS]\n\n\
         BLASTP OPTIONS:\n\
         \x20 -d, --db <FILE>                 Indexed protein database (.pdbidx)\n\
         \x20 -q, --query <FILE>              Query protein FASTA (.faa or .faa.gz)\n\
         \x20 -o, --out <FILE>                Output tabular hits file (or '-' for stdout)\n\
         \x20 -f, --outfmt 6 [FIELDS...]      Output columns (default: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore)\n\
         \x20 -k, --max-target-seqs <N>       Max target sequences per query (default: 25)\n\
         \x20 -e, --evalue <FLOAT>            Maximum E-value cutoff (default: 1e-5)\n\
         \x20 --min-pident, --id <FLOAT>      Minimum percent identity (default: 0)\n\
         \x20 --query-cover <FLOAT>           Minimum query coverage % (default: 0)\n\
         \x20 --subject-cover <FLOAT>         Minimum subject coverage % (default: 0)\n\
         \x20 --min-length <N>                Minimum alignment length in aa (default: 0)\n\
         \x20 --masking <0|1|none|seg|tantan> Low-complexity query masking (default: 1)\n\
         \x20 --comp-based-stats <0|1>        Composition-based score adjustment (default: 1)\n\
         \x20 -t, --threads <N>               Number of worker threads (default: 2)\n\
         \x20 --marferret-rollup <FILE>       Write MarFERReT per-contig rollup TSV directly\n\
         \x20 --marferret-proteins <FILE>     Write MarFERReT per-protein annotated TSV directly\n\
         \x20 --taxonomy <FILE>               MarFERReT taxonomies.tab[.gz] for rollup\n\
         \x20 --pfam <FILE>                   MarFERReT best_pfam_annotations.csv[.gz] for rollup\n\n\
         NOTES:\n\
         \x20 protalign-rs (.pdbidx) is an approximate DIAMOND alternative using fixed\n\
         \x20 Murphy-11 spaced seeds. Its hit sets and resulting KO counts can deviate\n\
         \x20 slightly from CheckM2+DIAMOND; use `makedb --sensitive` for higher recall.",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || matches!(args[0].as_str(), "-h" | "--help" | "help") {
        print_usage();
        return;
    }
    if matches!(args[0].as_str(), "-V" | "--version" | "version") {
        println!("protalign-rs {}", env!("CARGO_PKG_VERSION"));
        return;
    }

    let res = match args[0].as_str() {
        "makedb" => run_makedb(&args[1..]),
        "blastp" => run_blastp(&args[1..]),
        other => {
            eprintln!("error: unknown subcommand '{}'", other);
            print_usage();
            process::exit(2);
        }
    };

    if let Err(e) = res {
        eprintln!("error: {}", e);
        process::exit(1);
    }
}

fn next_arg(args: &[String], i: &mut usize, flag: &str) -> io::Result<String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, format!("missing value for {}", flag)))
}

fn run_makedb(args: &[String]) -> io::Result<()> {
    let mut in_path: Option<PathBuf> = None;
    let mut db_path: Option<PathBuf> = None;
    let mut sensitive = false;
    let mut max_seed_freq: u32 = 2000;
    let mut threads: usize = 2;
    let mut quiet = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--in" | "-i" => in_path = Some(PathBuf::from(next_arg(args, &mut i, "--in")?)),
            "--db" | "-d" | "-o" | "--out" => {
                db_path = Some(PathBuf::from(next_arg(args, &mut i, "--db")?))
            }
            "--sensitive" => sensitive = true,
            "--max-seed-freq" => {
                let v = next_arg(args, &mut i, "--max-seed-freq")?;
                max_seed_freq = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --max-seed-freq '{}'", v))
                })?;
            }
            "--threads" | "-t" => {
                let v = next_arg(args, &mut i, "--threads")?;
                threads = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --threads '{}'", v))
                })?;
            }
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown makedb option '{}'", other),
                ));
            }
        }
        i += 1;
    }

    let in_path = in_path
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "makedb requires --in <ref.faa>"))?;
    let db_path = db_path
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "makedb requires --db <ref.pdbidx>"))?;

    let t0 = Instant::now();
    let records = read_fasta_file(&in_path)?;
    let shapes = if sensitive {
        sensitive_shapes()
    } else {
        default_shapes()
    };
    let (total_residues, total_seeds) =
        build_index_parallel(&records, &shapes, max_seed_freq, threads, &db_path)?;

    if !quiet {
        eprintln!(
            "[protalign-rs makedb] indexed {} proteins ({} aa, {} shapes, {} seeds) in {:.2}s -> {}",
            records.len(),
            total_residues,
            shapes.len(),
            total_seeds,
            t0.elapsed().as_secs_f64(),
            db_path.display()
        );
    }
    Ok(())
}

fn run_blastp(args: &[String]) -> io::Result<()> {
    let mut db_path: Option<PathBuf> = None;
    let mut query_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut marferret_contigs: Option<PathBuf> = None;
    let mut marferret_proteins: Option<PathBuf> = None;
    let mut taxonomy_path: Option<PathBuf> = None;
    let mut pfam_path: Option<PathBuf> = None;
    let mut opts = SearchOptions::default();
    let mut out_fields = default_outfmt_fields();
    let mut quiet = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--db" | "-d" => db_path = Some(PathBuf::from(next_arg(args, &mut i, "--db")?)),
            "--query" | "-q" => {
                query_path = Some(PathBuf::from(next_arg(args, &mut i, "--query")?))
            }
            "--out" | "-o" => out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")?)),
            "--max-target-seqs" | "-k" => {
                let v = next_arg(args, &mut i, "--max-target-seqs")?;
                opts.max_target_seqs = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --max-target-seqs '{}'", v))
                })?;
            }
            "--evalue" | "-e" => {
                let v = next_arg(args, &mut i, "--evalue")?;
                opts.max_evalue = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --evalue '{}'", v))
                })?;
            }
            "--min-pident" | "--id" => {
                let v = next_arg(args, &mut i, "--min-pident")?;
                opts.min_pident = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --min-pident '{}'", v))
                })?;
            }
            "--query-cover" => {
                let v = next_arg(args, &mut i, "--query-cover")?;
                opts.min_qcov = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --query-cover '{}'", v))
                })?;
            }
            "--subject-cover" => {
                let v = next_arg(args, &mut i, "--subject-cover")?;
                opts.min_scov = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --subject-cover '{}'", v))
                })?;
            }
            "--min-length" => {
                let v = next_arg(args, &mut i, "--min-length")?;
                opts.min_length = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --min-length '{}'", v))
                })?;
            }
            "--masking" => {
                let v = next_arg(args, &mut i, "--masking")?;
                opts.masking = match v.to_ascii_lowercase().as_str() {
                    "0" | "none" | "false" | "off" => false,
                    "1" | "seg" | "tantan" | "true" | "on" => true,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid --masking '{}'", v),
                        ));
                    }
                };
            }
            "--seg" => {
                let v = next_arg(args, &mut i, "--seg")?;
                opts.masking = match v.to_ascii_lowercase().as_str() {
                    "no" | "0" | "false" => false,
                    "yes" | "1" | "true" => true,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid --seg '{}'", v),
                        ));
                    }
                };
            }
            "--comp-based-stats" => {
                let v = next_arg(args, &mut i, "--comp-based-stats")?;
                opts.comp_based_stats = match v.to_ascii_lowercase().as_str() {
                    "0" | "false" | "off" | "no" => false,
                    "1" | "2" | "3" | "4" | "true" | "on" | "yes" => true,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid --comp-based-stats '{}'", v),
                        ));
                    }
                };
            }
            "--threads" | "-t" => {
                let v = next_arg(args, &mut i, "--threads")?;
                opts.threads = v.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --threads '{}'", v))
                })?;
            }
            "--max-candidate-gb" => {
                let v = next_arg(args, &mut i, "--max-candidate-gb")?;
                let gb: usize = v.parse().ok().filter(|&g| g > 0 && g < 1 << 20).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid --max-candidate-gb '{}'", v))
                })?;
                opts.max_candidate_bytes = gb << 30;
            }
            "--outfmt" | "-f" => {
                let fmt = next_arg(args, &mut i, "--outfmt")?;
                // Accept either `"6 qseqid sseqid ..."` as one argument or `6` followed by field tokens.
                let mut tokens: Vec<String> = fmt.split_whitespace().map(|s| s.to_string()).collect();
                if tokens.is_empty() || tokens[0] != "6" {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("only tabular --outfmt 6 is supported (got '{}')", fmt),
                    ));
                }
                tokens.remove(0);
                while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                    if OutField::parse(&args[i + 1]).is_some() {
                        i += 1;
                        tokens.push(args[i].clone());
                    } else {
                        break;
                    }
                }
                if !tokens.is_empty() {
                    let mut parsed = Vec::with_capacity(tokens.len());
                    for tok in tokens {
                        let f = OutField::parse(&tok).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!("unsupported outfmt 6 field '{}'", tok),
                            )
                        })?;
                        parsed.push(f);
                    }
                    out_fields = parsed;
                }
            }
            "--marferret-rollup" => {
                marferret_contigs = Some(PathBuf::from(next_arg(args, &mut i, "--marferret-rollup")?))
            }
            "--marferret-proteins" => {
                marferret_proteins = Some(PathBuf::from(next_arg(
                    args,
                    &mut i,
                    "--marferret-proteins",
                )?))
            }
            "--taxonomy" => {
                taxonomy_path = Some(PathBuf::from(next_arg(args, &mut i, "--taxonomy")?))
            }
            "--pfam" => pfam_path = Some(PathBuf::from(next_arg(args, &mut i, "--pfam")?)),
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown blastp option '{}'", other),
                ));
            }
        }
        i += 1;
    }

    validate_search_options(&opts)?;

    let db_path = db_path
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "blastp requires --db <ref.pdbidx>"))?;
    let query_path = query_path
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "blastp requires --query <q.faa>"))?;

    let t0 = Instant::now();
    let meta = PdbIndexMeta::open(&db_path)?;
    let queries = read_fasta_file(&query_path)?;
    let hits = search_queries(&meta, &db_path, &queries, &opts)?;

    // Write tabular outfmt 6 hits
    if let Some(ref path) = out_path {
        if path.to_str() == Some("-") {
            let stdout = io::stdout();
            let mut w = BufWriter::new(stdout.lock());
            for hit in &hits {
                write_outfmt6_line(&mut w, hit, &queries, &meta, &out_fields)?;
            }
            w.flush()?;
        } else {
            let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
            for hit in &hits {
                write_outfmt6_line(&mut w, hit, &queries, &meta, &out_fields)?;
            }
            w.flush()?;
        }
    } else {
        let stdout = io::stdout();
        let mut w = BufWriter::new(stdout.lock());
        for hit in &hits {
            write_outfmt6_line(&mut w, hit, &queries, &meta, &out_fields)?;
        }
        w.flush()?;
    }

    // Optional direct MarFERReT per-protein + per-contig rollup
    if marferret_contigs.is_some() || marferret_proteins.is_some() {
        let tax_map = match taxonomy_path {
            Some(ref p) => load_taxonomy(p)?,
            None => Default::default(),
        };
        let pfam_map = match pfam_path {
            Some(ref p) => load_pfam(p)?,
            None => Default::default(),
        };
        let (prot_rows, contig_rows) =
            build_marferret_rollup(&hits, &queries, &meta, &tax_map, &pfam_map);
        if let Some(ref p) = marferret_proteins {
            write_marferret_proteins(p, &prot_rows)?;
        }
        if let Some(ref p) = marferret_contigs {
            write_marferret_contigs(p, &contig_rows)?;
        }
    }

    if !quiet {
        eprintln!(
            "[protalign-rs blastp] searched {} queries against {} targets ({} hits) in {:.2}s (threads={})",
            queries.len(),
            meta.num_seqs,
            hits.len(),
            t0.elapsed().as_secs_f64(),
            opts.threads
        );
    }

    Ok(())
}
