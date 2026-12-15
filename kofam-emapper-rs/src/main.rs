//! CLI entry point for `kofam-emapper-rs`:
//!   - `kofam`: KofamScan (`exec_annotation`) adaptive-threshold KO assignment & native Plan-7 HMM search
//!   - `emapper`: eggNOG-mapper v2 orthology transfer & 21-column `.emapper.annotations` generator
//!   - `kegg-decoder`: KEGG-Decoder biogeochemical pathway completeness matrix & inline SVG heatmap

use std::collections::BTreeSet;
use std::env;
use std::path::PathBuf;
use std::process;

use kofam_emapper_rs::emapper::{execute_emapper, EmapperConfig};
use kofam_emapper_rs::kegg_decoder::{execute_kegg_decoder, DecoderConfig, MatrixLayout};
use kofam_emapper_rs::kofam::{execute_kofam, KofamConfig, KofamFormat};

fn print_main_help() {
    eprintln!(
        "kofam-emapper-rs {} — pure-Rust KofamScan, eggNOG-mapper & KEGG-Decoder engine\n\n\
         USAGE:\n\
           kofam-emapper-rs <SUBCOMMAND> [OPTIONS]\n\n\
         SUBCOMMANDS:\n\
           kofam          Adaptive KOfam score gating (--tblout/--domtblout) or native Plan-7 HMM search (--faa + --profiles)\n\
           emapper        eggNOG-mapper v2 orthology transfer (--hits or --faa + --db) emitting 21-col .emapper.annotations\n\
           kegg-decoder   Biogeochemical pathway completeness (>=90 pathways), TSV/JSON matrix & standalone SVG heatmap\n\n\
         Run `kofam-emapper-rs <SUBCOMMAND> --help` for subcommand options.",
        env!("CARGO_PKG_VERSION")
    );
}

fn print_kofam_help() {
    eprintln!(
        "USAGE: kofam-emapper-rs kofam --ko-list <ko_list> [INPUT] [OPTIONS]\n\n\
         INPUTS (choose score-gating OR native HMM mode):\n\
           --tblout <file[.gz]>          HMMER3 --tblout hits table\n\
           --domtblout <file[.gz]>       HMMER3 --domtblout domain hits table\n\
           --faa <proteins.faa[.gz]>     Query proteins FASTA for native Plan-7 HMM search\n\
           --profiles <hmm|dir|hal>      KOfam HMM file, directory of .hmm files, or .hal list\n\
           --hmmscan-bin <path>          Optional external hmmsearch/hmmscan-rs binary\n\n\
         OPTIONS:\n\
           --ko-list <file[.gz]>         KOfam ko_list adaptive threshold table (required)\n\
           -o, --output <file>           Output file path (default: stdout)\n\
           -f, --format <fmt>            detail-tsv (default), detail, mapper, mapper-one-line\n\
           --threshold-scale <f>         Multiplier on ko_list thresholds (default: 1.0)\n\
           -E, --evalue <f>              Max E-value required for significance (*) (default: none)\n\
           --significant-only            Emit only hits passing adaptive threshold (*)\n\
           --report-unannotated          Include unannotated genes (default: on for mapper, off for detail)\n\
           --no-report-unannotated       Omit unannotated genes\n\
           --ko-filter <K00001,K00002>   Restrict native search to listed KOs\n\
           --max-profiles <N>            Cap number of HMM profiles searched\n\
           --threads, --cpu <N>          Worker threads (default: 2)\n\
           --max                         Disable MSV/Viterbi acceleration filters\n\
           --nobias                      Disable Null2 composition bias correction\n\
           --json <file>                 Write telemetry JSON summary"
    );
}

fn print_emapper_help() {
    eprintln!(
        "USAGE: kofam-emapper-rs emapper [INPUT] [OPTIONS]\n\n\
         INPUTS:\n\
           --hits <m8.tsv[.gz]>          DIAMOND/BLAST/protalign-rs tabular or .seed_orthologs hits\n\
           --faa <proteins.faa[.gz]>     Query proteins FASTA (for qcov, --db search, or direct annotation)\n\
           --db <ref.faa[.gz]>           Reference protein FASTA for built-in Murphy-11 spaced-seed search\n\
           --annot-tsv <file[.gz]>       Annotation lookup table (eggNOG 21-col, Bakta TSV, or headered TSV)\n\n\
         OPTIONS:\n\
           -o, --output <file>           Output 21-column .emapper.annotations file (default: stdout)\n\
           --seed-orthologs <file>       Optional 4-column .emapper.seed_orthologs output\n\
           -E, --evalue <f>              Max E-value cutoff (default: 1e-3)\n\
           --min-pident <f>              Minimum percent identity 0..100 (default: 0.0)\n\
           --min-qcov <f>                Minimum query coverage 0..100 (default: 0.0)\n\
           --min-score <f>               Minimum bitscore cutoff (default: 0.0)\n\
           --threads, --cpu <N>          Worker threads (default: 2)\n\
           --json <file>                 Write telemetry JSON summary"
    );
}

fn print_decoder_help() {
    eprintln!(
        "USAGE: kofam-emapper-rs kegg-decoder [INPUT] [OPTIONS]\n\n\
         INPUTS:\n\
           -i, --input <file[.gz]>       2-column KEGG-decoder input (<mag>_<gene>\\tKO)\n\
           --kofam <tsv[.gz]>            KofamScan detail-tsv or mapper file\n\
           --emapper <tsv[.gz]>          eggNOG-mapper 21-col .emapper.annotations file\n\
           --community-annotations <tsv> Merged community_annotations.tsv file\n\
           --per-mag-dir <dir>           Directory of per-MAG annotation TSVs\n\
           --bins <contig2bin.tsv>       Contig-to-bin mapping table\n\
           --gff <genes.gff3[.gz]>       Optional GFF3 for locus-tag -> contig mapping\n\
           --bakta-tsv <annot.tsv[.gz]>  Optional Bakta TSV for locus-tag -> contig mapping\n\n\
         OPTIONS:\n\
           -o, --output <file>           Completeness matrix TSV (default: stdout)\n\
           --svg <file.svg>              Standalone clustered inline SVG heatmap\n\
           --svg-only-active             Hide all-zero pathways in SVG heatmap\n\
           --json <file.json>            Structured JSON summary with top pathways per MAG\n\
           --write-decoder-input <file>  Also emit sanitized 2-col KEGG-decoder input TSV\n\
           --transpose                   Emit Function\\tMAG1\\tMAG2... instead of MAG rows\n\
           --include-community           Add COMMUNITY aggregate row across all KOs\n\
           --threads, --cpu <N>          Worker threads (default: 2)"
    );
}

fn next_val<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, String> {
    *i += 1;
    args.get(*i)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("{} requires a value", flag))
}

fn run_kofam_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = KofamConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_kofam_help();
                return Ok(());
            }
            "--ko-list" | "-k" => cfg.ko_list = PathBuf::from(next_val(args, &mut i, a)?),
            "--tblout" => cfg.tblout = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--domtblout" => cfg.domtblout = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--faa" | "-i" => cfg.faa = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--profiles" | "--profile" | "-p" => {
                cfg.profiles = Some(PathBuf::from(next_val(args, &mut i, a)?))
            }
            "--hmmscan-bin" => cfg.hmmscan_bin = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "-o" | "--output" => cfg.output = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--json" => cfg.json_out = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "-f" | "--format" => cfg.format = KofamFormat::parse(next_val(args, &mut i, a)?)?,
            "--threshold-scale" => {
                let v = next_val(args, &mut i, a)?;
                cfg.threshold_scale = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --threshold-scale '{}'", v))?;
            }
            "-E" | "--evalue" => {
                let v = next_val(args, &mut i, a)?;
                cfg.max_evalue = Some(
                    v.parse::<f64>()
                        .map_err(|_| format!("invalid --evalue '{}'", v))?,
                );
            }
            "--significant-only" => cfg.significant_only = true,
            "--report-unannotated" => cfg.report_unannotated = Some(true),
            "--no-report-unannotated" => cfg.report_unannotated = Some(false),
            "--max" => cfg.max_mode = true,
            "--nobias" => cfg.use_bias = false,
            "--ko-filter" => {
                let v = next_val(args, &mut i, a)?;
                let mut set = cfg.ko_filter.take().unwrap_or_default();
                for tok in v.split(',') {
                    let t = tok.trim();
                    if !t.is_empty() {
                        set.insert(t.to_string());
                    }
                }
                cfg.ko_filter = Some(set);
            }
            "--max-profiles" => {
                let v = next_val(args, &mut i, a)?;
                cfg.max_profiles = Some(
                    v.parse::<usize>()
                        .map_err(|_| format!("invalid --max-profiles '{}'", v))?,
                );
            }
            "--threads" | "--cpu" | "-t" => {
                let v = next_val(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
            }
            other if !other.starts_with('-') && cfg.faa.is_none() => {
                cfg.faa = Some(PathBuf::from(other));
            }
            other => return Err(format!("unknown kofam argument: '{}'", other)),
        }
        i += 1;
    }

    let stats = execute_kofam(&cfg)?;
    eprintln!(
        "[kofam] mode={} raw={} reported={} significant={} genes={} kos={} elapsed={:.3}s",
        stats.mode,
        stats.raw_hits,
        stats.reported_hits,
        stats.significant_hits,
        stats.annotated_genes,
        stats.unique_significant_kos,
        stats.elapsed_sec
    );
    Ok(())
}

fn run_emapper_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = EmapperConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_emapper_help();
                return Ok(());
            }
            "--hits" => cfg.hits = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--faa" | "-i" => cfg.faa = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--db" => cfg.db = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--annot-tsv" => cfg.annot_tsv = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "-o" | "--output" => cfg.output = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--seed-orthologs" => {
                cfg.seed_orthologs_out = Some(PathBuf::from(next_val(args, &mut i, a)?))
            }
            "--json" => cfg.json_out = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "-E" | "--evalue" => {
                let v = next_val(args, &mut i, a)?;
                cfg.max_evalue = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --evalue '{}'", v))?;
            }
            "--min-pident" => {
                let v = next_val(args, &mut i, a)?;
                cfg.min_pident = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-pident '{}'", v))?;
            }
            "--min-qcov" => {
                let v = next_val(args, &mut i, a)?;
                cfg.min_qcov = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-qcov '{}'", v))?;
            }
            "--min-score" => {
                let v = next_val(args, &mut i, a)?;
                cfg.min_score = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-score '{}'", v))?;
            }
            "--threads" | "--cpu" | "-t" => {
                let v = next_val(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
            }
            other => return Err(format!("unknown emapper argument: '{}'", other)),
        }
        i += 1;
    }

    let stats = execute_emapper(&cfg)?;
    eprintln!(
        "[emapper] mode={} selected={} tsv={} builtin={} ko={} cog={} ec={} go={} pfam={} elapsed={:.3}s",
        stats.mode,
        stats.seed_orthologs_selected,
        stats.annotated_from_tsv,
        stats.annotated_from_builtin,
        stats.annotated_with_ko,
        stats.annotated_with_cog,
        stats.annotated_with_ec,
        stats.annotated_with_go,
        stats.annotated_with_pfam,
        stats.elapsed_sec
    );
    Ok(())
}

fn run_decoder_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = DecoderConfig::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-h" | "--help" => {
                print_decoder_help();
                return Ok(());
            }
            "-i" | "--input" => cfg.input = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--kofam" => cfg.kofam = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--emapper" => cfg.emapper = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--community-annotations" => {
                cfg.community_annotations = Some(PathBuf::from(next_val(args, &mut i, a)?))
            }
            "--per-mag-dir" => cfg.per_mag_dir = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--bins" => cfg.bins = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--gff" | "--gff3" => cfg.gff = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--bakta-tsv" => cfg.bakta_tsv = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "-o" | "--output" => cfg.output = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--svg" => cfg.svg_out = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--svg-only-active" => cfg.svg_only_active = true,
            "--json" => cfg.json_out = Some(PathBuf::from(next_val(args, &mut i, a)?)),
            "--write-decoder-input" => {
                cfg.write_decoder_input = Some(PathBuf::from(next_val(args, &mut i, a)?))
            }
            "--transpose" => cfg.layout = MatrixLayout::PathwayRows,
            "--include-community" => cfg.include_community = true,
            "-v" => {
                // Accept upstream KEGG-decoder `-v static|none` flag for drop-in CLI compatibility.
                let _ = next_val(args, &mut i, a)?;
            }
            "--threads" | "--cpu" | "-t" => {
                let v = next_val(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads '{}'", v))?
                    .max(1);
            }
            other => return Err(format!("unknown kegg-decoder argument: '{}'", other)),
        }
        i += 1;
    }

    let stats = execute_kegg_decoder(&cfg)?;
    eprintln!(
        "[kegg-decoder] genomes={} pathways={} ko_assignments={} svg={} elapsed={:.3}s",
        stats.n_genomes,
        stats.n_pathways,
        stats.total_ko_assignments,
        stats.svg_written,
        stats.elapsed_sec
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_main_help();
        process::exit(2);
    }

    let res = match args[0].as_str() {
        "-h" | "--help" => {
            print_main_help();
            Ok(())
        }
        "-V" | "--version" => {
            println!("kofam-emapper-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        "kofam" => run_kofam_cli(&args[1..]),
        "emapper" => run_emapper_cli(&args[1..]),
        "kegg-decoder" => run_decoder_cli(&args[1..]),
        other => Err(format!(
            "unknown subcommand '{}' (expected kofam, emapper, or kegg-decoder)",
            other
        )),
    };

    if let Err(err) = res {
        eprintln!("kofam-emapper-rs error: {}", err);
        process::exit(1);
    }
    let _ = BTreeSet::<String>::new();
}
